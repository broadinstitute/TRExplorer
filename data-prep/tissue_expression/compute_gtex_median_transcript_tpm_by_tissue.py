"""Step 1 of the tissue expression pipeline (see README.md): computes each GTEx v10 transcript's median TPM in each
tissue that has at least --min-samples-per-tissue samples, the way gnomAD's pext does (Hail's lower median), by
streaming the per-sample transcript TPM file one line at a time.

Outputs, in --output-dir:
  GTExV10_median_transcript_TPM_by_tissue.tsv.gz: transcript_id, gene_id, then one column per included tissue
      (gnomAD's tissue names, in alphabetical order). These medians feed pext (step 2's check against gnomAD's file,
      and the pext shown on the locus page by step 3).
  GTExV10_tissues.tsv: every tissue in the TPM file, with its display name (empty for the small laser-capture
      subsamples, which tissue_to_tissue_category.tsv doesn't list), its number of samples in the file and whether it is
      included.

Usage:
    python3 compute_gtex_median_transcript_tpm_by_tissue.py \
        --transcript-tpm-tsv downloads/GTEx_Analysis_v10_RSEMv1.3.3_transcripts_tpm.txt.gz \
        --sample-attributes-tsv downloads/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt
"""

import argparse
import collections
import gzip
from pathlib import Path

import numpy as np

from transcripts_spanning_loci_utils import GTEX_V10_SOURCE, compute_lower_median, \
    convert_gtex_tissue_name_to_gnomad_style, format_number_for_tsv, read_tissue_to_tissue_category_tsv

ROWS_PER_CHUNK = 500


def read_gtex_tissue_of_each_sample(sample_attributes_tsv):
    """Returns {sample id: tissue name in gnomAD's form} from GTEx's sample attributes file (SAMPID and SMTSD)."""
    tissue_by_sample_id = {}
    with open(sample_attributes_tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        sample_id_column, tissue_column = header.index("SAMPID"), header.index("SMTSD")
        for line in f:
            fields = line.rstrip("\n").split("\t")
            tissue_by_sample_id[fields[sample_id_column]] = convert_gtex_tissue_name_to_gnomad_style(
                fields[tissue_column])
    return tissue_by_sample_id


def select_gtex_tissues_and_samples(tpm_file_sample_ids, tissue_by_sample_id, known_tissues, min_samples_per_tissue):
    """Groups the TPM file's samples by tissue and picks the tissues with enough samples.

    Args:
        tpm_file_sample_ids (list): the sample ids in the TPM file's header, in column order.
        tissue_by_sample_id (dict): sample id -> tissue, from read_gtex_tissue_of_each_sample.
        known_tissues (iterable): the GTEx tissues in tissue_to_tissue_category.tsv.
        min_samples_per_tissue (int): tissues with fewer samples are left out.

    Returns:
        tuple: (included_tissues, sample_columns_by_tissue, sample_count_by_tissue), where included_tissues is sorted
            alphabetically, sample_columns_by_tissue maps every tissue to its samples' 0-based positions among
            tpm_file_sample_ids, and sample_count_by_tissue counts every tissue's samples.
    """
    missing = [s for s in tpm_file_sample_ids if s not in tissue_by_sample_id]
    if missing:
        raise ValueError(f"{len(missing)} samples of the TPM file are not in the sample attributes file, eg. {missing[:3]}")
    sample_columns_by_tissue = collections.defaultdict(list)
    for column, sample_id in enumerate(tpm_file_sample_ids):
        sample_columns_by_tissue[tissue_by_sample_id[sample_id]].append(column)
    sample_count_by_tissue = {t: len(c) for t, c in sample_columns_by_tissue.items()}
    included_tissues = sorted(t for t, n in sample_count_by_tissue.items() if n >= min_samples_per_tissue)
    unknown = set(included_tissues) - set(known_tissues)
    if unknown:
        raise ValueError(f"Tissues missing from tissue_to_tissue_category.tsv: {sorted(unknown)}")
    return included_tissues, dict(sample_columns_by_tissue), sample_count_by_tissue


def compute_median_tpm_by_tissue(tpm_rows, sample_columns_of_included_tissues):
    """Returns a (rows, tissues) array of each row's lower median TPM over each tissue's samples.

    Args:
        tpm_rows (numpy.ndarray): (rows, samples) TPM values.
        sample_columns_of_included_tissues (list): for each tissue, the sample columns of its samples.
    """
    return np.column_stack([compute_lower_median(tpm_rows[:, columns], axis=1)
                            for columns in sample_columns_of_included_tissues])


def write_median_rows(output_file, transcript_and_gene_ids, tpm_rows, sample_columns_of_included_tissues):
    """Writes one line per row: transcript id, gene id and the medians."""
    medians = compute_median_tpm_by_tissue(np.array(tpm_rows), sample_columns_of_included_tissues)
    for (transcript_id, gene_id), row in zip(transcript_and_gene_ids, medians):
        output_file.write("\t".join([transcript_id, gene_id] + [format_number_for_tsv(v) for v in row]) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--transcript-tpm-tsv", required=True, help="GTEx's per-sample transcript TPM file")
    parser.add_argument("--sample-attributes-tsv", required=True, help="GTEx's sample attributes file")
    parser.add_argument("--tissue-to-tissue-category-tsv", default=str(Path(__file__).parent / "tissue_to_tissue_category.tsv"))
    parser.add_argument("--min-samples-per-tissue", type=int, default=50)
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()

    _, tissues_by_source = read_tissue_to_tissue_category_tsv(args.tissue_to_tissue_category_tsv)
    display_name_by_tissue = {t["tissue"]: t["display_name"] for t in tissues_by_source[GTEX_V10_SOURCE]}
    tissue_by_sample_id = read_gtex_tissue_of_each_sample(args.sample_attributes_tsv)
    output_dir = Path(args.output_dir)

    with gzip.open(args.transcript_tpm_tsv, "rt") as f, \
            gzip.open(output_dir / "GTExV10_median_transcript_TPM_by_tissue.tsv.gz", "wt", compresslevel=6) as out:
        header = f.readline().rstrip("\n").split("\t")
        if header[:2] != ["transcript_id", "gene_id"]:
            raise ValueError(f"Unexpected TPM file header: {header[:3]}")
        sample_ids = header[2:]
        included_tissues, sample_columns_by_tissue, sample_count_by_tissue = select_gtex_tissues_and_samples(
            sample_ids, tissue_by_sample_id, display_name_by_tissue, args.min_samples_per_tissue)
        print(f"{len(sample_ids):,} samples in {len(sample_count_by_tissue)} tissues; {len(included_tissues)} tissues "
              f"have at least {args.min_samples_per_tissue} samples")
        with open(output_dir / "GTExV10_tissues.tsv", "w") as tissues_file:
            tissues_file.write("tissue\ttissue_display_name\tnum_samples\tincluded\n")
            for tissue in sorted(sample_count_by_tissue):
                tissues_file.write(f"{tissue}\t{display_name_by_tissue.get(tissue, '')}\t{sample_count_by_tissue[tissue]}\t"
                                   f"{'yes' if tissue in included_tissues else 'no'}\n")

        sample_columns_of_included_tissues = [np.array(sample_columns_by_tissue[t]) for t in included_tissues]
        out.write("\t".join(["transcript_id", "gene_id"] + included_tissues) + "\n")
        ids, rows, n_rows = [], [], 0
        for line in f:
            transcript_id, gene_id, values = line.rstrip("\n").split("\t", 2)
            row = np.fromstring(values, dtype=np.float64, sep="\t")
            if len(row) != len(sample_ids):
                raise ValueError(f"{transcript_id} has {len(row)} values instead of {len(sample_ids)}")
            ids.append((transcript_id, gene_id))
            rows.append(row)
            if len(rows) == ROWS_PER_CHUNK:
                write_median_rows(out, ids, rows, sample_columns_of_included_tissues)
                n_rows += len(rows)
                ids, rows = [], []
                if n_rows % 20000 == 0:
                    print(f"{n_rows:,} transcripts done")
        if rows:
            write_median_rows(out, ids, rows, sample_columns_of_included_tissues)
            n_rows += len(rows)
    print(f"Wrote the medians of {n_rows:,} transcripts in {len(included_tissues)} tissues to {output_dir}")


if __name__ == "__main__":
    main()

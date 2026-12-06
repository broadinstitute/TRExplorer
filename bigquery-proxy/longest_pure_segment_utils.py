"""The strict count of a motif's longest pure segment, with no dependencies, so that jobs whose images lack the BigQuery
libraries can use it too."""


def compute_longest_pure_segment_repeat_count(sequence, motif):
    """Returns the longest pure segment (LPS) of a motif in a sequence: the largest number of consecutive copies of the
    motif, starting at any position. trgt-lps, which measured the HPRC256 alleles, gives this count for most alleles
    but not all (see bigquery_loader_utils.compute_hprc256_reference_lps_repeat_count). Case is ignored, since the
    reference genome writes repeats in lowercase.

    Args:
        sequence (str): the sequence to search
        motif (str): the repeat motif

    Returns:
        int: the number of copies, 0 if the motif doesn't occur
    """
    sequence = sequence.upper()
    motif = motif.upper()
    if not motif:
        return 0
    motif_size = len(motif)
    # Visits only the positions where the motif occurs: the run that ends with the copy at a position is one longer
    # than the run that ends with the copy just before it
    run_length_ending_at_position = {}
    longest_run = 0
    position = sequence.find(motif)
    while position != -1:
        run_length = run_length_ending_at_position.get(position - motif_size, 0) + 1
        run_length_ending_at_position[position] = run_length
        longest_run = max(longest_run, run_length)
        position = sequence.find(motif, position + 1)
    return longest_run

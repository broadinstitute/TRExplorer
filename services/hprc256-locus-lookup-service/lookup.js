/*
 * Looks up the rows of one TRExplorer locus in one of two tables in gs://tandem-repeat-explorer:
 *   - the HPRC256 per-sample table: one row per (LocusId, genotyped interval), with the 256 samples'
 *     allele sizes, purity, methylation and allele sequence ids, plus the interval's distinct allele
 *     sequences. Its row index header lists the 256 sample ids in code order.
 *   - the Asm305 table: one row per locus, whose interval is the locus itself and whose vc column is
 *     empty, with the 305 assembled genomes' allele sizes and allele sequence ids (no purity or
 *     methylation), plus the locus's distinct allele sequences. Its row index header lists the 305
 *     genome ids in code order, on a line of its own name.
 *
 * Both tables have the same columns and are stored the same way, as two files:
 *   - the data file (.tsv.gz): a gzip member holding the header lines, then one gzip member per row.
 *   - the row index (.row_offsets.tsv.gz, bgzipped, with a .tbi): one line per data row, positioned at
 *     the row's LocusId and giving the byte offset and length of the row's gzip member.
 * A row can be megabytes long, and the rows of all the loci in a variation cluster share one interval,
 * so a lookup reads only the requested LocusId's index lines and then only the bytes of its own rows.
 * Running the query here, in the bucket's region, spares the browser from downloading the index.
 */
import { open } from 'node:fs/promises'
import { promisify } from 'node:util'
import { gunzip } from 'node:zlib'

import { TabixIndexedFile } from '@gmod/tabix'

/* Where createLocusTable finds each table's data file: the URL in the environment variable named by
 * dataFileUrlEnvironmentVariableName, else the local file in the one named by
 * dataFilePathEnvironmentVariableName, else dataFilePublicUrl. A lookup returns the sample ids in
 * code order that the row index header lists on the line that starts with
 * sampleIdsInCodeOrderHeaderPrefix, which must list sampleIdCount ids. */
export const HPRC256_TABLE_SETTINGS = {
    dataFileUrlEnvironmentVariableName: 'HPRC256_TABLE_URL',
    dataFilePathEnvironmentVariableName: 'HPRC256_TABLE_PATH',
    dataFilePublicUrl: 'https://storage.googleapis.com/tandem-repeat-explorer/HPRC256_data_for_each_locus_page/2026_05_19_strict_lps/HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz',
    sampleIdsInCodeOrderHeaderPrefix: '##HPRC256_sample_ids_in_code_order=',
    sampleIdCount: 256,
}

export const ASM305_TABLE_SETTINGS = {
    dataFileUrlEnvironmentVariableName: 'ASM305_TABLE_URL',
    dataFilePathEnvironmentVariableName: 'ASM305_TABLE_PATH',
    dataFilePublicUrl: 'https://storage.googleapis.com/tandem-repeat-explorer/Asm305_data_for_each_locus_page/2026_12_04_v2/Asm305_allele_sequences_by_locus.tsv.gz',
    sampleIdsInCodeOrderHeaderPrefix: '##Asm305_sample_ids_in_code_order=',
    sampleIdCount: 305,
}

const DATA_FILE_SUFFIX = '.tsv.gz'
const ROW_INDEX_FILE_SUFFIX = '.row_offsets.tsv.gz'

// The row index's columns: chrom, locus_start_0based, locus_end_1based, LocusId, interval,
// row_byte_offset, row_compressed_byte_length.
const ROW_INDEX_COLUMN_COUNT = 7

// The data file's columns: chrom, start_0based, end_1based, LocusId, interval, vc, trid,
// per_sample_entries, unique_alleles.
const DATA_FILE_COLUMN_COUNT = 9

// Tabix indexes positions below 2^29; @gmod/tabix warns on every query that starts beyond it.
const TABIX_MAX_POSITION = 2 ** 29

// How long one read (of the index or of one row) may take before it is reported as failed, so a
// stalled read can't hold the request open until the platform's request timeout.
const READ_TIMEOUT_MS = 10000

// The library's default cache keeps up to 1 GiB of decompressed index chunks for 3 minutes, sized
// for a genome browser panning over a region. Lookups rarely repeat, so with the default, memory grows
// with every distinct lookup until it outgrows the instance. The cache holds only row index chunks
// (data rows are read with their own Range requests and not cached). A lookup reads one chunk, 16 to
// 66 KB compressed in the whole-genome row index, about 4 times that once decompressed, so 16 MiB
// keeps the last 60 to 250 chunks: enough for repeated and nearby lookups, at under 1% of the
// instance's memory.
const CHUNK_CACHE_BYTES = 16 * 2 ** 20

// Runs in the libuv thread pool rather than on the event loop, so decompressing a large row doesn't
// hold up the other requests the instance is serving.
const gunzipAsync = promisify(gunzip)

/* Returns the bytes [offset, offset + length) of the file at url, through an HTTP Range request.
 * Throws unless the server answers 206 with exactly that many bytes. */
const fetchByteRange = async (url, offset, length, signal) => {
    const response = await fetch(url, {
        // identity: a compressed answer to a Range request would not be the stored bytes.
        headers: { Range: `bytes=${offset}-${offset + length - 1}`, 'Accept-Encoding': 'identity' },
        signal,
    })
    if (response.status !== 206) {
        // A 200 would carry the whole file, so don't download it.
        await response.body?.cancel()
        throw new Error(`The request for bytes ${offset}-${offset + length - 1} of ${url} got HTTP ${response.status} instead of 206`)
    }
    const bytes = Buffer.from(await response.arrayBuffer())
    if (bytes.length !== length) {
        throw new Error(`The request for bytes ${offset}-${offset + length - 1} of ${url} got ${bytes.length} bytes instead of ${length}`)
    }
    return bytes
}

/* Returns the bytes [offset, offset + length) of the local file at path. Throws when the file ends
 * before them. Takes no timeout, since a read of a local file can't be aborted. */
const readLocalByteRange = async (path, offset, length) => {
    const fileHandle = await open(path, 'r')
    try {
        const bytes = Buffer.alloc(length)
        const { bytesRead } = await fileHandle.read(bytes, 0, length, offset)
        if (bytesRead !== length) {
            throw new Error(`Reading bytes ${offset}-${offset + length - 1} of ${path} got ${bytesRead} bytes instead of ${length}`)
        }
        return bytes
    } finally {
        await fileHandle.close()
    }
}

/* Opens the table that tableSettings (HPRC256_TABLE_SETTINGS, the default, or ASM305_TABLE_SETTINGS)
 * describes. Its data file is the URL in the table's URL environment variable (HPRC256_TABLE_URL or
 * ASM305_TABLE_URL) when that is set, else the local file in its path environment variable
 * (HPRC256_TABLE_PATH or ASM305_TABLE_PATH) when that is set, else the public copy in Cloud Storage.
 * The row index is at the same location with the final .tsv.gz replaced by .row_offsets.tsv.gz, and
 * its .tbi next to it. Returns { rowIndexFile, readDataFileBytes, sampleIdsInCodeOrderHeaderPrefix,
 * sampleIdCount }, where readDataFileBytes(offset, length, signal) returns a promise of those bytes of
 * the data file (the signal aborts a read from a URL), and the last two are the table settings of the
 * same names. */
export const createLocusTable = (environment = process.env, tableSettings = HPRC256_TABLE_SETTINGS) => {
    const {
        dataFileUrlEnvironmentVariableName, dataFilePathEnvironmentVariableName, dataFilePublicUrl,
        sampleIdsInCodeOrderHeaderPrefix, sampleIdCount,
    } = tableSettings
    const dataFileUrlSetting = environment[dataFileUrlEnvironmentVariableName]
    const dataFilePath = environment[dataFilePathEnvironmentVariableName]
    if (dataFileUrlSetting && !/^https?:\/\//.test(dataFileUrlSetting)) {
        throw new Error(`${dataFileUrlEnvironmentVariableName} must start with http:// or https://, got: ${dataFileUrlSetting}`)
    }
    const dataFileUrl = dataFileUrlSetting || (dataFilePath ? undefined : dataFilePublicUrl)
    const dataFileLocation = dataFileUrl || dataFilePath
    if (!dataFileLocation.endsWith(DATA_FILE_SUFFIX)) {
        throw new Error(`The data file's name must end with ${DATA_FILE_SUFFIX}, got: ${dataFileLocation}`)
    }
    const rowIndexLocation = dataFileLocation.slice(0, -DATA_FILE_SUFFIX.length) + ROW_INDEX_FILE_SUFFIX
    return {
        rowIndexFile: dataFileUrl
            ? new TabixIndexedFile({ url: rowIndexLocation, tbiUrl: `${rowIndexLocation}.tbi`, chunkCacheSize: CHUNK_CACHE_BYTES })
            : new TabixIndexedFile({ path: rowIndexLocation, tbiPath: `${rowIndexLocation}.tbi`, chunkCacheSize: CHUNK_CACHE_BYTES }),
        readDataFileBytes: dataFileUrl
            ? (offset, length, signal) => fetchByteRange(dataFileUrl, offset, length, signal)
            : (offset, length) => readLocalByteRange(dataFilePath, offset, length),
        sampleIdsInCodeOrderHeaderPrefix,
        sampleIdCount,
    }
}

// A TRExplorer LocusId: chromosome without chr, 0-based start, end, motif.
const LOCUS_ID_REGEX = /^([1-9]|1[0-9]|2[0-2]|X|Y|M)-([0-9]{1,10})-([0-9]{1,10})-([ACGTN]{1,1000})$/

/* Validates the value of the locusId query parameter ('' when it is missing) and returns
 * { locus: { locusId, chrom, start, end } }, or { error } when it is missing or malformed. */
export const parseLocusIdParam = (locusId) => {
    const match = LOCUS_ID_REGEX.exec(locusId)
    const start = match ? parseInt(match[2], 10) : NaN
    const end = match ? parseInt(match[3], 10) : NaN
    if (!match || !(start < end)) {
        return {
            error: 'locusId must look like 4-93448788-93448861-CCCTT: a chromosome (1-22, X, Y or M, without chr), '
                + 'a 0-based start, an end larger than the start, and a motif of A, C, G, T or N',
        }
    }
    return { locus: { locusId, chrom: match[1], start, end } }
}

/* Returns the sample ids listed in the header line that starts with sampleIdsInCodeOrderHeaderPrefix
 * (e.g. ##HPRC256_sample_ids_in_code_order=), in code order (the sample with code '00', or '000' in
 * the Asm305 table, first). Throws when the line is missing or does not list sampleIdCount ids. */
export const parseSampleIdsInCodeOrderFromHeader = (headerText, sampleIdsInCodeOrderHeaderPrefix, sampleIdCount) => {
    const line = headerText.split('\n').find((headerLine) => headerLine.startsWith(sampleIdsInCodeOrderHeaderPrefix))
    if (line === undefined) {
        throw new Error(`The row index header has no ${sampleIdsInCodeOrderHeaderPrefix} line`)
    }
    const sampleIds = line.slice(sampleIdsInCodeOrderHeaderPrefix.length).trimEnd().split(',')
    if (sampleIds.length !== sampleIdCount || sampleIds.some((sampleId) => !sampleId)) {
        throw new Error(`The row index header lists ${sampleIds.length} sample ids instead of ${sampleIdCount}`)
    }
    return sampleIds
}

/* Returns the table's sample ids in code order, from the row index's header. @gmod/tabix reads the
 * header once per file and shares that read between callers, each with its own timeout, and forgets
 * a failed read so that the next call tries again. */
export const readSampleIdsInCodeOrder = async (table) => parseSampleIdsInCodeOrderFromHeader(
    await table.rowIndexFile.getHeader({ signal: AbortSignal.timeout(READ_TIMEOUT_MS) }),
    table.sampleIdsInCodeOrderHeaderPrefix, table.sampleIdCount)

/* Returns the row index lines of the locus, as { interval, rowByteOffset, rowCompressedByteLength }.
 * The query covers only the locus's first base: an index line is positioned at its LocusId's own span,
 * which always contains that base, so the lines read don't grow with the span a request names. */
const readRowIndexLinesOfLocus = async (table, locus) => {
    const rowIndexLines = []
    if (locus.start >= TABIX_MAX_POSITION) {
        return rowIndexLines
    }
    await table.rowIndexFile.getLines(locus.chrom, locus.start, locus.start + 1, {
        signal: AbortSignal.timeout(READ_TIMEOUT_MS),
        lineCallback: (line) => {
            const fields = line.split('\t')
            if (fields[3] !== locus.locusId) {
                return
            }
            // An offset of 0 or more and a length of 1 or more, with at most 15 digits, so both stay exact numbers.
            if (fields.length !== ROW_INDEX_COLUMN_COUNT || !/^[0-9]{1,15}$/.test(fields[5]) || !/^[1-9][0-9]{0,14}$/.test(fields[6])) {
                throw new Error(`A row index line of ${locus.locusId} is malformed: ${line}`)
            }
            rowIndexLines.push({ interval: fields[4], rowByteOffset: Number(fields[5]), rowCompressedByteLength: Number(fields[6]) })
        },
    })
    return rowIndexLines
}

/* Reads, gunzips and splits the data file row that a row index line points to, and checks that it is
 * the row of the locus and interval the index line names. Returns the row's columns. */
const readDataFileRow = async (table, locus, rowIndexLine) => {
    const { interval, rowByteOffset, rowCompressedByteLength } = rowIndexLine
    const compressedRow = await table.readDataFileBytes(rowByteOffset, rowCompressedByteLength, AbortSignal.timeout(READ_TIMEOUT_MS))
    const rowText = (await gunzipAsync(compressedRow)).toString('utf8')
    const line = rowText.endsWith('\n') ? rowText.slice(0, -1) : rowText
    const fields = line.split('\t')
    if (line.includes('\n') || fields.length !== DATA_FILE_COLUMN_COUNT || fields[3] !== locus.locusId || fields[4] !== interval) {
        throw new Error(`The data file bytes ${rowByteOffset}-${rowByteOffset + rowCompressedByteLength - 1} do not hold `
            + `the row of ${locus.locusId} in ${interval}: they start with ${JSON.stringify(line.slice(0, 100))}`)
    }
    return fields
}

/* Returns the table rows of the locus, as { interval, vc, trid, perSampleEntries, uniqueAlleles },
 * narrowest interval first: ordered by end minus start, then by the interval string. */
const readIntervalsOfLocus = async (table, locus) => {
    const rowIndexLines = await readRowIndexLinesOfLocus(table, locus)
    const rows = await Promise.all(rowIndexLines.map((rowIndexLine) => readDataFileRow(table, locus, rowIndexLine)))
    const intervalsWithSpans = rows.map(([, start0based, end1based, , interval, vc, trid, perSampleEntries, uniqueAlleles]) => ({
        span: parseInt(end1based, 10) - parseInt(start0based, 10),
        row: { interval, vc, trid, perSampleEntries, uniqueAlleles },
    }))
    // Plain code unit comparison of the interval strings, the way BigQuery orders ASCII strings.
    intervalsWithSpans.sort((a, b) => a.span - b.span
        || (a.row.interval < b.row.interval ? -1 : a.row.interval > b.row.interval ? 1 : 0))
    return intervalsWithSpans.map(({ row }) => row)
}

const errorMessage = (e) => String(e && e.message ? e.message : e)

/* Reads the sample ids and the rows of one locus from the table, in parallel. Returns the response
 * body: { locusId, sampleIdsInCodeOrder, intervals, errors }, where errors holds a message for each
 * read that failed (its part of the body is then an empty list). */
export const lookupLocus = async (table, locus) => {
    const [sampleIdsResult, intervalsResult] = await Promise.allSettled([
        readSampleIdsInCodeOrder(table),
        readIntervalsOfLocus(table, locus),
    ])
    const errors = []
    if (sampleIdsResult.status === 'rejected') {
        errors.push(`Reading the sample ids from the row index header failed: ${errorMessage(sampleIdsResult.reason)}`)
    }
    if (intervalsResult.status === 'rejected') {
        errors.push(`Reading the table rows of ${locus.locusId} failed: ${errorMessage(intervalsResult.reason)}`)
    }
    return {
        locusId: locus.locusId,
        sampleIdsInCodeOrder: sampleIdsResult.status === 'fulfilled' ? sampleIdsResult.value : [],
        intervals: intervalsResult.status === 'fulfilled' ? intervalsResult.value : [],
        errors,
    }
}

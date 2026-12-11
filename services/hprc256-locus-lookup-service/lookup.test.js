/*
 * Tests for the hprc256-locus-lookup service. Run with `npm test`. None of them needs the network.
 *
 * Most tests use in-memory stand-ins for the HPRC256 and Asm305 tables, served through the real HTTP
 * server on a local port. The "two-file table on disk and over HTTP" tests write a small table to a
 * temporary directory (the row index made with the bgzip and tabix command line tools; these tests are
 * skipped when the tools are missing) and serve it from a local HTTP server. The "program started by
 * npm start" tests run index.js in its own process, with small HPRC256 and Asm305 tables on disk, and
 * measure its memory. The "per-sample table" tests read a real copy of the HPRC256 table, and run only
 * when HPRC256_TABLE_PATH (a local data file, with its row index and .tbi next to it) or
 * HPRC256_TABLE_URL is set. The "Asm305 table" tests read a real copy of the Asm305 table the same
 * way, when ASM305_TABLE_PATH or ASM305_TABLE_URL is set.
 */
import assert from 'node:assert/strict'
import { execFileSync, spawn, spawnSync } from 'node:child_process'
import { mkdtempSync, readFileSync, rmSync, statSync, writeFileSync } from 'node:fs'
import { createServer, request as httpRequest } from 'node:http'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { createInterface } from 'node:readline'
import { after, before, describe, test } from 'node:test'
import { fileURLToPath } from 'node:url'
import { gunzipSync, gzipSync } from 'node:zlib'

import { acceptEncodingAllowsGzip, createLocusLookupServer } from './index.js'
import {
    ASM305_TABLE_SETTINGS, HPRC256_TABLE_SETTINGS, createLocusTable, createRowIdTable, lookupLocus,
    lookupTissueExpression, parseLocusIdParam, parseSampleIdsInCodeOrderFromHeader, readRowIdTablePart,
    readSampleIdsInCodeOrder,
} from './lookup.js'

const EXAMPLE_LOCUS_ID = '4-93448788-93448861-CCCTT'
const SAMPLE_IDS = Array.from({ length: 256 }, (_, i) => `HG${String(i).padStart(5, '0')}`)
const SAMPLE_IDS_HEADER_LINE = `##HPRC256_sample_ids_in_code_order=${SAMPLE_IDS.join(',')}`
const DATA_FILE_HEADER_TEXT = [
    SAMPLE_IDS_HEADER_LINE,
    '##source_vcf=trgt-hprc.unique_trids.vcf.gz',
    '##per_sample_entry_fields=code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation',
    '#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\tunique_alleles\tmotif_lps',
    '',
].join('\n')
const ROW_INDEX_HEADER_TEXT = [
    SAMPLE_IDS_HEADER_LINE,
    '##data_file=HPRC256_test_table.tsv.gz',
    '#chrom\tlocus_start_0based\tlocus_end_1based\tLocusId\tinterval\trow_byte_offset\trow_compressed_byte_length',
    '',
].join('\n')
// The Asm305 row index header lists its 305 genome ids on a line of its own name, which a lookup in the
// HPRC256 table would not find.
const ASM305_SAMPLE_IDS = Array.from({ length: 305 }, (_, i) => `assembly${String(i).padStart(3, '0')}`)
const ASM305_ROW_INDEX_HEADER_TEXT = [
    `##Asm305_sample_ids_in_code_order=${ASM305_SAMPLE_IDS.join(',')}`,
    '##data_file=Asm305_test_table.tsv.gz',
    '#chrom\tlocus_start_0based\tlocus_end_1based\tLocusId\tinterval\trow_byte_offset\trow_compressed_byte_length',
    '',
].join('\n')
const CHROMOSOME_ORDER = [...Array.from({ length: 22 }, (_, i) => String(i + 1)), 'X', 'Y', 'M']

describe('parseLocusIdParam', () => {
    test('accepts a valid LocusId and returns its parts', () => {
        assert.deepEqual(parseLocusIdParam(EXAMPLE_LOCUS_ID), {
            locus: { locusId: EXAMPLE_LOCUS_ID, chrom: '4', start: 93448788, end: 93448861 },
        })
        for (const [locusId, chrom] of [['X-100-110-CAG', 'X'], ['Y-0-1-A', 'Y'], ['M-5-9-N', 'M'], ['22-1-2-AC', '22'], ['1-1-2-A', '1']]) {
            assert.equal(parseLocusIdParam(locusId).locus.chrom, chrom, locusId)
        }
    })

    test('rejects missing or malformed LocusIds', () => {
        for (const locusId of [
            '', 'chr4-93448788-93448861-CCCTT', '23-1-2-A', '0-1-2-A', 'MT-1-2-A', 'x-1-2-A',
            '4-93448788-93448861-ccctt', '4-93448788-93448861-', '4-93448788-93448861-CCXTT', '4-93448788-93448861',
            '4-10-10-A', '4-11-10-A', '4-1.5-10-A', '4--1-10-A', '4-12345678901-12345678902-A',
            `4-1-2-${'A'.repeat(1001)}`, ` ${EXAMPLE_LOCUS_ID}`, `${EXAMPLE_LOCUS_ID}\n`,
        ]) {
            const result = parseLocusIdParam(locusId)
            assert.ok(result.error, `expected an error for ${JSON.stringify(locusId)}`)
            assert.equal(result.locus, undefined)
        }
    })
})

/* parseSampleIdsInCodeOrderFromHeader with the sample ids header line settings of the HPRC256 table. */
const parseHprc256SampleIdsFromHeader = (headerText) => parseSampleIdsInCodeOrderFromHeader(
    headerText, HPRC256_TABLE_SETTINGS.sampleIdsInCodeOrderHeaderPrefix, HPRC256_TABLE_SETTINGS.sampleIdCount)

/* parseSampleIdsInCodeOrderFromHeader with the sample ids header line settings of the Asm305 table. */
const parseAsm305SampleIdsFromHeader = (headerText) => parseSampleIdsInCodeOrderFromHeader(
    headerText, ASM305_TABLE_SETTINGS.sampleIdsInCodeOrderHeaderPrefix, ASM305_TABLE_SETTINGS.sampleIdCount)

describe('parseSampleIdsInCodeOrderFromHeader', () => {
    test('returns the 256 sample ids in the order listed', () => {
        assert.deepEqual(parseHprc256SampleIdsFromHeader(ROW_INDEX_HEADER_TEXT), SAMPLE_IDS)
        assert.deepEqual(parseHprc256SampleIdsFromHeader(ROW_INDEX_HEADER_TEXT.replaceAll('\n', '\r\n')), SAMPLE_IDS)
    })

    test('throws when the line is missing or does not list 256 ids', () => {
        const headerListing = (sampleIds) => `##HPRC256_sample_ids_in_code_order=${sampleIds.join(',')}\n`
        assert.throws(() => parseHprc256SampleIdsFromHeader('##data_file=x\n#chrom\n'), /no ##HPRC256_sample_ids_in_code_order= line/)
        assert.throws(() => parseHprc256SampleIdsFromHeader(headerListing(SAMPLE_IDS.slice(1))), /255 sample ids/)
        assert.throws(() => parseHprc256SampleIdsFromHeader(headerListing(SAMPLE_IDS.concat('HG99999'))), /257 sample ids/)
        assert.throws(() => parseHprc256SampleIdsFromHeader(headerListing(SAMPLE_IDS.slice(1).concat(''))), /instead of 256/)
    })

    test('returns the 305 Asm305 genome ids from the Asm305 line, and throws when it does not list 305 ids', () => {
        assert.deepEqual(parseAsm305SampleIdsFromHeader(ASM305_ROW_INDEX_HEADER_TEXT), ASM305_SAMPLE_IDS)
        assert.throws(() => parseAsm305SampleIdsFromHeader(`##Asm305_sample_ids_in_code_order=${SAMPLE_IDS.join(',')}\n`),
            /256 sample ids instead of 305/)
    })

    test('reads only the line of the table it is given the settings of', () => {
        assert.throws(() => parseAsm305SampleIdsFromHeader(ROW_INDEX_HEADER_TEXT), /no ##Asm305_sample_ids_in_code_order= line/)
        assert.throws(() => parseHprc256SampleIdsFromHeader(ASM305_ROW_INDEX_HEADER_TEXT), /no ##HPRC256_sample_ids_in_code_order= line/)
        // The line that the Asm305 table had before its per-genome entries were added
        assert.throws(() => parseAsm305SampleIdsFromHeader(`##Asm305_sample_ids=${ASM305_SAMPLE_IDS.join(',')}\n`),
            /no ##Asm305_sample_ids_in_code_order= line/)
    })
})

/* A data file row with the given interval and LocusId; the interval column is built from them. */
const dataRow = (chrom, start, end, locusId, vc = '', trid = locusId) => [
    chrom, String(start), String(end), locusId, `${chrom}:${start}-${end}`, vc, trid,
    `entries of ${locusId} in ${chrom}:${start}-${end}`, `alleles of ${locusId} in ${chrom}:${start}-${end}`,
    `motif LPS of ${locusId} in ${chrom}:${start}-${end}`,
]

/* The response body's form of a data file row made by dataRow. */
const intervalOfRow = (row) => ({
    interval: row[4], vc: row[5], trid: row[6], perSampleEntries: row[7], uniqueAlleles: row[8], motifLps: row[9],
})

/* Builds the two files of a table from data rows given in data file order: the data file's bytes (a
 * gzip member holding the header, then one gzip member per row) and the row index's lines (as arrays
 * of fields, in row index order). */
const buildTwoFileStorage = (dataRows) => {
    const members = [gzipSync(DATA_FILE_HEADER_TEXT)]
    let rowByteOffset = members[0].length
    const rowIndexLines = []
    for (const row of dataRows) {
        const member = gzipSync(`${row.join('\t')}\n`)
        const [chrom, , , locusId, interval] = row
        const [, locusStart, locusEnd] = locusId.split('-')
        rowIndexLines.push([chrom, locusStart, locusEnd, locusId, interval, String(rowByteOffset), String(member.length)])
        members.push(member)
        rowByteOffset += member.length
    }
    const compareStrings = (a, b) => (a < b ? -1 : a > b ? 1 : 0)
    rowIndexLines.sort((a, b) => CHROMOSOME_ORDER.indexOf(a[0]) - CHROMOSOME_ORDER.indexOf(b[0])
        || Number(a[1]) - Number(b[1]) || Number(a[2]) - Number(b[2]) || compareStrings(a[3], b[3]) || compareStrings(a[4], b[4]))
    return { dataFileBytes: Buffer.concat(members), rowIndexLines }
}

/* The [offset, length] of the data file bytes that hold the given row of the storage. */
const byteRangeOfRow = (storage, row) => {
    const rowIndexLine = storage.rowIndexLines.find((fields) => fields[3] === row[3] && fields[4] === row[4])
    return [Number(rowIndexLine[5]), Number(rowIndexLine[6])]
}

/* A stand-in for the table that createLocusTable returns, holding the given data rows. Its row index
 * answers a query with the lines whose LocusId span overlaps it, as tabix does, and its data file reads
 * from the built bytes; both record each call. The header and row index reads throw the given errors.
 * tableSettings (HPRC256_TABLE_SETTINGS, or ASM305_TABLE_SETTINGS for a stand-in for the Asm305 table)
 * say which header line lists the sample ids, and how many. The returned storage can be changed before
 * a lookup to make the files disagree. */
const fakeTable = ({
    dataRows = [], rowIndexHeaderText = ROW_INDEX_HEADER_TEXT, headerError, linesError, tableSettings = HPRC256_TABLE_SETTINGS,
} = {}) => {
    const storage = buildTwoFileStorage(dataRows)
    const calls = { getHeader: 0, getLines: [], rowIndexLinesRead: [], dataFileByteRangesRead: [] }
    const rowIndexFile = {
        getHeader: async ({ signal }) => {
            calls.getHeader += 1
            assert.ok(signal instanceof AbortSignal)
            if (headerError) {
                throw headerError
            }
            return rowIndexHeaderText
        },
        getLines: async (chrom, start, end, { lineCallback, signal }) => {
            calls.getLines.push({ chrom, start, end })
            assert.ok(signal instanceof AbortSignal)
            if (linesError) {
                throw linesError
            }
            for (const fields of storage.rowIndexLines) {
                if (fields[0] === chrom && Number(fields[1]) < end && Number(fields[2]) > start) {
                    calls.rowIndexLinesRead.push(fields[3])
                    lineCallback(fields.join('\t'))
                }
            }
        },
    }
    const readDataFileBytes = async (offset, length, signal) => {
        calls.dataFileByteRangesRead.push([offset, length])
        assert.ok(signal instanceof AbortSignal)
        return storage.dataFileBytes.subarray(offset, offset + length)
    }
    const { sampleIdsInCodeOrderHeaderPrefix, sampleIdCount } = tableSettings
    return { table: { rowIndexFile, readDataFileBytes, sampleIdsInCodeOrderHeaderPrefix, sampleIdCount }, calls, storage }
}

const EXAMPLE_LOCUS = parseLocusIdParam(EXAMPLE_LOCUS_ID).locus
const EXAMPLE_CLUSTER_ROW = dataRow('4', 93448783, 93448949, EXAMPLE_LOCUS_ID, '4:93448783-93448949', 'VC:4:93448783-93448949')
const EXAMPLE_STANDALONE_ROW = dataRow('4', 93448788, 93448861, EXAMPLE_LOCUS_ID)
// Two more loci of the same variation cluster: they share its interval, and the first also overlaps
// the example locus's first base.
const OVERLAPPING_LOCUS_CLUSTER_ROW = dataRow('4', 93448783, 93448949, '4-93448783-93448800-CCTCT', '4:93448783-93448949', 'VC:4:93448783-93448949')
const LATER_LOCUS_CLUSTER_ROW = dataRow('4', 93448783, 93448949, '4-93448861-93448949-CCTCT', '4:93448783-93448949', 'VC:4:93448783-93448949')
// Rows on chromosome 1: one whose LocusId covers base 0, and two further along.
const CHR1_ROWS = [
    dataRow('1', 0, 6, '1-0-6-AC'),
    dataRow('1', 1000, 1030, '1-1000-1030-CAG'),
    dataRow('1', 100000, 100040, '1-100000-100040-AAAG'),
]
// Data file order: by chromosome, then by interval start.
const ALL_ROWS = [...CHR1_ROWS, EXAMPLE_CLUSTER_ROW, OVERLAPPING_LOCUS_CLUSTER_ROW, LATER_LOCUS_CLUSTER_ROW, EXAMPLE_STANDALONE_ROW]

// What a lookup of the example locus returns from a table holding ALL_ROWS.
const EXAMPLE_URL_PATH = `/?locusId=${EXAMPLE_LOCUS_ID}`
const EXPECTED_EXAMPLE_RESPONSE_BODY = {
    locusId: EXAMPLE_LOCUS_ID,
    sampleIdsInCodeOrder: SAMPLE_IDS,
    intervals: [intervalOfRow(EXAMPLE_STANDALONE_ROW), intervalOfRow(EXAMPLE_CLUSTER_ROW)],
    errors: [],
}

/* An Asm305 data file row of the LocusId: its interval is the locus itself, and its vc column is empty. */
const asm305DataRow = (locusId) => {
    const [chrom, start, end] = locusId.split('-')
    return dataRow(chrom, start, end, locusId)
}
// The example locus, a locus that overlaps its first base, and one on chromosome 1, in data file order.
const EXAMPLE_ASM305_ROW = asm305DataRow(EXAMPLE_LOCUS_ID)
const ASM305_ROWS = [asm305DataRow('1-1000-1030-CAG'), asm305DataRow('4-93448783-93448800-CCTCT'), EXAMPLE_ASM305_ROW]
const EXPECTED_EXAMPLE_ASM305_RESPONSE_BODY = {
    locusId: EXAMPLE_LOCUS_ID,
    sampleIdsInCodeOrder: ASM305_SAMPLE_IDS,
    intervals: [intervalOfRow(EXAMPLE_ASM305_ROW)],
    errors: [],
}

/* A stand-in for the Asm305 table holding ASM305_ROWS, made by fakeTable. */
const fakeAsm305Table = () => fakeTable({
    dataRows: ASM305_ROWS, rowIndexHeaderText: ASM305_ROW_INDEX_HEADER_TEXT, tableSettings: ASM305_TABLE_SETTINGS,
})

describe('lookupLocus', () => {
    test('returns only the rows of the requested LocusId, narrowest interval first', async () => {
        const { table } = fakeTable({ dataRows: ALL_ROWS })
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), {
            locusId: EXAMPLE_LOCUS_ID,
            sampleIdsInCodeOrder: SAMPLE_IDS,
            intervals: [intervalOfRow(EXAMPLE_STANDALONE_ROW), intervalOfRow(EXAMPLE_CLUSTER_ROW)],
            errors: [],
        })
    })

    test('queries only the first base of the LocusId and reads only its own rows from the data file', async () => {
        const { table, calls, storage } = fakeTable({ dataRows: ALL_ROWS })
        await lookupLocus(table, EXAMPLE_LOCUS)
        assert.deepEqual(calls.getLines, [{ chrom: '4', start: 93448788, end: 93448789 }])
        // The overlapping locus's index line is read, but neither other cluster locus's row is.
        assert.deepEqual(calls.rowIndexLinesRead.sort(), [EXAMPLE_LOCUS_ID, EXAMPLE_LOCUS_ID, '4-93448783-93448800-CCTCT'].sort())
        assert.deepEqual(calls.dataFileByteRangesRead.sort((a, b) => a[0] - b[0]),
            [byteRangeOfRow(storage, EXAMPLE_CLUSTER_ROW), byteRangeOfRow(storage, EXAMPLE_STANDALONE_ROW)])
    })

    test('reads only the first base of a LocusId whose span covers a whole chromosome', async () => {
        const { table, calls } = fakeTable({ dataRows: ALL_ROWS })
        const body = await lookupLocus(table, parseLocusIdParam('1-0-9999999999-A').locus)
        assert.deepEqual(body.intervals, [])
        assert.deepEqual(body.errors, [])
        assert.deepEqual(calls.getLines, [{ chrom: '1', start: 0, end: 1 }])
        assert.deepEqual(calls.rowIndexLinesRead, ['1-0-6-AC'])
        assert.deepEqual(calls.dataFileByteRangesRead, [])
    })

    test('does not query the row index for a start beyond the positions tabix can index', async () => {
        const { table, calls } = fakeTable({ dataRows: ALL_ROWS })
        const body = await lookupLocus(table, parseLocusIdParam('1-600000000-600000010-A').locus)
        assert.deepEqual({ intervals: body.intervals, errors: body.errors }, { intervals: [], errors: [] })
        assert.deepEqual(calls.getLines, [])
    })

    test('orders intervals of equal width by plain comparison of the interval strings', async () => {
        const locusId = '4-150-160-A'
        // The first three are 100 bp wide. As strings, '4:100-200' < '4:60-160' < '4:99-199', unlike their starts.
        const dataRows = [dataRow('4', 60, 160, locusId), dataRow('4', 99, 199, locusId), dataRow('4', 100, 200, locusId), dataRow('4', 140, 170, locusId)]
        const { table } = fakeTable({ dataRows })
        const { intervals } = await lookupLocus(table, parseLocusIdParam(locusId).locus)
        assert.deepEqual(intervals.map(({ interval }) => interval), ['4:140-170', '4:100-200', '4:60-160', '4:99-199'])
    })

    test('returns no intervals and no errors for a locus the table has no rows for', async () => {
        const { table, calls } = fakeTable({ dataRows: [OVERLAPPING_LOCUS_CLUSTER_ROW, LATER_LOCUS_CLUSTER_ROW] })
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), {
            locusId: EXAMPLE_LOCUS_ID, sampleIdsInCodeOrder: SAMPLE_IDS, intervals: [], errors: [],
        })
        assert.deepEqual(calls.dataFileByteRangesRead, [])
    })

    test('reports a failed row index read and keeps the sample ids', async () => {
        const { table } = fakeTable({ dataRows: ALL_ROWS, linesError: new Error('HTTP 503') })
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), {
            locusId: EXAMPLE_LOCUS_ID,
            sampleIdsInCodeOrder: SAMPLE_IDS,
            intervals: [],
            errors: [`Reading the table rows of ${EXAMPLE_LOCUS_ID} failed: HTTP 503`],
        })
    })

    test('reports a failed data file read', async () => {
        const { table } = fakeTable({ dataRows: ALL_ROWS })
        table.readDataFileBytes = async () => {
            throw new Error('The operation was aborted due to timeout')
        }
        const { intervals, errors } = await lookupLocus(table, EXAMPLE_LOCUS)
        assert.deepEqual(intervals, [])
        assert.deepEqual(errors, [`Reading the table rows of ${EXAMPLE_LOCUS_ID} failed: The operation was aborted due to timeout`])
    })

    test('reports a failed header read and keeps the rows', async () => {
        const { table } = fakeTable({ dataRows: [EXAMPLE_STANDALONE_ROW], headerError: new Error('HTTP 500') })
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), {
            locusId: EXAMPLE_LOCUS_ID,
            sampleIdsInCodeOrder: [],
            intervals: [intervalOfRow(EXAMPLE_STANDALONE_ROW)],
            errors: ['Reading the sample ids from the row index header failed: HTTP 500'],
        })
    })

    test('reports both failures in a fixed order', async () => {
        const { table } = fakeTable({ headerError: new Error('header'), linesError: new Error('rows') })
        assert.deepEqual((await lookupLocus(table, EXAMPLE_LOCUS)).errors, [
            'Reading the sample ids from the row index header failed: header',
            `Reading the table rows of ${EXAMPLE_LOCUS_ID} failed: rows`,
        ])
    })

    test('reports a row index line that points at another row of the data file', async () => {
        const { table, storage } = fakeTable({ dataRows: ALL_ROWS })
        const exampleStandaloneLine = storage.rowIndexLines.find((fields) => fields[4] === EXAMPLE_STANDALONE_ROW[4])
        const laterLocusLine = storage.rowIndexLines.find((fields) => fields[3] === LATER_LOCUS_CLUSTER_ROW[3])
        exampleStandaloneLine.splice(5, 2, laterLocusLine[5], laterLocusLine[6])
        const { intervals, errors } = await lookupLocus(table, EXAMPLE_LOCUS)
        assert.deepEqual(intervals, [])
        assert.match(errors[0], /do not hold the row of 4-93448788-93448861-CCCTT in 4:93448788-93448861: they start with "4\\t93448783/)
    })

    test('returns an empty motifLps for a row whose motif_lps column is empty', async () => {
        const rowWithEmptyMotifLps = [...EXAMPLE_STANDALONE_ROW.slice(0, 9), '']
        const { table } = fakeTable({ dataRows: [rowWithEmptyMotifLps] })
        const { intervals, errors } = await lookupLocus(table, EXAMPLE_LOCUS)
        assert.deepEqual(errors, [])
        assert.deepEqual(intervals, [intervalOfRow(rowWithEmptyMotifLps)])
        assert.equal(intervals[0].motifLps, '')
    })

    test('reports a data file row that does not have 10 columns', async () => {
        // 9 columns: a row of the data files that had no motif_lps column
        for (const dataRow of [EXAMPLE_STANDALONE_ROW.slice(0, 9), EXAMPLE_STANDALONE_ROW.slice(0, 8)]) {
            const { table } = fakeTable({ dataRows: [dataRow] })
            const { intervals, errors } = await lookupLocus(table, EXAMPLE_LOCUS)
            assert.deepEqual(intervals, [])
            assert.match(errors[0], /do not hold the row of/)
        }
    })

    test('reports data file bytes that are not a gzip member', async () => {
        const { table, storage } = fakeTable({ dataRows: [EXAMPLE_STANDALONE_ROW] })
        storage.rowIndexLines[0][5] = String(Number(storage.rowIndexLines[0][5]) + 1)
        const { intervals, errors } = await lookupLocus(table, EXAMPLE_LOCUS)
        assert.deepEqual(intervals, [])
        assert.match(errors[0], /^Reading the table rows of 4-93448788-93448861-CCCTT failed: /)
    })

    test('reports a malformed row index line', async () => {
        for (const [column, value] of [[5, ''], [5, '-1'], [5, '1e3'], [6, '0'], [6, ''], [6, '1234567890123456']]) {
            const { table, storage, calls } = fakeTable({ dataRows: [EXAMPLE_STANDALONE_ROW] })
            storage.rowIndexLines[0][column] = value
            const { errors } = await lookupLocus(table, EXAMPLE_LOCUS)
            assert.match(errors[0], /A row index line of 4-93448788-93448861-CCCTT is malformed/, `${column}=${value}`)
            assert.deepEqual(calls.dataFileByteRangesRead, [])
        }
    })

    test('returns the Asm305 rows and the 305 genome ids from the Asm305 line of its header', async () => {
        const { table, calls, storage } = fakeAsm305Table()
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), EXPECTED_EXAMPLE_ASM305_RESPONSE_BODY)
        assert.equal(calls.getHeader, 1)
        assert.deepEqual(calls.dataFileByteRangesRead, [byteRangeOfRow(storage, EXAMPLE_ASM305_ROW)])
    })

    test('reports an Asm305 header without the Asm305 line and keeps the rows', async () => {
        const { table } = fakeTable({ dataRows: ASM305_ROWS, rowIndexHeaderText: ROW_INDEX_HEADER_TEXT, tableSettings: ASM305_TABLE_SETTINGS })
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), {
            ...EXPECTED_EXAMPLE_ASM305_RESPONSE_BODY,
            sampleIdsInCodeOrder: [],
            errors: ['Reading the sample ids from the row index header failed: The row index header has no ##Asm305_sample_ids_in_code_order= line'],
        })
    })
})

describe('readSampleIdsInCodeOrder', () => {
    test('returns the sample ids from the row index header, read with a timeout', async () => {
        const { table, calls } = fakeTable()
        assert.deepEqual(await readSampleIdsInCodeOrder(table), SAMPLE_IDS)
        assert.equal(calls.getHeader, 1)
    })

    test('reports a failed header read, and a later call can succeed', async () => {
        const { table, calls } = fakeTable({ headerError: new Error('HTTP 503') })
        await assert.rejects(readSampleIdsInCodeOrder(table), /HTTP 503/)
        table.rowIndexFile.getHeader = async () => {
            calls.getHeader += 1
            return ROW_INDEX_HEADER_TEXT
        }
        assert.deepEqual(await readSampleIdsInCodeOrder(table), SAMPLE_IDS)
        assert.equal(calls.getHeader, 2)
    })

    test('rejects a header that lists the wrong number of ids', async () => {
        const { table } = fakeTable({ rowIndexHeaderText: '##HPRC256_sample_ids_in_code_order=HG00096\n' })
        await assert.rejects(readSampleIdsInCodeOrder(table), /1 sample ids instead of 256/)
    })

    test('returns the 305 genome ids of the Asm305 table', async () => {
        assert.deepEqual(await readSampleIdsInCodeOrder(fakeAsm305Table().table), ASM305_SAMPLE_IDS)
    })
})

describe('createLocusTable', () => {
    test('reads the row index next to the local data file named by HPRC256_TABLE_PATH', async () => {
        const table = createLocusTable({ HPRC256_TABLE_PATH: '/nonexistent-directory/table.tsv.gz' })
        const { errors } = await lookupLocus(table, EXAMPLE_LOCUS)
        assert.equal(errors.length, 2)
        for (const error of errors) {
            assert.match(error, /ENOENT.*\/nonexistent-directory\/table\.row_offsets\.tsv\.gz/)
        }
    })

    test('rejects an HPRC256_TABLE_URL that is not an http or https URL', () => {
        for (const dataFileUrl of ['/tmp/table.tsv.gz', 'gs://bucket/table.tsv.gz', 'httpbucket/table.tsv.gz']) {
            assert.throws(() => createLocusTable({ HPRC256_TABLE_URL: dataFileUrl }), /must start with http/, dataFileUrl)
        }
    })

    test('rejects a data file whose name does not end with .tsv.gz', () => {
        assert.throws(() => createLocusTable({ HPRC256_TABLE_PATH: '/tmp/table.tsv.bgz' }), /must end with \.tsv\.gz/)
        assert.throws(() => createLocusTable({ HPRC256_TABLE_URL: 'https://example.org/table.tsv' }), /must end with \.tsv\.gz/)
    })

    test('opens the Asm305 table from ASM305_TABLE_PATH, ignoring the HPRC256 variables', async () => {
        const table = createLocusTable({
            ASM305_TABLE_PATH: '/nonexistent-directory/asm305.tsv.gz',
            HPRC256_TABLE_PATH: '/nonexistent-directory/hprc256.tsv.gz',
            HPRC256_TABLE_URL: 'https://example.org/hprc256.tsv.gz',
        }, ASM305_TABLE_SETTINGS)
        const { sampleIdsInCodeOrder, errors } = await lookupLocus(table, EXAMPLE_LOCUS)
        assert.deepEqual(sampleIdsInCodeOrder, [])
        assert.equal(errors.length, 2)
        assert.match(errors[0], /^Reading the sample ids from the row index header failed: .*ENOENT.*\/nonexistent-directory\/asm305\.row_offsets\.tsv\.gz/)
        assert.match(errors[1], /^Reading the table rows of .*ENOENT.*\/nonexistent-directory\/asm305\.row_offsets\.tsv\.gz/)
    })

    test('rejects an ASM305_TABLE_URL that is not an http or https URL', () => {
        assert.throws(() => createLocusTable({ ASM305_TABLE_URL: 'gs://bucket/asm305.tsv.gz' }, ASM305_TABLE_SETTINGS),
            /ASM305_TABLE_URL must start with http/)
    })
})

const tabixToolsAreInstalled = ['bgzip', 'tabix'].every((tool) => spawnSync(tool, ['--version']).status === 0)

const TEST_TABLE_FILE_NAMES = {
    data: 'HPRC256_test_table.tsv.gz',
    rowIndex: 'HPRC256_test_table.row_offsets.tsv.gz',
}

const ASM305_TEST_TABLE_FILE_NAMES = {
    data: 'Asm305_test_table.tsv.gz',
    rowIndex: 'Asm305_test_table.row_offsets.tsv.gz',
}

/* Writes the two files of a table built by buildTwoFileStorage into the directory, under the given
 * file names: the data file, and the row index, starting with the given header, bgzipped and indexed
 * with tabix. Returns the data file's path. */
const writeTwoFileTable = (directory, storage, fileNames = TEST_TABLE_FILE_NAMES, rowIndexHeaderText = ROW_INDEX_HEADER_TEXT) => {
    writeFileSync(join(directory, fileNames.data), storage.dataFileBytes)
    const rowIndexPath = join(directory, fileNames.rowIndex.replace(/\.gz$/, ''))
    writeFileSync(rowIndexPath, rowIndexHeaderText + storage.rowIndexLines.map((fields) => `${fields.join('\t')}\n`).join(''))
    execFileSync('bgzip', ['-f', rowIndexPath])
    execFileSync('tabix', ['-p', 'bed', `${rowIndexPath}.gz`])
    return join(directory, fileNames.data)
}

describe('two-file table on disk and over HTTP', { skip: !tabixToolsAreInstalled && 'needs the bgzip and tabix command line tools' }, () => {
    const storage = buildTwoFileStorage(ALL_ROWS)
    const fileNames = TEST_TABLE_FILE_NAMES
    let directory
    let server
    let baseUrl
    // What the server does with Range requests for the data file: 'honor', 'ignore' (answer 200 with
    // the whole file) or 'shorten' (answer 206 with one byte too few). The row index is always honored.
    let dataFileRangeBehavior = 'honor'
    const dataFileRangesRequested = []

    before(async () => {
        directory = mkdtempSync(join(tmpdir(), 'hprc256-locus-lookup-test-'))
        writeTwoFileTable(directory, storage)

        server = createServer((req, res) => {
            const fileName = req.url.slice(1)
            if (!Object.values(fileNames).concat(`${fileNames.rowIndex}.tbi`).includes(fileName)) {
                res.writeHead(404).end()
                return
            }
            const bytes = readFileSync(join(directory, fileName))
            const isDataFile = fileName === fileNames.data
            if (isDataFile) {
                dataFileRangesRequested.push(req.headers.range)
            }
            const rangeMatch = /^bytes=(\d+)-(\d+)$/.exec(req.headers.range || '')
            if (!rangeMatch || (isDataFile && dataFileRangeBehavior === 'ignore')) {
                res.writeHead(200, { 'Content-Length': bytes.length }).end(bytes)
                return
            }
            const first = Number(rangeMatch[1])
            const last = Math.min(Number(rangeMatch[2]), bytes.length - 1)
            const lastSent = isDataFile && dataFileRangeBehavior === 'shorten' ? last - 1 : last
            res.writeHead(206, { 'Content-Range': `bytes ${first}-${lastSent}/${bytes.length}` })
                .end(bytes.subarray(first, lastSent + 1))
        })
        await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve))
        baseUrl = `http://127.0.0.1:${server.address().port}`
    })

    after(async () => {
        // fetch keeps connections alive, and close() would wait for them to time out.
        server.closeAllConnections()
        await new Promise((resolve) => server.close(resolve))
        rmSync(directory, { recursive: true })
    })

    /* The table read from the local files, with its row index's lines and data file reads recorded. */
    const localTableRecordingReads = () => {
        const table = createLocusTable({ HPRC256_TABLE_PATH: join(directory, fileNames.data) })
        const reads = { getLines: [], rowIndexLinesRead: [], dataFileByteRangesRead: [] }
        const { getLines } = table.rowIndexFile
        table.rowIndexFile.getLines = (chrom, start, end, options) => {
            reads.getLines.push({ chrom, start, end })
            return getLines.call(table.rowIndexFile, chrom, start, end, {
                ...options,
                lineCallback: (line) => {
                    reads.rowIndexLinesRead.push(line.split('\t')[3])
                    options.lineCallback(line)
                },
            })
        }
        const { readDataFileBytes } = table
        table.readDataFileBytes = (offset, length, signal) => {
            reads.dataFileByteRangesRead.push([offset, length])
            return readDataFileBytes(offset, length, signal)
        }
        return { table, reads }
    }

    test('the data file reads as one TSV and its size is the last row\'s offset plus length', () => {
        const dataFilePath = join(directory, fileNames.data)
        const lastLine = storage.rowIndexLines.reduce((a, b) => (Number(a[5]) > Number(b[5]) ? a : b))
        assert.equal(statSync(dataFilePath).size, Number(lastLine[5]) + Number(lastLine[6]))
        const lines = gunzipSync(readFileSync(dataFilePath)).toString('utf8').split('\n')
        assert.equal(lines.filter((line) => line && !line.startsWith('#')).length, ALL_ROWS.length)
    })

    test('a lookup from local files reads only the first base of the row index and only the locus\'s own rows', async () => {
        const { table, reads } = localTableRecordingReads()
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), EXPECTED_EXAMPLE_RESPONSE_BODY)
        assert.deepEqual(reads.getLines, [{ chrom: '4', start: 93448788, end: 93448789 }])
        assert.deepEqual(reads.rowIndexLinesRead.sort(), [EXAMPLE_LOCUS_ID, EXAMPLE_LOCUS_ID, '4-93448783-93448800-CCTCT'].sort())
        assert.deepEqual(reads.dataFileByteRangesRead.sort((a, b) => a[0] - b[0]),
            [byteRangeOfRow(storage, EXAMPLE_CLUSTER_ROW), byteRangeOfRow(storage, EXAMPLE_STANDALONE_ROW)])
    })

    test('a LocusId whose span covers a whole chromosome reads only the row index lines at its first base', async () => {
        const { table, reads } = localTableRecordingReads()
        const body = await lookupLocus(table, parseLocusIdParam('1-0-9999999999-A').locus)
        assert.deepEqual({ intervals: body.intervals, errors: body.errors }, { intervals: [], errors: [] })
        assert.deepEqual(reads.getLines, [{ chrom: '1', start: 0, end: 1 }])
        assert.deepEqual(reads.rowIndexLinesRead, ['1-0-6-AC'])
        assert.deepEqual(reads.dataFileByteRangesRead, [])
    })

    test('a lookup over HTTP requests only the locus\'s own rows from the data file', async () => {
        dataFileRangeBehavior = 'honor'
        dataFileRangesRequested.length = 0
        const table = createLocusTable({ HPRC256_TABLE_URL: `${baseUrl}/${fileNames.data}` })
        assert.deepEqual(await lookupLocus(table, EXAMPLE_LOCUS), EXPECTED_EXAMPLE_RESPONSE_BODY)
        const expectedRanges = [EXAMPLE_CLUSTER_ROW, EXAMPLE_STANDALONE_ROW]
            .map((row) => byteRangeOfRow(storage, row))
            .map(([offset, length]) => `bytes=${offset}-${offset + length - 1}`)
        assert.deepEqual(dataFileRangesRequested.sort(), expectedRanges.sort())
    })

    test('a Range answer with the wrong status or length becomes an error', async () => {
        // A locus with one row, so the one error message is known.
        const row = CHR1_ROWS[1]
        const [offset, length] = byteRangeOfRow(storage, row)
        const dataFileUrl = `${baseUrl}/${fileNames.data}`
        const requestDescription = `Reading the table rows of ${row[3]} failed: The request for bytes ${offset}-${offset + length - 1} of ${dataFileUrl}`
        for (const [behavior, expectedError] of [
            ['ignore', `${requestDescription} got HTTP 200 instead of 206`],
            ['shorten', `${requestDescription} got ${length - 1} bytes instead of ${length}`],
        ]) {
            dataFileRangeBehavior = behavior
            const body = await lookupLocus(createLocusTable({ HPRC256_TABLE_URL: dataFileUrl }), parseLocusIdParam(row[3]).locus)
            assert.deepEqual(body, { locusId: row[3], sampleIdsInCodeOrder: SAMPLE_IDS, intervals: [], errors: [expectedError] }, behavior)
        }
        dataFileRangeBehavior = 'honor'
    })
})

/* Sends one HTTP request and returns a promise of { statusCode, headers, body } once the response has
 * ended and the request has been sent in full, with the body as the bytes received (not gunzipped).
 * A given body is sent as the request body, framed as the given headers say. */
const sendHttpRequest = (url, { method = 'GET', headers = {}, body } = {}) => new Promise((resolve, reject) => {
    let receivedResponse
    let requestWasSent = false
    const resolveOnceBothAreDone = () => {
        if (receivedResponse && requestWasSent) {
            resolve(receivedResponse)
        }
    }
    const request = httpRequest(url, { method, headers }, (response) => {
        const chunks = []
        response.on('data', (chunk) => chunks.push(chunk))
        response.on('end', () => {
            receivedResponse = { statusCode: response.statusCode, headers: response.headers, body: Buffer.concat(chunks) }
            resolveOnceBothAreDone()
        })
        response.on('error', reject)
    })
    request.on('finish', () => {
        requestWasSent = true
        resolveOnceBothAreDone()
    })
    request.on('error', reject)
    request.end(body)
})

/* The JSON body of a response from sendHttpRequest, gunzipped first when its Content-Encoding is gzip. */
const parseJsonBody = (response) => JSON.parse(
    (response.headers['content-encoding'] === 'gzip' ? gunzipSync(response.body) : response.body).toString('utf8'))

/* Runs testBody with the base URL of a locus lookup server that answers from the given tables (keyed
 * by source, such as { hprc256: table }) on a free local port, then closes the server. */
const withLocusLookupServer = async (tablesBySource, testBody) => {
    const server = createLocusLookupServer(tablesBySource)
    await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve))
    try {
        await testBody(`http://127.0.0.1:${server.address().port}`)
    } finally {
        // Keep-alive connections would otherwise hold close() open until they time out.
        server.closeAllConnections()
        await new Promise((resolve) => server.close(resolve))
    }
}

/* Checks the headers that every successful lookup response has. */
const assertSuccessfulLookupHeaders = (response, isGzipped) => {
    assert.equal(response.statusCode, 200)
    assert.equal(response.headers['access-control-allow-origin'], '*')
    assert.equal(response.headers['cache-control'], 'public, max-age=3600')
    assert.equal(response.headers['content-type'], 'application/json; charset=utf-8')
    assert.equal(response.headers['vary'], 'Accept-Encoding')
    assert.equal(response.headers['content-encoding'], isGzipped ? 'gzip' : undefined)
    assert.equal(Number(response.headers['content-length']), response.body.length)
}

describe('acceptEncodingAllowsGzip', () => {
    test('allows gzip when gzip, or else *, is listed with a quality above 0', () => {
        for (const [acceptEncoding, allowsGzip] of [
            [undefined, false], ['', false], ['gzip', true], ['gzip, deflate, br, zstd', true], ['GZIP', true],
            ['gzip;q=0.5', true], ['gzip; q=0.001', true], ['gzip;q=0', false], ['gzip;q=0.000', false],
            ['*', true], ['*;q=0', false], ['identity', false], ['br', false], ['x-gzip', false],
            ['deflate, *;q=0.5', true], ['gzip;q=0, *', false], ['*;q=0, gzip', true], ['gzip;q=abc', false],
        ]) {
            assert.equal(acceptEncodingAllowsGzip(acceptEncoding), allowsGzip, JSON.stringify(acceptEncoding))
        }
    })
})

describe('HTTP server', () => {
    test('answers a valid GET with an uncompressed, cacheable, cross-origin JSON body', async () => {
        await withLocusLookupServer({ hprc256: fakeTable({ dataRows: ALL_ROWS }).table }, async (baseUrl) => {
            const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH)
            assertSuccessfulLookupHeaders(response, false)
            assert.deepEqual(parseJsonBody(response), EXPECTED_EXAMPLE_RESPONSE_BODY)
        })
    })

    test('gzips the body exactly when Accept-Encoding allows it', async () => {
        await withLocusLookupServer({ hprc256: fakeTable({ dataRows: ALL_ROWS }).table }, async (baseUrl) => {
            for (const [acceptEncoding, isGzipped] of [
                ['gzip', true], ['gzip, deflate, br', true], ['*', true],
                ['gzip;q=0', false], ['identity', false], ['br', false],
            ]) {
                const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { headers: { 'Accept-Encoding': acceptEncoding } })
                assertSuccessfulLookupHeaders(response, isGzipped)
                assert.deepEqual(parseJsonBody(response), EXPECTED_EXAMPLE_RESPONSE_BODY, acceptEncoding)
            }
        })
    })

    test('answers a locus without rows with an empty interval list', async () => {
        await withLocusLookupServer({ hprc256: fakeTable().table }, async (baseUrl) => {
            const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH)
            assertSuccessfulLookupHeaders(response, false)
            assert.deepEqual(parseJsonBody(response), { ...EXPECTED_EXAMPLE_RESPONSE_BODY, intervals: [] })
        })
    })

    test('does not let a response with a failed read be cached', async () => {
        await withLocusLookupServer({ hprc256: fakeTable({ linesError: new Error('timeout') }).table }, async (baseUrl) => {
            for (const acceptEncoding of ['identity', 'gzip']) {
                const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { headers: { 'Accept-Encoding': acceptEncoding } })
                assert.equal(response.statusCode, 200)
                assert.equal(response.headers['cache-control'], 'no-store')
                const body = parseJsonBody(response)
                assert.deepEqual(body.errors, [`Reading the table rows of ${EXAMPLE_LOCUS_ID} failed: timeout`])
                assert.deepEqual(body.intervals, [])
            }
        })
    })

    test('rejects a missing, repeated or malformed locusId with a 400', async () => {
        const { table, calls } = fakeTable({ dataRows: ALL_ROWS })
        await withLocusLookupServer({ hprc256: table }, async (baseUrl) => {
            for (const urlPath of [
                '/', '/?locusId=', '/?locusId=chr4-1-2-A', `/?locusId=${EXAMPLE_LOCUS_ID}&locusId=${EXAMPLE_LOCUS_ID}`,
                `/?locusId[]=${EXAMPLE_LOCUS_ID}`, `/?locusid=${EXAMPLE_LOCUS_ID}`,
            ]) {
                const response = await sendHttpRequest(baseUrl + urlPath, { headers: { 'Accept-Encoding': 'gzip' } })
                assert.equal(response.statusCode, 400, urlPath)
                assert.equal(response.headers['access-control-allow-origin'], '*')
                assert.equal(response.headers['cache-control'], 'no-store')
                assert.match(parseJsonBody(response).error, /^locusId must look like/)
            }
        })
        assert.deepEqual(calls, { getHeader: 0, getLines: [], rowIndexLinesRead: [], dataFileByteRangesRead: [] })
    })

    test('answers a CORS preflight and rejects other methods with a 405', async () => {
        await withLocusLookupServer({ hprc256: fakeTable({ dataRows: ALL_ROWS }).table }, async (baseUrl) => {
            const preflight = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { method: 'OPTIONS' })
            assert.equal(preflight.statusCode, 204)
            assert.equal(preflight.headers['access-control-allow-origin'], '*')
            assert.equal(preflight.headers['access-control-allow-methods'], 'GET')
            assert.equal(preflight.headers['access-control-max-age'], '3600')

            for (const method of ['POST', 'PUT', 'DELETE', 'PATCH', 'HEAD']) {
                const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { method })
                assert.equal(response.statusCode, 405, method)
                assert.equal(response.headers['allow'], 'GET, OPTIONS')
                assert.equal(response.headers['access-control-allow-origin'], '*')
                if (method !== 'HEAD') {
                    assert.deepEqual(parseJsonBody(response), { error: 'Only GET requests are supported' })
                }
            }
        })
    })

    test('rejects a GET or OPTIONS request that has a body with a 400, without reading the table', async () => {
        const { table, calls } = fakeTable({ dataRows: ALL_ROWS })
        await withLocusLookupServer({ hprc256: table }, async (baseUrl) => {
            for (const [method, headers] of [
                ['GET', { 'Content-Length': 5 }], ['GET', { 'Transfer-Encoding': 'chunked' }], ['OPTIONS', { 'Content-Length': 5 }],
            ]) {
                const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { method, headers, body: 'hello' })
                assert.equal(response.statusCode, 400, `${method} ${JSON.stringify(headers)}`)
                assert.equal(response.headers['cache-control'], 'no-store')
                assert.deepEqual(parseJsonBody(response), { error: 'Requests must not have a body' })
            }
            // A GET with an empty body is still answered.
            const emptyBodyResponse = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { headers: { 'Content-Length': 0 } })
            assert.equal(emptyBodyResponse.statusCode, 200)
        })
        assert.equal(calls.getLines.length, 1)
    })

    test('answers a failure of the handler with a 500 and keeps serving', async () => {
        // A read that fails with a reason that can't be turned into text (an object without a prototype)
        // makes the lookup itself throw instead of reporting the failure in its errors list.
        await withLocusLookupServer({ hprc256: fakeTable({ headerError: Object.create(null) }).table }, async (baseUrl) => {
            const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH)
            assert.equal(response.statusCode, 500)
            assert.deepEqual(parseJsonBody(response), { error: 'Internal error' })
            assert.equal((await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { method: 'OPTIONS' })).statusCode, 204)
        })
    })
})

describe('HTTP server with the HPRC256 and Asm305 tables', () => {
    const NO_CALLS = { getHeader: 0, getLines: [], rowIndexLinesRead: [], dataFileByteRangesRead: [] }

    /* Stand-ins for both tables, holding ALL_ROWS and ASM305_ROWS, keyed by source as the server takes
     * them, with the calls made to each. */
    const fakeHprc256AndAsm305Tables = () => {
        const hprc256 = fakeTable({ dataRows: ALL_ROWS })
        const asm305 = fakeAsm305Table()
        return {
            tablesBySource: { hprc256: hprc256.table, asm305: asm305.table },
            hprc256Calls: hprc256.calls,
            asm305Calls: asm305.calls,
        }
    }

    test('answers a request without source, or with source=hprc256, with exactly the HPRC256 response bytes', async () => {
        const { tablesBySource, asm305Calls } = fakeHprc256AndAsm305Tables()
        await withLocusLookupServer(tablesBySource, async (baseUrl) => {
            for (const urlPath of [EXAMPLE_URL_PATH, `${EXAMPLE_URL_PATH}&source=hprc256`, `/?source=hprc256&locusId=${EXAMPLE_LOCUS_ID}`]) {
                const response = await sendHttpRequest(baseUrl + urlPath)
                assertSuccessfulLookupHeaders(response, false)
                assert.deepEqual(response.body, Buffer.from(JSON.stringify(EXPECTED_EXAMPLE_RESPONSE_BODY)), urlPath)
            }
        })
        assert.deepEqual(asm305Calls, NO_CALLS)
    })

    test('answers source=asm305 with the Asm305 rows and the 305 genome ids from the Asm305 header', async () => {
        const { tablesBySource, hprc256Calls, asm305Calls } = fakeHprc256AndAsm305Tables()
        await withLocusLookupServer(tablesBySource, async (baseUrl) => {
            for (const acceptEncoding of ['identity', 'gzip']) {
                const response = await sendHttpRequest(`${baseUrl}${EXAMPLE_URL_PATH}&source=asm305`, { headers: { 'Accept-Encoding': acceptEncoding } })
                assertSuccessfulLookupHeaders(response, acceptEncoding === 'gzip')
                assert.deepEqual(parseJsonBody(response), EXPECTED_EXAMPLE_ASM305_RESPONSE_BODY, acceptEncoding)
            }
        })
        // One header read per request: the stand-in doesn't keep the header the way @gmod/tabix does.
        assert.equal(asm305Calls.getHeader, 2)
        assert.deepEqual(hprc256Calls, NO_CALLS)
    })

    test('answers source=asm305 for a locus the Asm305 table has no rows for with the genome ids, no intervals and no errors', async () => {
        const { tablesBySource, hprc256Calls, asm305Calls } = fakeHprc256AndAsm305Tables()
        // The HPRC256 table has a row for this locus, the Asm305 table does not.
        const locusId = LATER_LOCUS_CLUSTER_ROW[3]
        await withLocusLookupServer(tablesBySource, async (baseUrl) => {
            const response = await sendHttpRequest(`${baseUrl}/?locusId=${locusId}&source=asm305`)
            assertSuccessfulLookupHeaders(response, false)
            assert.deepEqual(parseJsonBody(response), { locusId, sampleIdsInCodeOrder: ASM305_SAMPLE_IDS, intervals: [], errors: [] })
        })
        assert.deepEqual(asm305Calls.dataFileByteRangesRead, [])
        assert.deepEqual(hprc256Calls, NO_CALLS)
    })

    test('rejects a source other than hprc256 or asm305, or a repeated source, with a 400, without reading either table', async () => {
        const { tablesBySource, hprc256Calls, asm305Calls } = fakeHprc256AndAsm305Tables()
        await withLocusLookupServer(tablesBySource, async (baseUrl) => {
            for (const sourceParams of [
                'source=', 'source', 'source=HPRC256', 'source=asm', 'source=__proto__', 'source=hasOwnProperty',
                'source=hprc256&source=hprc256', 'source=asm305&source=asm305', 'source=hprc256&source=asm305',
            ]) {
                const response = await sendHttpRequest(`${baseUrl}${EXAMPLE_URL_PATH}&${sourceParams}`, { headers: { 'Accept-Encoding': 'gzip' } })
                assert.equal(response.statusCode, 400, sourceParams)
                assert.equal(response.headers['access-control-allow-origin'], '*')
                assert.equal(response.headers['cache-control'], 'no-store')
                assert.deepEqual(parseJsonBody(response), { error: 'source must be hprc256 or asm305' }, sourceParams)
            }
        })
        assert.deepEqual(hprc256Calls, NO_CALLS)
        assert.deepEqual(asm305Calls, NO_CALLS)
    })
})

describe('the program started by npm start', () => {
    const storage = buildTwoFileStorage(ALL_ROWS)
    let directory
    let program
    let baseUrl

    /* The resident memory of the program's process, in bytes, as ps reports it. */
    const residentMemoryBytesOfProgram = () => Number(execFileSync('ps', ['-o', 'rss=', '-p', String(program.pid)]).toString().trim()) * 1024

    before(async () => {
        directory = mkdtempSync(join(tmpdir(), 'hprc256-locus-lookup-test-'))
        // Without the tabix tools there are no tables to read; only the lookup tests below need them.
        const dataFilePath = tabixToolsAreInstalled ? writeTwoFileTable(directory, storage) : join(directory, TEST_TABLE_FILE_NAMES.data)
        const asm305DataFilePath = tabixToolsAreInstalled
            ? writeTwoFileTable(directory, buildTwoFileStorage(ASM305_ROWS), ASM305_TEST_TABLE_FILE_NAMES, ASM305_ROW_INDEX_HEADER_TEXT)
            : join(directory, ASM305_TEST_TABLE_FILE_NAMES.data)
        const environment = { ...process.env, PORT: '0', HPRC256_TABLE_PATH: dataFilePath, ASM305_TABLE_PATH: asm305DataFilePath }
        delete environment.HPRC256_TABLE_URL
        delete environment.ASM305_TABLE_URL
        // The same command `npm start` runs, without npm in between, so the process measured is the server.
        program = spawn(process.execPath, [fileURLToPath(new URL('./index.js', import.meta.url))], {
            env: environment, stdio: ['ignore', 'pipe', 'inherit'],
        })
        const port = await new Promise((resolve, reject) => {
            program.once('exit', (code) => reject(new Error(`index.js exited with code ${code} before it was listening`)))
            createInterface({ input: program.stdout }).on('line', (line) => {
                const match = /listening on port (\d+)/.exec(line)
                if (match) {
                    resolve(match[1])
                }
            })
        })
        baseUrl = `http://127.0.0.1:${port}`
    })

    after(() => {
        program.kill()
        rmSync(directory, { recursive: true })
    })

    test('answers a POST whose gzipped body would inflate to 1 GiB with a 405, without inflating it', { timeout: 30000 }, async () => {
        // 1024 gzip members of 1 MiB of zeros each: about 1 MB sent, 1 GiB once inflated.
        const gzipMemberOfOneMebibyteOfZeros = gzipSync(Buffer.alloc(2 ** 20), { level: 9 })
        assert.equal(gunzipSync(gzipMemberOfOneMebibyteOfZeros).length, 2 ** 20)
        const body = Buffer.concat(Array(1024).fill(gzipMemberOfOneMebibyteOfZeros))
        assert.ok(body.length < 2 * 2 ** 20)

        // A first request, so the memory measured before the POST already includes the server's own buffers.
        await sendHttpRequest(`${baseUrl}/`)
        const memoryBefore = residentMemoryBytesOfProgram()
        const startTime = performance.now()
        const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'Content-Encoding': 'gzip', 'Content-Length': body.length },
            body,
        })
        const elapsedMilliseconds = performance.now() - startTime
        // Another request, which on a reused keep-alive connection is read only after the POST's body.
        await sendHttpRequest(`${baseUrl}/`)
        const memoryGrowth = residentMemoryBytesOfProgram() - memoryBefore
        console.log(`POST of ${body.length} gzipped bytes: answered in ${elapsedMilliseconds.toFixed(0)} ms, `
            + `server memory grew by ${(memoryGrowth / 2 ** 20).toFixed(1)} MiB`)
        assert.equal(response.statusCode, 405)
        assert.deepEqual(parseJsonBody(response), { error: 'Only GET requests are supported' })
        assert.ok(elapsedMilliseconds < 2000, `took ${elapsedMilliseconds} ms`)
        assert.ok(memoryGrowth < 8 * 2 ** 20, `memory grew by ${memoryGrowth} bytes`)
    })

    test('answers a GET that has a body with a 400', async () => {
        for (const headers of [{ 'Content-Length': 5 }, { 'Transfer-Encoding': 'chunked' }]) {
            const response = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { headers, body: 'hello' })
            assert.equal(response.statusCode, 400, JSON.stringify(headers))
            assert.deepEqual(parseJsonBody(response), { error: 'Requests must not have a body' })
        }
    })

    test('answers GET, with and without gzip, and OPTIONS from the table in HPRC256_TABLE_PATH', { skip: !tabixToolsAreInstalled && 'needs the bgzip and tabix command line tools' }, async () => {
        const plainResponse = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH)
        assertSuccessfulLookupHeaders(plainResponse, false)
        assert.deepEqual(parseJsonBody(plainResponse), EXPECTED_EXAMPLE_RESPONSE_BODY)

        const gzippedResponse = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { headers: { 'Accept-Encoding': 'gzip, deflate, br' } })
        assertSuccessfulLookupHeaders(gzippedResponse, true)
        assert.deepEqual(gunzipSync(gzippedResponse.body), plainResponse.body)

        const preflight = await sendHttpRequest(baseUrl + EXAMPLE_URL_PATH, { method: 'OPTIONS' })
        assert.equal(preflight.statusCode, 204)
        assert.equal(preflight.headers['access-control-allow-origin'], '*')
        assert.equal(preflight.headers['access-control-allow-methods'], 'GET')
    })

    test('answers source=asm305 from the table in ASM305_TABLE_PATH, with the genome ids from its header', { skip: !tabixToolsAreInstalled && 'needs the bgzip and tabix command line tools' }, async () => {
        // Reading the Asm305 header with the HPRC256 settings would fail and put an error in the body.
        const hitResponse = await sendHttpRequest(`${baseUrl}${EXAMPLE_URL_PATH}&source=asm305`)
        assertSuccessfulLookupHeaders(hitResponse, false)
        assert.deepEqual(parseJsonBody(hitResponse), EXPECTED_EXAMPLE_ASM305_RESPONSE_BODY)

        const missLocusId = LATER_LOCUS_CLUSTER_ROW[3]
        const missResponse = await sendHttpRequest(`${baseUrl}/?locusId=${missLocusId}&source=asm305`)
        assertSuccessfulLookupHeaders(missResponse, false)
        assert.deepEqual(parseJsonBody(missResponse), {
            locusId: missLocusId, sampleIdsInCodeOrder: ASM305_SAMPLE_IDS, intervals: [], errors: [],
        })
    })
})

const realTableLocation = process.env.HPRC256_TABLE_URL || process.env.HPRC256_TABLE_PATH

describe('per-sample table', { skip: !realTableLocation && 'set HPRC256_TABLE_PATH or HPRC256_TABLE_URL to run' }, () => {
    test('the example locus has its standalone and variation cluster intervals, each with 256 sample entries', async () => {
        const body = await lookupLocus(createLocusTable(), EXAMPLE_LOCUS)
        assert.deepEqual(body.errors, [])
        assert.equal(body.sampleIdsInCodeOrder.length, 256)
        assert.deepEqual(body.intervals.map(({ interval, vc, trid }) => ({ interval, vc, trid })), [
            { interval: '4:93448788-93448861', vc: '', trid: EXAMPLE_LOCUS_ID },
            { interval: '4:93448783-93448949', vc: '4:93448783-93448949', trid: 'VC:4:93448783-93448949' },
        ])
        for (const { perSampleEntries } of body.intervals) {
            assert.equal(perSampleEntries.split(';').length, 256)
        }
    })

    test('the lps values are strict-lps counts: HG00133 has 70 consecutive CCCTT copies, where trgt-lps counted 85', async () => {
        const body = await lookupLocus(createLocusTable(), EXAMPLE_LOCUS)
        const standaloneInterval = body.intervals.find(({ vc }) => vc === '')
        const entry = standaloneInterval.perSampleEntries.split(';')[body.sampleIdsInCodeOrder.indexOf('HG00133')]
        assert.equal(entry.split('|')[3], '70,9')
    })

    test('a LocusId the table does not have gets no intervals and no errors', async () => {
        const body = await lookupLocus(createLocusTable(), parseLocusIdParam('1-1-2-A').locus)
        assert.deepEqual({ intervals: body.intervals, errors: body.errors }, { intervals: [], errors: [] })
    })
})

const realAsm305TableLocation = process.env.ASM305_TABLE_URL || process.env.ASM305_TABLE_PATH

describe('Asm305 table', { skip: !realAsm305TableLocation && 'set ASM305_TABLE_PATH or ASM305_TABLE_URL to run' }, () => {
    test('the example locus has one interval, the locus itself, with an entry for each of the 305 genomes in code order', async () => {
        const body = await lookupLocus(createLocusTable(process.env, ASM305_TABLE_SETTINGS), EXAMPLE_LOCUS)
        assert.deepEqual(body.errors, [])
        assert.equal(body.sampleIdsInCodeOrder.length, 305)
        assert.deepEqual(body.intervals.map(({ interval, vc, trid }) => ({ interval, vc, trid })), [
            { interval: '4:93448788-93448861', vc: '', trid: EXAMPLE_LOCUS_ID },
        ])
        const entries = body.intervals[0].perSampleEntries.split(';')
        // Each entry has 8 fields and starts with its genome's position in sampleIdsInCodeOrder, as 3 hexadecimal digits.
        assert.deepEqual(entries.map((entry) => entry.split('|').length), Array(305).fill(8))
        assert.deepEqual(entries.map((entry) => entry.split('|')[0]),
            body.sampleIdsInCodeOrder.map((_, position) => position.toString(16).padStart(3, '0')))
    })
})

const ROW_ID_TABLE_HEADER_TEXT = [
    '##tissues=Liver,Lung',
    '##tissue_sample_counts=3,2',
    '#chrom\tstart_0based\tend\tLocusId\ttranscript_set_id\trow_byte_offset\trow_compressed_byte_length\texample_column',
    '',
].join('\n')

/* A stand-in for a table read the second way (readRowIdTablePart): dataRows are { rowId, text } (text
 * is the row after its id), and indexLines are [chrom, start, end, LocusId, rowId, exampleColumnValue]. A
 * row index line can be given a wrong row id with wrongRowIdOfLocusId. */
const fakeRowIdTable = ({ dataRows, indexLines, headerText = ROW_ID_TABLE_HEADER_TEXT, linesError, wrongRowIdOfLocusId } = {}) => {
    const members = [gzipSync('#transcript_set_id\tgene_names\tLiver\tLung\n')]
    const rowByteRange = {}
    let offset = members[0].length
    for (const { rowId, text } of dataRows) {
        const member = gzipSync(`${rowId}\t${text}\n`)
        rowByteRange[rowId] = [offset, member.length]
        offset += member.length
        members.push(member)
    }
    const dataFileBytes = Buffer.concat(members)
    const lines = indexLines.map(([chrom, start, end, locusId, rowId, exampleColumnValue]) => [
        chrom, String(start), String(end), locusId, locusId === wrongRowIdOfLocusId ? `${rowId}9` : rowId,
        String(rowByteRange[rowId][0]), String(rowByteRange[rowId][1]), exampleColumnValue])
    return {
        rowIndexFile: {
            getHeader: async () => headerText,
            getLines: async (chrom, start, end, { lineCallback }) => {
                if (linesError) {
                    throw linesError
                }
                for (const fields of lines) {
                    if (fields[0] === chrom && Number(fields[1]) < end && Number(fields[2]) > start) {
                        lineCallback(fields.join('\t'))
                    }
                }
            },
        },
        readDataFileBytes: async (offset, length) => dataFileBytes.subarray(offset, offset + length),
    }
}

const GENE1_ROW = { rowId: '1', text: 'GENE1\t1,2.5,0\t0,3' }
const GENE2_ROW = { rowId: '2', text: 'GENE2,GENE3\t5,5,5\t0,0' }
// Two loci share row 1, and two loci start at the same base with rows 1 and 2
const ROW_ID_TABLE_INDEX_LINES = [
    ['1', 100, 110, '1-100-110-CAG', '1', 'GENE1'],
    ['1', 500, 530, '1-500-530-CAG', '1', ''],
    ['1', 500, 520, '1-500-520-AG', '2', ''],
]
const locusOf = (locusId) => parseLocusIdParam(locusId).locus

describe('tissue expression tables', () => {
    test('a found locus returns the header values, its own row index columns and its data row', async () => {
        const table = fakeRowIdTable({ dataRows: [GENE1_ROW, GENE2_ROW], indexLines: ROW_ID_TABLE_INDEX_LINES })
        assert.deepEqual(await readRowIdTablePart(table, locusOf('1-100-110-CAG')), {
            found: true,
            headerValues: { tissues: 'Liver,Lung', tissue_sample_counts: '3,2' },
            rowIndexColumns: { example_column: 'GENE1' },
            row: ['1', 'GENE1', '1,2.5,0', '0,3'],
        })
    })

    test('loci that share a row, and loci that start at the same base, each get their own line', async () => {
        const table = fakeRowIdTable({ dataRows: [GENE1_ROW, GENE2_ROW], indexLines: ROW_ID_TABLE_INDEX_LINES })
        assert.deepEqual((await readRowIdTablePart(table, locusOf('1-500-530-CAG'))).row[0], '1')
        assert.deepEqual((await readRowIdTablePart(table, locusOf('1-500-520-AG'))).row, ['2', 'GENE2,GENE3', '5,5,5', '0,0'])
        assert.deepEqual((await readRowIdTablePart(table, locusOf('1-500-530-CAG'))).rowIndexColumns, { example_column: '' })
    })

    test('a locus without a row index line is not found', async () => {
        const table = fakeRowIdTable({ dataRows: [GENE1_ROW], indexLines: ROW_ID_TABLE_INDEX_LINES.slice(0, 1) })
        assert.deepEqual(await readRowIdTablePart(table, locusOf('1-100-110-CA')), { found: false })
        assert.deepEqual(await readRowIdTablePart(table, locusOf('2-100-110-CAG')), { found: false })
    })

    test('a data row whose id does not match its row index line is an error', async () => {
        const table = fakeRowIdTable({
            dataRows: [GENE1_ROW], indexLines: ROW_ID_TABLE_INDEX_LINES.slice(0, 1), wrongRowIdOfLocusId: '1-100-110-CAG',
        })
        await assert.rejects(readRowIdTablePart(table, locusOf('1-100-110-CAG')), /do not hold row 19 of 1-100-110-CAG/)
    })

    test('a header without a #chrom line is an error', async () => {
        const table = fakeRowIdTable({ dataRows: [GENE1_ROW], indexLines: [], headerText: '##tissues=Liver\n' })
        await assert.rejects(readRowIdTablePart(table, locusOf('1-100-110-CAG')), /no #chrom line/)
    })

    test('lookupTissueExpression answers each part on its own, including a part with no row and a failed part', async () => {
        const tables = {
            gtexTpm: fakeRowIdTable({ dataRows: [GENE1_ROW], indexLines: ROW_ID_TABLE_INDEX_LINES.slice(0, 1) }),
            encodeTpm: fakeRowIdTable({ dataRows: [GENE1_ROW], indexLines: [] }),
            encodeReadDepth: fakeRowIdTable({ dataRows: [], indexLines: [], linesError: new Error('stalled') }),
        }
        const body = await lookupTissueExpression(tables, locusOf('1-100-110-CAG'))
        assert.equal(body.locusId, '1-100-110-CAG')
        assert.equal(body.gtexTpm.found, true)
        assert.deepEqual(body.encodeTpm, { found: false })
        assert.match(body.encodeReadDepth.error, /encodeReadDepth table for 1-100-110-CAG failed: stalled/)
        assert.deepEqual(body.errors, [body.encodeReadDepth.error])
    })

    test('createRowIdTable leaves out a table that has no location', () => {
        const settings = { dataFileUrlEnvironmentVariableName: 'TEST_URL', dataFilePathEnvironmentVariableName: 'TEST_PATH', dataFilePublicUrl: undefined }
        assert.equal(createRowIdTable({}, settings), null)
        assert.ok(createRowIdTable({ TEST_PATH: '/tmp/table.tsv.gz' }, settings).rowIndexFile)
    })

    test('the server answers source=tissue_expression from a lookup function, not caching an answer with an error', async () => {
        const goodTables = { gtexTpm: fakeRowIdTable({ dataRows: [GENE1_ROW], indexLines: ROW_ID_TABLE_INDEX_LINES.slice(0, 1) }) }
        const failingTables = { gtexTpm: fakeRowIdTable({ dataRows: [], indexLines: [], linesError: new Error('stalled') }) }
        for (const [tables, cacheControl] of [[goodTables, 'public, max-age=3600'], [failingTables, 'no-store']]) {
            await withLocusLookupServer({ tissue_expression: (locus) => lookupTissueExpression(tables, locus) }, async (baseUrl) => {
                const response = await sendHttpRequest(`${baseUrl}/?locusId=1-100-110-CAG&source=tissue_expression`)
                assert.equal(response.statusCode, 200)
                assert.equal(response.headers['cache-control'], cacheControl)
                assert.equal(parseJsonBody(response).locusId, '1-100-110-CAG')
            })
        }
    })
})

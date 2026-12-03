/*
 * HTTP server of the hprc256-locus-lookup Cloud Run service. `npm start` runs it, listening on all
 * interfaces on the port in PORT (8080 when PORT is unset), as Cloud Run expects.
 *
 * GET /?locusId=4-93448788-93448861-CCCTT
 *   200 {"locusId": "...", "sampleIdsInCodeOrder": [...256 ids], "intervals": [...], "errors": []}
 *   400 {"error": "..."} when locusId is missing or malformed, or the request has a body
 *   405 {"error": "..."} for any method other than GET and OPTIONS
 *
 * "intervals" holds the table rows of the locus, narrowest interval first, and is empty when the
 * table has none. "errors" lists any read of the table that failed, in which case the response
 * isn't cached. The body is gzipped when the request's Accept-Encoding allows it.
 *
 * This is a plain node:http server, not a Functions Framework function, because the framework reads
 * and gunzips every request body before the function runs: a small gzipped POST could inflate to more
 * memory than the instance has. This server never reads a request body.
 */
import { realpathSync } from 'node:fs'
import { createServer } from 'node:http'
import { fileURLToPath } from 'node:url'
import { promisify } from 'node:util'
import { gzip } from 'node:zlib'

import { createLocusTable, lookupLocus, parseLocusIdParam } from './lookup.js'

const DEFAULT_PORT = 8080

const JSON_CONTENT_TYPE = 'application/json; charset=utf-8'

// An hour covers reloading the same locus page, and the request URL doesn't change when a deploy
// switches to a new table, so a longer cache would keep serving the old answer that much longer.
const CACHE_CONTROL_SUCCESS = 'public, max-age=3600'

// Runs in the libuv thread pool rather than on the event loop, so compressing a large response
// doesn't hold up the other requests the instance is serving.
const gzipAsync = promisify(gzip)

/* Returns whether an Accept-Encoding header value allows a gzip-encoded response: it lists gzip with
 * a quality above 0, or does not list gzip but lists * with a quality above 0. No header allows only
 * an unencoded response. */
export const acceptEncodingAllowsGzip = (acceptEncoding) => {
    let gzipQuality
    let wildcardQuality
    for (const item of (acceptEncoding || '').split(',')) {
        const [coding, ...parameters] = item.split(';').map((part) => part.trim().toLowerCase())
        const qualityParameter = parameters.find((parameter) => parameter.startsWith('q='))
        const quality = qualityParameter === undefined ? 1 : Number(qualityParameter.slice(2))
        if (coding === 'gzip') {
            gzipQuality = quality
        } else if (coding === '*') {
            wildcardQuality = quality
        }
    }
    return (gzipQuality ?? wildcardQuality ?? 0) > 0
}

/* Returns whether the request carries a body: a Transfer-Encoding header, or a Content-Length other
 * than 0. Only the headers are looked at; the body itself is never read. */
const requestHasBody = (req) => req.headers['transfer-encoding'] !== undefined
    || (req.headers['content-length'] !== undefined && Number(req.headers['content-length']) !== 0)

/* Returns the values of the locusId parameter in a request target such as /?locusId=... */
const locusIdParamValues = (requestTarget) => {
    const queryStart = requestTarget.indexOf('?')
    return new URLSearchParams(queryStart === -1 ? '' : requestTarget.slice(queryStart + 1)).getAll('locusId')
}

/* Ends the response with the given status, headers and body bytes. */
const sendBytes = (res, statusCode, headers, bytes) => {
    res.writeHead(statusCode, { ...headers, 'Content-Length': bytes.length })
    res.end(bytes)
}

/* Ends the response with the given status and {error} JSON body, which is never cached. */
const sendError = (res, statusCode, error, headers = {}) => {
    sendBytes(res, statusCode, { 'Content-Type': JSON_CONTENT_TYPE, 'Cache-Control': 'no-store', ...headers },
        Buffer.from(JSON.stringify({ error })))
}

/* Answers one request (a node:http IncomingMessage and ServerResponse) from the table. A request
 * that has a body is answered from its headers alone; node:http then discards the body as it arrives
 * without keeping it. */
export const handleRequest = async (req, res, table) => {
    res.setHeader('Access-Control-Allow-Origin', '*')
    if (req.method !== 'GET' && req.method !== 'OPTIONS') {
        sendError(res, 405, 'Only GET requests are supported', { Allow: 'GET, OPTIONS' })
        return
    }
    if (requestHasBody(req)) {
        sendError(res, 400, 'Requests must not have a body')
        return
    }
    if (req.method === 'OPTIONS') {
        res.writeHead(204, { 'Access-Control-Allow-Methods': 'GET', 'Access-Control-Max-Age': '3600' })
        res.end()
        return
    }

    // A missing or repeated parameter (?locusId=a&locusId=b) counts as missing.
    const locusIdValues = locusIdParamValues(req.url)
    const { locus, error } = parseLocusIdParam(locusIdValues.length === 1 ? locusIdValues[0] : '')
    if (error) {
        sendError(res, 400, error)
        return
    }

    const body = await lookupLocus(table, locus)
    for (const lookupError of body.errors) {
        console.error(`${locus.locusId}: ${lookupError}`)
    }
    const headers = {
        'Content-Type': JSON_CONTENT_TYPE,
        'Cache-Control': body.errors.length ? 'no-store' : CACHE_CONTROL_SUCCESS,
        // The body depends on Accept-Encoding, so a shared cache must keep the two forms apart.
        Vary: 'Accept-Encoding',
    }
    const json = JSON.stringify(body)
    if (acceptEncodingAllowsGzip(req.headers['accept-encoding'])) {
        sendBytes(res, 200, { ...headers, 'Content-Encoding': 'gzip' }, await gzipAsync(json))
    } else {
        sendBytes(res, 200, headers, Buffer.from(json))
    }
}

/* Returns an HTTP server that answers every request from the given table. A failure the handler does
 * not catch itself becomes a 500 (or a closed connection, once the response has started), so one bad
 * request can't stop the process. */
export const createLocusLookupServer = (table) => createServer((req, res) => {
    handleRequest(req, res, table).catch((e) => {
        console.error(`${req.method} ${req.url} failed:`, e)
        if (res.headersSent) {
            res.destroy()
        } else {
            sendError(res, 500, 'Internal error')
        }
    })
})

// Start the server only when this file is the program being run (`npm start`), not when the tests
// import it.
if (process.argv[1] !== undefined && realpathSync(process.argv[1]) === fileURLToPath(import.meta.url)) {
    // Created once per process, so the row index's .tbi and header are downloaded and parsed on the
    // first request and then reused by every later request.
    const server = createLocusLookupServer(createLocusTable())
    server.listen(Number(process.env.PORT || DEFAULT_PORT), () => {
        console.log(`hprc256-locus-lookup is listening on port ${server.address().port}`)
    })
}

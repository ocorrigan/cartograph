/*
 * api.js: talking to the server.
 *
 * Owns the two things every call to this application's API has in common:
 * checking the status before reading a body, and decoding a streamed NDJSON
 * response line by line.
 *
 * The status check is not a nicety. The streaming endpoints answer with a
 * sequence of JSON objects, one per line, while every error answers with a
 * single JSON object. Reading an error body as NDJSON therefore produces a
 * parse error rather than the server's explanation, so the check has to
 * happen first and the reason has to be carried out to the caller.
 *
 * No dependencies.
 */

/**
 * Throw with the server's own message when a response is not OK.
 *
 * Called before any attempt to read a body as NDJSON: an error response is
 * JSON, not a stream of JSON lines, so parsing it line by line produces a
 * syntax error that says nothing about what actually went wrong (a 413 size
 * refusal, a 422 validation failure, a 500).
 */
async function ensureOk(res, fallback) {
    if (res.ok) return res;
    let detail = "";
    try {
        const body = await res.json();
        detail = body && body.error ? body.error : "";
    } catch (e) {
        /* not JSON; fall back to the status */
    }
    throw new Error(detail || `${fallback || "Request failed"} (HTTP ${res.status})`);
}

/**
 * Read an NDJSON response, calling `onMessage` for each decoded line.
 * Checks the status first, so a non-OK response reports its reason.
 */
async function readNdjson(res, onMessage, fallback) {
    await ensureOk(res, fallback);

    const reader = res.body.getReader();
    const decoder = new TextDecoder();
    let buffer = "";

    while (true) {
        const {value, done} = await reader.read();
        if (done) break;
        buffer += decoder.decode(value, {stream: true});
        const lines = buffer.split("\n");
        buffer = lines.pop();               // hold the partial trailing line
        for (const line of lines) {
            if (!line.trim()) continue;
            onMessage(JSON.parse(line));
        }
    }
    // A final line with no trailing newline.
    if (buffer.trim()) onMessage(JSON.parse(buffer));
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {ensureOk, readNdjson};
}

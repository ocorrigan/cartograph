/*
 * csv-values.js: the one CSV implementation for PMI, UMAP and Properties.
 *
 * One parser and one writer, shared by all three pages. A naive line-splitting
 * parser cannot handle a newline inside a quoted field, misreads the doubled
 * quotes RFC 4180 uses to escape one, and leaves a stray CR on the last cell of
 * every row in a CRLF file; this one handles all three.
 *
 * Written here rather than vendoring a library (Papa Parse being the obvious
 * candidate): the requirement is a single well-specified format, the parser
 * below is ~60 lines against Papa's ~45 KB, and the one behaviour that
 * actually needs care (spreadsheet formula injection) is not something any
 * CSV library does for you. If the format needs ever outgrow this, Papa Parse
 * drops into the same three call sites.
 *
 * Handles: UTF-8 BOM, CRLF / LF / CR line endings, commas and quotes inside
 * fields, doubled quotes, newlines inside quoted fields, empty fields, and
 * arbitrary Unicode. Round-trips losslessly.
 *
 * parseCSV is the name pmi, umap and properties call. Dependencies:
 * parseCsvRows in this module, nothing else.
 *
 * The checks at the start of the pages' CSV loaders are here too:
 * findCsvColumn, checkCsvUpload and their CSV_UPLOAD_MESSAGES. They are
 * pure; readCsvUpload in ui-utils.js is the DOM half that calls them.
 * Loaded by pmi.html, umap.html and properties.html. Takes no config.
 */

const BOM = "﻿";

// ── numbers ──────────────────────────────────────────────────────────

/**
 * Parse a CSV cell as a number.
 *
 * Returns the number for anything finite (including 0, -0 normalised to 0,
 * negatives and decimals) and null only for input that is genuinely absent or
 * not a number: empty or whitespace-only cells, "NaN", "Infinity", values that
 * overflow to infinity, and text.
 *
 * Uses Number() rather than parseFloat() so partial matches are rejected:
 * parseFloat("12abc") is 12, which quietly invents data from a malformed cell.
 * Number("") is 0, so blank has to be excluded before the conversion.
 */
function parseFiniteNumber(value) {
    if (value === null || value === undefined) return null;

    if (typeof value === "number") {
        if (!Number.isFinite(value)) return null;
        return value === 0 ? 0 : value;          // normalise -0
    }

    if (typeof value !== "string") return null;  // booleans, objects, arrays

    const trimmed = value.trim();
    if (trimmed === "") return null;             // Number("") would be 0

    const parsed = Number(trimmed);
    if (!Number.isFinite(parsed)) return null;   // NaN, Infinity, 1e999
    return parsed === 0 ? 0 : parsed;            // normalise -0
}

// ── spreadsheet formula injection ────────────────────────────────────
// A cell opening with one of these is executed as a formula by Excel, Google
// Sheets and LibreOffice. A cycle named =HYPERLINK("http://evil","click") is a
// live link in the recipient's spreadsheet; DDE payloads starting with = or @
// have been used to run commands. Names here are user-controlled and the CSV
// is meant to be opened in a spreadsheet, so the export has to defuse them.
const FORMULA_TRIGGERS = ["=", "+", "-", "@", "\t", "\r"];

/** The value with any leading apostrophes removed. */
function stripLeadingApostrophes(text) {
    let i = 0;
    while (i < text.length && text[i] === "'") i++;
    return text.slice(i);
}

/** Whether a value would be read as a formula once the apostrophes a previous
 *  guard added are peeled off. */
function looksLikeFormula(text) {
    const bare = stripLeadingApostrophes(text);
    return FORMULA_TRIGGERS.some(trigger => bare.startsWith(trigger));
}

/**
 * Defuse a value that a spreadsheet would execute, by prefixing an apostrophe:
 * the convention every major spreadsheet reads as "this is text".
 *
 * The prefix is applied to values that *already* start with apostrophes too,
 * so the transform stays reversible: "=x" becomes "'=x" and the literal "'=x"
 * becomes "''=x", and unguardFormula can tell them apart on the way back in.
 */
function guardFormula(text) {
    return looksLikeFormula(text) ? "'" + text : text;
}

/** Undo guardFormula. Removes one apostrophe, and only when what follows is
 *  something that was guarded, so an ordinary name beginning with an
 *  apostrophe is left alone. */
function unguardFormula(text) {
    if (!text.startsWith("'")) return text;
    return looksLikeFormula(text) ? text.slice(1) : text;
}

// ── writing ──────────────────────────────────────────────────────────

/**
 * Format a value for a CSV cell.
 *
 * null and undefined become an empty cell, which parseFiniteNumber reads back
 * as null. Numbers are written bare so they read back as numbers (0 included),
 * and negatives are *not* formula-guarded, since a bare -1.5 is a number to a
 * spreadsheet, not a formula. Strings are formula-guarded, then quoted if they
 * contain a delimiter, a quote or a line break, with inner quotes doubled.
 */
function csvEscape(value) {
    if (value === null || value === undefined) return "";
    if (typeof value === "number") return Number.isFinite(value) ? String(value) : "";

    const text = guardFormula(String(value));
    if (/[",\r\n]/.test(text)) return '"' + text.replace(/"/g, '""') + '"';
    return text;
}

/**
 * Build a CSV document from a header list and row objects.
 *
 * Emits CRLF line endings and a UTF-8 BOM, which is what Excel needs to read
 * a UTF-8 file as UTF-8 rather than as the local code page; without it,
 * non-ASCII molecule names arrive mangled. parseCsv strips the BOM, so the
 * round trip is unaffected.
 */
function toCsv(headers, rows, options) {
    const opts = options || {};
    const lines = [headers.map(csvEscape).join(",")];
    for (const row of rows) {
        lines.push(headers.map(header => csvEscape(row[header])).join(","));
    }
    const body = lines.join(opts.newline || "\r\n");
    return (opts.bom === false ? "" : BOM) + body;
}

// ── reading ──────────────────────────────────────────────────────────

/** Remove a leading UTF-8 BOM, which otherwise becomes part of the first
 *  header name and makes that column impossible to look up. */
function stripBom(text) {
    return text.startsWith(BOM) ? text.slice(BOM.length) : text;
}

/**
 * Split a CSV document into records of cells.
 *
 * Scans character by character rather than splitting on line breaks first,
 * which is what lets a quoted field contain a newline, the case the three
 * page-local parsers all got wrong, silently truncating such a record and
 * shifting every column after it.
 */
function parseCsvCells(text) {
    const source = stripBom(String(text === null || text === undefined ? "" : text));
    const records = [];
    let record = [];
    let field = "";
    let quoted = false;          // this field was written in quotes
    let inQuotes = false;        // the scanner is inside them right now

    // A quoted cell is taken verbatim; an unquoted one is trimmed, so " 1.5 "
    // reads as a number while a deliberately padded name survives.
    const endField = () => {
        record.push(unguardFormula(quoted ? field : field.trim()));
        field = "";
        quoted = false;
    };
    const endRecord = () => {
        endField();
        records.push(record);
        record = [];
    };

    let i = 0;
    while (i < source.length) {
        const ch = source[i];

        if (inQuotes) {
            if (ch === '"') {
                if (source[i + 1] === '"') { field += '"'; i += 2; continue; }
                inQuotes = false; i++; continue;
            }
            field += ch; i++; continue;      // commas and newlines are data here
        }

        if (ch === '"') { inQuotes = true; quoted = true; i++; continue; }
        if (ch === ",") { endField(); i++; continue; }
        if (ch === "\r" || ch === "\n") {
            endRecord();
            i += (ch === "\r" && source[i + 1] === "\n") ? 2 : 1;
            continue;
        }
        field += ch; i++;
    }

    // A trailing record with no final line break. A document ending in a line
    // break leaves nothing pending, so no phantom row is produced.
    if (field !== "" || quoted || record.length > 0) endRecord();
    return records;
}

/** Split one CSV line into cells. */
function parseCsvLine(line) {
    const records = parseCsvCells(line);
    return records.length ? records[0] : [];
}

/** Parse a whole CSV into row objects keyed by header. */
function parseCsvRows(text) {
    const records = parseCsvCells(text);
    if (records.length < 2) return [];
    const headers = records[0];
    return records.slice(1).map(cells => {
        const row = {};
        headers.forEach((header, i) => {
            row[header] = cells[i] === undefined ? "" : cells[i];
        });
        return row;
    });
}


// ── Rows to bulk-request arrays ──────────────────────────────────────
// Pairing belongs with the parser: what these turn into is a pair of arrays
// the API sends positionally, so the order they are built in is part of the
// CSV's meaning rather than part of the request's.

/**
 * Build paired {smiles, name} objects from parsed CSV rows.
 *
 * Rows without a usable SMILES (absent, empty, or whitespace only) are
 * dropped as whole objects, so the name goes with them. Names are taken from
 * `nameCol` when it exists and holds something; otherwise a molecule is
 * numbered by its position among the rows that survived, so the numbering has
 * no gaps where blank rows were.
 */
function pairCsvMolecules(rows, smilesCol, nameCol) {
    const paired = [];
    for (const row of rows || []) {
        const rawSmiles = row ? row[smilesCol] : undefined;
        if (typeof rawSmiles !== "string") continue;
        const smiles = rawSmiles.trim();
        if (!smiles) continue;

        const rawName = nameCol && row[nameCol] !== undefined ? String(row[nameCol]) : "";
        const name = rawName.trim() || `Molecule ${paired.length + 1}`;
        paired.push({smiles, name, row});
    }
    return paired;
}

/** The SMILES of a paired list, in order. */
function smilesOf(molecules) {
    return molecules.map(m => m.smiles);
}

/** The names of a paired list, in the same order. */
function namesOf(molecules) {
    return molecules.map(m => m.name);
}

// ── Checking an upload ───────────────────────────────────────────────
// The checks every page's CSV loaders make before their own pipelines
// start. readCsvUpload in ui-utils.js runs them on a chosen file and
// shows the message; these stay pure so Node can test them.

/** What each failed check tells the user. A page may override the text. */
const CSV_UPLOAD_MESSAGES = {
    noData:         "No data found in CSV file",
    noSmilesColumn: "No 'smiles' column found in CSV file",
    noValidSmiles:  "No valid SMILES found in CSV file",
};

// The row ceilings a CSV upload is truncated to. They mirror MAX_CSV_ROWS and
// MAX_CSV_ROWS_PMI in cartograph/config.py and must be kept in step with them.
// The PMI ceiling is set per profile, so the PMI page
// uses the cap /app_config reports and falls back to this, the web value.
const MAX_CSV_ROWS     = 1000;   // UMAP and Properties
const MAX_CSV_ROWS_PMI = 200;    // PMI: the web MAX_PMI_PRODUCTS, every row conformer-scored

/** What a truncated upload tells the user. The file is still used. */
function csvTruncatedMessage(limit, total) {
    return `CSV file has ${total} rows; only the first ${limit} were loaded`;
}

/**
 * Cap parsed rows at `limit`. Returns {rows, warning}: the first `limit` rows
 * and the csvTruncatedMessage when there were more, otherwise the rows as
 * given and a null warning. No limit (undefined or null) caps nothing.
 */
function capCsvRows(rows, limit) {
    if (limit === undefined || limit === null || !rows || rows.length <= limit) {
        return {rows, warning: null};
    }
    return {rows: rows.slice(0, limit),
            warning: csvTruncatedMessage(limit, rows.length)};
}

/** The header of the first row that matches `name` ignoring case, or
 *  undefined. `name` is given in lower case. */
function findCsvColumn(rows, name) {
    if (!rows || rows.length === 0) return undefined;
    return Object.keys(rows[0]).find(h => h.toLowerCase() === name);
}

/**
 * Check parsed rows as far as `level` asks:
 *   "rows"         : at least one data row
 *   "smilesColumn" : and a `smiles` column, found ignoring case
 *   "molecules"    : and at least one row with a usable SMILES (the default)
 *
 * Returns {problem, smilesCol, nameCol, molecules}. `problem` is null when
 * every check asked for passed, otherwise the CSV_UPLOAD_MESSAGES key of the
 * first that failed. Past "rows", the columns are found and the rows paired
 * with pairCsvMolecules, so a page gets the same pairs whichever level it
 * asks for.
 */
function checkCsvUpload(rows, level) {
    const wanted = level || "molecules";
    const result = {problem: null, smilesCol: undefined, nameCol: undefined,
                    molecules: []};
    if (!rows || rows.length === 0) {
        result.problem = "noData";
        return result;
    }
    if (wanted === "rows") return result;

    result.smilesCol = findCsvColumn(rows, "smiles");
    result.nameCol   = findCsvColumn(rows, "name");
    if (!result.smilesCol) {
        result.problem = "noSmilesColumn";
        return result;
    }

    result.molecules = pairCsvMolecules(rows, result.smilesCol, result.nameCol);
    if (wanted === "molecules" && result.molecules.length === 0) {
        result.problem = "noValidSmiles";
    }
    return result;
}

// ── parseCSV ──────────────────────────────────────────────────────────
// Called by this name on pmi, umap and properties.
function parseCSV(text) {
    return parseCsvRows(text);
}

if (typeof module !== "undefined" && module.exports) {
    module.exports = {
        BOM, parseFiniteNumber, csvEscape, guardFormula, unguardFormula,
        pairCsvMolecules, smilesOf, namesOf,
        looksLikeFormula, parseCsvCells, parseCsvLine, parseCsvRows, toCsv,
        stripBom, parseCSV,
        CSV_UPLOAD_MESSAGES, findCsvColumn, checkCsvUpload,
        MAX_CSV_ROWS, MAX_CSV_ROWS_PMI, csvTruncatedMessage, capCsvRows,
    };
}

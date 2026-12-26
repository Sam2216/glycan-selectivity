/* Deterministic selectivity audit for normalized, non-patient assay tables. */
(function (root) {
  "use strict";
  const keyColumns = ["run_id", "reagent", "condition", "scaffold", "linkage", "spacer", "unit"];
  const columns = [...keyColumns, "identity", "signal"];
  const maxBytes = 2 * 1024 * 1024;
  const maxRows = 10000;
  const statuses = ["matched", "missing_neu5ac", "missing_neu5gc", "ambiguous"];

  function parseCsv(text) {
    const records = [];
    let fields = [];
    let field = "";
    let state = "start";
    let line = 1;
    let recordLine = line;
    text = text.replace(/^\uFEFF/, "").replace(/\r\n?/g, "\n");

    function endField() {
      fields.push(field);
      field = "";
      state = "start";
    }

    function endRecord() {
      endField();
      if (fields.length > 1 || fields[0].trim()) {
        records.push({line: recordLine, fields});
      }
      if (records.length > maxRows + 1) throw new Error(`Use at most ${maxRows} data rows.`);
      fields = [];
      recordLine = line + 1;
    }

    for (let i = 0; i < text.length; i++) {
      const char = text[i];
      if (state === "quoted") {
        if (char === '"' && text[i + 1] === '"') {
          field += '"';
          i++;
        } else if (char === '"') {
          state = "closed";
        } else {
          field += char;
        }
      } else if (char === ",") {
        endField();
      } else if (char === "\n") {
        endRecord();
      } else if (char === '"' && state === "start") {
        state = "quoted";
      } else {
        if (state === "closed" || char === '"') throw new Error(`Malformed CSV quote on line ${line}.`);
        field += char;
        state = "plain";
      }
      if (char === "\n") line++;
    }
    if (state === "quoted") throw new Error(`Unclosed quoted field starting on line ${recordLine}.`);
    endRecord();
    return records;
  }

  function normalize(record, indexes) {
    const row = Object.fromEntries(columns.map(name => [name, record.fields[indexes[name]].trim()]));
    for (const name of columns) {
      if (!row[name] || row[name].length > 160 || /[\x00-\x1f\x7f]/.test(row[name])) {
        throw new Error(`Line ${record.line}: ${name} requires a single printable value (1–160 characters).`);
      }
    }
    if (!["Neu5Ac", "Neu5Gc"].includes(row.identity)) {
      throw new Error(`Line ${record.line}: identity must be Neu5Ac or Neu5Gc.`);
    }
    if (!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(row.signal)
        || !Number.isFinite(Number(row.signal))) {
      throw new Error(`Line ${record.line}: signal must be a finite decimal number.`);
    }
    return {...row, signal: Number(row.signal), line: record.line};
  }

  function audit(text) {
    if (new TextEncoder().encode(text).length > maxBytes) throw new Error("Use a CSV file under 2 MiB.");
    const [header, ...records] = parseCsv(text);
    if (!header) throw new Error("CSV is empty.");
    const names = header.fields.map(value => value.trim());
    if (names.length !== columns.length || !columns.every(name => names.includes(name))) {
      throw new Error("CSV headers must match the template. Download it to check the column names.");
    }
    if (!records.length) throw new Error("Add at least one data row under the header.");
    const indexes = Object.fromEntries(names.map((name, index) => [name, index]));
    const groups = new Map();
    for (const record of records) {
      if (record.fields.length !== names.length) throw new Error(`Line ${record.line}: column count does not match the header.`);
      const row = normalize(record, indexes);
      const key = JSON.stringify(keyColumns.map(name => row[name]));
      if (!groups.has(key)) {
        const context = Object.fromEntries(keyColumns.map(name => [name, row[name]]));
        groups.set(key, {context, Neu5Ac: [], Neu5Gc: []});
      }
      groups.get(key)[row.identity].push(row);
    }

    const counts = Object.fromEntries(statuses.map(status => [status, 0]));
    const entries = [];
    for (const {context, Neu5Ac: ac, Neu5Gc: gc} of groups.values()) {
      let status = "matched";
      if (ac.length > 1 || gc.length > 1) status = "ambiguous";
      else if (!ac.length) status = "missing_neu5ac";
      else if (!gc.length) status = "missing_neu5gc";
      const delta = status === "matched" ? gc[0].signal - ac[0].signal : null;
      if (delta !== null && !Number.isFinite(delta)) {
        throw new Error(`Lines ${ac[0].line} and ${gc[0].line}: signal difference exceeds numeric range.`);
      }
      counts[status]++;
      entries.push({
        ...context, status,
        neu5ac_signal: ac.length === 1 ? ac[0].signal : null,
        neu5gc_signal: gc.length === 1 ? gc[0].signal : null,
        delta_gc_minus_ac: delta,
        neu5ac_lines: ac.map(row => row.line).join("|"),
        neu5gc_lines: gc.map(row => row.line).join("|"),
      });
    }
    return {inputRows: records.length, counts, entries};
  }

  function csvCell(value) {
    if (value === null) return "";
    if (typeof value === "number") return String(value);
    const safe = /^[\s]*[=+\-@]/.test(value) ? "'" + value : value;
    return '"' + safe.replace(/"/g, '""') + '"';
  }

  function exportCsv(result) {
    const header = [...keyColumns, "status", "neu5ac_signal", "neu5gc_signal",
      "delta_gc_minus_ac", "neu5ac_lines", "neu5gc_lines"];
    return [header.join(","), ...result.entries.map(entry =>
      header.map(name => csvCell(entry[name])).join(","))].join("\r\n") + "\r\n";
  }

  const api = Object.freeze({audit, exportCsv, maxBytes});
  if (typeof module === "object" && module.exports) module.exports = api;
  else root.GlycanAudit = api;
})(globalThis);

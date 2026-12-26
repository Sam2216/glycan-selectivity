"use strict";

const byId = id => document.getElementById(id);
const fileInput = byId("input-file");
const demoButton = byId("demo");
const clearButton = byId("clear");
const exportButton = byId("export");
const statusFilter = byId("status-filter");
const errorBox = byId("error");
const table = byId("entries");
const statuses = {
  matched: "Matched",
  missing_neu5ac: "Missing Neu5Ac",
  missing_neu5gc: "Missing Neu5Gc",
  ambiguous: "Duplicate observations",
};
const pageSize = 12;
const numbers = new Intl.NumberFormat("en", {maximumSignificantDigits: 8});
let result = null;
let page = 0;
let request = 0;

function clearResult(message) {
  result = null;
  page = 0;
  statusFilter.value = "all";
  byId("output").hidden = true;
  table.replaceChildren();
  byId("source").textContent = message;
  exportButton.disabled = true;
  errorBox.hidden = true;
  errorBox.textContent = "";
}

function signal(value) {
  return value === null ? "—" : numbers.format(value);
}

function rowCell(row, value, subtext = "") {
  const cell = row.insertCell();
  cell.textContent = value;
  if (subtext) {
    const detail = document.createElement("small");
    detail.textContent = subtext;
    cell.append(detail);
  }
  return cell;
}

function renderRows() {
  if (!result) return;
  const filter = statusFilter.value;
  const visible = result.entries.filter(entry => filter === "all"
    || filter === entry.status || (filter === "missing" && entry.status.startsWith("missing_")));
  const start = page * pageSize;
  table.replaceChildren();
  for (const entry of visible.slice(start, start + pageSize)) {
    const row = table.insertRow();
    rowCell(row, entry.scaffold + " · " + entry.linkage + " · " + entry.spacer,
      [entry.run_id, entry.reagent, entry.condition, entry.unit].join(" · "));
    rowCell(row, statuses[entry.status]).className = "state " + entry.status;
    rowCell(row, signal(entry.neu5ac_signal));
    rowCell(row, signal(entry.neu5gc_signal));
    rowCell(row, signal(entry.delta_gc_minus_ac));
    rowCell(row, "Ac " + (entry.neu5ac_lines || "—"), "Gc " + (entry.neu5gc_lines || "—"));
  }
  if (!visible.length) {
    const cell = rowCell(table.insertRow(), "No contexts in this view.");
    cell.colSpan = 6;
  }
  byId("range").textContent = visible.length
    ? `${start + 1}–${Math.min(start + pageSize, visible.length)} of ${visible.length} contexts`
    : "0 contexts";
  byId("pagination").hidden = visible.length <= pageSize;
  byId("previous").disabled = page === 0;
  byId("next").disabled = start + pageSize >= visible.length;
}

async function importData(label, load) {
  const current = ++request;
  clearResult("Reading CSV…");
  clearButton.disabled = false;
  try {
    const text = await load();
    if (current !== request) return;
    result = GlycanAudit.audit(text);
    byId("source").textContent = label + " · " + result.inputRows + " data rows";
    byId("matched").textContent = result.counts.matched;
    byId("missing").textContent = result.counts.missing_neu5ac + result.counts.missing_neu5gc;
    byId("ambiguous").textContent = result.counts.ambiguous;
    byId("output").hidden = false;
    exportButton.disabled = false;
    renderRows();
  } catch (error) {
    if (current !== request) return;
    clearResult("CSV could not be loaded.");
    errorBox.textContent = error.message;
    errorBox.hidden = false;
  }
}

fileInput.addEventListener("change", () => {
  const file = fileInput.files[0];
  if (!file) return;
  importData(file.name, async () => {
    if (file.size > GlycanAudit.maxBytes) throw new Error("Use a CSV file under 2 MiB.");
    return file.text();
  });
});
demoButton.addEventListener("click", () => {
  fileInput.value = "";
  importData("Synthetic example", async () => {
    const response = await fetch("assets/demo.csv");
    if (!response.ok) throw new Error("The example could not be loaded. Try uploading a CSV.");
    return response.text();
  });
});
clearButton.addEventListener("click", () => {
  request++;
  fileInput.value = "";
  clearResult("Load a CSV or try the synthetic demo.");
  clearButton.disabled = true;
});
statusFilter.addEventListener("change", () => {
  page = 0;
  renderRows();
});
byId("previous").addEventListener("click", () => {
  page--;
  renderRows();
});
byId("next").addEventListener("click", () => {
  page++;
  renderRows();
});
exportButton.addEventListener("click", () => {
  if (!result) return;
  const url = URL.createObjectURL(new Blob([GlycanAudit.exportCsv(result)], {type: "text/csv;charset=utf-8"}));
  const anchor = document.createElement("a");
  anchor.href = url;
  anchor.download = "glycan-selectivity-audit.csv";
  document.body.append(anchor);
  anchor.click();
  anchor.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});

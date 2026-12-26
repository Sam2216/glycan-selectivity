"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const {audit, exportCsv} = require("../docs/assets/audit.js");
const template = readFileSync("docs/assets/template.csv", "utf8");
const demo = readFileSync("docs/assets/demo.csv", "utf8");

test("synthetic fixture has four matches, two missing controls and one duplicate", () => {
  const result = audit(demo);
  assert.equal(result.inputRows, 13);
  assert.deepEqual(result.counts, {matched:4, missing_neu5ac:1, missing_neu5gc:1, ambiguous:1});
  assert.deepEqual(result.entries.filter(e => e.status === "matched").map(e => e.delta_gc_minus_ac),
    [28, -120, 75, -8]);
});

test("different condition, spacer, unit and run never join", () => {
  const result = audit(template + [
    "r1,P,low,S,a2-3,Sp0,RFU,Neu5Ac,10",
    "r2,P,low,S,a2-3,Sp0,RFU,Neu5Gc,12",
    "r1,P,high,S,a2-3,Sp0,RFU,Neu5Gc,12",
    "r1,P,low,S,a2-3,Sp8,RFU,Neu5Gc,12",
    "r1,P,low,S,a2-3,Sp0,Z,Neu5Gc,12",
  ].join("\n"));
  assert.deepEqual(result.counts, {matched:0, missing_neu5ac:4, missing_neu5gc:1, ambiguous:0});
});

test("BOM, CRLF, quotes, blank lines and reordered columns preserve provenance", () => {
  const input = "\uFEFFsignal,identity,unit,spacer,linkage,scaffold,condition,reagent,run_id\r\n"
    + '10,Neu5Ac,RFU,Sp0,a2-3,"S, ""1""",low,P,r1\r\n\r\n'
    + '3e1,Neu5Gc,RFU,Sp0,a2-3,"S, ""1""",low,P,r1\r\n';
  const [pair] = audit(input).entries;
  assert.equal(pair.scaffold, 'S, "1"');
  assert.deepEqual([pair.delta_gc_minus_ac,pair.neu5ac_lines,pair.neu5gc_lines], [20,"2","4"]);
});

test("duplicates are marked and receive no contrast", () => {
  const line = "r1,P,low,S,a2-3,Sp0,RFU,Neu5Ac,10\n";
  const [entry] = audit(template + line + line).entries;
  assert.equal(entry.status, "ambiguous");
  assert.equal(entry.delta_gc_minus_ac, null);
  assert.equal(entry.neu5ac_lines, "2|3");
});

test("bad rows reject the complete import", () => {
  assert.throws(() => audit(template), /at least one/);
  assert.throws(() => audit("x,x\n1,2"), /headers/);
  assert.throws(() => audit(template + '"r1'), /Unclosed/);
  assert.throws(() => audit(template + '"r1"x'), /Malformed/);
  assert.throws(() => audit(template + "r1,P,low,S,a2-3,Sp0,RFU,Neu5Ac"), /column count/);
  assert.throws(() => audit(template + "r1,P,low,S,a2-3,Sp0,RFU,Ac,0"), /identity/);
  assert.throws(() => audit(template + "r1,P,low,S,a2-3,Sp0,RFU,Neu5Ac,Infinity"), /finite/);
  assert.throws(() => audit(template + "r1,P,low,S,a2-3,Sp0,RFU,Neu5Ac,0xFF"), /finite/);
  assert.throws(() => audit(template + "r1,P,,S,a2-3,Sp0,RFU,Neu5Ac,0"), /condition/);
  assert.throws(() => audit(template + "r1,P,low,S,a2-3,Sp0,RFU,Neu5Ac,1e308\n"
    + "r1,P,low,S,a2-3,Sp0,RFU,Neu5Gc,-1e308"), /range/);
});

test("export keeps negative signals numeric and protects text cells from formula evaluation", () => {
  const result = audit(template + "=1+1,P,low,S,a2-3,Sp0,RFU,Neu5Ac,-10");
  assert.match(exportCsv(result), /"'=1\+1","P".*,-10,,,/);
});

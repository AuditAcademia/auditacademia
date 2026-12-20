import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { purecnTrace } from "./purecn-trace.mjs";

const read = name => readFileSync(new URL("../" + name, import.meta.url), "utf8").replace(/\r\n/g, "\n");
const data = file => read("traces/purecn/" + file);
const reference = JSON.parse(data("reference.json"));

// The three generated numeric tables below contain no escaped fields.
function table(name) {
  const [first, ...rows] = data(name).trim().split("\n");
  const cols = first.split(",");
  return rows.map(line => {
    const values = line.split(",");
    assert.equal(values.length, cols.length);
    return Object.fromEntries(cols.map((key, i) => [key, values[i]]));
  });
}

test("the paper counts, three changed estimates and separate sensitivity bound agree", () => {
  const rows = table("pitt.csv"), pitt = reference.studies[0];
  assert.equal(rows.length, pitt.matches);
  const lost = [];
  for (const row of rows) {
    assert.ok(Math.abs(row.original - row.published) < pitt.absolute_tolerance);
    assert.ok(+row.fixed >= 0 && +row.fixed <= 1 + 1e-12);
    assert.equal(+row.boundary > .8, +row.fixed > .8);
    if (+row.original > .8 && +row.fixed <= .8) lost.push(row.cell);
    assert.ok(+row.original > .8 || +row.fixed <= .8);
  }
  assert.deepEqual(lost, pitt.changed_cells);
  for (const stratum of table("strata.csv")) {
    const selected = rows.filter(r => +r.ccf === +stratum.ccf &&
      (stratum.group === "All" || r.subtype === stratum.group));
    assert.equal(selected.length, +stratum.total);
    for (const field of ["published", "original", "boundary", "fixed", "upper", "bins_only"]) {
      const key = {upper: "ceiling", bins_only: "bins_only_ceiling"}[field] || field;
      assert.equal(selected.filter(r => +r[field] > .8).length, +stratum[key]);
    }
  }
  assert.equal(rows.filter(r => +r.ccf === .2 && +r.upper > .8).length, 53);
  assert.equal(rows.filter(r => +r.ccf === .2 && r.subtype === "HER2+" && +r.upper > .8).length, 16);
});

test("the public depth test separates sample matches from aliquot matches", () => {
  const tcga = table("tcga.csv").filter(r => r.alternative === "fixed");
  for (const [match, ref] of Object.entries(reference.studies[1].public_depth_test)) {
    const rows = tcga.filter(r => r.test === (match === "sample_vial" ? "sample_and_vial" : "exact_aliquot"));
    const get = status => rows.find(r => r.status === status);
    assert.equal(+get("all").records, ref.tested);
    assert.equal(+get("lost").records, ref.loss);
    assert.equal(+get("gained").records, ref.gain);
    assert.equal(+get("lost").samples, ref.affected_samples);
  }
  assert.equal(table("plasma.csv").length, 9);
  assert.equal(table("cutoffs.csv").filter(r => r.original !== r.fixed).length, 1);
});

test("the register renders all candidates with working links to the evidence", () => {
  let html;
  const files = new Set();
  const esc = v => String(v).replaceAll("&", "&amp;").replaceAll('"', "&quot;").replaceAll("<", "&lt;");
  purecnTrace({read, esc, page: p => { html = p.body; }, write: name => files.add(name.split("/").pop())});
  assert.equal(html.split('class="ref-row"').length - 1, reference.scope.records);
  assert.ok(!html.includes("{{"));
  for (const [,ref] of html.matchAll(/href="([^"]+)"/g)) {
    if (ref.startsWith("#")) assert.ok(html.includes(`id="${ref.slice(1)}"`), ref);
    else if (!ref.startsWith("/") && !ref.startsWith("https://")) assert.ok(files.has(ref), ref);
  }
  for (const filename of reference.tables) assert.ok(files.has(filename));
  assert.equal(JSON.parse(data("records.json")).filter(r => r.category === "Explicit use").length, 2);
});

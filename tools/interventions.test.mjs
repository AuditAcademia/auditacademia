import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";

const read = file => fs.readFileSync(new URL("../src/" + file, import.meta.url), "utf8");
const d = JSON.parse(read("data/intervention-results.json"));
test("published comparisons preserve exposure, tissue and trial denominators", () => {
  assert.equal(d.tabin.after_excluding_single_clone, 800);
  assert.deepEqual(d.tabin.positive_clone_bounds, [8,24]);
  assert.equal(d.pollock[0].rate, 63/77);
  assert.deepEqual(d.brim3.gaps_pp, [9.7,5.7,1.9,1.4]);
  assert.equal(d.brim3.control_crossover, 84/338);
  assert.equal(d.areas.comparisons[1].larger, 900);
  assert.equal(d.areas.omit_one_equal_area.larger, 870);
});
test("the discrepancy and its limits are reported together", () => {
  const html = read("content/interventions.html");
  const k = d.karyotypes;
  assert.equal(k.n_transient_rows, 36+14+4);
  assert.equal(k.n_transient_caption, 53);
  assert.ok(k.using_rows.welch.printed_p_possible);
  for (const result of [k.using_rows,k.omit_any_one]) {
    assert.ok(result.welch.min > .05 && result.pooled.min > .05);
    for (const n of [result.welch.min, result.welch.max]) assert.ok(html.includes(n.toFixed(3)));
  }
  assert.equal(d.parreno.shared, 217);
  assert.equal(d.parreno.universal, 0);
  assert.match(html, /two biological replicates/);
  assert.match(html, /abstract level/);
});

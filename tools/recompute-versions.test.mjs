import test from "node:test";
import assert from "node:assert/strict";
import { compareVersions } from "./recompute-versions.mjs";

const woman = ["39461792", "PMC7619756", "5c73e59c7579b9cac80078aeeab094c4d9674a725c6ec8939fc788f57c186e79"];
const disc = ["39383454", "PMC7616701", "befa84e043db17c05e5b0338973cf4fbedbe499cb4b25f021195a3a7c15f2e0f"];
const results = "Results, the sentence on re-interventions up to two years";
const examples = [
  [woman, "Table 3, row HELLP syndrome, placebo column", 1, 6, "167"],
  [woman, "Table 3, row Shock haemorrhagic, placebo column", 1, 6, "167"],
  [disc, results, 26, 178, "8.0"],
  [disc, results, 5, 149, "1.7"]
];

function fixture([[pmid, id, sha256], locator, numerator, denominator, reported]) {
  return { kind: "percentage", work: { pmid }, locator, inputs: { numerator, denominator }, reported,
    read_by_checker: { source: "ncbi", part: "full_text", id, sha256 } };
}

test("Four manuscript entries have matching published percentages at one decimal place", () => {
  for (const example of examples) {
    const d = fixture(example);
    const v = compareVersions(d);
    assert.ok(v.manuscript.includes(d.read_by_checker.id));
    assert.ok(v.journal.includes(example[0] === woman ? "01749-5" : "NEJMoa2312631"));
    assert.equal(v.journal_percentage, (100 * d.inputs.numerator / d.inputs.denominator).toFixed(1));
    assert.ok(v.summary.includes(d.reported + "%"));
    assert.ok(v.summary.includes(v.journal_percentage + "%"));
  }
});

test("A version comparison does not carry over to another source, number or row", () => {
  for (const example of examples) {
    const d = fixture(example);
    for (const change of [
      { work: { pmid: "1" } }, { locator: "Discussion" }, { reported: "10" }, { kind: "ratio" },
      { inputs: { ...d.inputs, denominator: 10 } }, { inputs: { ...d.inputs, numerator: 8 } },
      { read_by_checker: undefined }, { read_by_checker: { ...d.read_by_checker, sha256: "a".repeat(64) } },
      { read_by_checker: { ...d.read_by_checker, id: "PMC1" } }
    ]) assert.equal(compareVersions({ ...d, ...change }), undefined);
  }
});

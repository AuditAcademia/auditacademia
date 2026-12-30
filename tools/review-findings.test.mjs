import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import { discrepancy, findingsFor, parts } from "./review-findings.mjs";

const answers = ["K3", "1.6", "6.2", "6.8", "8.4"].map(id =>
  ({ id, status: "flag", note: "Adjusted estimate", locator: "Table 1" }));
const sub = { folder: "v1", data: { answers }, lead: { headline: "A comparison", check: "6.2" },
  impacts: [{ evidence: "untested", checks: ["1.6"] }] };
const entry = { highlights: [{ text: "A comparison", checks: ["6.2", "6.8"], kind: "arithmetic" }],
  design: ["K3", "8.4"] };
const causal = { asserted: true, location: "abstract", assertion: "X initiated Y", alternative: "Y could also precede X", check: "1.6" };

test("one discrepancy can cite several checks, and the remaining questions stay available", () => {
  const f = findingsFor(sub, entry);
  assert.equal(f.highlights.filter(h => discrepancy(h.kind)).length, 1);
  assert.deepEqual(parts(f).map(([key,, ids]) => [key, ids]), [
    ["discrepancies", ["6.2", "6.8"]], ["design", ["K3", "8.4"]], ["other", ["1.6"]]]);
  for (const k of ["scope", "measurement", "sensitivity", "reuse", "result", "design"]) assert.ok(!discrepancy(k));
});

test("an unclassified version has no implied errors, causal label or design assignments", () => {
  const f = findingsFor(sub);
  assert.equal(f.causal, undefined);
  assert.deepEqual(parts(f).map(([key]) => key), ["other"]);
  assert.equal(f.other_checks.length, answers.length);
});

test("a short headline preserves its precise finding and the evidence behind it", () => {
  const lead = { headline: "The chart counts three extra patients", detail: "A comparison", check: "6.2" };
  assert.deepEqual(findingsFor({ ...sub, lead }, entry).highlights, entry.highlights);
  for (const change of [{ detail: "Unrelated finding" }, { check: "6.8" }])
    assert.throws(() => findingsFor({ ...sub, lead: { ...lead, ...change } }, entry), /lead/);
});

test("short editorial headlines have a word and character budget, with no automatic cuts", () => {
  const withTitle = headline => findingsFor({ ...sub, lead: { ...sub.lead, headline } });
  withTitle("one ".repeat(15) + "two");
  withTitle("a".repeat(110));
  for (const bad of ["", "one ".repeat(16) + "two", "a".repeat(111), "one\ntwo"])
    assert.throws(() => withTitle(bad), /five-second/);
  // Reviews awaiting editorial selection still use the complete paper title.
  findingsFor({ ...sub, lead: undefined });
});

test("untested claims require a sourced assertion and an alternative before highlighting", () => {
  assert.equal(findingsFor(sub, entry).causal, undefined);
  assert.equal(findingsFor(sub, { ...entry, causal }).causal, causal);
  for (const bad of [{ asserted: false }, { location: "discussion" }, { alternative: "" }, { check: "K3" }])
    assert.throws(() => findingsFor(sub, { ...entry, causal: { ...causal, ...bad } }), /causal label/);
});

test("reject duplicate, missing and stale evidence", () => {
  assert.throws(() => findingsFor(sub, { ...entry, design: ["6.8"] }), /duplicate/);
  assert.throws(() => findingsFor(sub, { ...entry, design: ["bogus"] }), /missing/);
  assert.throws(() => findingsFor({ ...sub, lead: { ...sub.lead, headline: "Changed" } }, entry), /lead/);
});

test("Díaz-Gay distinguishes a discrepancy from a disclosed contrast and reports the positive controls", () => {
  const data = JSON.parse(fs.readFileSync(new URL("../src/data/review-findings.json", import.meta.url)));
  const d = data["reviews/pmid-40267983/r3l1c7-1"];
  assert.equal(d.highlights[0].checks[0], "6.17");
  assert.match(d.highlights[0].text, /3.63/);
  assert.ok(d.highlights.some(h => h.checks.includes("6.8") && !discrepancy(h.kind)));
  assert.ok(d.design.includes("8.4"));
  assert.ok(d.design.includes("9.28"));
  assert.match(d.retained.text, /21 of 83/);
  assert.ok(!d.causal);
});

test("a randomized trial headline needs checked wording for its main outcome", () => {
  const data = { study_type: "randomized_trial", study_methods: { prediction_model: false }, answers: [...answers,
    { id:"1.5", status:"pass", note:"The clinical effect persists.", locator:"Figure 1" }] };
  const headline = "Two labels are swapped. The clinical effect persists.";
  const main_result = { text:"The clinical effect persists.", check:"1.5" };
  const trial = { ...sub, data, lead: { ...sub.lead, headline, main_result } };
  const make = result => findingsFor({ ...trial, lead:{ ...trial.lead, main_result:result } });
  assert.doesNotThrow(() => make(main_result));
  assert.doesNotThrow(() => findingsFor({ ...trial, lead:undefined }));
  for (const bad of [undefined, { ...main_result, text:headline }, { ...main_result, text:"Only in the body." },
      { ...main_result, check:"unknown" }]) assert.throws(() => make(bad), /main result/);
  for (const bad of [{status:"could_not_check"}, {status:"not_applicable"}, {locator:""}, {note:""}]) {
    const changed = data.answers.map(a => a.id === "1.5" ? { ...a, ...bad } : a);
    assert.throws(() => findingsFor({ ...trial, data:{ ...data, answers:changed } }), /main result/);
  }
});

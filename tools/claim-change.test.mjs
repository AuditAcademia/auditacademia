import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { claimChangeErrors, claimImpactErrors, IMPACT_SCALE, impactPriority, EVIDENCE_LABELS, evidenceErrors } from "./claim-change.mjs";

const answers = [{ id: "5.3", status: "flag" }, { id: "5.4", status: "pass" }];
const passage = { locator: "p. 1", published: "Original summary" };
const proposal = {
  checks: ["5.3"], finding: "Count differs", retained: "Direction holds", resolve: "Check rows",
  abstract: { ...passage, proposed: "Revised wording" },
  conclusion: { ...passage, unchanged: true }
};
const errors = (change, ids = ["5.3", "5.4"]) =>
  claimChangeErrors({ answers, claim_change: change }, new Set(ids));

const item = { claim: "The two sets are disjoint.", impact: "opposite", reason: "Six entries occur in both.", scope: "Using both full lists.", checks: ["5.3"] };
const ratings = items => claimImpactErrors(items, [...answers, { id: "5.5", status: "could_not_check" }], new Set(["5.3", "5.4", "5.5"]));
test("claim ratings are optional and can use supporting passes as well as flags", () => {
  assert.deepEqual(ratings(undefined), []);
  assert.deepEqual(IMPACT_SCALE.map(x => x[0]), ["strengthens", "barely_affects", "changes", "opposite"]);
  for (const [impact] of IMPACT_SCALE) assert.deepEqual(ratings([{ ...item, impact, checks: ["5.4"] }]), []);
  assert.deepEqual(ratings([item, { claim: "Another claim", impact: "changes", reason: "Smaller effect.", checks: ["5.3"] }]), []);
});
test("reject unsupported, ambiguous or unscoped reversal ratings", () => {
  for (const items of [[], {}, [null], [item, item]]) assert.ok(ratings(items).length);
  for (const bad of [{ impact: "wrong" }, { scope: undefined }, { reason: "" }, { claim: " " },
    { checks: [] }, { checks: ["5.5"] }, { checks: ["5.3", "unknown"] }]) assert.ok(ratings([{ ...item, ...bad }]).length);
});
test("reviews with reversals come first, including mixed assessments", () => {
  const other = { ...item, impact: "barely_affects" };
  const mixed = [other, item];
  assert.ok(impactPriority(mixed) < impactPriority([other]));
  assert.ok(impactPriority([other]) < impactPriority(undefined));
  assert.equal(impactPriority([other]), impactPriority([{ ...item, impact: "changes" }]));
});

test("optional proposal can retain a passage", () => {
  assert.deepEqual(errors(undefined), []);
  assert.deepEqual(errors(proposal), []);
});
test("the proposal cites at least one visible flag", () => {
  for (const checks of [[], ["5.4"], ["5.3", "missing"]]) assert.ok(errors({ ...proposal, checks }).length);
  assert.ok(errors(proposal, ["5.4"]).length);
});
test("require both passages, a decision per passage, evidence and scope", () => {
  for (const field of Object.keys(proposal)) assert.ok(errors({ ...proposal, [field]: undefined }).length);
  for (const abstract of [passage, { ...passage, proposed: " " }, { ...proposal.abstract, locator: "" },
    { ...proposal.abstract, published: "" }, { ...proposal.abstract, unchanged: true },
    { ...proposal.abstract, unchanged: "false" }]) assert.ok(errors({ ...proposal, abstract }).length);
});

const rules = JSON.parse(readFileSync(new URL("../src/data/checklist.json", import.meta.url))).if_audit_correct;
const assess = review => evidenceErrors(review, rules, { newSubmission: true });
const unsupported = { ...item, evidence: "untested", impact: "changes", reason: "The late signal was measured. The proposed cause is untested." };
const revised = { ...proposal, abstract: { ...passage, evidence: "untested", proposed: unsupported.reason } };

test("a causal claim reduced to an observation changes direction only with evidence of the reverse", () => {
  assert.deepEqual(assess({}), []);
  assert.deepEqual(assess({ claim_impacts: [unsupported], claim_change: revised }), []);
  assert.deepEqual(Object.keys(EVIDENCE_LABELS), Object.keys(rules.ratings));
  for (const evidence of Object.keys(EVIDENCE_LABELS)) for (const [impact] of IMPACT_SCALE) {
    const shouldPass = { untested: ["changes"], narrowed: ["changes"],
      supported: ["strengthens", "barely_affects"], contradicted: ["opposite"] }[evidence].includes(impact);
    const reason = evidence === "untested" ? unsupported.reason : item.reason;
    assert.equal(assess({ claim_impacts: [{ ...item, impact, evidence, reason }] }).length === 0,
      shouldPass, evidence + " / " + impact);
  }
  assert.ok(assess({ claim_impacts: [item] }).length);
  assert.ok(assess({ claim_change: proposal }).length);
  assert.deepEqual(evidenceErrors({ claim_impacts: [item], claim_change: proposal }, rules), []);
  assert.ok(assess({ claim_impacts: [{ ...unsupported, evidence: "constructor" }] }).length);
});

test("the proposed passages must identify an untested mechanism without preserving it by a hedge", () => {
  for (const text of ["The cells differ.", "The mechanism is untested but can explain the result.",
    "This untested effect MAY contribute.", "The untested mechanism remains  plausible."]) {
    for (const key of ["abstract", "conclusion"]) {
      const change = { ...revised, [key]: { ...revised.abstract, proposed: text } };
      assert.ok(assess({ claim_change: change }).length);
    }
    assert.ok(assess({ claim_impacts: [{ ...unsupported, reason: text }] }).length);
  }
  assert.ok(assess({ claim_change: { ...revised, retained: "The mechanism may contribute." } }).length);
  assert.ok(assess({ claim_change: { ...revised, conclusion: { ...revised.conclusion, evidence: "untested" } } }).length);
  assert.deepEqual(assess({ claim_change: { ...revised, abstract: {
    ...revised.abstract, published: "A may contribute to B.", proposed: unsupported.reason } } }), []);
});

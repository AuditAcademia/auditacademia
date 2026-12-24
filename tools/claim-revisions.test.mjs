import test from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { applyClaimRevision } from "./claim-revisions.mjs";
import { evidenceErrors } from "./claim-change.mjs";

const read = name => JSON.parse(readFileSync(new URL("../src/data/" + name + ".json", import.meta.url), "utf8"));
const revisions = read("claim-revisions");
const rule = read("checklist").if_audit_correct;
const folder = "reviews/pmid-38238650/r3l1c7-1";
const info = { report: folder, report_sha256: revisions.reviews[folder].report_sha256 };
const abs = p => "https://example.org" + p;

test("editorial changes are pinned to the exact active report and leave the submission intact", () => {
  const data = Object.freeze({ reviewer: { model: "original" }, claim_change: { finding: "As submitted" } });
  const sub = { folder, data };
  assert.throws(() => applyClaimRevision(sub, { ...info, report_sha256: "wrong" }, revisions, abs), /different submission/);
  assert.throws(() => applyClaimRevision(sub, { ...info, report: "other" }, revisions, abs), /different submission/);
  for (const other of [{ ...sub, replacedBy: {} }, { ...sub, folder: folder + "0" }]) {
    applyClaimRevision(other, info, revisions, abs);
    assert.equal(other.data, data);
    assert.equal(other.revision, undefined);
  }
  applyClaimRevision(sub, info, revisions, abs);
  assert.equal(sub.data.reviewer.model, "original");
  assert.equal(data.claim_change.finding, "As submitted");
  assert.equal(sub.data.claim_revision.submitted, abs("/" + folder + "/submitted-review.json"));
  assert.deepEqual(sub.impacts.map(x => [x.evidence, x.impact]),
    [["supported", "barely_affects"], ["untested", "changes"]]);
});

test("every editorial assessment has evidence for both passages and separates uncertainty from reversal", () => {
  assert.ok(revisions.date && revisions.agent && revisions.model);
  for (const [name, data] of Object.entries(revisions.reviews)) {
    assert.deepEqual(evidenceErrors(data, rule, { newSubmission: true }), [], name);
    const { abstract, conclusion, retained } = data.claim_change;
    assert.ok(abstract.proposed && conclusion.proposed && data.claim_impacts.length, name);
    for (const text of [abstract.proposed, conclusion.proposed, retained]) {
      assert.doesNotMatch(text, /\b(can explain|may contribute|remains plausible)\b/i, name);
    }
    for (const rating of data.claim_impacts) {
      if (rating.evidence === "untested") assert.equal(rating.impact, "changes", name);
      if (rating.impact === "opposite") assert.ok(rating.scope && rating.evidence === "contradicted", name);
    }
  }
});

import test from "node:test";
import assert from "node:assert/strict";
import { repairErrors, assessClaims, pairHTML, REPAIRS } from "./claim-repairs.mjs";
import { impactPriority } from "./claim-change.mjs";

const repair = { kind: "reporting_discrepancy", action: "Reconcile the sign with the plotted points.", featured: true };
const item = { claim: "The sign is positive.", impact: "opposite", checks: ["7.1"], repair };
const summary = { checks: ["7.1"] };

test("a complete review requires a valid repair for every rated claim and one featured pair", () => {
  for (const input of [undefined, [], [null], [item, item], [{ ...item, repair: undefined }]])
    assert.ok(repairErrors(input, summary).length);
  assert.deepEqual(repairErrors(undefined, summary, { accessOnly: true }), []);
  for (const changes of [{ kind: "none" }, { kind: "constructor" }, { kind: "__proto__" },
    { featured: "true" }, { featured: false }, { action: " " }, { action: "<state the repair>" }, { action: "X".repeat(601) }])
    assert.ok(repairErrors([{ ...item, repair: { ...repair, ...changes } }], summary).length);
  assert.ok(repairErrors([item], { checks: ["1.1"] }).length);
  assert.deepEqual(repairErrors([item, { ...item, impact: "barely_affects", repair: {
    kind: "none", action: "The survival curves still agree with the text." } }], summary), []);
});

test("a reversed label stays local to its claim and cannot promote a report as a substantive reversal", () => {
  assert.equal(impactPriority([item]), impactPriority([{ impact: "changes" }]));
  assert.ok(impactPriority([{ ...item, repair: { kind: "specification_dependent" } }]) < impactPriority([item]));
  const html = pairHTML({ ...item, claim: "<label>", index: 3 }, "/report/", s => s.replaceAll("<", "&lt;"), true);
  assert.ok(html.includes("/report/#impact-3") && html.includes(REPAIRS[repair.kind][0]));
  assert.ok(html.includes(repair.action) && !html.includes("<label>"));
});

test("backfill is pinned and separate from peer inputs, with no silent fallback to a different claim", () => {
  const { repair: omitted, ...claim } = item;
  const make = () => ({ folder: "report", data: { answers: [] }, info: { report_sha256: "abc" }, impacts: [claim], consequences: {},
    findings: { highlights: [{ text: "Sign", checks: ["7.1"] }] } });
  const old = { report_sha256: "abc", claims: { [claim.claim]: { ...repair, highlights: ["Sign"] } } };
  for (const change of [{ report_sha256: "xyz" }, { claims: {} }, { claims: { ...old.claims, extra: repair } }])
    assert.throws(() => assessClaims(make(), { ...old, ...change }));
  const s = make();
  assessClaims(s, old);
  assert.equal(s.findings.highlights[0].claim_index, 0);
  assert.equal(s.impacts[0].repair.editorial, true);
  assert.equal(s.consequences.featured_claim.claim, item.claim);
  assert.ok(!claim.repair && !repair.editorial);
  const newer = { ...make(), impacts: [item] };
  assert.throws(() => assessClaims(newer, old), /duplicate/);
  assessClaims(newer);
  assert.equal(newer.impacts[0].repair.editorial, false);
  assert.equal(item.repair.editorial, undefined);
});

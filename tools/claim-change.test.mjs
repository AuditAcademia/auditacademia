import test from "node:test";
import assert from "node:assert/strict";
import { claimChangeErrors } from "./claim-change.mjs";

const answers = [{ id: "5.3", status: "flag" }, { id: "5.4", status: "pass" }];
const passage = { locator: "p. 1", published: "Original summary" };
const proposal = {
  checks: ["5.3"], finding: "Count differs", retained: "Direction holds", resolve: "Check rows",
  abstract: { ...passage, proposed: "Revised wording" },
  conclusion: { ...passage, unchanged: true }
};
const errors = (change, ids = ["5.3", "5.4"]) =>
  claimChangeErrors({ answers, claim_change: change }, new Set(ids));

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

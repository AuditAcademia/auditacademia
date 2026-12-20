import test from "node:test";
import assert from "node:assert/strict";
import { armComparison } from "./recompute.mjs";

test("Table 1 lamp shares use the raw fractions for the percentage point difference", () => {
  const a = { events: 20, n: 54 }, b = { events: 7, n: 74 };
  const { treatedPct, controlPct, differencePoints } = armComparison(a, b);
  assert.equal(treatedPct.toFixed(1), "37.0");
  assert.equal(controlPct.toFixed(1), "9.5");
  assert.equal(differencePoints.toFixed(1), "27.6");
  assert.equal(armComparison(b, a).differencePoints.toFixed(1), "-27.6");
  assert.equal(armComparison(a, a).differencePoints, 0);
});

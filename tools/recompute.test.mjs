import test from "node:test";
import assert from "node:assert/strict";
import { armComparison, recompute } from "./recompute.mjs";

test("Table 1 lamp shares use the raw fractions for the percentage point difference", () => {
  const a = { events: 20, n: 54 }, b = { events: 7, n: 74 };
  const { treatedPct, controlPct, differencePoints } = armComparison(a, b);
  assert.equal(treatedPct.toFixed(1), "37.0");
  assert.equal(controlPct.toFixed(1), "9.5");
  assert.equal(differencePoints.toFixed(1), "27.6");
  assert.equal(armComparison(b, a).differencePoints.toFixed(1), "-27.6");
  assert.equal(armComparison(a, a).differencePoints, 0);
});

test("A mean change below 0 is tested like one above 0", () => {
  const mean = (n, reported) => recompute("grim", { n, integer_data: true }, reported);
  assert.equal(mean(4, "-1.25").result, "follows"); // -5 / 4
  assert.match(mean(4, "-1.25").shown, /A total of -5 over 4/);
  // 25 whole numbers can average 0.52 or 0.56, but not 0.53, whatever the sign.
  for (const sign of ["", "-"]) {
    assert.equal(mean(25, sign + "0.52").result, "follows");
    assert.equal(mean(25, sign + "0.53").result, "does_not_follow");
    assert.equal(mean(30, sign + "0.46").result, "follows_if_truncated"); // 14 / 30
  }
  assert.equal(mean(100, "0.0").computed, "0");
});

// Arithmetic a machine can settle. Pure functions, no dependencies, same answer every time.
// Used by the submission checker and by the site build, so both state the same result.
//
// A reported number "follows" when the value recomputed from the inputs rounds to it at the
// precision it was printed with. A number that is the computed one cut off instead of rounded
// gets its own result, so a rounding habit is never reported as an error.

// Subtract the original proportions before formatting any of the three values.
export function armComparison(treated, control) {
  const a = treated.events / treated.n, b = control.events / control.n;
  return { treatedPct: 100 * a, controlPct: 100 * b, differencePoints: 100 * (a - b) };
}

export const KINDS = {
  percentage: "numerator out of denominator, as a percentage",
  ratio: "numerator divided by denominator",
  difference: "a minus b",
  sum: "parts added to a total",
  grim: "a mean of whole-number data from n values (the GRIM test)",
  p_value: "a p-value from its printed test statistic and degrees of freedom (t, F, chi-square, r or z)",
};
export const RESULT_TEXT = { follows: "Follows", within_rounding: "Within rounding", follows_if_truncated: "Follows if cut off, not rounded", follows_if_one_tailed: "Follows if the test was one-tailed", does_not_follow: "Does not follow" };
export const ALPHA = 0.05;

const num = v => typeof v === "number" && Number.isFinite(v);
const int = v => Number.isInteger(v);
export const decimalsOf = s => { const m = String(s ?? "").trim().match(/^-?(\d*)(?:\.(\d+))?$/); return m && (m[1] || m[2]) ? (m[2] || "").length : null; };
const trim = (x, d) => Number(x.toFixed(Math.min(12, d + 4))).toString();
const cutOff = (x, d) => Math.sign(x) * Math.floor(Math.abs(x) * 10 ** d + 1e-9) / 10 ** d;
const same = (a, b) => Math.abs(a - b) < 1e-9;

// ---- distributions, for p-values. Standard series and continued fractions; good to about ten digits.
function lgamma(x) {
  const c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (x < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * x)) - lgamma(1 - x);
  x -= 1; let a = c[0]; const t = x + 7.5;
  for (let i = 1; i < 9; i++) a += c[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}
function betacf(a, b, x) {
  const tiny = 1e-300; let c = 1, d = 1 - (a + b) * x / (a + 1); if (Math.abs(d) < tiny) d = tiny; d = 1 / d; let h = d;
  for (let m = 1; m <= 500; m++) {
    let aa = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m));
    d = 1 + aa * d; if (Math.abs(d) < tiny) d = tiny; c = 1 + aa / c; if (Math.abs(c) < tiny) c = tiny; d = 1 / d; h *= d * c;
    aa = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1));
    d = 1 + aa * d; if (Math.abs(d) < tiny) d = tiny; c = 1 + aa / c; if (Math.abs(c) < tiny) c = tiny; d = 1 / d; const del = d * c; h *= del;
    if (Math.abs(del - 1) < 1e-14) break;
  }
  return h;
}
function ibeta(a, b, x) { // regularized incomplete beta
  if (x <= 0) return 0; if (x >= 1) return 1;
  const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
}
function gammq(a, x) { // upper regularized incomplete gamma
  if (x <= 0) return 1;
  if (x < a + 1) { let ap = a, sum = 1 / a, del = sum; for (let n = 0; n < 1000; n++) { ap += 1; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-15) break; } return 1 - sum * Math.exp(-x + a * Math.log(x) - lgamma(a)); }
  const tiny = 1e-300; let b = x + 1 - a, c = 1 / tiny, d = 1 / b, h = d;
  for (let i = 1; i < 1000; i++) { const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < tiny) d = tiny; c = b + an / c; if (Math.abs(c) < tiny) c = tiny; d = 1 / d; const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-15) break; }
  return Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
}
// The p-value of a statistic: two-tailed for t, r and z; the upper tail for F and chi-square, as those tests are reported.
export function pOf(test, s, i) {
  s = Math.abs(s);
  if (test === "t") return ibeta(i.df / 2, 0.5, i.df / (i.df + s * s));
  if (test === "r") { if (s >= 1) return 0; const t = s * Math.sqrt(i.df / (1 - s * s)); return ibeta(i.df / 2, 0.5, i.df / (i.df + t * t)); }
  if (test === "z") return gammq(0.5, s * s / 2);
  if (test === "chi2") return gammq(i.df / 2, s / 2);
  if (test === "F") return ibeta(i.df2 / 2, i.df1 / 2, i.df2 / (i.df2 + i.df1 * s));
  return NaN;
}
const TESTS = { t: "t", F: "F", chi2: "chi-square", r: "r", z: "z" };
const sig = p => p < 1e-4 ? p.toExponential(2) : Number(p.toPrecision(3)).toString();

function pValue(i, reported, d, r, problems) {
  const rel = i.relation === undefined ? "=" : i.relation, ds = decimalsOf(i.statistic), s = Number(i.statistic);
  if (!TESTS[i.test]) problems.push('p_value needs inputs.test: one of "t", "F", "chi2", "r", "z".');
  if (ds === null || typeof i.statistic !== "string") problems.push('p_value needs inputs.statistic as text exactly as printed, such as "2.20", so the checker knows how it was rounded.');
  if (!["=", "<", ">"].includes(rel)) problems.push('inputs.relation says how the p-value is printed: "=" (the default), "<" or ">".');
  if (i.test === "F" ? !(num(i.df1) && i.df1 > 0 && num(i.df2) && i.df2 > 0) : i.test !== "z" && TESTS[i.test] && !(num(i.df) && i.df > 0)) problems.push(i.test === "F" ? "an F test needs inputs.df1 and inputs.df2, both above 0." : `a ${TESTS[i.test]} test needs inputs.df, above 0. For r, df is n minus 2.`);
  if (i.test === "r" && Math.abs(s) >= 1) problems.push("r must be between -1 and 1.");
  if ((i.test === "F" || i.test === "chi2") && s < 0) problems.push("an F or chi-square statistic cannot be negative.");
  if (d !== null && !(r >= 0 && r <= 1)) problems.push("a reported p-value is between 0 and 1.");
  if (problems.length || d === null) return { ok: false, problems };
  // The statistic was itself rounded, so it stands for a small range, and so does its p-value.
  const h = 0.5 * 10 ** -ds, top = i.test === "r" ? Math.min(Math.abs(s) + h, 0.999999999) : Math.abs(s) + h;
  const pMid = pOf(i.test, s, i), pHi = pOf(i.test, Math.max(0, Math.abs(s) - h), i), pLo = pOf(i.test, top, i), step = 10 ** -d;
  const fits = (lo, hi) => rel === "<" ? lo < r : rel === ">" ? hi > r : lo <= r + step / 2 && hi >= r - step / 2;
  const fitsCut = (lo, hi) => rel === "=" && lo < r + step && hi >= r;
  const canHalve = ["t", "r", "z"].includes(i.test);
  const result = fits(pLo, pHi) ? "follows" : fitsCut(pLo, pHi) ? "follows_if_truncated" : canHalve && (fits(pLo / 2, pHi / 2) || fitsCut(pLo / 2, pHi / 2)) ? "follows_if_one_tailed" : "does_not_follow";
  // Does the mismatch change which side of 0.05 the result is on? Unknown when either side is not clear.
  const saidSig = rel === "<" ? (r <= ALPHA ? true : null) : rel === ">" ? (r >= ALPHA ? false : null) : same(r, ALPHA) ? null : r < ALPHA;
  const isSig = pHi < ALPHA ? true : pLo >= ALPHA ? false : null;
  const flips = result === "does_not_follow" && saidSig !== null && isSig !== null && saidSig !== isSig;
  const label = `${TESTS[i.test]}${i.test === "F" ? `(${i.df1}, ${i.df2})` : i.test === "z" ? "" : `(${i.df})`} = ${i.statistic}`;
  const tail = canHalve ? " two-tailed" : "";
  return { ok: true, problems, result, computed: sig(pMid), range: [sig(pLo), sig(pHi)], flips_significance: flips,
    shown: `${label} gives p = ${sig(pMid)}${tail} (${sig(pLo)} to ${sig(pHi)} allowing for the rounding of the statistic). Reported: p ${rel} ${reported}. `
      + (result === "follows" ? "The reported p-value follows." : result === "follows_if_truncated" ? "The reported p-value is the computed one cut off, not rounded." : result === "follows_if_one_tailed" ? `It follows only if the test was one-tailed (p = ${sig(pMid / 2)}).` : `It does not follow. ${flips ? "The two are on different sides of 0.05." : "Both are on the same side of 0.05, or that cannot be told."}`) };
}

export function recompute(kind, inputs, reported) {
  const problems = [], d = decimalsOf(reported), r = Number(reported), i = inputs || {};
  if (!KINDS[kind]) problems.push(`kind must be one of: ${Object.keys(KINDS).join(", ")}.`);
  if (d === null) problems.push('reported must be the number exactly as printed, as text, such as "7.7" or "12". No percent sign, no words.');
  if (kind === "p_value") return pValue(i, reported, d, r, problems);
  let v = null, tol = 0.5 * 10 ** -(d ?? 0), how = "";
  if (kind === "percentage") {
    if (!int(i.numerator) || !int(i.denominator) || i.numerator < 0 || i.denominator <= 0) problems.push("percentage needs inputs.numerator (a whole number, 0 or more) and inputs.denominator (a whole number above 0).");
    else { v = 100 * i.numerator / i.denominator; how = `${i.numerator} / ${i.denominator} x 100`; }
  } else if (kind === "ratio") {
    if (!num(i.numerator) || !num(i.denominator) || i.denominator === 0) problems.push("ratio needs inputs.numerator and inputs.denominator as numbers, with a denominator that is not 0.");
    else { v = i.numerator / i.denominator; how = `${i.numerator} / ${i.denominator}`; }
  } else if (kind === "difference") {
    if (!num(i.a) || !num(i.b)) problems.push("difference needs inputs.a and inputs.b as numbers.");
    else { v = i.a - i.b; how = `${i.a} - ${i.b}`; }
  } else if (kind === "sum") {
    const p = i.parts;
    if (!Array.isArray(p) || p.length < 2 || !p.every(num)) problems.push("sum needs inputs.parts: a list of two or more numbers.");
    else { const scale = 10 ** Math.max(0, ...p.map(x => (String(x).split(".")[1] || "").length)); v = p.reduce((a, x) => a + Math.round(x * scale), 0) / scale; how = p.join(" + "); }
  } else if (kind === "grim") {
    const items = i.items === undefined ? 1 : i.items;
    if (!int(i.n) || i.n <= 0 || !int(items) || items <= 0) problems.push("grim needs inputs.n (how many values, a whole number above 0) and optionally inputs.items (how many whole-number items were averaged per value; default 1).");
    if (i.integer_data !== true) problems.push('grim needs inputs.integer_data set to true: your statement that each underlying value is a whole number, such as a count or a single rating. It does not apply to measurements.');
    if (!problems.length && d !== null) {
      // The total has the sign of the mean, and a mean change can be below 0.
      const N = i.n * items, k0 = Math.round(r * N), near = [k0 - 2, k0 - 1, k0, k0 + 1, k0 + 2].filter(k => r < 0 ? k <= 0 : k >= 0);
      const fits = near.filter(k => Math.abs(k / N - r) <= tol + 1e-12), cut = near.filter(k => same(cutOff(k / N, d), r));
      if (fits.length) return { ok: true, problems, result: "follows", computed: trim(fits[0] / N, d), shown: `A total of ${fits[0]} over ${N} whole-number values gives ${trim(fits[0] / N, d)}, which rounds to the reported ${reported}.` };
      if (cut.length) return { ok: true, problems, result: "follows_if_truncated", computed: trim(cut[0] / N, d), shown: `A total of ${cut[0]} over ${N} whole-number values gives ${trim(cut[0] / N, d)}. The reported ${reported} is that number cut off, not rounded.` };
      return { ok: true, problems, result: "does_not_follow", computed: null, shown: `No whole-number total over ${N} values gives a mean that rounds to ${reported}, or that is ${reported} when cut off. The nearest are ${trim((k0 - 1) / N, d)}, ${trim(k0 / N, d)} and ${trim((k0 + 1) / N, d)}.` };
    }
  }
  if (problems.length || v === null) return { ok: false, problems };
  const diff = Math.abs(v - r);
  let result = diff <= tol + 1e-12 ? "follows" : same(cutOff(v, d), r) ? "follows_if_truncated" : "does_not_follow";
  // Parts that were themselves rounded can legitimately miss the printed total by a little.
  if (kind === "sum" && result !== "follows") { const pd = Math.max(0, ...i.parts.map(x => (String(x).split(".")[1] || "").length)); if (diff <= i.parts.length * 0.5 * 10 ** -pd + tol + 1e-12 && pd > 0) result = "within_rounding"; }
  return { ok: true, problems, result, computed: trim(v, d), difference: trim(diff, d),
    shown: `${how} = ${trim(v, d)}. Reported: ${reported}. ` + (result === "follows" ? "The reported number follows." : result === "within_rounding" ? "The total is off by no more than the rounding of its parts." : result === "follows_if_truncated" ? "The reported number is the computed one cut off, not rounded." : `It does not follow: off by ${trim(diff, d)}.`) };
}

// When a number does not follow, would another number printed in the same paper make it follow?
// A wrong denominator (730 assigned where 712 were analysed) is the commonest reason for a false alarm,
// so the checker looks, and says what it finds. candidates: every number printed in the paper.
export function alternatives(kind, inputs, reported, candidates, max = 5) {
  const slots = kind === "percentage" || kind === "ratio" ? ["denominator", "numerator"] : kind === "difference" ? ["b", "a"] : [];
  const out = [], seen = new Set();
  for (const name of slots) for (const c of candidates) {
    if (out.length >= max) return out;
    if (!num(c) || c === inputs[name] || seen.has(name + c) || (kind === "percentage" && (!int(c) || c < 0))) continue;
    seen.add(name + c);
    const res = recompute(kind, { ...inputs, [name]: c }, reported);
    if (res.ok && res.result === "follows") out.push({ replace: name, with: c });
  }
  return out;
}

// Every number a recompute rests on, by name, with what the submission says about where it is printed.
// The entry is either the words that print it (text) or { typed: why the checker cannot read it, quote: optional }.
export function numbersOf(d) {
  const i = d?.inputs || {}, q = d?.quotes || {}, out = [{ name: "reported", value: d?.reported, reported: true, entry: q.reported }];
  const add = (name, value = i[name]) => out.push({ name, value, entry: q[name] });
  if (d?.kind === "percentage" || d?.kind === "ratio") { add("numerator"); add("denominator"); }
  else if (d?.kind === "difference") { add("a"); add("b"); }
  else if (d?.kind === "sum") (Array.isArray(i.parts) ? i.parts : []).forEach((v, k) => out.push({ name: `part ${k + 1}`, value: v, entry: Array.isArray(q.parts) ? q.parts[k] : undefined }));
  else if (d?.kind === "grim") { add("n"); if (i.items !== undefined && i.items !== 1) add("items"); }
  else if (d?.kind === "p_value") { add("statistic", Number(i.statistic)); if (i.test === "F") { add("df1"); add("df2"); } else if (i.test !== "z") add("df"); }
  return out.map(n => ({ ...n, typed: !!n.entry && typeof n.entry === "object", quote: typeof n.entry === "string" ? n.entry : typeof n.entry?.quote === "string" ? n.entry.quote : null, why: typeof n.entry?.typed === "string" ? n.entry.typed : null }));
}

// Arithmetic a machine can settle. Pure functions, no dependencies, same answer every time.
// Used by the submission checker and by the site build, so both state the same result.
//
// A reported number "follows" when the value recomputed from the inputs rounds to it at the
// precision it was printed with (either rounding convention is accepted).

export const KINDS = {
  percentage: "numerator out of denominator, as a percentage",
  ratio: "numerator divided by denominator",
  difference: "a minus b",
  sum: "parts added to a total",
  grim: "a mean of whole-number data from n values (the GRIM test)",
};
const num = v => typeof v === "number" && Number.isFinite(v);
const int = v => Number.isInteger(v);
export const decimalsOf = s => { const m = String(s ?? "").trim().match(/^-?\d+(?:\.(\d+))?$/); return m ? (m[1] || "").length : null; };
const trim = (x, d) => Number(x.toFixed(Math.min(12, d + 4))).toString();

export function recompute(kind, inputs, reported) {
  const problems = [], d = decimalsOf(reported), r = Number(reported), i = inputs || {};
  if (!KINDS[kind]) problems.push(`kind must be one of: ${Object.keys(KINDS).join(", ")}.`);
  if (d === null) problems.push('reported must be the number exactly as printed, as text, such as "7.7" or "12". No percent sign, no words.');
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
      const N = i.n * items, k0 = Math.round(r * N), fits = [k0 - 1, k0, k0 + 1].filter(k => k >= 0 && Math.abs(k / N - r) <= tol + 1e-12);
      return { ok: true, problems, result: fits.length ? "follows" : "does_not_follow", computed: fits.length ? trim(fits[0] / N, d) : null,
        shown: fits.length ? `A total of ${fits[0]} over ${N} whole-number values gives ${trim(fits[0] / N, d)}, which rounds to the reported ${reported}.`
          : `No whole-number total over ${N} values gives a mean that rounds to ${reported}. The nearest are ${trim((k0 - 1) / N, d)}, ${trim(k0 / N, d)} and ${trim((k0 + 1) / N, d)}.` };
    }
  }
  if (problems.length || v === null) return { ok: false, problems };
  const diff = Math.abs(v - r);
  let result = diff <= tol + 1e-12 ? "follows" : "does_not_follow";
  // Parts that were themselves rounded can legitimately miss the printed total by a little.
  if (kind === "sum" && result === "does_not_follow") { const pd = Math.max(0, ...i.parts.map(x => (String(x).split(".")[1] || "").length)); if (diff <= i.parts.length * 0.5 * 10 ** -pd + tol + 1e-12 && pd > 0) result = "within_rounding"; }
  return { ok: true, problems, result, computed: trim(v, d), difference: trim(diff, d),
    shown: `${how} = ${trim(v, d)}. Reported: ${reported}. ` + (result === "follows" ? "The reported number follows." : result === "within_rounding" ? "The total is off by no more than the rounding of its parts." : `It does not follow: off by ${trim(diff, d)}.`) };
}
// Every number a recompute rests on, by name, with what the submission says about where it is printed.
// The entry is either the words that print it (text) or { typed: why the checker cannot read it, quote: optional }.
export function numbersOf(d) {
  const i = d?.inputs || {}, q = d?.quotes || {}, out = [{ name: "reported", value: d?.reported, reported: true, entry: q.reported }];
  const add = name => out.push({ name, value: i[name], entry: q[name] });
  if (d?.kind === "percentage" || d?.kind === "ratio") { add("numerator"); add("denominator"); }
  else if (d?.kind === "difference") { add("a"); add("b"); }
  else if (d?.kind === "sum") (Array.isArray(i.parts) ? i.parts : []).forEach((v, k) => out.push({ name: `part ${k + 1}`, value: v, entry: Array.isArray(q.parts) ? q.parts[k] : undefined }));
  else if (d?.kind === "grim") { add("n"); if (i.items !== undefined && i.items !== 1) add("items"); }
  return out.map(n => ({ ...n, typed: !!n.entry && typeof n.entry === "object", quote: typeof n.entry === "string" ? n.entry : typeof n.entry?.quote === "string" ? n.entry.quote : null, why: typeof n.entry?.typed === "string" ? n.entry.typed : null }));
}
export const RESULT_TEXT = { follows: "Follows", within_rounding: "Within rounding", does_not_follow: "Does not follow" };

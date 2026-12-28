// These are effects on individual claims. Never infer a rating from a flag count.
export const IMPACT_SCALE = [
  ["strengthens", "Strengthens the claim", "The audit adds evidence in the same direction. Simply reproducing a number is insufficient."],
  ["barely_affects", "Barely affects the claim", "The main result and its interpretation hold up, even if a detail changes."],
  ["changes", "Changes the claim", "The size, scope or interpretation changes the conclusion. A causal claim reduced to an observation belongs here."],
  ["opposite", "Points in the opposite direction", "The evidence now supports the reverse of the stated claim. Uncertainty alone does not qualify."]
];

export function claimImpactErrors(impacts, answers, applicable) {
  if (impacts === undefined) return [];
  if (!Array.isArray(impacts) || !impacts.length) return ["claim_impacts needs one or more claims"];
  const evidence = new Set((Array.isArray(answers) ? answers : [])
    .filter(a => a?.status === "pass" || a?.status === "flag").map(a => a.id));
  const errors = [], seen = new Set();
  for (const [i, item] of impacts.entries()) {
    const at = "claim_impacts[" + i + "]";
    const fields = ["claim", "reason"];
    if (item?.impact === "opposite" || item?.scope !== undefined) fields.push("scope");
    for (const key of fields) {
      if (typeof item?.[key] !== "string" || !item[key].trim()) errors.push(at + " needs a " + key);
    }
    if (!IMPACT_SCALE.some(([id]) => id === item?.impact)) errors.push(at + " needs a valid impact");
    const claim = typeof item?.claim === "string" && item.claim.trim().toLowerCase();
    if (claim && seen.has(claim)) errors.push(at + " repeats a claim");
    seen.add(claim);
    if (!Array.isArray(item?.checks) || !item.checks.length ||
        item.checks.some(id => typeof id !== "string" || !applicable.has(id) || !evidence.has(id))) {
      errors.push(at + " must reference a pass or flag shown in this review");
    }
  }
  return errors;
}

// Keep a label reversal visible on its own claim without promoting the whole report.
export function impactPriority(impacts) {
  if (!impacts?.length) return 2;
  return impacts.some(item => item?.impact === "opposite" && item.repair?.kind !== "reporting_discrepancy") ? 0 : 1;
}

// Optional, review-specific proposals.
export function claimChangeErrors(review, applicable) {
  const c = review.claim_change;
  if (c === undefined) return [];
  if (!c || typeof c !== "object" || Array.isArray(c)) return ["claim_change must be an object"];
  const errors = [];
  const hasText = s => typeof s === "string" && s.trim().length > 0;
  for (const key of ["finding", "retained", "resolve"]) {
    if (!hasText(c[key])) errors.push("claim_change." + key + " needs text");
  }
  const answers = Array.isArray(review.answers) ? review.answers : [];
  const flagged = new Set(answers.filter(a => a?.status === "flag").map(a => a.id));
  if (!Array.isArray(c.checks) || !c.checks.length ||
      c.checks.some(id => !flagged.has(id) || !applicable.has(id))) {
    errors.push("claim_change.checks must cite flagged checks shown in this report");
  }
  for (const key of ["abstract", "conclusion"]) {
    const part = c[key];
    if (!hasText(part?.locator) || !hasText(part?.published)) {
      errors.push("claim_change." + key + " needs a locator and a summary of the published claim");
    }
    if (part?.unchanged === true ? part.proposed !== undefined : part?.unchanged !== undefined || !hasText(part?.proposed)) {
      errors.push("claim_change." + key + " needs proposed wording or unchanged set to true, never both");
    }
  }
  return errors;
}

// A finding can change a causal claim without proving the reverse.
// Require the evidence fields on new submissions. Historical reviews remain readable.
export const EVIDENCE_LABELS = {
  supported: "Supported by the study",
  narrowed: "Narrower finding supported",
  untested: "Causal mechanism untested",
  contradicted: "Evidence supports the reverse"
};

export function evidenceErrors(review, rules, { newSubmission = false } = {}) {
  const errors = [], change = review.claim_change;
  // Guard the declared untested interpretation. Quoted source summaries and historical prose stay intact.
  const hedges = /\b(?:can\s+explain|may\s+contribute|remains\s+plausible)\b/i;
  const ratings = Array.isArray(review.claim_impacts) ? review.claim_impacts : [];
  let hasUntested = false;
  const assess = (item, path, text, rating) => {
    if (!item || typeof item !== "object") return;
    const kind = item.evidence;
    if (kind === undefined && (!newSubmission || (!rating && item.unchanged === true))) return;
    if (typeof kind !== "string" || !Object.hasOwn(rules.ratings, kind)) {
      errors.push(path + ".evidence must be one of " + Object.keys(rules.ratings).join(", ") + ".");
      return;
    }
    if (rating && !rules.ratings[kind].includes(item.impact))
      errors.push(path + ".impact for " + kind + " must be " + rules.ratings[kind].join(" or ") + ".");
    if (!rating && item.unchanged === true && kind !== "supported")
      errors.push(path + " cannot be unchanged when the claim is " + kind + ".");
    if (kind === "untested") {
      hasUntested = true;
      if (!/\buntested\b/i.test(text || "") || hedges.test(text || ""))
        errors.push(path + " must state the observation and name the mechanism as untested without giving it causal credit.");
    }
  };
  ratings.forEach((item, i) => assess(item, "claim_impacts[" + i + "]", item?.reason, true));
  for (const key of ["abstract", "conclusion"]) {
    const part = change?.[key];
    assess(part, "claim_change." + key, part?.proposed, false);
  }
  if (hasUntested && hedges.test(change?.retained || ""))
    errors.push("claim_change.retained must report what holds without preserving an untested cause.");
  return errors;
}

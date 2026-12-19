// These are effects on individual claims. Never infer a rating from a flag count.
export const IMPACT_SCALE = [
  ["strengthens", "Strengthens the claim", "The audit adds evidence in the same direction. Simply reproducing a number is insufficient."],
  ["barely_affects", "Barely affects the claim", "The main result and its interpretation hold up, even if a detail changes."],
  ["changes", "Changes the claim", "The size, scope or interpretation changes enough to alter the conclusion."],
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

// Stable order within each group. Highlight reversals without averaging claims.
export function impactPriority(impacts) {
  if (!impacts?.length) return 2;
  return impacts.some(item => item?.impact === "opposite") ? 0 : 1;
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

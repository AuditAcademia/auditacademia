// Optional, review-specific proposals. Never infer a revision from a flag count.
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

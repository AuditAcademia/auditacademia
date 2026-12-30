// Editorial annotations belong to a particular submission. They never edit a vote,
// the submitted answers, or the effects assigned to individual claims.
export const TYPES = {
  arithmetic: "Calculation discrepancy",
  code: "Code discrepancy",
  reporting: "Reporting discrepancy",
  reuse: "Citation discrepancy",
  measurement: "Measurement check",
  sensitivity: "Sensitivity analysis",
  design: "Design limit",
  scope: "Interpretation",
  result: "Reproduced result",
};
export const discrepancy = kind => ["arithmetic", "code", "reporting"].includes(kind);
const priority = kind => ["arithmetic", "code"].includes(kind) ? 0 : discrepancy(kind) ? 1 : 2;
const text = value => typeof value === "string" && value.trim().length > 0;

export function findingsFor(sub, entry) {
  const available = new Map(sub.data.answers.map(a => [a.id, a]));
  const flags = sub.data.answers.filter(a => a.status === "flag").map(a => a.id);
  const used = new Set();
  function requireField(condition, message) {
    if (!condition) throw new Error(sub.folder + " · " + message);
  }
  // Trial headlines must carry their outcome even when shared without the review.
  // Editors verify meaning. The build verifies the wording and its source link.
  const lead = sub.lead, result = lead?.main_result;
  // This is a reading budget for editorial titles only. Never truncate a study
  // title, a clinical outcome or a qualifier to make it fit.
  if (lead) {
    const title = lead.headline;
    requireField(text(title) && title.trim().split(/\s+/u).length <= 16 &&
      [...title].length <= 110 && !/[\r\n]/.test(title),
      "write a five-second headline in at most 16 words and 110 characters");
  }
  const trial = sub.data.study_type === "randomized_trial";
  if (lead && !sub.replacedBy && (trial || result !== undefined)) {
    const answer = available.get(result?.check);
    requireField(text(result?.text) && /\p{L}/u.test(result.text) && lead.headline.includes(result.text) &&
      /\p{L}/u.test(lead.headline.replace(result.text, "")),
      "include the main result and the finding in the headline");
    requireField(answer && ["pass", "flag"].includes(answer.status) && text(answer.note) && text(answer.locator),
      "the headline main result needs a located, checked answer");
  }
  function check(id) {
    const answer = available.get(id);
    requireField(answer?.status === "flag" && text(answer.note) && text(answer.locator), "missing flagged evidence " + id);
    requireField(!used.has(id), "duplicate check " + id);
    used.add(id);
  }
  const highlights = (entry?.highlights ?? []).map(item => {
    requireField(Object.hasOwn(TYPES, item.kind) && text(item.text), "invalid highlight");
    requireField(Array.isArray(item.checks) && item.checks.length, "missing checks");
    item.checks.forEach(check);
    return item;
  });
  if (entry) {
    // Keep the precise first finding tied to its original claim and evidence
    // even when the reader-facing title uses simpler language.
    requireField(lead && highlights[0]?.checks[0] === lead.check &&
      highlights[0].text === (lead.detail ?? lead.headline), "update the lead and its evidence together");
  }
  const design = entry?.design ?? [];
  requireField(Array.isArray(design), "expected a list of design checks");
  design.forEach(check);
  // A cautious interpretation or a missing experiment alone never earns a badge.
  // Editors must verify a primary-source assertion and name a specific rival.
  const causal = entry?.causal;
  if (causal !== undefined) {
    requireField(["title", "abstract"].includes(causal?.location) &&
      text(causal.assertion) && text(causal.alternative) &&
      causal.assertion !== causal.alternative && causal.asserted === true &&
      available.get(causal.check)?.status === "flag" &&
      sub.impacts?.some(c => c.evidence === "untested" && c.checks.includes(causal.check)),
      "causal label needs an asserted title or abstract mechanism, a rival and the matching untested claim");
  }
  const retained = entry?.retained;
  if (retained) {
    requireField(text(retained.text) && Array.isArray(retained.checks) && retained.checks.length &&
      retained.checks.every(id => text(available.get(id)?.note) && text(available.get(id).locator)), "missing reproduction evidence");
  }
  return {
    editorial: !!entry,
    highlights: highlights.toSorted((a, b) => priority(a.kind) - priority(b.kind)),
    design_checks: design, other_checks: flags.filter(id => !used.has(id)),
    ...(retained && { retained }), ...(causal && { causal }),
  };
}

export function parts(f) {
  const selected = f.highlights.filter(h => discrepancy(h.kind));
  const remaining = f.highlights.filter(h => !discrepancy(h.kind) && h.kind !== "design");
  const limits = f.highlights.filter(h => h.kind === "design").flatMap(h => h.checks);
  return [
    ["discrepancies", "Paper-specific discrepancies & code errors", selected.flatMap(h => h.checks)],
    ["comparisons", "Other findings and comparisons", remaining.flatMap(h => h.checks)],
    ["design", "Design limits", [...limits, ...f.design_checks]],
    ["other", "Other checklist questions", f.other_checks],
  ].filter(([, , ids]) => ids.length);
}

export function findingOrder(a, b) {
  return priority(a.findings.highlights[0]?.kind) - priority(b.findings.highlights[0]?.kind);
}

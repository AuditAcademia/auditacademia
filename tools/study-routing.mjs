// The checker and site must agree on coverage, including for archived reports.
export function checklistSince(list, version, minimum) {
  const versions = [...list.answers_compatible_with, list.version];
  const start = versions.indexOf(minimum);
  return start >= 0 && versions.indexOf(version) >= start;
}

export function studyRouting(list, review, { newSubmission = false } = {}) {
  const errors = [], methods = Object.keys(list.study_methods);
  const type = review.study_type, declared = review.study_methods;
  const versions = [...list.answers_compatible_with, list.version];
  const version = review.checklist_version;
  if (!versions.includes(version) || (newSubmission && version !== list.version))
    errors.push(`Use checklist_version ${list.version} for new submissions. Older versions are for existing reports only.`);
  if (!list.study_types.includes(type)) errors.push(`study_type must be one of: ${list.study_types.join(", ")}.`);
  if (type === "theory_perspective" && !checklistSince(list, version, "0.8.0"))
    errors.push("Theory / perspective requires checklist 0.8.0 or later.");
  const combined = checklistSince(list, version, "0.5.0");
  if (combined || newSubmission || declared !== undefined) {
    for (const key of methods) {
      if (typeof declared?.[key] !== "boolean") errors.push(`Answer study_methods.${key} with true or false. ${list.study_methods[key]}`);
      else if (type === key && !declared[key]) errors.push(`study_methods.${key} must be true for study_type ${type}.`);
    }
    for (const key of Object.keys(declared || {})) if (!methods.includes(key)) errors.push(`Unknown study_methods key ${key}.`);
  }
  const types = [...new Set([type, ...methods.filter(k => declared?.[k] === true)])];
  const topics = Array.isArray(review.topics) ? review.topics : [];
  for (const t of topics) if (!list.topics.includes(t)) errors.push(`Unknown topic ${t}.`);
  const matches = specs => (specs || ["all"]).some(spec => spec === "all" ||
    (spec.startsWith("topic:") ? topics.includes(spec.slice(6)) : (list.type_groups[spec] || [spec]).some(k => types.includes(k))));
  const on = (c, b) => (!b.since || checklistSince(list, version, b.since)) &&
    (!c.since || checklistSince(list, version, c.since)) &&
    matches(c.applies_to || b.applies_to) && (c.needs !== "external_claim" || !!review.external_claim);
  const due = list.blocks.flatMap(b => b.checks.filter(c => on(c, b)));
  // Older forms marked blocks by their default even when an individual
  // question overrode it. Those individual answers remain required in due.
  const blocks = new Set(list.blocks.filter(b => combined
    ? b.checks.some(c => on(c, b)) : matches(b.applies_to)).map(b => b.id));
  return { errors, types, due, on, blocks };
}

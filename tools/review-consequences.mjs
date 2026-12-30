import { pairHTML } from "./claim-repairs.mjs";

// The short, visible consequence belongs to one review version. The longer
// abstract/conclusion proposals and per-claim ratings remain independent.
export const kinds = {
  recalculated: "Recalculated",
  sensitive: "Sensitive to assumptions",
  new_research: "Requires new research",
  source_check: "Source comparison",
  reproduced: "Result reproduced",
  unresolved: "Unresolved"
};
export const bases = {
  traced: "Follow-up checked",
  conditional: "Implication only"
};

export const questions = {
  told: "What were we told?",
  found: "What did we actually find?",
  why: "Why should you care?"
};

const limits = { published: 140, checked: 140, scientific: 340, downstream: 340, holds: 220, unknown: 220 };
export function consequenceErrors(value, answers, applicable, explainer) {
  if (!value || typeof value !== "object" || Array.isArray(value))
    return ["Missing consequences. Every new or replacement review needs 'If the audit is correct'. See review.example.json."];
  const errors = [];
  const fail = msg => errors.push("consequences." + msg);
  if (explainer && value.plain_language !== undefined)
    fail("plain_language cannot have both editorial and submitted answers.");
  const plain = explainer ?? value.plain_language;
  const seen = new Set();
  for (const [key, label] of Object.entries(questions)) {
    const s = typeof plain?.[key] === "string" ? plain[key].trim() : "";
    const normalized = s.toLowerCase().replace(/[^\p{L}\p{N}]+/gu, " ").trim();
    if (s.length < 12 || s.length > 220 || s.split(/\s+/u).length > 40 || /[\r\n]/.test(s) ||
        !/\p{L}/u.test(s) || /^(?:<[^>]+>|n\/?a|todo|tbd|unknown|none|not applicable|not available|to be determined|placeholder)[.!]?$/i.test(s) ||
        Object.values(questions).some(q => q.toLowerCase().slice(0, -1) === normalized))
      fail(`plain_language.${key} must answer “${label}” in 12–220 characters and at most 40 words. Aim for eighth-grade English.`);
    else if (seen.has(normalized)) fail("plain_language needs a different answer to each question.");
    seen.add(normalized);
  }
  for (const [key, allowed] of [["kind", kinds], ["downstream_basis", bases]]) {
    if (typeof value[key] !== "string" || !Object.hasOwn(allowed, value[key]))
      fail(key + " must be one of " + Object.keys(allowed).join(", ") + ".");
  }
  for (const [key, max] of Object.entries(limits)) {
    const text = typeof value[key] === "string" ? value[key].trim() : "";
    const min = ["published", "checked"].includes(key) ? 1 : 12;
    if (text.length < min || text.length > max || /^(?:<[^>]+>|\.{2,}|…|n\/?a|todo|tbd|unknown|none)$/i.test(text))
      fail(key + " needs specific text (" + min + "–" + max + " characters).");
  }
  if (typeof value.scientific === "string" && typeof value.downstream === "string" && value.scientific.trim() === value.downstream.trim())
    fail("downstream must address later use separately from the scientific finding.");
  const checks = value.checks;
  if (!Array.isArray(checks) || !checks.length || new Set(checks).size !== checks.length) {
    fail("checks must list distinct supporting answers.");
  } else {
    for (const id of checks) {
      const a = answers.find(a => a?.id === id);
      if (typeof id !== "string" || !a || (applicable && !applicable.has(id)) ||
          a.status === "not_applicable" || ![a.locator, a.note].every(v => typeof v === "string" && v.trim()))
        fail("checks must cite applicable answers with a locator and note. Check " + (typeof id === "string" ? id : "the ID") + ".");
    }
    if (value.downstream_basis === "traced" && (!checks.includes("10.8") ||
        !answers.some(a => a?.id === "10.8" && ["pass", "flag"].includes(a.status))))
      fail("downstream_basis traced needs documented follow-up in check 10.8. Otherwise use conditional.");
  }
  return errors;
}

// Only the exact versions predating the requirement have an editorial entry.
// PR validation always requires the inline field, irrespective of the base.
export function consequencesFor(sub, historical, explainer) {
  const inline = sub.data.consequences;
  if (historical && inline !== undefined) throw new Error("Duplicate consequences for " + sub.folder);
  if (explainer && (!explainer.report_sha256 || explainer.report_sha256 !== sub.info?.report_sha256))
    throw new Error("Plain-language answers target a different review version: " + sub.folder);
  const value = historical ?? inline;
  const errors = consequenceErrors(value, sub.data.answers, undefined, explainer);
  if (errors.length) throw new Error(sub.folder + " " + errors.join(" "));
  const fields = ["kind", ...Object.keys(limits), "downstream_basis", "checks"];
  if (historical?.trace_id) fields.push("trace_id");
  const summary = Object.fromEntries(fields.map(key => [key, value[key]]));
  const { told, found, why } = explainer ?? value.plain_language;
  return { ...summary, plain_language: { told, found, why, editorial: !!explainer },
    editorial: !!historical, label: kinds[value.kind], basis_label: bases[value.downstream_basis] };
}

function plainAnswers(c, esc) {
  return `<dl class="reader-questions">${Object.entries(questions).map(([key, label]) =>
    `<div><dt>${label}</dt><dd>${esc(c.plain_language[key])}</dd></div>`).join("")}</dl>`;
}

// Use the same summary anywhere the site previews the review headline.
export function preview(c, url, esc) {
  if (!c) return "";
  return `<div class="effect-preview">
  <a href="${esc(url)}#if-audit-correct">If the audit is correct</a> <span class="effect-type">${esc(c.label)}</span>
  ${plainAnswers(c, esc)}
  <p><b>Scientific change</b> ${esc(c.scientific)}</p>
  <p><b>Downstream</b> ${esc(c.downstream)} <small>${esc(c.basis_label)}</small></p>
  ${pairHTML(c.featured_claim, url, esc)}
</div>`;
}

export function panel(c, { esc, links, replacement, trace, wording }) {
  return `<section id="if-audit-correct" class="effects" aria-labelledby="effects-title">
  <div class="effect-header"><h2 id="effects-title">If the audit is correct</h2><span class="effect-type">${esc(c.label)}</span></div>
  ${replacement ? `<p class="effect-archive">This is an archived assessment. <a href="${esc(replacement)}">Read the current review →</a></p>` : ""}
  ${plainAnswers(c, esc)}
  ${c.plain_language.editorial && !c.editorial ? '<small class="reader-source">Three answers by the editors · outside the peer vote</small>' : ""}
  <dl class="effect-comparison"><div><dt>Reported</dt><dd>${esc(c.published)}</dd></div>
    <div><dt>After checking</dt><dd>${esc(c.checked)}</dd></div></dl>
  <dl class="effect-body">
    <div><dt>Scientific change</dt><dd>${esc(c.scientific)}</dd></div>
    <div><dt>Downstream <small>${esc(c.basis_label)}</small></dt><dd>${esc(c.downstream)}</dd></div>
    <div><dt>What still holds</dt><dd>${esc(c.holds)}</dd></div>
    <div><dt>Still unknown</dt><dd>${esc(c.unknown)}</dd></div>
  </dl>
  ${pairHTML(c.featured_claim, "", esc, true)}
  <div class="effect-links">${c.editorial ? "Editorial summary · outside the peer vote" : "Reviewer’s assessment"}
    ${links}${trace ? ` <a href="${esc(trace)}">Citation trace</a>` : ""}
    ${wording ? '<a href="#claim-change">Abstract and conclusion ↓</a>' : ""}</div>
</section>`;
}

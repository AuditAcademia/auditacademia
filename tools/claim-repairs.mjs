import { IMPACT_SCALE } from "./claim-change.mjs";

// These are different kinds of evidence, not rungs on a severity scale.
export const REPAIRS = {
  comparison_not_established: ["Comparison not established", "The materials, groups or measurement cannot establish the stated contrast. Verify the materials or obtain a valid comparison."],
  not_identified: ["Not identified", "Different explanations fit the observations. State what independent evidence would distinguish them."],
  specification_dependent: ["Specification-dependent", "A defensible analysis choice matters. Specify a rule and show sensitivity to alternatives."],
  reporting_discrepancy: ["Reporting discrepancy", "A label, number, equation or description needs correction. Check any effect on the underlying result separately."],
  unresolved: ["Unresolved", "The available records cannot settle the discrepancy. Name the missing evidence."],
  none: ["No repair needed", "The specific result holds at the stated scope. Other claims in the same paper can still need repair."]
};

export function repairErrors(items, summary, { accessOnly = false } = {}) {
  if (items === undefined && accessOnly) return [];
  if (!Array.isArray(items) || !items.length) return ["claim_impacts needs at least one claim with impact and repair."];
  const errors = [];
  let selected = 0;
  for (const [i, item] of items.entries()) {
    const path = "claim_impacts[" + i + "].repair";
    const r = item?.repair;
    if (!r || typeof r.kind !== "string" || !Object.hasOwn(REPAIRS, r.kind)) {
      errors.push(path + ".kind must be one of " + Object.keys(REPAIRS).join(", "));
      continue;
    }
    if (typeof r.action !== "string" || r.action.trim().length < 12 || r.action.length > 600 ||
        /^(?:<.*>|n\/a|tbd|todo|unknown|none|no repair needed)\.?$/i.test(r.action.trim()))
      errors.push(path + ".action must explain the repair or what holds in 12–600 characters.");
    if (r.kind === "none" && !["strengthens", "barely_affects"].includes(item.impact))
      errors.push(path + " cannot use none for a changed or reversed claim.");
    if (r.featured !== undefined && typeof r.featured !== "boolean") errors.push(path + ".featured must be true or false.");
    if (r.featured === true) {
      selected++;
      if (Array.isArray(summary?.checks) && !summary.checks.some(id => Array.isArray(item.checks) && item.checks.includes(id)))
        errors.push(path + " must share a supporting check with consequences.");
    }
  }
  if (selected !== 1) errors.push("Mark one claim with repair.featured set to true for the paper preview.");
  return errors;
}

// Attach editorial work only after loading and verifying the original submission.
// Pins bind to a specific version, and exact claim text survives display sorting.
export function assessClaims(sub, historical) {
  const fail = message => { throw new Error(sub.folder + " " + message); };
  const related = new Map();
  let claims = sub.impacts;
  if (historical) {
    if (!historical.report_sha256 || historical.report_sha256 !== sub.info.report_sha256)
      fail("repair assessments target a different submission");
    const pending = new Map(Object.entries(historical.claims));
    const attach = (item, assessment) => {
      if (!assessment) fail("missing repair for " + item.claim);
      const { highlights, ...repair } = assessment;
      for (const text of highlights || []) {
        if (related.has(text)) fail("duplicate highlight assessment");
        related.set(text, item.claim);
      }
      return { ...item, repair: { ...repair, editorial: true } };
    };
    claims = (claims || []).map(item => {
      if (item.repair !== undefined) fail("duplicate inline and editorial repairs");
      const repair = pending.get(item.claim);
      pending.delete(item.claim);
      return attach(item, repair);
    });
    if (pending.size) fail("unmatched repair for " + [...pending.keys()][0]);
    for (const item of historical.additional || []) claims.push(attach({ ...item, editorial: true }, item.repair));
  } else {
    const answers = sub.data.answers;
    // K1-only access notices stop before review of any scientific claim.
    if (claims === undefined && !sub.data.materials?.some(m => ["paper_pdf", "paper_html", "paper_xml"].includes(m.kind) && m.status === "obtained") &&
        answers.length === 1 && answers[0].id === "K1" &&
        ["could_not_check", "flag"].includes(answers[0].status) && !sub.findings.highlights.length) return;
    claims = claims?.map(item => ({ ...item, editorial: false, repair: { ...item.repair, editorial: false } }));
  }
  const errors = repairErrors(claims, historical ? undefined : sub.consequences);
  if (errors.length) fail(errors.join(" "));
  sub.impacts = claims;
  const index = claims.findIndex(c => c.repair.featured);
  const { claim, impact, repair } = claims[index];
  sub.consequences.featured_claim = { index, claim, impact, repair };
  sub.findings.highlights = sub.findings.highlights.map(h => {
    const named = related.get(h.text) ?? h.claim;
    related.delete(h.text);
    const matches = claims.map((c, i) => ({ c, i })).filter(({ c }) =>
      (!named || c.claim === named) && (historical || h.checks.some(id => c.checks.includes(id))));
    if (matches.length !== 1) fail("link the highlight to one rated claim via its claim text and checks");
    return { ...h, claim_index: matches[0].i };
  });
  if (related.size && !sub.replacedBy) fail("unmatched editorial highlight");
}

export function pairHTML(item, url, esc, withAction = false) {
  if (!item?.repair) return "";
  const { claim, impact, repair, index } = item;
  const label = IMPACT_SCALE.find(([id]) => id === impact)[1];
  return `<div class="claim-pair">
    <div class="pair-subject"><strong>Claim under review</strong> <a href="${esc(url)}#impact-${index}">${esc(claim)}</a></div>
    <div><span data-direction="${impact}">${esc(label)}</span> <span data-repair="${repair.kind}">${esc(REPAIRS[repair.kind][0])}</span></div>
    ${withAction ? `<p>${esc(repair.action)}</p>` : ""}
    <small>${repair.editorial ? "Editorial repair assessment · outside the peer vote" : "Reviewer’s assessment"} · One claim</small>
  </div>`;
}

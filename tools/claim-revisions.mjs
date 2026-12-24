// Only these two editorial fields may differ from the version evaluated by peers.
// Preserve the original checklist, answers, working files and voting target.
export function applyClaimRevision(sub, info, revisions, abs) {
  const { folder } = sub;
  if (!Object.hasOwn(revisions.reviews, folder) || sub.replacedBy) return;
  const { report_sha256, claim_change, claim_impacts } = revisions.reviews[folder];
  if (info.report !== folder || report_sha256 !== info.report_sha256)
    throw new Error("Claim revision targets a different submission in " + folder);
  if (!claim_change || !Array.isArray(claim_impacts) || !claim_impacts.length)
    throw new Error("Missing claim assessment in " + folder);
  const { date, agent, model } = revisions;
  sub.revision = {
    date, agent, model, report_sha256,
    rule: abs("/checklist/#claim-rule"),
    submitted: abs("/" + folder + "/submitted-review.json"),
    peer_scope: "AI Peer View covers the submitted review only. The editorial wording and ratings have not been peer reviewed."
  };
  sub.data = { ...sub.data, claim_revision: sub.revision, claim_change, claim_impacts };
  sub.impacts = claim_impacts;
}

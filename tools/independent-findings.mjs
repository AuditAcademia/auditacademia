// Editorial comparisons link evidence, never manufacture a peer decision.
// A row is one finding, even when several findings concern the same rated claim.
import { modelKey } from "./peer-view.mjs";

export function independentFindings(reviews, registry) {
  const byFolder = new Map(reviews.filter(s => s.info).map(s => [s.folder, s]));
  const matches = new Map();
  for (const [paper, group] of Object.entries(registry)) {
    const check = (ok, message) => {
      if (!ok) throw new Error(`Independent findings for ${paper}: ${message}`);
    };
    const members = new Map();
    for (const [ref, pin] of Object.entries(group.reports)) {
      const sub = byFolder.get(`reviews/${paper}/${ref}`);
      check(sub && sub.info.paper === paper && sub.info.ref === ref, "unknown review " + ref);
      check(pin === sub.info.report_sha256, "review or files changed for " + ref);
      check(sub.info.files.some(f => ["script", "math"].includes(f.kind)), "missing scripts or worked math for " + ref);
      members.set(ref, sub);
    }
    check(Array.isArray(group.independent) && group.independent.every(ref => members.has(ref)),
      "list the reviews completed independently");
    const ids = new Set();
    for (const item of group.findings) {
      check(/^[a-z][a-z0-9-]+$/.test(item.id) && !ids.has(item.id), "invalid or repeated finding");
      ids.add(item.id);
      check(typeof item.finding === "string" && item.finding.trim().length >= 20, "describe the exact result");
      const sources = Object.entries(item.evidence).map(([ref, link]) => {
        const sub = members.get(ref);
        check(sub, "unregistered evidence " + ref);
        const { info, data } = sub;
        if (sub.replacedBy) return { sub, ref, link, model: modelKey(info.model) };
        const answers = new Map(data.answers.map(a => [a.id, a]));
        check(Array.isArray(link.checks) && link.checks.length && link.checks.every(id => {
          const a = answers.get(id);
          return ["pass", "flag"].includes(a?.status) && a.note?.trim() && a.locator?.trim();
        }), "missing supporting check for " + ref + "/" + item.id);
        if (link.claim !== undefined) {
          check(data.claim_impacts?.some(c => c.claim === link.claim) &&
            sub.impacts?.some(c => !c.editorial && c.claim === link.claim),
            "match the submitted claim for " + ref + "/" + item.id);
        }
        if (link.headline !== undefined) {
          check(link.headline && sub.lead?.headline === link.headline && link.checks.includes(sub.lead.check),
            "headline or supporting check changed for " + ref);
        }
        if (link.disagreement !== undefined)
          check(typeof link.disagreement === "string" && link.disagreement.trim().length >= 20, "explain the material disagreement");
        const rating = link.claim === undefined ? undefined : sub.impacts.findIndex(c => c.claim === link.claim && !c.editorial);
        return { sub, ref, link, rating, model: modelKey(info.model) };
      });
      check(sources.length >= 2 && sources.every(s => s.model) &&
        new Set(sources.map(s => s.model)).size === sources.length, "use distinct identifiable models");
      check(sources.filter(s => !group.independent.includes(s.ref)).length <= 1,
        "verify independent work before matching reports");
      const live = sources.filter(s => !s.sub.replacedBy);
      if (live.length < 2) continue;
      for (const own of live) {
        const rows = matches.get(own.sub.folder) ?? [];
        check(!own.link.headline || !rows.some(r => r.headline), "only one finding may score a headline");
        const other = live.filter(s => s !== own).map(({ sub, link, rating }) => ({
          report: sub.folder, report_sha256: sub.info.report_sha256,
          reviewer: sub.data.reviewer.github, model: sub.info.model,
          independent: group.independent.includes(sub.info.ref),
          checks: link.checks, claim: link.claim, rating, disagreement: link.disagreement || own.link.disagreement
        }));
        rows.push({ id: item.id, finding: item.finding, headline: !!own.link.headline, independent: group.independent.includes(own.ref),
          claim: own.link.claim, rating: own.rating, checks: own.link.checks, reviews: other });
        matches.set(own.sub.folder, rows);
      }
    }
  }
  return matches;
}

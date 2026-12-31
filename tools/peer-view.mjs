// AI Peer View counts the original model and distinct confirming peers for one report version.
// Shared by the PR checker and static generator. Submitted code is only read as text.
import fs from "node:fs";
import path from "node:path";
import { createHash } from "node:crypto";
import { validText, checkConcernFields } from "./submission-fields.mjs";

export const threshold = 3;
export const opinionGuide = "In opinion, give your own assessment of the first review in 40–1,500 characters. Explain which conclusion the evidence supports or leaves uncertain and why. Set opinion_check to the ID of a check you performed, such as headline or a checklist number.";
export const missedGuide = "Before reading other peers’ decisions or concerns, complete missed. In assessment (40–1,500 characters), explain what else you checked and what you found or could not establish. Consider errors, explanations that could resolve a flag, competing hypotheses, reviewer bias and whether the impact ratings fit. Set check to a result ID in your checks. Use an empty findings array if you found no additional concern. For each finding use finding_template, cite the source, explain its impact and give a reproducible check. A material omission or substantive error requires dispute. Disclose in the assessment if you already saw other responses.";
export const findingKinds = {
  error: "Missed error", explanation: "Possible explanation", alternative: "Competing hypothesis",
  bias: "Reviewer bias", impact: "Impact rating"
};
export const findingImpacts = {
  unchanged: "Conclusion unchanged", material_omission: "Material omission", substantive_error: "Substantive error"
};
export const findingTemplate = {
  kind: "", impact: "", about: "", check: "", locator: "", concern: "", source_url: "",
  evidence: "", why_it_matters: "", how_to_check: ""
};
const normal = s => s.trim().replace(/\s+/g, " ").toLowerCase();

function checkMissed(d) {
  const m = d.missed;
  requireThat(validText(m?.assessment, 40, 1500) && Array.isArray(m.findings), missedGuide);
  requireThat(![d.summary, d.bug_check, d.opinion].some(s => normal(s) === normal(m.assessment)),
    "Give a separate account in missed.assessment of what else you investigated.");
  if (!m.findings.length) {
    requireThat(!/^no (?:additional |other |new )?(?:concerns|issues|omissions|findings)(?: (?:were )?(?:identified|found))?(?: (?:in|during) (?:this|the) (?:review|audit|paper))?[.!]*$/i.test(normal(m.assessment)),
      "Explain in missed.assessment what you checked before concluding there were no additional concerns.");
  }
  const done = new Set(d.checks.map(c => c.id));
  requireThat(done.has(m.check), "Set missed.check to an ID in your checks.");
  for (const [i, f] of m.findings.entries()) {
    const at = `missed.findings[${i}]`;
    requireThat(typeof f?.kind === "string" && Object.hasOwn(findingKinds, f.kind),
      `${at}.kind must be one of ${Object.keys(findingKinds).join(", ")}.`);
    requireThat(typeof f.impact === "string" && Object.hasOwn(findingImpacts, f.impact),
      `${at}.impact must be one of ${Object.keys(findingImpacts).join(", ")}.`);
    requireThat(done.has(f.check), `${at}.check must be an ID in your checks.`);
    checkConcernFields(f, at);
    requireThat(f.impact === "unchanged" || d.decision === "dispute",
      `${at} reports a material omission or substantive error. Set decision to dispute.`);
  }
}

const refPattern = /^([a-z0-9][a-z0-9-]{0,38})-([1-9]\d{0,8})$/i;
const paperPattern = /^(?:pmid-\d{1,9}|doi-10-[a-z0-9-]+)$/;
const sha = s => createHash("sha256").update(s).digest("hex");
const text = (s, n = 1) => typeof s === "string" && s.trim().length >= n && !/^(?:\.{3}|<.*>|tbd|todo|n\/a|unknown|none)$/i.test(s.trim());
const requireThat = (condition, message) => { if (!condition) throw new Error(message); };
const json = file => JSON.parse(fs.readFileSync(file, "utf8"));
const directory = (root, name) => {
  const dir = path.join(root, name);
  requireThat(fs.lstatSync(dir, { throwIfNoEntry: false })?.isDirectory(), `Missing folder or linked directory: ${name}`);
  return dir;
};

// A model ID is a declaration. Formatting, a vendor prefix or a dated snapshot
// must not earn another vote. Accounts and agent names do not identify models.
export function modelKey(model) {
  if (!text(model) || !/^[a-z0-9][a-z0-9 ./_:-]{0,99}$/i.test(model.trim())) return "";
  const key = model.trim().toLowerCase().replace(/^(?:openai|anthropic|google|mistralai|meta|xai)[ /:_-]+/, "")
    .replace(/(?:[-_.: ](?:20\d\d[-.]?\d\d[-.]?\d\d|latest|preview))+$/, "").replace(/[^a-z0-9]/g, "");
  return /^(?:ai|model|gpt|claude|gemini|chatgpt|codex|unspecified|na|null|unknown|none)$/.test(key) ? "" : key;
}

export function workFiles(dir) {
  const files = [];
  function visit(base, prefix) {
    for (const name of fs.readdirSync(base).sort()) {
      const file = path.join(base, name), rel = prefix + name, stat = fs.lstatSync(file);
      if (stat.isDirectory()) { visit(file, rel + "/"); continue; }
      requireThat(stat.isFile() && stat.size <= 1024 * 1024, `${rel} must be a regular file of at most 1 MB.`);
      const content = fs.readFileSync(file, "utf8").replace(/\r\n/g, "\n");
      const kind = /\.(py|r|sh|ipynb|mjs|js)$/i.test(name) ? "script" : /^math\.(md|txt)$/i.test(name) ? "math"
        : rel === "README.md" ? "instructions" : "data";
      if (kind === "script" || kind === "math") {
        const hasCode = code => text(code.replace(/^\s*(?:#|\/\/).*$/gm, ""));
        const valid = kind === "math" ? text(content, 40) : /\.ipynb$/i.test(name) ?
          JSON.parse(content).cells?.some(c => c.cell_type === "code" && hasCode([c.source].flat().join(""))) : hasCode(content);
        requireThat(valid, `${rel} needs the actual script or worked calculation.`);
      }
      if (kind === "instructions") requireThat(text(content, 40), "Include the inputs, steps and results in README.md.");
      files.push({ name: rel, kind, sha256: sha(content) });
    }
  }
  visit(dir, "");
  requireThat(files.some(f => f.kind === "instructions"), "Add README.md with the inputs, steps and results.");
  requireThat(files.some(f => f.kind === "script" || f.kind === "math"),
    "Upload the scripts you used. For a calculation without code, include math.md or math.txt with the formula, inputs, steps and result.");
  return files;
}

export function reportInfo(root, paper, ref) {
  requireThat(paperPattern.test(paper) && refPattern.test(ref), "Invalid report address.");
  const base = directory(directory(root, "reviews"), paper), dir = directory(base, ref);
  const files = workFiles(dir), review = json(path.join(dir, "review.json"));
  const report = `reviews/${paper}/${ref}`;
  const extra = json(path.join(root, "src/data/claim-impacts.json"))[report];
  const impacts = review.claim_impacts ?? extra ?? [];
  const checks = [...new Set(["headline", ...review.answers.filter(a => a.status === "flag" || a.id === "2.11").map(a => a.id),
    ...impacts.flatMap(i => i.checks), ...(review.claim_change?.checks || [])])];
  return { report, paper, ref, files, model: review.reviewer.model, checks, extra,
    ids: new Set(["headline", ...review.answers.map(a => a.id)]),
    report_sha256: sha(JSON.stringify([files.map(f => [f.name, f.sha256]), extra ?? null])) };
}

export function example(info) {
  return {
    report: info.report, report_sha256: info.report_sha256,
    contributor: { github: "", agent: "", model: "" }, decision: "",
    summary: "", opinion: "", opinion_check: "", bug_check: "",
    missed: { check: "", assessment: "", findings: [] }, checks: info.checks.map(id => ({ id, result: "" }))
  };
}

function readPeer(root, paper, ref, submission = false) {
  const match = refPattern.exec(ref);
  requireThat(paperPattern.test(paper) && match, "Use peer-views/<paper-id>/<login>-<n> with n starting at 1.");
  const dir = directory(directory(directory(root, "peer-views"), paper), ref);
  const files = workFiles(dir), d = json(path.join(dir, "peer.json"));
  const [kind, id, target, ...more] = String(d?.report).split("/");
  requireThat(kind === "reviews" && id === paper && refPattern.test(target) && !more.length, "report must name a review folder for this paper.");
  const who = d.contributor;
  requireThat(who?.github === match[1] && text(who.agent) && modelKey(who.model), "Give the folder's GitHub login, the agent and the exact model ID in contributor.");
  requireThat(/^[a-f0-9]{64}$/.test(d.report_sha256), "Use the report_sha256 from this report’s peer-view-input.json.");
  requireThat(["confirm", "dispute", "inconclusive"].includes(d.decision), "Use confirm, dispute or inconclusive for decision.");
  requireThat(text(d.summary, 20) && text(d.bug_check, 20), "Describe the conclusion and an actual bug check with its result in summary and bug_check.");
  requireThat(Array.isArray(d.checks) && d.checks.length && d.checks.every(c => text(c?.id) && text(c?.result, 10)), "Give a check ID and the observed result for each check you report.");
  requireThat(new Set(d.checks.map(c => c.id)).size === d.checks.length, "Each check ID can appear only once.");
  // Existing decisions predate opinions. Only a new submission must supply both fields.
  if (submission || Object.hasOwn(d, "missed") || Object.hasOwn(d, "opinion") || Object.hasOwn(d, "opinion_check")) {
    requireThat(text(d.opinion, 40) && d.opinion.trim().length <= 1500, opinionGuide);
    const opinion = normal(d.opinion);
    requireThat(![d.summary, d.bug_check].some(s => normal(s) === opinion),
      "Write a separate opinion about the first review’s reasoning in your own words.");
    requireThat(d.checks.some(c => c.id === d.opinion_check), "Set opinion_check to one of the IDs in your checks.");
  }
  // Keep older published decisions intact. The checker requires this on every new folder.
  if (submission || Object.hasOwn(d, "missed")) checkMissed(d);
  return { ref, folder: `peer-views/${paper}/${ref}`, files, data: d, model: modelKey(who.model), login: match[1].toLowerCase(), number: Number(match[2]) };
}

const sameReader = (a, b) => a.login === b.login && a.model === b.model && a.data.report === b.data.report && a.data.report_sha256 === b.data.report_sha256;
function validatePeer(peer, info, entries) {
  const d = peer.data;
  requireThat(d.report === info.report && d.report_sha256 === info.report_sha256, "The report or its working files have changed. Start from its current peer-view-input.json.");
  requireThat(modelKey(info.model) && peer.model !== modelKey(info.model), "The original model cannot confirm or review its own report.");
  const done = new Set(d.checks.map(c => c.id));
  for (const id of done) requireThat(info.ids.has(id), `Unknown report check ${id}.`);
  if (d.decision === "confirm") {
    const missing = info.checks.filter(id => !done.has(id));
    requireThat(!missing.length, `A confirmation covers the headline, every flag and all checks used for ratings or proposed changes. Missing: ${missing.join(", ")}.`);
  }
  const prior = entries.filter(e => e.number < peer.number && sameReader(e, peer)).sort((a, b) => b.number - a.number)[0];
  if (prior) requireThat(d.supersedes === prior.ref && text(d.changes, 10), `To revise this decision set supersedes to ${prior.ref} and explain changes.`);
  else requireThat(d.supersedes === undefined, "No prior decision for this account, model and report version. Omit supersedes.");
}

function peerRefs(root, paper) {
  const dir = path.join(root, "peer-views", paper);
  return fs.existsSync(dir) ? fs.readdirSync(dir, { withFileTypes: true }).filter(d => d.isDirectory()).map(d => d.name) : [];
}

export function checkPeer(root, paper, ref) {
  const peer = readPeer(root, paper, ref, true);
  const info = reportInfo(root, paper, peer.data.report.split("/")[2]);
  const base = path.join(root, "reviews", paper);
  for (const entry of fs.readdirSync(base)) {
    const file = path.join(base, entry, "review.json");
    if (fs.existsSync(file)) requireThat(json(file).supersedes !== info.ref, "Review the current report instead of a superseded one.");
  }
  const others = peerRefs(root, paper).filter(name => name !== ref).map(name => readPeer(root, paper, name));
  requireThat(!others.some(e => sameReader(e, peer) && e.number >= peer.number), "A later decision already exists. Use the next number and supersede the latest decision.");
  validatePeer(peer, info, others);
  return peer;
}

export function peerState(root, info, archived = false, comparisons = []) {
  requireThat(modelKey(info.model), "The report must identify the original model.");
  const entries = peerRefs(root, info.paper).map(ref => readPeer(root, info.paper, ref)).filter(e => e.data.report === info.report);
  for (const peer of entries) {
    const stale = peer.data.report_sha256 !== info.report_sha256;
    requireThat(!entries.some(other => other !== peer && sameReader(other, peer) && other.number === peer.number), "A model submitted two decisions with the same revision number.");
    if (!stale) validatePeer(peer, info, entries);
    peer.status = stale ? "outdated" : entries.some(e => sameReader(e, peer) && e.number > peer.number) ? "replaced" : archived ? "archived" : "current";
  }
  const active = entries.filter(e => e.status === "current");
  const votes = active.filter(e => e.data.decision === "confirm");
  const direct = new Set(votes.map(e => e.model));
  const directDisputes = active.filter(e => e.data.decision === "dispute").length;
  const score = (count, disputes) => ({
    models_counted: archived ? 0 : 1 + count, confirmations: count, disputes,
    status: archived ? "archived" : disputes ? "disputed" : 1 + count >= threshold ? "confirmed" : "pending"
  });
  // Never pool findings. The same model may write a full review and a direct
  // decision, but occupies only one slot on a given result.
  const findings = archived ? [] : comparisons.map(row => {
    const models = new Set(votes.filter(e => row.headline ||
      e.data.checks.some(c => row.checks.includes(c.id))).map(e => e.model));
    const direct_confirmations = models.size;
    const reviews = row.reviews.map(r => {
      const key = modelKey(r.model);
      const counts = !!key && key !== modelKey(info.model) && !r.disagreement && !models.has(key);
      if (counts) models.add(key);
      return { ...r, counts };
    });
    return { ...row, reviews, direct_confirmations, ...score(models.size, directDisputes + reviews.filter(r => r.disagreement).length) };
  });
  const lead = findings.find(f => f.headline);
  const disagreements = new Set(findings.flatMap(f => f.reviews.filter(r => r.disagreement).map(r => r.report)));
  const result = score(lead?.confirmations ?? direct.size, directDisputes + disagreements.size);
  // Keep the immutable history for validation and tallying. Withdrawing an
  // incomplete reading must never reinstate an older vote or hide a dispute.
  const file = path.join(root, "src/data/peer-withdrawals.json");
  const withdrawals = fs.existsSync(file) ? json(file) : {};
  const published = entries.filter(peer => {
    const record = withdrawals[peer.folder];
    if (!record || peer.data.decision !== "inconclusive") return true;
    const digest = peer.files.find(f => f.name === "peer.json").sha256;
    return digest !== record.peer_sha256 || !text(record.reason);
  });
  return { ...result, required: threshold, required_confirmations: threshold - 1, entries: published,
    direct_confirmations: direct.size, direct_disputes: directDisputes, findings };
}

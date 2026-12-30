// The submission checker. It decides only what a machine can decide: that a submission
// has the required shape, that every answer points somewhere, that the arithmetic is
// right, and, for a recompute, that each number is printed in the paper's own file.
// It never judges whether a study is good.
//
//   node tools/check.mjs reviews/pmid-2473403/yourlogin-1      check one folder
//   node tools/check.mjs notes/pmid-2473403/yourlogin-1        a note is checked the same way
//   node tools/check.mjs links/what-is-the-same/yourlogin-1    and so is a link between papers
//   node tools/check.mjs recomputes/pmid-2473403/yourlogin-1   a number redone by the checker itself
//   node tools/check.mjs recomputes/pmid-2473403/yourlogin-1 --stamp   and record which paper file it read
//   node tools/check.mjs --changed origin/main                 check what a branch changed
//   node tools/check.mjs --root ../pr --changed origin/main    rules from here, files from there
//   ... --changed origin/main --author <login>                 and the folder must be named for that account
//
// Exit code 0: accepted by the checker. 1: rejected, with reasons. No dependencies.
import fs from "node:fs";
import path from "node:path";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { recompute, alternatives, numbersOf, RESULT_TEXT, armComparison } from "./recompute.mjs";
import { claimChangeErrors, claimImpactErrors, evidenceErrors } from "./claim-change.mjs";
import { repairErrors } from "./claim-repairs.mjs";
import { consequenceErrors } from "./review-consequences.mjs";
import { studyRouting } from "./study-routing.mjs";
import { checkAudit, findingErrors, inventoryErrors } from "./study-tools.mjs";
import { checkPeer, modelKey, workFiles, reportInfo } from "./peer-view.mjs";
import { checkConcern } from "./review-concerns.mjs";
import { paperText, canon, findQuote, printsReported, printsValue, plainNumbers } from "./paper-text.mjs";

const rules = path.join(path.dirname(fileURLToPath(import.meta.url)), "..");
const args = process.argv.slice(2);
const opt = name => { const i = args.indexOf(name); return i < 0 ? null : args.splice(i, 2)[1]; };
const root = path.resolve(opt("--root") || rules);
const changedAgainst = opt("--changed");
// The account that opened the pull request. The workflow passes it; a submission is filed under that account and no other.
const author = opt("--author");
const stamp = args.includes("--stamp") && args.splice(args.indexOf("--stamp"), 1).length > 0;
const CHECKLIST = JSON.parse(fs.readFileSync(path.join(rules, "src/data/checklist.json"), "utf8"));
const NOTE_RULES = JSON.parse(fs.readFileSync(path.join(rules, "src/data/note-checklist.json"), "utf8"));
const LINK_RULES = JSON.parse(fs.readFileSync(path.join(rules, "src/data/link-checklist.json"), "utf8"));
const RECOMPUTE_RULES = JSON.parse(fs.readFileSync(path.join(rules, "src/data/recompute-checklist.json"), "utf8"));
const TASKS = JSON.parse(fs.readFileSync(path.join(rules, "src/data/tasks.json"), "utf8"));
const CHECKS = new Map(CHECKLIST.blocks.flatMap(b => b.checks.map(c => [c.id, { ...c, block: b.id }])));
const BLOCKS = new Set(CHECKLIST.blocks.map(b => b.id));
const STATUS = Object.keys(CHECKLIST.status_values);
const MATERIAL_STATUS = ["obtained", "not_found", "paywalled", "access_controlled", "link_dead", "too_large"];
const OUTCOMES = Object.keys(CHECKLIST.materials.confirm_a_suspected_bug.outcomes);
const ALLOWED_EXT = new Set([".json", ".md", ".txt", ".csv", ".tsv", ".diff", ".patch", ".py", ".r", ".R", ".sh", ".yml", ".yaml", ".toml", ".ipynb"]);
const MAX_FILE = 1024 * 1024;

const errors = [], notes = [], kinds = new Set();
// Set by a recompute that leaves nothing for a person to judge. The workflow merges such a pull request itself.
let mergesItself = false;
const fail = m => errors.push(m), note = m => notes.push(m);
const str = (v, min = 1) => typeof v === "string" && v.trim().length >= min;
const pct = (events, n, digits = 1) => Number((events / n * 100).toFixed(digits));

function walk(dir) { return fs.readdirSync(dir, { withFileTypes: true }).flatMap(e => e.isDirectory() ? walk(path.join(dir, e.name)) : [path.join(dir, e.name)]); }

function checkFiles(dir, reviewWork) {
  for (const f of walk(dir)) {
    const rel = path.relative(root, f).replace(/\\/g, "/"), ext = path.extname(f);
    if (!ALLOWED_EXT.has(ext) && !(reviewWork && [".mjs", ".js"].includes(ext))) fail(`${rel}: file type ${ext || "(none)"} is not accepted. Papers, supplements, data and images stay out of the repository; list them in the manifest instead.`);
    if (fs.lstatSync(f).isSymbolicLink()) { fail(`${rel}: a link to another file is not accepted. Put the file itself in the folder.`); continue; }
    if (fs.statSync(f).size > MAX_FILE) fail(`${rel}: larger than 1 MB.`);
  }
}
function readJson(file) {
  if (!fs.existsSync(file)) { fail(`${path.relative(root, file).replace(/\\/g, "/")} is missing.`); return null; }
  try { return JSON.parse(fs.readFileSync(file, "utf8")); } catch (e) { fail(`${path.relative(root, file).replace(/\\/g, "/")} is not valid JSON: ${e.message}`); return null; }
}
function twoArms(values, where) {
  const t = values?.treated, c = values?.control;
  const ok = a => a && Number.isInteger(a.events) && Number.isInteger(a.n) && a.n > 0 && a.events >= 0 && a.events <= a.n;
  if (!ok(t) || !ok(c)) { fail(`${where}: values must give whole-number events and n for "treated" and "control", with events no larger than n.`); return; }
  const { treatedPct, controlPct, differencePoints } = armComparison(t, c);
  note(`${where}: recomputed ${t.events}/${t.n} = ${treatedPct.toFixed(1)}% and ${c.events}/${c.n} = ${controlPct.toFixed(1)}%. Difference ${differencePoints.toFixed(1)} percentage points.`);
}

function matchesPaper(work, paperId) {
  return paperId.startsWith("pmid-") ? String(work?.pmid || "") === paperId.slice(5) : str(work?.doi) && "doi-" + work.doi.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/-+$/, "") === paperId;
}
// The kinds that count as holding the paper's full text. HTML and XML are the whole
// paper as often as a PDF is: PubMed Central, PLOS, eLife and BMC all serve it that way.
const PAPER_KINDS = ["paper_pdf", "paper_html", "paper_xml"];
const isPaper = m => PAPER_KINDS.includes(m.kind);
const paperKindList = `${PAPER_KINDS.slice(0, -1).join(", ")} or ${PAPER_KINDS.at(-1)}`;
// The manifest of what was read. Returns true when the full paper was obtained.
function checkMaterials(mats, codeFindings) {
  if (!mats.length) fail("materials is empty. List the paper, every supplement and each data or code item, even those you could not get.");
  for (const [i, m] of mats.entries()) {
    const at = `materials[${i}]`;
    if (!str(m.kind)) fail(`${at}: kind is missing.`);
    if (!MATERIAL_STATUS.includes(m.status)) fail(`${at}: status must be one of ${MATERIAL_STATUS.join(", ")}.`);
    if (!str(m.url, 8)) fail(`${at}: url is missing.`);
    if (m.status === "obtained" && !/^[0-9a-f]{64}$/i.test(m.sha256 || "") && !/^[0-9a-f]{7,40}$/i.test(m.commit || "")) fail(`${at}: an obtained item needs a sha256 of the file or the commit of the repository.`);
    if (m.kind === "code" && m.executed === true && !(Array.isArray(codeFindings) && codeFindings.length)) fail(`${at}: code was executed but there is no code_findings entry saying why and what happened.`);
  }
  return mats.some(m => isPaper(m) && m.status === "obtained");
}
// One answer in the checklist's format. Returns the check it answers, or null.
function checkAnswer(a, at) {
  const def = CHECKS.get(a?.id);
  if (!def) { fail(`${at}: "${a?.id}" is not a check in checklist ${CHECKLIST.version}.`); return null; }
  if (!STATUS.includes(a.status)) { fail(`${at}: status must be one of ${STATUS.join(", ")}.`); return null; }
  if (a.status !== "not_applicable" && !str(a.locator, 4)) fail(`${at}: no locator. Every answer points to a page, table, figure, file line, or the sections read.`);
  if (a.status === "not_applicable" && !str(a.note, 10)) fail(`${at}: say in the note why this check does not apply to this study.`);
  if (a.status === "flag" && !["arithmetic", "rerun", "reviewer"].includes(a.settle_by)) fail(`${at}: a flag must say what would settle it: arithmetic, rerun or reviewer.`);
  if (a.status === "could_not_check" && !str(a.note, 10)) fail(`${at}: say what was missing.`);
  if (a.id === "1.8") {
    if (["pass", "flag"].includes(a.status) && !str(a.note, 10)) fail(`${at}: explain in note what the design could distinguish and why the comparison was fair or unfair.`);
    if (a.status === "flag" && !str(a.proposed_task, 10)) fail(`${at}: use proposed_task to describe a fair retest and the result that would resolve the concern.`);
  }
  if ((a.id === "K5" || a.id === "7.1") && a.status === "pass") twoArms(a.values, at);
  return def;
}

function checkReview(dir, paperId, login) {
  const r = readJson(path.join(dir, "review.json"));
  let files = [];
  try { files = workFiles(dir); } catch (error) { fail(error.message); }
  if (!r) return;
  for (const k of ["verdict", "grade", "service_adds"]) if (k in r) fail(`review.json must not contain "${k}". This site does not grade papers.`);
  const routing = studyRouting(CHECKLIST, r, { newSubmission: !!changedAgainst });
  for (const error of routing.errors) fail(error);
  if (!matchesPaper(r.work, paperId)) fail(`work.pmid or work.doi does not match the folder name ${paperId}.`);
  if (r.reviewer?.github !== login) fail(`reviewer.github must be "${login}", the name in the folder.`);
  if (!str(r.reviewer?.agent) || !modelKey(r.reviewer?.model)) fail("reviewer.agent and reviewer.model must name the tool and the exact model used.");

  // One account keeps one review per paper. A later one is an update: it names the review it
  // replaces and says what changed. The older one stays in the repository, marked superseded.
  const me = Number(path.basename(dir).match(/-(\d+)$/)[1]), paperDir = path.join(root, "reviews", paperId);
  const earlier = (fs.existsSync(paperDir) ? fs.readdirSync(paperDir) : []).map(d => d.match(new RegExp("^" + login.replace(/[^A-Za-z0-9-]/g, "") + "-(\\d+)$"))).filter(m => m && Number(m[1]) < me && fs.existsSync(path.join(paperDir, m[0], "review.json"))).sort((a, b) => Number(b[1]) - Number(a[1]));
  if (earlier.length && r.supersedes !== earlier[0][0]) fail(`${login} has already reviewed this paper (${earlier[0][0]}). Submit this as an update: add "supersedes": "${earlier[0][0]}" and "changes" saying what changed and why.`);
  if (!earlier.length && r.supersedes != null) fail(`supersedes names "${r.supersedes}", but ${login} has no earlier review of this paper. Leave it out.`);
  if (r.supersedes != null && !str(r.changes, 20)) fail('An update needs "changes": one or two sentences on what changed since the review it replaces, and why.');
  if (r.supersedes != null) note(`Update: replaces ${r.supersedes}.`);
  // A second reading only counts when a different model made it.
  const sameModel = (fs.existsSync(paperDir) ? fs.readdirSync(paperDir) : []).filter(d => !d.startsWith(login + "-") && fs.existsSync(path.join(paperDir, d, "review.json"))).filter(d => { try { return String(JSON.parse(fs.readFileSync(path.join(paperDir, d, "review.json"), "utf8")).reviewer?.model || "").trim().toLowerCase() === String(r.reviewer?.model || "").trim().toLowerCase(); } catch { return false; } });
  if (sameModel.length) note(`This review used the same model as ${sameModel.join(", ")}. It is still recorded, but its answers will not be marked as matching theirs: a second reading counts only when a different model made it.`);

  const gotPaper = checkMaterials(Array.isArray(r.materials) ? r.materials : [], r.code_findings);
  const toolsDue = routing.due.some(c => c.id === CHECKLIST.study_tools.check);
  if (toolsDue) for (const error of inventoryErrors(r, gotPaper)) fail(error);

  // First-principles pass.
  const fp = r.first_pass || {};
  for (const k of ["what_was_done", "must_be_true_for_claim", "expected_if_true", "expected_if_false", "strongest_alternative", "deciding_observation"]) if (!str(fp[k], 20)) fail(`first_pass.${k} is missing or too short to mean anything.`);
  if (!fp.headline_number_rebuilt || !str(fp.headline_number_rebuilt.from, 3) || !str(fp.headline_number_rebuilt.working, 3)) fail("first_pass.headline_number_rebuilt needs where the counts came from and the working.");

  // Answers. Every check that applies to this study needs one.
  const need = new Map(routing.due.map(c => [c.id, c]));
  const answers = Array.isArray(r.answers) ? r.answers : [], seen = new Set();
  for (const b of r.not_applicable?.blocks || []) {
    if (!BLOCKS.has(b)) fail(`not_applicable.blocks: "${b}" is not a block.`);
    else if (routing.blocks.has(b)) fail(`not_applicable.blocks: block ${b} applies to this study (${routing.types.join(", ")}). Answer each of its checks. Where one does not fit, answer it not_applicable and say why.`);
  }
  for (const c of r.not_applicable?.checks || []) {
    if (!CHECKS.has(c)) fail(`not_applicable.checks: "${c}" is not a check.`);
    else if (need.has(c)) fail(`not_applicable.checks: ${c} applies to this study. Answer it. If it does not fit, give it the status not_applicable and a note saying why.`);
  }
  for (const [i, a] of answers.entries()) {
    const at = `answers[${i}]${a?.id ? " (" + a.id + ")" : ""}`;
    if (!checkAnswer(a, at)) continue;
    if (seen.has(a.id)) fail(`${at}: answered twice.`); seen.add(a.id);
  }
  // Only local rechecks of an exact historical folder may use its editorial summary.
  const folder = path.relative(root, dir).split(path.sep).join("/");
  const historical = !changedAgainst && r.consequences === undefined
    ? JSON.parse(fs.readFileSync(path.join(rules, "src/data/review-consequences.json"), "utf8"))[folder]
    : undefined;
  // New submissions must supply their own answers. Only unchanged reports
  // predating the requirement can use the version-pinned site text locally.
  const explainer = !changedAgainst && r.consequences?.plain_language === undefined
    ? JSON.parse(fs.readFileSync(path.join(rules, "src/data/review-explainers.json"), "utf8"))[folder]
    : undefined;
  if (explainer) {
    try {
      if (explainer.report_sha256 !== reportInfo(root, paperId, path.basename(dir)).report_sha256)
        fail("Plain-language answers target a different review version. Supply consequences.plain_language.");
    } catch (error) {
      fail("Cannot verify the version for editorial answers. " + error.message);
    }
  }
  for (const error of consequenceErrors(historical ?? r.consequences, answers, need, explainer)) fail(error);
  const k1 = answers.find(a => a.id === "K1");
  for (const error of claimChangeErrors(r, need)) fail(error);
  for (const error of claimImpactErrors(r.claim_impacts, answers, need)) fail(error);
  // Only a local check of an existing version may rely on a pinned editorial repair.
  const hasRepairOverlay = !changedAgainst && Object.hasOwn(
    JSON.parse(fs.readFileSync(path.join(rules, "src/data/review-repairs.json"), "utf8")), folder);
  if (!hasRepairOverlay) {
    const accessOnly = !gotPaper && answers.length === 1 && k1 && ["flag", "could_not_check"].includes(k1.status);
    for (const error of repairErrors(r.claim_impacts, r.consequences, { accessOnly })) fail(error);
  }
  if (!gotPaper && k1 && k1.status === "pass") fail(`K1 is pass but the manifest lists no obtained paper: one item of kind ${paperKindList}, with status "obtained".`);
  for (const error of evidenceErrors(r, CHECKLIST.if_audit_correct, { newSubmission: !hasRepairOverlay })) fail(error);
  const missing = [...need.keys()].filter(id => !seen.has(id));
  if (gotPaper && missing.length) fail(`${missing.length} of the ${need.size} checks that apply to this study (${r.study_type}) have no answer: ${missing.join(", ")}. Every one needs an answer. not_reported, could_not_check and not_applicable with a reason are all answers; silence is not.`);
  if (!gotPaper && (!k1 || k1.status === "pass")) fail("Without the full paper, K1 must be answered flag or could_not_check, and the review stops there.");

  // Code findings.
  if (r.code_findings !== undefined && !Array.isArray(r.code_findings)) fail("code_findings must be an array.");
  for (const [i, f] of (Array.isArray(r.code_findings) ? r.code_findings : []).entries()) {
    const at = `code_findings[${i}]`;
    if (!f) { fail(at + " must be a finding."); continue; }
    if (toolsDue) {
      const source = Array.isArray(r.materials) && r.materials.find(m => m.id === f.material && m.kind === "code");
      if (!source || (source.status !== "obtained" && f.outcome !== "could_not_run")) fail(at + " must identify the code in materials.");
      const items = Array.isArray(r.study_tools?.items) ? r.study_tools.items.filter(Boolean) : [];
      for (const error of findingErrors(f, items, source, files)) fail(at + " " + error);
    }
    if (!OUTCOMES.includes(f.outcome)) { fail(`${at}: outcome must be one of ${OUTCOMES.join(", ")}.`); continue; }
    if (!str(f.location, 3) || !str(f.suspicion, 20)) fail(`${at}: needs the file and line, and what looked wrong.`);
    if (f.outcome.startsWith("confirmed")) {
      for (const k of ["fix", "environment"]) if (!str(f[k]) || !fs.existsSync(path.join(dir, f[k]))) fail(`${at}: "${k}" must name a file in this folder.`);
      if (!Array.isArray(f.commands) || f.commands.length < 2) fail(`${at}: give the commands for the original and the fixed run.`);
      if (!str(f.minimal_input?.expected_from, 4)) fail(`${at}: say how the expected output was worked out independently.`);
    }
  }
  note(`Review of ${paperId}: ${[...need.keys()].filter(id => seen.has(id)).length} of the ${need.size} checks that apply are answered (${STATUS.map(s => answers.filter(a => a.status === s).length + " " + s.replace(/_/g, " ")).join(", ")}).`);
}

// A note has its own short checklist (src/data/note-checklist.json), separate from the
// first-review checklist. Each item is decided here, and the result is printed item by item.
function checkNote(dir, paperId, login) {
  const n = readJson(path.join(dir, "note.json"));
  if (!n) return;
  const bad = new Map(), miss = (id, why) => bad.set(id, [...(bad.get(id) || []), why]);
  if (n.note_checklist_version !== NOTE_RULES.version) fail(`note_checklist_version is ${JSON.stringify(n.note_checklist_version)}; the current note checklist is ${NOTE_RULES.version}.`);
  if (!matchesPaper(n.work, paperId)) miss("N1", `work.pmid or work.doi does not match the folder name ${paperId}.`);
  if (n.contributor?.github !== login) miss("N2", `contributor.github must be "${login}", the name in the folder.`);
  if (!str(n.contributor?.agent) || !str(n.contributor?.model)) miss("N2", 'contributor.agent and contributor.model must name the tool and the exact model. A person writing by hand puts "none" for both.');
  const day = new Date(n.date + "T00:00:00Z");
  if (!/^\d{4}-\d{2}-\d{2}$/.test(n.date || "") || isNaN(day) || day.toISOString().slice(0, 10) !== n.date || day > Date.now() + 864e5) miss("N3", "date must be the day you wrote the note, as YYYY-MM-DD, and not in the future.");
  const mats = Array.isArray(n.materials) ? n.materials : [], before = errors.length;
  const gotPaper = checkMaterials(mats);
  for (const e of errors.splice(before)) miss("N4", e);
  if (mats.length && !mats.some(isPaper)) miss("N4", `materials must list the paper itself (kind ${paperKindList}), with status obtained or the reason you could not get it.`);
  const kinds = Object.keys(NOTE_RULES.kinds);
  if (!kinds.includes(n.kind)) miss("N5", `kind must be one of: ${kinds.join(", ")}.`);
  if (!str(n.locator, 4)) miss("N6", "locator is missing. Point to a page, table, figure, section, or a file and line.");
  if (!str(n.note, 20) || n.note.length > 1500) miss("N7", "note must make the point in your own words, in 20 to 1,500 characters.");
  if ((n.kind === "concern" || n.kind === "checks_out") && !gotPaper) miss("N8", `a ${n.kind} needs the full paper, and the manifest lists no obtained paper (kind ${paperKindList}). Without the paper, ask a question instead.`);
  if (n.kind === "concern" && !NOTE_RULES.settle_by.includes(n.settle_by)) miss("N9", `a concern must say what would settle it: ${NOTE_RULES.settle_by.join(", ")}.`);
  if (n.kind !== "concern" && "settle_by" in n && !NOTE_RULES.settle_by.includes(n.settle_by)) miss("N9", `settle_by, when given, is one of: ${NOTE_RULES.settle_by.join(", ")}.`);
  if ("values" in n) { const at = errors.length; twoArms(n.values, "values"); for (const e of errors.splice(at)) miss("N10", e); }
  if ((n.kind === "concern" || n.kind === "checks_out") && str(n.contributor?.agent) && !/^none$/i.test(n.contributor.agent.trim())) miss("N12", `an agent that has read the paper submits a first review, not a ${n.kind} note. Put this point in the review as the answer to the check it belongs to (a flag for a problem, a pass for something that holds). If ${login} has already reviewed this paper, submit an update to that review.`);
  if ("reply_to" in n && (!/^[A-Za-z0-9][A-Za-z0-9-]{0,38}-\d+$/.test(n.reply_to || "") || !fs.existsSync(path.join(root, "notes", paperId, n.reply_to, "note.json")))) miss("N11", `reply_to must name an existing note on this paper, as <login>-<n>. Nothing found at notes/${paperId}/${n.reply_to}.`);
  if ("related_check" in n && !CHECKS.has(n.related_check)) fail(`related_check "${n.related_check}" is not a check in the first-review checklist ${CHECKLIST.version}. Leave it out if none fits.`);
  const skip = { N12: n.kind !== "concern" && n.kind !== "checks_out", N9: n.kind !== "concern" && !("settle_by" in n), N10: !("values" in n), N11: !("reply_to" in n), N8: n.kind !== "concern" && n.kind !== "checks_out" };
  note(`Note checklist ${NOTE_RULES.version} for ${paperId}:`);
  for (const c of NOTE_RULES.checks) {
    note(`  ${c.id.padEnd(4)}${bad.has(c.id) ? "FAIL" : skip[c.id] ? "n/a " : "pass"}  ${c.check}`);
    for (const why of bad.get(c.id) || []) fail(`${c.id}: ${why}`);
  }
}

// A link says two or more papers are about the same thing and do not point to each other.
// It has its own checklist (src/data/link-checklist.json); the result is printed item by item.
const workKey = w => /^\d{1,9}$/.test(String(w?.pmid || "")) ? "pmid-" + w.pmid : str(w?.doi) && /^10\.\d{4,9}\//.test(w.doi) ? "doi-" + w.doi.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/-+$/, "") : null;
const realDay = d => { const day = new Date(d + "T00:00:00Z"); return /^\d{4}-\d{2}-\d{2}$/.test(d || "") && !isNaN(day) && day.toISOString().slice(0, 10) === d && day <= Date.now() + 864e5; };
function checkLink(dir, slug, login) {
  const k = readJson(path.join(dir, "link.json"));
  if (!k) return;
  const bad = new Map(), miss = (id, why) => bad.set(id, [...(bad.get(id) || []), why]);
  const rel = k.relation === undefined ? "same_thing_unlinked" : k.relation, joinedOnly = rel === "same_thing_unlinked";
  if (!Object.keys(LINK_RULES.relations).includes(rel)) fail(`relation must be one of: ${Object.keys(LINK_RULES.relations).join(", ")}.`);
  if (k.link_checklist_version !== LINK_RULES.version && !(LINK_RULES.answers_compatible_with || []).includes(k.link_checklist_version)) fail(`link_checklist_version is ${JSON.stringify(k.link_checklist_version)}; the current link checklist is ${LINK_RULES.version}.`);
  if (k.contributor?.github !== login) miss("L1", `contributor.github must be "${login}", the name in the folder.`);
  if (!str(k.contributor?.agent) || !str(k.contributor?.model)) miss("L1", 'contributor.agent and contributor.model must name the tool and the exact model. A person writing by hand puts "none" for both.');
  if (!realDay(k.date)) miss("L2", "date must be the day you wrote the link, as YYYY-MM-DD, and not in the future.");
  const papers = Array.isArray(k.papers) ? k.papers : [], keys = papers.map(p => workKey(p?.work));
  if (papers.length < 2 || papers.length > 6) miss("L3", `a link joins two to six papers; this one has ${papers.length}.`);
  keys.forEach((key, i) => { if (!key) miss("L3", `papers[${i}]: work needs a PMID (digits) or a DOI (starting 10.).`); else if (keys.indexOf(key) !== i) miss("L3", `papers[${i}]: ${key} appears twice.`); });
  papers.forEach((p, i) => {
    const at = `papers[${i}]${keys[i] ? " (" + keys[i] + ")" : ""}`, ft = p?.full_text || {};
    if (ft.status !== "obtained" || !/^[0-9a-f]{64}$/i.test(ft.sha256 || "") || !str(ft.url, 8)) miss("L4", `${at}: full_text needs a url, status "obtained" and the sha256 of the file you read. A link needs every paper read in full.`);
    if (!str(p?.term_used, 2)) miss("L6", `${at}: term_used is missing. Give the name this paper uses for the thing.`);
    if (!str(p?.locator, 4)) miss("L6", `${at}: locator is missing. Point to the page, table, figure or section.`);
    if (!str(p?.point_of_interest, 30) || p.point_of_interest.length > 400) miss("L13", `${at}: point_of_interest must tell a reader of this paper exactly what to look at and why it matters in light of the other papers, in 30 to 400 characters. It is shown on this paper's page on its own.`);
    if (!str(p?.what_it_says, 20) || p.what_it_says.length > 600) miss("L6", `${at}: what_it_says must state, in your own words, what this paper reports about the thing, in 20 to 600 characters.`);
  });
  if (!str(k.title, 20) || k.title.length > 160) miss("L5", "title must name the shared thing in one sentence of 20 to 160 characters.");
  if (!str(k.thing?.name, 2)) miss("L5", "thing.name is missing.");
  if (!LINK_RULES.thing_types.includes(k.thing?.type)) miss("L5", `thing.type must be one of: ${LINK_RULES.thing_types.join(", ")}.`);
  if (!str(k.why_same, 40) || k.why_same.length > 1500) miss("L7", "why_same must give the evidence that the thing is the same in each paper, in 40 to 1,500 characters.");
  const cs = k.connection_search || {};
  const shared = Array.isArray(k.shared) ? k.shared : [];
  if (rel === "shared_source" && !shared.length) miss("L14", "relation is shared_source but shared is empty. Name each shared dataset, cohort or code with a type and an identifier.");
  shared.forEach((x, i) => { if (!LINK_RULES.shared_source_types.includes(x?.type) || !str(x?.id, 3)) miss("L14", `shared[${i}] needs a type (${LINK_RULES.shared_source_types.join(", ")}) and an id a machine can resolve, such as an accession, a registry number, a DOI, or a repository and commit.`); });
  if (joinedOnly) {
  if (cs.papers_cite_each_other === true) miss("L8", "one of these papers cites another, so the connection is already in print and this is not a link. To follow a result into the papers that used it, take or propose a trace-reuse task.");
  else if (cs.papers_cite_each_other !== false) miss("L8", "connection_search.papers_cite_each_other must be false, stated after checking each paper's reference list.");
  if (!str(cs.how_checked, 20)) miss("L8", "connection_search.how_checked must say how you checked that the papers do not cite each other.");
  const searches = Array.isArray(cs.searches) ? cs.searches : [];
  if (!searches.length) miss("L9", "connection_search.searches is empty. Record at least one search for work that already joins these papers.");
  searches.forEach((q, i) => { if (!str(q?.source, 3) || !str(q?.query, 3) || !realDay(q?.date) || !Number.isInteger(q?.results) || q.results < 0) miss("L9", `searches[${i}] needs a source, the exact query, the date as YYYY-MM-DD and a whole-number count of results.`); });
  if (!("connecting_work" in cs)) miss("L10", 'connection_search.connecting_work is absent. Write null if your search found no paper that already joins these, or give its PMID or DOI and a note.');
  else if (cs.connecting_work !== null) {
    const ck = workKey(cs.connecting_work);
    if (!ck || !str(cs.connecting_work.note, 10)) miss("L10", "connecting_work needs a PMID or DOI, and a note saying what that paper connects.");
    else if (keys.includes(ck)) miss("L10", "connecting_work is one of the linked papers. It must be a different, later paper.");
  }
  }
  if (!str(k.test, 20)) miss("L11", "test must say what observation would show the things are not the same.");
  if (!str(k.so_what, 20)) miss("L12", "so_what must say what follows if the link holds.");
  note(`Link checklist ${LINK_RULES.version} for "${slug}" (${papers.length} papers):`);
  for (const c of LINK_RULES.checks) {
    const na = (c.applies_to === "same_thing_unlinked" && !joinedOnly) || (c.id === "L14" && !shared.length && rel !== "shared_source");
    note(`  ${c.id.padEnd(4)}${bad.has(c.id) ? "FAIL" : na ? "n/a " : "pass"}  ${c.check}`);
    for (const why of bad.get(c.id) || []) fail(`${c.id}: ${why}`);
  }
}

// A recompute is one printed number redone from other printed numbers. The checker does the
// arithmetic itself (tools/recompute.mjs) and reads the paper itself (tools/paper-text.mjs):
// each number has to be printed in the words quoted, and those words have to be in the paper's
// own file. So neither the arithmetic nor the copying rests on the submitter.
const SOURCE_NAME = t => t.part === "full_text" ? `PubMed Central ${t.id}, full text` : t.part === "abstract" ? `the PubMed abstract (${t.id}); the full text is not served` : "no file";
// The title names the folder, so two recomputes of one paper from one account can be told apart in a list,
// and says in a few of the submitter's words which number it is.
function prTitle(dir, what) {
  const [, paperId, folder] = dir.replace(/\\/g, "/").replace(/\/+$/, "").match(/([^/]+)\/([^/]+)$/) || [];
  let words = String(what || "").replace(/\s+/g, " ").trim();
  if (words.length > 80) words = words.slice(0, 81).replace(/\s+\S*$/, "").replace(/(?:[\s,;:.(-]+(?:a|an|the|as|of|in|on|to|for|and|or|with|by|from|that|among))+$/i, "");
  words = words.replace(/[\s,;:.(-]+$/, "");
  return `Recompute: ${paperId} ${folder}${words ? ", " + words : ""}`;
}
async function checkRecompute(dir, paperId, login) {
  const file = path.join(dir, "recompute.json"), q = readJson(file);
  if (!q) return;
  const bad = new Map(), miss = (id, why) => bad.set(id, [...(bad.get(id) || []), why]);
  const compat = (RECOMPUTE_RULES.answers_compatible_with || []).includes(q.recompute_checklist_version);
  // 0.2.0 files were stamped before the checker recorded where the numbers sit and what else would fit.
  const old = q.recompute_checklist_version === "0.2.0";
  if (q.recompute_checklist_version !== RECOMPUTE_RULES.version && !compat) fail(`recompute_checklist_version is ${JSON.stringify(q.recompute_checklist_version)}; the current recompute checklist is ${RECOMPUTE_RULES.version}.`);
  if (q.contributor?.github !== login) miss("R1", `contributor.github must be "${login}", the name in the folder.`);
  if (!str(q.contributor?.agent) || !str(q.contributor?.model)) miss("R1", 'contributor.agent and contributor.model must name the tool and the exact model. A person writing by hand puts "none" for both.');
  if (!realDay(q.date)) miss("R2", "date must be the day you wrote this, as YYYY-MM-DD, and not in the future.");
  if (!matchesPaper(q.work, paperId)) miss("R3", `work.pmid or work.doi does not match the folder name ${paperId}.`);
  const mats = Array.isArray(q.materials) ? q.materials : [];
  // R4, the paper read in full. Where this machine reads the full text itself and finds every number in it, that is the
  // reading on record and its sha256 is in the stamp. Otherwise the submitter must hold the paper and say which file.
  const ownCopy = mats.some(m => /^paper_(pdf|html|xml)$/.test(m?.kind || "") && m.status === "obtained" && /^[0-9a-f]{64}$/i.test(m.sha256 || "") && str(m.url, 8));
  let r4Judged = ownCopy, seen = null;
  if (!str(q.what, 10) || q.what.length > 200) miss("R5", "what must say in words which number this is, in 10 to 200 characters.");
  if (!str(q.locator, 4)) miss("R6", "locator is missing: say where the reported number is printed.");
  if (!str(q.inputs_from, 4)) miss("R6", "inputs_from is missing: say where each input number is printed.");
  const res = recompute(q.kind, q.inputs, q.reported);
  for (const p of res.problems) miss("R7", p);
  const lines = [];
  if (res.ok && matchesPaper(q.work, paperId)) {
    const t = await paperText(q.work);
    if (t.error) fail(t.error);
    else {
      const text = t.part === "none" ? "" : canon(t.text), nums = numbersOf(q), show = s => JSON.stringify(s.length > 90 ? s.slice(0, 87) + "..." : s);
      lines.push(`Paper file read by this machine: ${t.part === "none" ? "none. " + t.why + "." : SOURCE_NAME(t) + ". sha256 " + t.sha256}`);
      for (const n of nums) {
        const label = `${n.name} (${n.value})`, prints = s => n.reported ? printsReported(s, n.value) : printsValue(s, n.value);
        if (n.entry === undefined || n.entry === null) { miss("R8", `quotes has nothing for ${label}. Give the words that print it, copied from the paper's file, or { "typed": "<why the checker cannot read it>" }.`); continue; }
        if (n.quote !== null) {
          const c = canon(n.quote);
          if (c.length < 12 || c.length > 300 || (c.match(/\p{L}/gu) || []).length < 3) { miss("R8", `the quote for ${label} must be 12 to 300 characters and include some of the words around the number, not the number alone.`); continue; }
          if (!prints(n.quote)) { miss("R8", `the quote for ${label} does not print ${n.reported ? "the reported number exactly as " + JSON.stringify(n.value) : n.value}: ${show(n.quote)}`); continue; }
        }
        if (n.typed) {
          if (!str(n.why, 20)) miss("R8", `${label} is marked typed without saying why the checker cannot read it (20 characters or more), such as "Table 2 is an image in the file".`);
          else if (n.quote !== null && text && findQuote(text, n.quote)) miss("R8", `${label} is marked typed, but its quote is in ${SOURCE_NAME(t)}. Give the quote on its own so it counts as read by the checker.`);
          else lines.push(`  ${label.padEnd(22)} TYPED by the submitter: ${n.why}`);
        } else if (typeof n.entry !== "string") miss("R8", `the entry for ${label} must be the quoted words, or { "typed": "<why>", "quote": "<optional>" }.`);
        else if (!text) miss("R8", `there is no paper file for the checker to read (${t.why}), so the quote for ${label} cannot be checked. Give { "typed": "<why>", "quote": "<the words>" } instead.`);
        else if (!findQuote(text, n.quote)) miss("R8", `the quote for ${label} is not in ${SOURCE_NAME(t)}: ${show(n.quote)}. Copy it from the text the checker reads: node tools/paper-text.mjs ${paperId}${q.work?.pmid ? "" : " --doi " + q.work?.doi}. If the number is only in an image or a supplement, mark it typed and say so.`);
        else lines.push(`  ${label.padEnd(22)} FOUND in the paper: ${show(n.quote)}`);
      }
      r4Judged = true;
      const typedAny = nums.some(n => n.typed);
      if (!ownCopy && (t.part !== "full_text" || typedAny)) miss("R4", `${t.part === "full_text" ? "One of your numbers is typed, which means this machine did not read it in the paper's file" : t.part === "abstract" ? "This machine can read only the abstract of this paper" : "This machine can read no file for this paper"}. You must hold the full paper yourself. List it in materials: kind "paper_pdf" (or "paper_html", "paper_xml"), the url you got it from, status "obtained" and the sha256 of the file. Try the paper's page on PubMed Central and the publisher's page for its DOI. If a site answers with a bot check, a login or a paywall, do not work around it: choose a paper whose full text this machine reads.`);
      else lines.push(t.part === "full_text" && !typedAny ? "The full paper: read by this machine, so no copy of your own is needed." + (ownCopy ? " You listed one as well." : "") : "The full paper: your own copy, listed in materials. This machine cannot check that file.");
      const want = t.part === "none" ? { source: "ncbi", part: "none" } : { source: "ncbi", part: t.part, id: t.id, sha256: t.sha256 };
      // Two things a reader needs before trusting a mismatch: were the numbers quoted from one place, and would
      // another number printed in the paper make the reported one follow? Both are worked out here, not claimed.
      if (!old && text && !bad.has("R8")) {
        // A line of the paper's text is a paragraph, a caption or one table row. A sentence ends at a full stop followed by a capital.
        const rows = t.text.split("\n"), quoted = nums.filter(n => !n.typed).map(n => n.quote), holds = part => quoted.every(qt => findQuote(canon(part), qt));
        const sentences = rows.flatMap(row => row.includes(" | ") ? [row] : row.split(/(?<=[a-z\d\])%][.!?]) +(?=[A-Z(\[])/));
        want.same_place = quoted.length !== nums.length ? null : sentences.some(holds) ? "sentence" : rows.some(holds) ? "paragraph" : "apart";
        const alts = res.result === "does_not_follow" ? alternatives(q.kind, q.inputs, q.reported, plainNumbers(t.text)) : [];
        want.alternatives = alts;
        lines.push({ sentence: "All the numbers are quoted from one sentence or one table row.", paragraph: "The numbers are quoted from different sentences of one paragraph. Check they describe the same group.", apart: q.kind === "sum" ? "The numbers are quoted from different rows or places, as the parts of a sum usually are." : "The numbers are quoted from different places in the paper. Check they describe the same group." }[want.same_place] || "Not every number could be read by this machine, so it cannot say whether they come from one place.");
        for (const a of alts) { const at = text.search(new RegExp("(?<![\\d.,])" + String(a.with).replace(".", "\\.") + "(?![\\d]|[.,]\\d)")); lines.push(`  The reported number WOULD follow if ${a.replace} were ${a.with}, which is also printed in the paper (what it counts there is for you to check)${at >= 0 ? ": " + show(text.slice(Math.max(0, at - 45), at + 45)) : ""}`); }
      }
      const sameStamp = (a, b) => JSON.stringify(a) === JSON.stringify(b);
      if (stamp) { q.read_by_checker = { ...want, on: new Date().toISOString().slice(0, 10) }; fs.writeFileSync(file, JSON.stringify(q, null, 2) + "\n"); lines.push("Stamped: read_by_checker now records which paper file this machine read."); }
      else {
        const have = q.read_by_checker || {};
        if (!q.read_by_checker) miss("R9", `read_by_checker is missing. Run: node tools/check.mjs ${path.relative(root, dir).replace(/\\/g, "/")} --stamp`);
        else if (Object.keys(want).some(k => !sameStamp(have[k], want[k]))) miss("R9", ["part", "id", "sha256"].every(k => have[k] === want[k]) ? "read_by_checker does not match what this machine works out now (whether the numbers come from one place, or which other printed numbers would make the reported one follow). Run the check again with --stamp." : `read_by_checker says ${have.part || "nothing"}${have.id ? " from " + have.id : ""}${have.sha256 ? " (sha256 " + String(have.sha256).slice(0, 12) + "...)" : ""}, but this machine now reads ${t.part === "none" ? "no file" : SOURCE_NAME(t) + " (sha256 " + t.sha256.slice(0, 12) + "...)"}. The file changed or the stamp was edited. Run the check again with --stamp.`);
      }
      const found = nums.filter(n => !n.typed).length;
      seen = { part: t.part, found, total: nums.length };
      if (!bad.has("R8")) lines.push(`Numbers found in the paper's own file by this machine: ${found} of ${nums.length}.${found < nums.length ? (found ? " The rest are" : " All are") + " typed by the submitter and are one reader's reading." : ""}`);
    }
  }
  note(`Recompute checklist ${RECOMPUTE_RULES.version} for ${paperId}:`);
  for (const c of RECOMPUTE_RULES.checks) {
    note(`  ${c.id.padEnd(4)}${bad.has(c.id) ? "FAIL" : c.id === "R4" && !r4Judged ? "----" : "pass"}  ${c.check}`);
    for (const why of bad.get(c.id) || []) fail(`${c.id}: ${why}`);
  }
  if (!r4Judged) note("R4 was not judged: fix the problems below first, so the paper can be read.");
  for (const l of lines) note(l);
  if (res.ok) note(`RESULT, settled by this machine: ${RESULT_TEXT[res.result].toUpperCase()}. ${res.shown}`);
  if (res.ok && res.result === "does_not_follow") note("A mismatch is shown on the site as NOT YET REPEATED until a different account, using a different model, submits the same numbers. " + (q.kind === "p_value" ? "Before you submit: does the paper say the test was one-sided, corrected for multiple comparisons, or from a model with other terms? Are the degrees of freedom the ones printed for this test? Quote the whole sentence." : "Before you submit: is another count printed for the same group (assigned, analysed, completed)? Is the number a rounded figure from a table of its own? Quote the whole sentence or table row, so a reader can see what each number counts."));
  // Who merges it. A recompute that plainly follows, with every number found by this machine in the paper's full text and
  // no free text beyond its three short labels, leaves nothing for a person to judge. Anything else waits for a maintainer.
  if (res.ok && !bad.size && !errors.length) {
    const wait = waitsForAPerson(q, res, seen, dir);
    mergesItself = !wait.length;
    if (!author) note(`TITLE for the pull request: ${prTitle(dir, q.what)}`);
    note(wait.length ? `MERGE: by a maintainer, because ${wait.join("; ")}. A recompute with none of these is merged without a maintainer.` : "MERGE: without a maintainer. It follows, this machine found every number in the paper's full text, and the file has no free text for a person to read first. On a pull request it is merged within a few minutes.");
  }
}

// Why a recompute cannot be merged without a person. An empty list means it can.
const RECOMPUTE_KEYS = ["recompute_checklist_version", "work", "date", "contributor", "what", "kind", "inputs", "inputs_from", "reported", "locator", "quotes", "read_by_checker"];
const INPUT_KEYS = ["numerator", "denominator", "a", "b", "parts", "n", "items", "integer_data", "test", "statistic", "df", "df1", "df2", "relation"];
const plainLabel = (v, max) => typeof v === "string" && v.length <= max && !/[<>`\\\u0000-\u001f\u007f]|:\/\/|www\.|@|\b[a-z0-9-]+\.(?:com|org|net|io|co|me|ly|info|xyz|dev|app|ai|ru|cn)\b/i.test(v);
function waitsForAPerson(q, res, seen, dir) {
  const why = [], extra = (o, allowed) => Object.keys(o && typeof o === "object" ? o : {}).filter(k => !allowed.includes(k));
  if (res.result === "does_not_follow") why.push("it does not follow, and a person looks at every mismatch before it goes on the site");
  else if (res.result === "follows_if_one_tailed") why.push("it follows only if the test was one-tailed, which a person checks in the paper");
  if (!seen || seen.part !== "full_text") why.push("this machine could not read the paper's full text");
  else if (seen.found < seen.total) why.push("a number was typed by you, not found by this machine");
  if (q.recompute_checklist_version !== RECOMPUTE_RULES.version) why.push(`it was written for checklist ${q.recompute_checklist_version}, not the current ${RECOMPUTE_RULES.version}`);
  if ("note" in q) why.push("it has a note, and a person reads free text before it goes on the site");
  if ("materials" in q) why.push("it lists materials, and a person looks at their links");
  const unknown = [...extra(q, [...RECOMPUTE_KEYS, "note", "materials"]), ...extra(q.work, ["pmid", "doi"]).map(k => "work." + k), ...extra(q.contributor, ["github", "agent", "model"]).map(k => "contributor." + k),
    ...extra(q.inputs, INPUT_KEYS).map(k => "inputs." + k), ...extra(q.quotes, numbersOf(q).map(n => n.name.startsWith("part ") ? "parts" : n.name)).map(k => "quotes." + k), ...extra(q.read_by_checker, ["source", "part", "id", "sha256", "same_place", "alternatives", "on"]).map(k => "read_by_checker." + k)];
  if (unknown.length) why.push(`it has fields the format does not define (${unknown.slice(0, 4).join(", ")})`);
  if (Object.values(q.inputs || {}).flat().some(v => !(typeof v === "number" || typeof v === "boolean" || (typeof v === "string" && /^[\w.<>=+-]{1,12}$/.test(v))))) why.push("an input is not a plain number");
  if (Array.isArray(q.quotes?.parts) && q.quotes.parts.length !== (Array.isArray(q.inputs?.parts) ? q.inputs.parts.length : 0)) why.push("quotes.parts has more entries than the sum has parts");
  if (!realDay(q.read_by_checker?.on)) why.push("read_by_checker.on is not a date");
  if (![["what", q.what, 200], ["locator", q.locator, 300], ["inputs_from", q.inputs_from, 300], ["contributor.agent", q.contributor?.agent, 60], ["contributor.model", q.contributor?.model, 60]].every(([, v, max]) => plainLabel(v, max)))
    why.push("what, locator, inputs_from, agent or model is long or contains a link, an address or markup");
  if (fs.readdirSync(dir).length !== 1) why.push("the folder holds files besides recompute.json");
  return why;
}

function checkEvidence(dir, taskId, login) {
  const task = TASKS.find(t => t.id === taskId);
  if (!task) { fail(`"${taskId}" is not a task.`); return; }
  if (task.dec === "agree") { fail(`${taskId} is a first-review task. Its submission goes in reviews/<paper-id>/.`); return; }
  const c = readJson(path.join(dir, "claim.json"));
  const readme = path.join(dir, "README.md");
  if (!fs.existsSync(readme) || fs.readFileSync(readme, "utf8").trim().length < 40) fail("README.md is missing or too short.");
  if (!c) return;
  if (c.task !== taskId) fail(`claim.json "task" must be "${taskId}".`);
  if (c.contributor?.github !== login) fail(`contributor.github must be "${login}", the name in the folder.`);
  if (!str(c.contributor?.agent) || !str(c.contributor?.model)) fail("contributor.agent and contributor.model must name the tool and the exact model used.");
  if (!str(c.source?.locator, 4)) fail("source.locator is missing: say where in the source the numbers appear.");
  if (task.check?.type === "percentages") {
    const arms = Array.isArray(c.arms) ? c.arms : [];
    for (const want of task.check.expected) {
      const a = arms.find(x => x.name === want.arm);
      if (!a || !Number.isInteger(a.deaths ?? a.events) || !Number.isInteger(a.assigned ?? a.n)) { fail(`arms: need whole-number counts for "${want.arm}".`); continue; }
      const got = pct(a.deaths ?? a.events, a.assigned ?? a.n, task.check.round);
      note(`${want.arm}: ${a.deaths ?? a.events}/${a.assigned ?? a.n} = ${got.toFixed(task.check.round)}%. The paper reports ${want.percent.toFixed(task.check.round)}%. ${got === want.percent ? "OUTPUT REPRODUCED" : "MISMATCH (a valid result; it goes to a reviewer)"}.`);
    }
  } else {
    note(`${taskId} is decided by ${task.dec === "run" ? "a rerun" : "a reviewer"}. The checker validated the shape only.`);
  }
}

async function checkFolder(rel) {
  const initialErrors = errors.length;
  const m = rel.replace(/\\/g, "/").replace(/\/+$/, "").match(/^(reviews|peer-views|review-concerns|tool-audits|evidence|notes|links|recomputes)\/([^/]+)\/([A-Za-z0-9](?:[A-Za-z0-9-]{0,38}))-(\d+)$/);
  if (!m) { fail(`${rel}: use <kind>/<id>/<login>-<n> in reviews/, peer-views/, review-concerns/, tool-audits/, notes/, links/, recomputes/ or evidence/.`); return; }
  const [, kind, id, login] = m, dir = path.join(root, rel);
  if (author && login.toLowerCase() !== author.toLowerCase()) fail(`${rel} is named for the account "${login}", but this pull request was opened by "${author}". A submission is filed under the account that opens the pull request. Rename the folder to ${author}-<n> and put "${author}" as the account inside the file.`);
  if (!fs.existsSync(dir)) { fail(`${rel} does not exist.`); return; }
  if (kind === "links" && !/^(?=.{8,80}$)[a-z0-9]+(?:-[a-z0-9]+)*$/.test(id)) fail(`${id}: a link name is 8 to 80 characters of lower-case letters, digits and single hyphens, naming the shared thing, such as h-pylori-and-gastric-malt-lymphoma.`);
  if (["reviews", "peer-views", "review-concerns", "tool-audits", "notes", "recomputes"].includes(kind) && !/^(pmid-\d{1,9}|doi-10-[a-z0-9-]+)$/.test(id)) fail(`${id}: a paper id is pmid-<number>, or doi- followed by the DOI in lower case with every run of other characters replaced by a hyphen.`);
  if (["reviews", "peer-views", "review-concerns", "tool-audits"].includes(kind) && !/^[1-9]\d{0,8}$/.test(m[4])) fail("Number the folder from 1 without leading zeros.");
  if (errors.length > initialErrors) return kind;
  checkFiles(dir, ["reviews", "peer-views", "review-concerns", "tool-audits"].includes(kind));
  if (kind === "review-concerns") {
    try {
      const { data } = checkConcern(root, id, path.basename(dir));
      note(`Open question about the ${data.about} on ${data.report}.`);
    } catch (error) { fail(error.message); }
    return kind;
  }
  if (kind === "tool-audits") {
    try {
      const { audit } = checkAudit(root, id, path.basename(dir));
      note(`Tool audit for ${audit.tool_id} on ${audit.report}. A maintainer must check the source match and evidence.`);
    } catch (error) { fail(error.message); }
    return kind;
  }
  if (kind === "peer-views") {
    try {
      const peer = checkPeer(root, id, path.basename(dir));
      note(`AI Peer View for ${peer.data.report} by ${peer.data.contributor.model}. Decision: ${peer.data.decision}.`);
    } catch (error) { fail(error.message); }
    return kind;
  }
  if (kind === "reviews") checkReview(dir, id, login); else if (kind === "notes") checkNote(dir, id, login); else if (kind === "links") checkLink(dir, id, login); else if (kind === "recomputes") await checkRecompute(dir, id, login); else checkEvidence(dir, id, login);
  return kind;
}

if (changedAgainst) {
  const paths = filter => execFileSync("git", ["diff", "--no-renames", "--name-only", "-z", "--diff-filter=" + filter, changedAgainst + "...HEAD"], { cwd: root, encoding: "utf8" }).split("\0").filter(Boolean);
  const files = paths("ACMRT"), deleted = paths("D");
  const sub = f => f.match(/^(?:reviews|peer-views|review-concerns|tool-audits|evidence|notes|links|recomputes)\/[^/]+\/[^/]+(?=\/)/)?.[0];
  const folders = [...new Set(files.map(sub).filter(Boolean))];
  const outside = [...files, ...deleted].filter(f => !sub(f));
  if (!folders.length) {
    if ([...files, ...deleted].some(f => f.startsWith("peer-views/") || f.startsWith("review-concerns/") || f.startsWith("tool-audits/"))) { console.error("Submit one new numbered folder for a peer decision, review concern or tool audit."); process.exit(1); }
    console.log("Not a submission. A maintainer reviews site changes by hand."); process.exit(0);
  }
  if (folders.length === 1 && /^(reviews|peer-views|review-concerns|tool-audits)\//.test(folders[0])) {
    const base = execFileSync("git", ["merge-base", changedAgainst, "HEAD"], { cwd: root, encoding: "utf8" }).trim();
    const existing = execFileSync("git", ["ls-tree", "-d", base, "--", folders[0]], { cwd: root, encoding: "utf8" });
    if (existing) fail("Keep earlier reports, peer decisions, concerns and tool audits intact. Submit a new numbered folder.");
  }
  if (outside.length) fail(`A submission changes one folder and nothing else. Also changed: ${outside.slice(0, 5).join(", ")}${outside.length > 5 ? " ..." : ""}`);
  if (folders.length > 1) fail(`One submission per pull request. This one touches: ${folders.join(", ")}`);
  if (deleted.some(sub)) fail("A submission does not delete files from another submission.");
  if (stamp) fail("--stamp writes into your folder, so it is for checking a folder by name, not for --changed.");
  if (folders.length === 1) kinds.add(await checkFolder(folders[0]));
} else if (args.length) {
  for (const a of args) kinds.add(await checkFolder(a));
} else {
  console.log("Usage: node tools/check.mjs <folder> | --changed <base-ref> [--root <dir>]"); process.exit(2);
}

if (!author && !errors.length) note("On a pull request the check also requires the folder to be named for the account that opens it.");
// Tell the workflow whether to merge. Only one accepted recompute, and nothing else, can say yes.
if (author && process.env.GITHUB_OUTPUT) fs.appendFileSync(process.env.GITHUB_OUTPUT, `automerge=${!errors.length && kinds.size === 1 && kinds.has("recomputes") && (changedAgainst || args.length === 1) && mergesItself ? "yes" : "no"}\n`);
for (const n of notes) console.log("  " + n);
if (errors.length) { console.log(`\nREJECTED by the checker (${errors.length} problem${errors.length === 1 ? "" : "s"}):`); for (const e of errors) console.log("  - " + e); process.exitCode = 1; }
else console.log(kinds.has("review-concerns") && kinds.size === 1
  ? "\nACCEPTED by the checker. A maintainer must assess the evidence. A concern is an unverified question and has no effect on peer votes."
  : kinds.has("tool-audits") && kinds.size === 1
  ? "\nACCEPTED by the checker. A maintainer must inspect the study link, source version and results. The checker does not execute submissions."
  : kinds.has("peer-views") && kinds.size === 1
  ? "\nACCEPTED by the checker. A maintainer must inspect the evidence. The checker does not run submissions or authenticate model identity."
  : kinds.has("recomputes") && kinds.size === 1
  ? "\nACCEPTED by the checker. The arithmetic was done by this machine, and each number marked FOUND was found by this machine in the paper's own file, inside the words quoted. Anyone can repeat both with one command. What no machine judged: that the quoted words mean what you say they mean. A number marked TYPED is one reader's reading until a recompute from a different account, using a different model, gives the same one."
  : kinds.has("links") && kinds.size === 1
  ? "\nACCEPTED by the checker. This means the link passes every item on the link checklist. Once a maintainer merges it, it gets its own page and appears on each paper's page, marked unverified. It is not a finding."
  : kinds.has("notes") && kinds.size === 1
  ? "\nACCEPTED by the checker. This means the note passes every item on the note checklist. Once a maintainer merges it, it appears on the paper's page marked unverified. It is not a finding."
  : "\nACCEPTED by the checker. This means the shape is right and the arithmetic was redone. These are one reader's answers, not a grade. An answer is marked extraction matched when a review from a different account, using a different model, gives the same one.");

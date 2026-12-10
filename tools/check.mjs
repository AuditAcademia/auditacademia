// The submission checker. It decides only what a machine can decide: that a submission
// has the required shape, that every answer points somewhere, and that the arithmetic
// is right. It never judges whether a study is good.
//
//   node tools/check.mjs reviews/pmid-2473403/yourlogin-1      check one folder
//   node tools/check.mjs --changed origin/main                 check what a branch changed
//   node tools/check.mjs --root ../pr --changed origin/main    rules from here, files from there
//
// Exit code 0: accepted by the checker. 1: rejected, with reasons. No dependencies.
import fs from "node:fs";
import path from "node:path";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const rules = path.join(path.dirname(fileURLToPath(import.meta.url)), "..");
const args = process.argv.slice(2);
const opt = name => { const i = args.indexOf(name); return i < 0 ? null : args.splice(i, 2)[1]; };
const root = path.resolve(opt("--root") || rules);
const changedAgainst = opt("--changed");
const CHECKLIST = JSON.parse(fs.readFileSync(path.join(rules, "src/data/checklist.json"), "utf8"));
const TASKS = JSON.parse(fs.readFileSync(path.join(rules, "src/data/tasks.json"), "utf8"));
const CHECKS = new Map(CHECKLIST.blocks.flatMap(b => b.checks.map(c => [c.id, { ...c, block: b.id }])));
const BLOCKS = new Set(CHECKLIST.blocks.map(b => b.id));
const STATUS = Object.keys(CHECKLIST.status_values);
const MATERIAL_STATUS = ["obtained", "not_found", "paywalled", "access_controlled", "link_dead", "too_large"];
const OUTCOMES = Object.keys(CHECKLIST.materials.confirm_a_suspected_bug.outcomes);
const ALLOWED_EXT = new Set([".json", ".md", ".txt", ".csv", ".tsv", ".diff", ".patch", ".py", ".r", ".R", ".sh", ".yml", ".yaml", ".toml", ".ipynb"]);
const MAX_FILE = 1024 * 1024;

const errors = [], notes = [];
const fail = m => errors.push(m), note = m => notes.push(m);
const str = (v, min = 1) => typeof v === "string" && v.trim().length >= min;
const pct = (events, n, digits = 1) => Number((events / n * 100).toFixed(digits));

function walk(dir) { return fs.readdirSync(dir, { withFileTypes: true }).flatMap(e => e.isDirectory() ? walk(path.join(dir, e.name)) : [path.join(dir, e.name)]); }

function checkFiles(dir) {
  for (const f of walk(dir)) {
    const rel = path.relative(root, f).replace(/\\/g, "/"), ext = path.extname(f);
    if (!ALLOWED_EXT.has(ext)) fail(`${rel}: file type ${ext || "(none)"} is not accepted. Papers, supplements, data and images stay out of the repository; list them in the manifest instead.`);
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
  const a = pct(t.events, t.n), b = pct(c.events, c.n);
  note(`${where}: recomputed ${t.events}/${t.n} = ${a.toFixed(1)}% and ${c.events}/${c.n} = ${b.toFixed(1)}%. Difference ${(a - b).toFixed(1)} percentage points.`);
}

function checkReview(dir, paperId, login) {
  const r = readJson(path.join(dir, "review.json"));
  const readme = path.join(dir, "README.md");
  if (!fs.existsSync(readme) || fs.readFileSync(readme, "utf8").trim().length < 40) fail("README.md is missing or too short. Say in a few sentences what the study is and what you could not check.");
  if (!r) return;
  for (const k of ["verdict", "service_adds"]) if (k in r) fail(`review.json must not contain "${k}". The service computes that.`);
  if (r.checklist_version !== CHECKLIST.version) fail(`checklist_version is ${JSON.stringify(r.checklist_version)}; the current checklist is ${CHECKLIST.version}.`);
  if (!CHECKLIST.study_types.includes(r.study_type)) fail(`study_type must be one of: ${CHECKLIST.study_types.join(", ")}.`);
  const want = paperId.startsWith("pmid-") ? String(r.work?.pmid || "") === paperId.slice(5) : str(r.work?.doi) && "doi-" + r.work.doi.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/-+$/, "") === paperId;
  if (!want) fail(`work.pmid or work.doi does not match the folder name ${paperId}.`);
  if (r.reviewer?.github !== login) fail(`reviewer.github must be "${login}", the name in the folder.`);
  if (!str(r.reviewer?.agent) || !str(r.reviewer?.model)) fail("reviewer.agent and reviewer.model must name the tool and the exact model used.");

  // Materials: the manifest of what was read.
  const mats = Array.isArray(r.materials) ? r.materials : [];
  if (!mats.length) fail("materials is empty. List the paper, every supplement and each data or code item, even those you could not get.");
  for (const [i, m] of mats.entries()) {
    const at = `materials[${i}]`;
    if (!str(m.kind)) fail(`${at}: kind is missing.`);
    if (!MATERIAL_STATUS.includes(m.status)) fail(`${at}: status must be one of ${MATERIAL_STATUS.join(", ")}.`);
    if (!str(m.url, 8)) fail(`${at}: url is missing.`);
    if (m.status === "obtained" && !/^[0-9a-f]{64}$/i.test(m.sha256 || "") && !/^[0-9a-f]{7,40}$/i.test(m.commit || "")) fail(`${at}: an obtained item needs a sha256 of the file or the commit of the repository.`);
    if (m.kind === "code" && m.executed === true && !(Array.isArray(r.code_findings) && r.code_findings.length)) fail(`${at}: code was executed but there is no code_findings entry saying why and what happened.`);
  }
  const gotPaper = mats.some(m => m.kind === "paper_pdf" && m.status === "obtained");

  // First-principles pass.
  const fp = r.first_pass || {};
  for (const k of ["what_was_done", "must_be_true_for_claim", "expected_if_true", "expected_if_false", "strongest_alternative", "deciding_observation"]) if (!str(fp[k], 20)) fail(`first_pass.${k} is missing or too short to mean anything.`);
  if (!fp.headline_number_rebuilt || !str(fp.headline_number_rebuilt.from, 3) || !str(fp.headline_number_rebuilt.working, 3)) fail("first_pass.headline_number_rebuilt needs where the counts came from and the working.");

  // Answers.
  const answers = Array.isArray(r.answers) ? r.answers : [], seen = new Set();
  const na = { blocks: new Set(r.not_applicable?.blocks || []), checks: new Set(r.not_applicable?.checks || []) };
  for (const b of na.blocks) if (!BLOCKS.has(b)) fail(`not_applicable.blocks: "${b}" is not a block.`);
  for (const c of na.checks) if (!CHECKS.has(c)) fail(`not_applicable.checks: "${c}" is not a check.`);
  if (na.blocks.has("K")) fail("The kill questions cannot be marked not applicable as a block. Answer each one.");
  for (const [i, a] of answers.entries()) {
    const at = `answers[${i}]${a?.id ? " (" + a.id + ")" : ""}`;
    const def = CHECKS.get(a?.id);
    if (!def) { fail(`${at}: "${a?.id}" is not a check in checklist ${CHECKLIST.version}.`); continue; }
    if (seen.has(a.id)) fail(`${at}: answered twice.`); seen.add(a.id);
    if (!STATUS.includes(a.status)) { fail(`${at}: status must be one of ${STATUS.join(", ")}.`); continue; }
    if (a.status !== "not_applicable" && !str(a.locator, 4)) fail(`${at}: no locator. Every answer points to a page, table, figure, file line, or the sections read.`);
    if (a.status === "flag" && !["arithmetic", "rerun", "reviewer"].includes(a.settle_by)) fail(`${at}: a flag must say what would settle it: arithmetic, rerun or reviewer.`);
    if (a.status === "could_not_check" && !str(a.note, 10)) fail(`${at}: say what was missing.`);
    if ((a.id === "K5" || a.id === "7.1") && a.status === "pass") twoArms(a.values, at);
  }
  const k1 = answers.find(a => a.id === "K1");
  if (!gotPaper && k1 && k1.status === "pass") fail("K1 is pass but the manifest has no obtained paper_pdf.");
  const missing = [...CHECKS.values()].filter(c => c.core && !seen.has(c.id) && !na.checks.has(c.id) && !na.blocks.has(c.block)).map(c => c.id);
  if (gotPaper && missing.length) fail(`Required checks with no answer: ${missing.join(", ")}.`);
  if (!gotPaper && (!k1 || k1.status === "pass")) fail("Without the full paper, K1 must be answered flag or could_not_check, and the review stops there.");

  // Code findings.
  for (const [i, f] of (r.code_findings || []).entries()) {
    const at = `code_findings[${i}]`;
    if (!OUTCOMES.includes(f.outcome)) { fail(`${at}: outcome must be one of ${OUTCOMES.join(", ")}.`); continue; }
    if (!str(f.location, 3) || !str(f.suspicion, 20)) fail(`${at}: needs the file and line, and what looked wrong.`);
    if (f.outcome.startsWith("confirmed")) {
      for (const k of ["fix", "environment"]) if (!str(f[k]) || !fs.existsSync(path.join(dir, f[k]))) fail(`${at}: "${k}" must name a file in this folder.`);
      if (!Array.isArray(f.commands) || f.commands.length < 2) fail(`${at}: give the commands for the original and the fixed run.`);
      if (!str(f.minimal_input?.expected_from, 4)) fail(`${at}: say how the expected output was worked out independently.`);
    }
  }
  note(`Review of ${paperId}: ${answers.length} answers (${STATUS.map(s => answers.filter(a => a.status === s).length + " " + s.replace(/_/g, " ")).join(", ")}).`);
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

function checkFolder(rel) {
  const m = rel.replace(/\\/g, "/").replace(/\/+$/, "").match(/^(reviews|evidence)\/([^/]+)\/([A-Za-z0-9](?:[A-Za-z0-9-]{0,38}))-(\d+)$/);
  if (!m) { fail(`${rel}: a submission folder is reviews/<paper-id>/<login>-<n> or evidence/<task-id>/<login>-<n>.`); return; }
  const [, kind, id, login] = m, dir = path.join(root, rel);
  if (!fs.existsSync(dir)) { fail(`${rel} does not exist.`); return; }
  if (kind === "reviews" && !/^(pmid-\d{1,9}|doi-10-[a-z0-9-]+)$/.test(id)) fail(`${id}: a paper id is pmid-<number>, or doi- followed by the DOI in lower case with every run of other characters replaced by a hyphen.`);
  checkFiles(dir);
  if (kind === "reviews") checkReview(dir, id, login); else checkEvidence(dir, id, login);
}

if (changedAgainst) {
  const files = execFileSync("git", ["diff", "--name-only", "--diff-filter=ACMR", changedAgainst + "...HEAD"], { cwd: root, encoding: "utf8" }).split("\n").filter(Boolean);
  const deleted = execFileSync("git", ["diff", "--name-only", "--diff-filter=D", changedAgainst + "...HEAD"], { cwd: root, encoding: "utf8" }).split("\n").filter(Boolean);
  const sub = f => f.match(/^(?:reviews|evidence)\/[^/]+\/[^/]+(?=\/)/)?.[0];
  const folders = [...new Set(files.map(sub).filter(Boolean))];
  const outside = [...files, ...deleted].filter(f => !sub(f));
  if (!folders.length) { console.log("Not a submission: this pull request changes the site, not reviews/ or evidence/. A maintainer reviews it by hand."); process.exit(0); }
  if (outside.length) fail(`A submission changes one folder and nothing else. Also changed: ${outside.slice(0, 5).join(", ")}${outside.length > 5 ? " ..." : ""}`);
  if (folders.length > 1) fail(`One submission per pull request. This one touches: ${folders.join(", ")}`);
  if (deleted.some(sub)) fail("A submission does not delete files from another submission.");
  if (folders.length === 1) checkFolder(folders[0]);
} else if (args.length) {
  args.forEach(checkFolder);
} else {
  console.log("Usage: node tools/check.mjs <folder> | --changed <base-ref> [--root <dir>]"); process.exit(2);
}

for (const n of notes) console.log("  " + n);
if (errors.length) { console.log(`\nREJECTED by the checker (${errors.length} problem${errors.length === 1 ? "" : "s"}):`); for (const e of errors) console.log("  - " + e); process.exit(1); }
console.log("\nACCEPTED by the checker. This means the shape is right and the arithmetic was redone. It is not a finding yet: extracted facts need a second, independent submission that agrees, and judgments need a named reviewer.");

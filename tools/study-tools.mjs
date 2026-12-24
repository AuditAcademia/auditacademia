// Validate assertions and evidence. Never load submitted code as a module.
import fs from "node:fs";
import path from "node:path";
import { modelKey, reportInfo, workFiles } from "./peer-view.mjs";
import { checklistSince } from "./study-routing.mjs";

const read = file => JSON.parse(fs.readFileSync(new URL("../src/data/" + file, import.meta.url), "utf8"));
const studyChecklist = read("checklist.json");
const checklist = studyChecklist.study_tools;
export const auditRules = read("tool-checklist.json");
const historical = read("tool-references.json");
const value = (x, n = 1) => typeof x === "string" && x.trim().length >= n && !/^(?:<.*>|\.{2,}|tbd|n\/a|-+)$/i.test(x.trim());
const hash = x => typeof x === "string" && /^[0-9a-f]{64}$/i.test(x);
const present = x => Number.isFinite(x) || value(x);
export const publicUrl = x => {
  try {
    const u = new URL(x);
    return value(x) && ["https:", "http:"].includes(u.protocol) && !u.username && !u.password;
  } catch { return false; }
};

export function inventoryErrors(data, paperRead = true) {
  const inventory = data.study_tools, errors = [];
  if (!checklist.status.includes(inventory?.status) || !Array.isArray(inventory?.items) || !value(inventory?.checked, 10))
    return ["study_tools needs status, checked (where you looked) and an items array. See check 2.11."];
  const { items, status } = inventory;
  if ((status === "listed") !== !!items.length) errors.push("Use listed with one or more study_tools items. Otherwise leave items empty.");
  const answer = Array.isArray(data.answers) && data.answers.find(a => a?.id === checklist.check);
  const essayWithoutTools = data.study_type === "theory_perspective" &&
    Object.keys(studyChecklist.study_methods).every(key => data.study_methods?.[key] === false) &&
    status === "none_named" && !items.length && answer?.status === "not_applicable" && value(answer.note, 10);
  if (paperRead && !essayWithoutTools && (!answer || answer.status === "not_applicable" ||
      (status === "could_not_check" && answer.status !== "could_not_check") ||
      (status === "none_named" && !["not_reported", "flag"].includes(answer.status))))
    errors.push("Check 2.11 requires a tool inventory. Use not_reported or flag if no tool is named. " + checklist.exception);
  const seen = new Set(), names = new Map();
  for (const [i, tool] of items.entries()) {
    const at = "study_tools.items[" + i + "]";
    if (!value(tool?.id) || !/^(?=.{1,80}$)[a-z0-9]+(?:-[a-z0-9]+)*$/.test(tool.id)) { errors.push(at + " needs a lowercase tool id."); continue; }
    if (!value(tool.name) || !value(tool.version) || !value(tool.role, 5) || !value(tool.locator, 4))
      errors.push(at + " needs name, version (or not_reported), role and locator.");
    const key = tool.id + "@" + String(tool.version).toLowerCase().trim();
    if (seen.has(key) || (names.has(tool.id) && names.get(tool.id) !== tool.name)) errors.push(at + " duplicates a tool and version or reuses its id for another name.");
    seen.add(key); names.set(tool.id, tool.name);
    if (!checklist.source.includes(tool.source)) errors.push(at + " needs source from the checklist.");
    if ((["open_source", "public_code"].includes(tool.source) || tool.source_url !== undefined) && !publicUrl(tool.source_url))
      errors.push(at + " needs a public source_url.");
    if (tool.source === "open_source" && (!value(tool.license, 2) || /^(unknown|none|not_reported)$/i.test(tool.license)))
      errors.push(at + " needs the license for open source. Use public_code when the license is unknown.");
  }
  if (Array.isArray(data.materials) && data.materials.some(m => m?.kind === "code" && m.executed) && !items.length)
    errors.push("Identify the tool whose code was tested.");
  return errors;
}

export function inventoryOf(report, data) {
  if (data.study_tools || checklistSince(studyChecklist, data.checklist_version, checklist.required_since)) {
    const errors = inventoryErrors(data, data.answers.some(a => a.id === "K1" && a.status === "pass"));
    if (errors.length) throw Error(report + " " + errors.join(" "));
    return data.study_tools;
  }
  const items = historical[report] || [];
  return { status: items.length ? "partial" : "not_inventoried", items };
}

// Use the same test for findings in a full review and follow-up audits.
export function findingErrors(f, items, source, files) {
  const errors = [];
  const need = (ok, message) => { if (!ok) errors.push(message); };
  const tools = items.filter(t => t.id === f.tool_id && (f.study_version === undefined || t.version === f.study_version));
  need(tools.length === 1, "Match tool_id to one listed tool. Use study_version to disambiguate releases.");
  need(Object.hasOwn(auditRules.outcomes, f.outcome), "Choose an outcome from tool-checklist.json.");
  need(auditRules.version_match.includes(f.version_match) && value(f.version_evidence, 10), "Supply version_match and version_evidence.");
  for (const k of ["location", "suspicion", "could_affect", "result"]) need(value(f[k], k === "location" ? 4 : 10), "Explain " + k + ".");
  need(publicUrl(source?.url), "Give the code source URL or a code material with a URL.");
  if (f.outcome === "could_not_run") return errors;
  need(hash(source?.sha256) || (typeof source?.commit === "string" && /^(?:[0-9a-f]{40}|[0-9a-f]{64})$/i.test(source.commit)), "Pin the inspected code with a full commit or file sha256.");
  need(value(f.control, 10), "Describe an alternative explanation or a control and its result.");
  const input = f.minimal_input;
  need(present(input?.expected) && value(input?.expected_from, 4) && present(f.on_minimal_input?.original), "Provide expected, expected_from and observed original output.");
  if (!String(f.outcome).startsWith("confirmed_")) return errors;
  const file = name => files.find(x => x.name === name);
  need(file(f.fix) && file(f.environment) && f.fix !== f.environment, "Include the fix and environment in the submission folder.");
  need(hash(input?.sha256) && file(input?.file)?.sha256 === input.sha256, "Include the minimal input and its matching normalized SHA-256.");
  need(Array.isArray(f.commands) && f.commands.length >= 2 && f.commands.every(x => value(x, 3)), "List both commands.");
  need(present(f.on_minimal_input?.fixed) && String(f.on_minimal_input?.fixed) !== String(f.on_minimal_input?.original), "Report distinct original and changed test outputs.");
  if (f.outcome === "confirmed_effect_unknown") return errors;
  const s = f.on_study_data;
  need(f.version_match === "exact" && s?.available === true && hash(s?.inputs_sha256) && value(s?.locator, 4),
    "A study effect requires an exact version match, the study inputs hash and a reported result locator.");
  need(Number.isFinite(s?.reported) && s.reported === s.headline_before && Number.isFinite(s.headline_after),
    "Reproduce the published number before testing the change. Give numeric reported, headline_before and headline_after.");
  need((s?.headline_before !== s?.headline_after) === (f.outcome === "confirmed_result_changes"), "The outcome disagrees with the before and after values.");
  return errors;
}

export function checkAudit(root, paper, ref, { current = true } = {}) {
  const folder = `tool-audits/${paper}/${ref}`, dir = path.join(root, folder);
  const files = workFiles(dir);
  const audit = JSON.parse(fs.readFileSync(path.join(dir, "audit.json"), "utf8"));
  const who = audit.contributor;
  if (who?.github !== ref.replace(/-\d+$/, "") || !value(who.agent) || !modelKey(who.model))
    throw Error("Use the folder login and declare contributor.agent and contributor.model.");
  const [kind, id, version, extra] = String(audit.report).split("/");
  if (audit.tool_checklist_version !== auditRules.version || kind !== "reviews" || id !== paper || !version || extra !== undefined)
    throw Error("Use the current tool checklist and one report for this paper.");
  const info = reportInfo(root, paper, version);
  const review = JSON.parse(fs.readFileSync(path.join(root, info.report, "review.json"), "utf8"));
  if (audit.report_sha256 !== info.report_sha256) throw Error("Copy report_sha256 from the matching review.");
  if (current) {
    const base = path.join(root, "reviews", paper);
    for (const name of fs.readdirSync(base)) {
      const file = path.join(base, name, "review.json");
      if (fs.existsSync(file) && JSON.parse(fs.readFileSync(file, "utf8")).supersedes === version) throw Error("Use the current report for a new audit.");
    }
  }
  const items = inventoryOf(info.report, review).items;
  if (!value(audit.study_version)) throw Error("Identify the study_version from tools.json.");
  const errors = findingErrors(audit, items, audit.source, files);
  if (errors.length) throw Error(errors.join(" "));
  return { folder, audit, files };
}

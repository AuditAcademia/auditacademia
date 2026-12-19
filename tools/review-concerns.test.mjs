import assert from "node:assert/strict";
import { execFileSync, spawnSync } from "node:child_process";
import fs from "node:fs";
import os from "node:os";
import { join } from "node:path";
import test from "node:test";
import { fileURLToPath } from "node:url";
import { peerState, reportInfo } from "./peer-view.mjs";
import * as concerns from "./review-concerns.mjs";

const repo = fileURLToPath(new URL("../", import.meta.url));
const paper = "pmid-12", report = "reviews/pmid-12/reader-1";
const dir = "review-concerns/pmid-12/checker-1";
function setup(t) {
  const temp = fs.mkdtempDisposableSync(join(os.tmpdir(), "aa-concern-"));
  t.after(() => temp.remove());
  const cwd = temp.path;
  const write = (name, value) => {
    const file = join(cwd, name);
    fs.mkdirSync(join(file, ".."), { recursive: true });
    fs.writeFileSync(file, typeof value === "string" ? value : JSON.stringify(value));
  };
  const addReport = (folder, supersedes) => {
    const work = "Add 8 and 2 to get 10. Four of the ten were positive. Four divided by ten is 0.4.";
    write(folder + "/review.json", { reviewer: { model: "author-model" }, supersedes, answers: [{ id: "4.1", status: "pass" }] });
    write(folder + "/README.md", work);
    write(folder + "/math.md", work);
  };
  write("src/data/claim-impacts.json", {});
  addReport(report);
  const info = reportInfo(cwd, paper, "reader-1");
  const data = {
    contributor: { github: "checker", agent: "Agent", model: "reader-model" }, date: "2025-01-01",
    report, report_sha256: info.report_sha256, about: "review", check: "4.1", locator: "Check 4.1",
    concern: "Could the review have missed the two exclusions in Table 1?",
    source_url: "https://example.org/paper", evidence: "The Table 1 footnote excludes two cases after baseline.",
    why_it_matters: "The denominator may differ between visits.",
    how_to_check: "Match the visit identifiers and compare the two denominators."
  };
  const save = change => write(dir + "/concern.json", { ...data, ...change });
  const cli = (...args) => spawnSync(process.execPath, [join(repo,"tools/check.mjs"), "--root", cwd, ...args], { cwd, encoding: "utf8" });
  return { cwd, info, cli, addReport, save, write };
}

test("a missed point must name the paper or review, the exact report, evidence, significance and a test", t => {
  const { cli, save, addReport } = setup(t);
  const run = changes => { save(changes); return cli(dir, "--author", "checker"); };
  const ok = run({});
  assert.equal(ok.status, 0, ok.stdout + ok.stderr);
  assert.equal(run({ about: "paper", check: undefined, locator: "Table 1" }).status, 0);
  for (const changes of [
    { about: "person" }, { report: "reviews/pmid-99/reader-1" }, { report_sha256: "0".repeat(64) },
    { contributor: { github: "checker", agent: "Agent", model: "unknown" } },
    { date: "2024-02-31" }, { check: "99.9" }, { source_url: "javascript:alert(1)" },
    ...["concern","locator","evidence","why_it_matters","how_to_check"].map(k => ({ [k]: "" }))
  ]) assert.equal(run(changes).status, 1, JSON.stringify(changes));
  addReport("reviews/pmid-12/reader-2", "reader-1");
  assert.match(run({}).stdout, /current report/);
});

test("a concern belongs to the PR author, takes one new folder, and cannot change votes", t => {
  const { cli, cwd, info, save } = setup(t);
  const git = (...args) => execFileSync("git", args, { cwd });
  const commit = () => { git("add", "."); git("-c", "user.name=test", "-c", "user.email=test@example.org", "commit", "-qm", "test"); };
  git("init", "-q"); commit();
  const before = peerState(cwd, info);
  save({}); commit();
  const check = who => cli("--changed", "HEAD~1", "--author", who);
  assert.equal(check("checker").status, 0);
  assert.match(check("someone").stdout, /opened by/);
  assert.deepEqual(peerState(cwd, reportInfo(cwd, paper, "reader-1")), before);
  save({ concern: "Changing a published concern in place." }); commit();
  assert.match(check("checker").stdout, /new numbered folder/);
});

test("a concern remains on its original report, with escaped evidence, after the report is replaced", t => {
  const { cwd, info, save, addReport } = setup(t);
  save({ evidence: "Table 1 says <b>two</b> were excluded." });
  addReport("reviews/pmid-12/reader-2", "reader-1");
  const items = [concerns.checkConcern(cwd, paper, "checker-1", { current: false })];
  assert.equal(typeof concerns.concernView, "function", "the site needs a public concerns section");
  const render = (manifest, replacedBy) => concerns.concernView({
    manifest, replacedBy, items, repo: "https://example.org/repo",
    abs: p => "https://example.org" + p, esc: s => String(s).replaceAll("<", "&lt;").replaceAll(">", "&gt;")
  });
  const old = render(info, { folder: "reviews/pmid-12/reader-2" });
  assert.equal(old.summary.count, 1);
  assert.equal(old.template, null);
  assert.ok(old.panel.includes("&lt;b&gt;two&lt;/b&gt;"));
  assert.ok(old.panel.includes("checker") && old.panel.includes("reader-model"));
  assert.ok(old.panel.includes("https://example.org/paper"));
  assert.ok(old.panel.includes("Match the visit identifiers"));
  const updated = render(reportInfo(cwd, paper, "reader-2"));
  assert.equal(updated.summary.count, 0);
  assert.ok(!updated.panel.includes("Table 1 says"));
  assert.equal(updated.template.report, "reviews/pmid-12/reader-2");
});

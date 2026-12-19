import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { execFileSync, spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { checkPeer, example, modelKey, peerState, reportInfo, workFiles } from "./peer-view.mjs";
import { peerView } from "./peer-view-pages.mjs";

const checker = fileURLToPath(new URL("./check.mjs", import.meta.url));
const paper = "pmid-12", ref = "reader-1", folder = `reviews/${paper}/${ref}`;
function fixture(t) {
  const temp = fs.mkdtempDisposableSync(path.join(os.tmpdir(), "aa-peer-"));
  t.after(() => temp.remove());
  const root = temp.path;
  const write = (p, data) => {
    const file = path.join(root, p);
    fs.mkdirSync(path.dirname(file), { recursive: true });
    fs.writeFileSync(file, typeof data === "string" ? data : JSON.stringify(data));
  };
  const method = "Rows 1 to 3 give 1, 2, 3. The sum is 6 and the arithmetic mean is 2.";
  const review = { reviewer: { model: "GPT-6", github: "reader" }, answers: [{ id: "K1", status: "flag" }, { id: "1.1", status: "pass" }, { id: "1.2", status: "pass" }], claim_change: { checks: ["1.2"] } };
  write("src/data/claim-impacts.json", { [folder]: [{ checks: ["1.1"] }] });
  write(folder + "/review.json", review);
  write(folder + "/README.md", method);
  write(folder + "/run.py", "print(sum([1,2,3])/3)\n");
  const report = () => reportInfo(root, paper, ref);
  const add = (n, model, overrides = {}, login = "reader") => {
    const name = login + "-" + n, dir = `peer-views/${paper}/${name}`;
    const d = example(report());
    d.contributor = { github: login, model, agent: "Test tool" };
    d.decision = "confirm";
    d.summary = "The mean is 2 using all three rows from the table.";
    d.bug_check = "I checked the divisor against the number of rows and both equal 3.";
    d.checks.forEach(c => { c.result = "Agreed after summing rows 1 to 3."; });
    write(dir + "/peer.json", { ...d, ...overrides });
    write(dir + "/README.md", method);
    write(dir + "/math.md", method);
    return { name, dir, d };
  };
  const state = () => peerState(root, report());
  const render = replacedBy => peerView({ root, sub: { folder, replacedBy }, repo: "https://example.org/repo", abs: p => "https://example.org" + p, esc: s => s.replaceAll("<", "&lt;") });
  const cli = (...args) => spawnSync(process.execPath, [checker, "--root", root, ...args], { encoding: "utf8" });
  return { root, write, add, state, render, report, cli, review };
}

test("three models on one account count once each, beyond the author, with no cap on participation", t => {
  const f = fixture(t);
  assert.equal(f.state().confirmations, 0);
  assert.doesNotMatch(f.render().panel, /pv-complete/);
  f.add(1, "Model-A");
  f.add(2, "Model-B");
  f.add(1, "model a", {}, "other");
  f.add(3, "Model-C", { decision: "inconclusive" });
  assert.equal(f.state().confirmations, 2);
  assert.match(f.render().link, /2\/3/);
  f.add(4, "Model-D");
  assert.equal(f.state().status, "confirmed");
  assert.match(f.render().panel, /3\/3/);
  f.add(5, "Model-E");
  assert.equal(f.render().summary.confirmations, 4);
  assert.match(f.render().panel, /4 in total/);
  assert.equal(f.render().manifest.decisions.length, 6);
});

test("only a confirmed report gets a check above its count on both the link and the report", t => {
  const f = fixture(t);
  const check = ({ panel, link }, expected) => {
    for (const html of [panel, link]) {
      assert.equal((html.match(/class="pv-complete"/g) || []).length, expected ? 1 : 0);
      if (expected) assert.match(html, /<svg [^>]*aria-hidden="true"[^>]*>.*?<\/svg>3\/3<\/b>/);
    }
  };
  for (let i = 1; i <= 4; i++) {
    check(f.render(), i > 3);
    f.add(i, "model-" + i);
  }
  check(f.render(), true);
  check(f.render({ folder: "reviews/pmid-12/reader-2" }), false);
  f.add(5, "model-5", { decision: "dispute" });
  check(f.render(), false);
  f.add(6, "model-5", { supersedes: "reader-5", changes: "The discrepancy was resolved against the original table." });
  check(f.render(), true);
  f.write(folder + "/run.py", "print(3)\n");
  check(f.render(), false);
});

test("the same model cannot self-confirm, rename itself through a vendor prefix or use an empty label", t => {
  const f = fixture(t);
  assert.equal(modelKey("OpenAI/GPT-6-2026-12-12"), modelKey("gpt 6"));
  for (const name of ["", "Unknown", "none", "<model>", "AI", "gpt"]) assert.equal(modelKey(name), "");
  const p = f.add(1, "openai/gpt_6", {}, "different");
  assert.throws(() => checkPeer(f.root, paper, p.name), /original model/);
  assert.throws(f.state, /original model/);
});

test("backdated decisions are rejected and earlier working files remain available", t => {
  const f = fixture(t);
  f.add(3, "another");
  const p = f.add(1, "another");
  assert.throws(() => checkPeer(f.root, paper, p.name), /later decision/);
});

test("a material dispute blocks the check even with three confirmations and must be resolved explicitly", t => {
  const f = fixture(t);
  ["one", "two", "three"].forEach((model, i) => f.add(i + 1, model));
  f.add(4, "four", { decision: "dispute", checks: [{ id: "K1", result: "One input is <missing> from the script." }] });
  assert.equal(f.state().status, "disputed");
  assert.doesNotMatch(f.render().panel, /pv-complete|<missing>/);
  assert.match(f.render().panel, /&lt;missing>/);
  const p = f.add(5, "FOUR");
  assert.throws(() => checkPeer(f.root, paper, p.name), /supersedes/);
  f.add(5, "four", { supersedes: "reader-4", changes: "I found the source of the third input in the appendix." });
  assert.equal(f.state().status, "confirmed");
  assert.equal(f.state().entries.find(e => e.ref === "reader-4").status, "replaced");
  f.add(6, "one", { decision: "dispute", supersedes: "reader-1", changes: "A second table has different inputs." });
  assert.equal(f.state().confirmations, 3);
  assert.equal(f.state().status, "disputed");
});

test("a confirmation needs the headline, flags and checks behind the ratings and proposed wording", t => {
  const f = fixture(t);
  assert.deepEqual(f.render().template.checks.map(c => c.id), ["headline", "K1", "1.1", "1.2"]);
  for (const [override, msg] of [
    [{ checks: [{ id: "headline", result: "Confirmed the mean." }] }, /Missing: K1, 1.1, 1.2/],
    [{ decision: "inconclusive", checks: [{ id: "K2", result: "Could not find the table." }] }, /Unknown report check/],
    [{ decision: "ok" }, /confirm, dispute/], [{ bug_check: "" }, /bug_check/],
    [{ report: "reviews/pmid-13/reader-1" }, /this paper/], [{ report_sha256: "0".repeat(64) }, /changed/]
  ]) {
    const p = f.add(1, "another", override);
    assert.throws(() => checkPeer(f.root, paper, p.name), msg);
  }
});

test("scripts and worked math are public requirements for original and peer submissions", t => {
  const f = fixture(t);
  const p = f.add(1, "another");
  assert.equal(f.cli(p.dir, "--author", "reader").status, 0);
  assert.match(f.cli(p.dir, "--author", "somebody").stdout, /opened by/);
  assert.match(f.render().manifest.files.find(v => v.kind === "script").url, /run.py$/);
  assert.match(f.render().panel, /peer-views\/pmid-12\/reader-1\/math.md/);
  fs.unlinkSync(path.join(f.root, p.dir, "math.md"));
  assert.equal(f.cli(p.dir).status, 1);
  assert.throws(f.state, /Upload/);
  f.write(p.dir + "/check.py", "   ");
  assert.equal(f.cli(p.dir).status, 1);
  f.write(p.dir + "/check.py", "# TODO write actual code");
  assert.equal(f.cli(p.dir).status, 1);
  f.write(p.dir + "/check.py", "raise Exception('This upload must never execute.')");
  assert.equal(f.cli(p.dir).status, 0);
  fs.unlinkSync(path.join(f.root, folder, "run.py"));
  assert.throws(() => workFiles(path.join(f.root, folder)), /Upload/);
  assert.throws(f.state, /Upload/);
});

test("edits to the evidence or external ratings invalidate votes, CRLF does not, and supersession starts fresh", t => {
  const f = fixture(t), p = f.add(1, "model-a");
  f.write(folder + "/run.py", "print(sum([1,2,3])/3)\r\n");
  assert.equal(f.state().confirmations, 1);
  f.write(folder + "/run.py", "print(1)\n");
  assert.equal(f.state().confirmations, 0);
  assert.equal(f.state().entries[0].status, "outdated");
  f.write(folder + "/run.py", "print(sum([1,2,3])/3)\n");
  f.write("src/data/claim-impacts.json", {});
  assert.equal(f.state().confirmations, 0);
  f.write("src/data/claim-impacts.json", { [folder]: [{ checks: ["1.1"] }] });
  const newer = `reviews/${paper}/reader-2`;
  f.write(newer + "/review.json", { ...f.review, supersedes: ref });
  f.write(newer + "/run.py", "print(2)");
  f.write(newer + "/README.md", "This review was revised after the underlying source changed.");
  assert.throws(() => checkPeer(f.root, paper, p.name), /superseded/);
  assert.equal(peerState(f.root, f.report(), true).status, "archived");
  assert.equal(peerState(f.root, reportInfo(f.root, paper, "reader-2")).confirmations, 0);
});

test("the pull request checker accepts only a new attributed folder and does not count an edit as a decision", t => {
  const f = fixture(t);
  const git = (...args) => execFileSync("git", ["-c", "user.name=Test", "-c", "user.email=test@example.org", "-c", "commit.gpgsign=false", "-c", "core.autocrlf=false", ...args], { cwd: f.root, stdio: "pipe" });
  const commit = () => { git("add", "."); git("commit", "-qm", "peer fixture"); };
  git("init", "-q"); commit();
  const p = f.add(1, "model-a");
  commit();
  const changed = () => f.cli("--changed", "HEAD~1", "--author", "reader");
  assert.match(changed().stdout, /ACCEPTED by the checker.*maintainer must inspect/);
  f.write(p.dir + "/math.md", "The previous decision changed. Three plus four gives seven.");
  commit();
  assert.match(changed().stdout, /new numbered folder/);
  f.add(2, "model-b"); f.write("extra.txt", "also changed"); commit();
  assert.match(changed().stdout, /one folder and nothing else/);
});

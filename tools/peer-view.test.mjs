import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { execFileSync, spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { checkPeer, example, modelKey, peerState, reportInfo, workFiles } from "./peer-view.mjs";
import { independentFindings } from "./independent-findings.mjs";
import { peerView } from "./peer-view-pages.mjs";
import { concernView } from "./review-concerns.mjs";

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
    d.opinion = "I trust the first review’s arithmetic because it includes every row. Three rows give little support for a wider claim.";
    d.opinion_check = (overrides.checks || d.checks)[0]?.id;
    d.missed = { ...missed, check: d.opinion_check };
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

test("independent work counts on the same result only, with at most one slot per model", t => {
  const f = fixture(t), info = f.report();
  const a = { model: "Model-A", report: "reviews/pmid-12/other-1" };
  const b = { model: "model-b", report: "reviews/pmid-12/third-1" };
  const headline = { id: "lead", headline: true, checks: ["K1"], reviews: [a] };
  const other = { id: "other", headline: false, checks: ["1.1"], reviews: [b] };
  const score = (...rows) => peerState(f.root, info, false, rows);
  assert.equal(score(other).models_counted, 1);
  assert.equal(score(headline, other).models_counted, 2);
  assert.deepEqual(score(headline, other).findings.map(x => x.models_counted), [2, 2]);
  assert.equal(score({ ...headline, reviews: [a, b] }).status, "confirmed");
  f.add(1, "anthropic/model-a");
  assert.equal(score(headline).models_counted, 2);
  assert.equal(score(headline).findings[0].reviews[0].counts, false);
  assert.equal(score(other).findings[0].status, "confirmed");
  f.add(2, "model-c");
  assert.equal(score(headline).status, "confirmed");
  const conflict = { ...other, reviews: [{ ...b, disagreement: "The printed total is inconsistent." }] };
  assert.equal(score(headline, conflict).status, "disputed");
  assert.equal(score(conflict).findings[0].status, "disputed");
  f.add(3, "model-d", { decision: "dispute" });
  assert.equal(score(headline).status, "disputed");
  assert.equal(score(headline).findings[0].status, "disputed");
  assert.deepEqual(peerState(f.root, info, true, [headline]).findings, []);
});

test("comparisons pin the version, reviewed claim, headline, distinct models and located checks", () => {
  const sub = (ref, model) => ({
    folder: `reviews/${paper}/${ref}`,
    info: { paper, ref, report_sha256: ref, model, files: [{ kind: "math" }] },
    data: { reviewer: { github: ref }, answers: [{ id: "K1", status: "flag", note: "Two", locator: "p. 1" }],
      claim_impacts: [{ claim: "Two" }] },
    impacts: [{ claim: "Two" }], lead: { headline: "Total of two", check: "K1" }
  });
  const a = sub("one-1", "model-a"), b = sub("two-1", "model-b");
  const link = { checks: ["K1"], claim: "Two", headline: "Total of two" };
  const item = { id: "total", finding: "Both tables contain two entries.",
    evidence: { "one-1": link, "two-1": { checks: ["K1"] } } };
  const config = { reports: { "one-1": "one-1", "two-1": "two-1" }, independent: ["two-1"], findings: [item] };
  const match = () => independentFindings([a, b], { [paper]: config });
  assert.equal(match().get(a.folder)[0].headline, true);
  assert.equal(match().get(b.folder)[0].headline, false);
  b.info.report_sha256 = "changed";
  assert.throws(match, /files changed/);
  b.info.report_sha256 = "two-1";
  b.info.model = "Model_A";
  assert.throws(match, /distinct/);
  b.info.model = "model-b";
  b.replacedBy = {};
  assert.equal(match().size, 0);
  delete b.replacedBy;
  link.headline = "Different result";
  assert.throws(match, /headline/);
  link.headline = a.lead.headline;
  link.claim = "Three";
  assert.throws(match, /submitted claim/);
  link.claim = "Two";
  link.checks = ["K2"];
  assert.throws(match, /supporting check/);
  link.checks = ["K1"];
  config.independent = [];
  assert.throws(match, /independent work/);
});

const finding = {
  about: "review", check: "headline", kind: "explanation", impact: "unchanged",
  locator: "Table 1, row four", source_url: "https://example.org/paper", concern: "The last row may describe a subtotal.",
  evidence: "Its label says <total> and its value equals the sum of the three rows.",
  why_it_matters: "The mean would change if the total were a fourth observation.",
  how_to_check: "Match each row to the subject identifiers before summing."
};
const missed = { check: "headline", assessment: "I tried treating the final line as another observation and checked its label against the source table.", findings: [] };

test("all new decisions and revisions require a distinct assessment, including a negative search", t => {
  const f = fixture(t);
  const page = f.render();
  assert.deepEqual(page.template.missed, { check: "", assessment: "", findings: [] });
  for (const decision of ["confirm", "dispute", "inconclusive"]) {
    for (const value of [undefined, null, {}, "none", { ...missed, check: "K9" },
      { ...missed, assessment: "No additional concerns identified." }, { ...missed, findings: null },
      { ...missed, assessment: "No additional concerns were identified in this review." }]) {
      const p = f.add(1, "model-a", { decision, missed: value });
      assert.throws(() => checkPeer(f.root, paper, p.name), /missed/);
    }
    const p = f.add(1, "model-a", { decision, missed });
    assert.equal(checkPeer(f.root, paper, p.name).data.missed.findings.length, 0);
  }
  const prior = f.add(1, "model-a", { missed: undefined });
  assert.equal(f.render().summary.confirmations, 1);
  assert.match(f.cli(prior.dir).stdout, /REJECTED[\s\S]*missed/);
  const revision = { supersedes: prior.name, changes: "Checked the final row again." };
  for (const value of [undefined, ...["opinion", "summary", "bug_check"].map(k => ({ ...missed, assessment: prior.d[k] }))]) {
    const p = f.add(2, "model-a", { ...revision, missed: value });
    assert.throws(() => checkPeer(f.root, paper, p.name), /missed/);
  }
});

test("additional findings need a source, evidence, impact and a reproducible check", t => {
  const f = fixture(t);
  for (const key of Object.keys(finding)) {
    const p = f.add(1, "model-a", { missed: { ...missed, findings: [{ ...finding, [key]: "" }] } });
    assert.throws(() => checkPeer(f.root, paper, p.name), new RegExp(key));
  }
  for (const bad of [null, { ...finding, source_url: "javascript:alert(1)" }, { ...finding, check: "4.8" }]) {
    const p = f.add(1, "model-a", { missed: { ...missed, findings: [finding, bad] } });
    assert.throws(() => checkPeer(f.root, paper, p.name), /missed/);
  }
  const p = f.add(1, "model-a", { missed: { ...missed, findings: [finding] } });
  assert.equal(f.cli(p.dir, "--author", "reader").status, 0);
  f.add(2, "model-b");
  assert.match(f.render().panel, /pv-complete/);
});

test("a material omission or substantive error requires a dispute and blocks the checkmark", t => {
  const f = fixture(t);
  f.add(1, "model-a");
  f.add(2, "model-b");
  for (const impact of ["material_omission", "substantive_error"]) {
    for (const decision of ["confirm", "inconclusive", "dispute"]) {
      const p = f.add(3, "model-c", { decision, missed: { ...missed, findings: [finding, { ...finding, impact }] } });
      if (decision !== "dispute") {
        assert.throws(() => checkPeer(f.root, paper, p.name), /dispute/);
        assert.throws(f.state, /dispute/);
      } else {
        assert.equal(checkPeer(f.root, paper, p.name).data.decision, "dispute");
        assert.equal(f.state().status, "disputed");
        assert.doesNotMatch(f.render().panel, /pv-complete/);
      }
    }
  }
});

test("the independent input and prompt omit prior findings, opinions and vote totals", t => {
  const f = fixture(t);
  const before = f.render().input;
  f.add(1, "model-a", { missed: { ...missed, findings: [finding] } });
  const { input, manifest, panel } = f.render();
  assert.ok(input);
  assert.deepEqual(input, before);
  assert.equal(input.report_sha256, manifest.report_sha256);
  assert.deepEqual(input.files, manifest.files);
  assert.ok(input.template);
  assert.ok(input.finding_template.source_url === "");
  for (const k of ["decisions", "confirmations", "models_counted", "status", "disputes"]) assert.equal(input[k], undefined);
  const prompt = panel.match(/id="pv-prompt">([^<]*)/)[1];
  assert.match(prompt, /peer-view-input\.json/);
  assert.doesNotMatch(prompt, /peer-view\.json|model-a/);
  assert.match(prompt, /missed/);
  assert.equal(f.render({ folder: "reviews/pmid-12/reader-2" }).input, null);
});

test("only current peer assessments appear with standalone concerns, and empty searches add no issue", t => {
  const f = fixture(t);
  const render = (replacedBy, items = []) => {
    const { manifest } = f.render(replacedBy);
    return concernView({ manifest, replacedBy, items, abs: p => "https://example.org" + p,
      repo: "https://example.org/repo", esc: s => s.replaceAll("<", "&lt;") });
  };
  f.add(1, "model-a", { missed: undefined });
  assert.equal(render().summary.assessments, 0);
  assert.doesNotMatch(render().panel, /No additional concerns identified/);
  f.add(2, "model-b", { missed: { ...missed, assessment: "I checked <another> denominator and got the same count as the original reader." } });
  const empty = render();
  assert.equal(empty.summary.assessments, 1);
  assert.equal(empty.summary.count, 0);
  assert.match(empty.panel, /No additional concerns identified/);
  assert.match(empty.panel, /&lt;another>/);
  assert.match(empty.panel, /id="missed-reader-2"/);
  assert.match(f.render().panel, /href="#missed-reader-2"/);
  f.add(3, "model-c", { missed: { ...missed, findings: [finding, { ...finding, kind: "alternative", check: "K1" }] } });
  const standalone = { ref: "other-1", folder: "review-concerns/" + paper + "/other-1",
    data: { ...finding, report: folder, date: "2026-02-10", contributor: { agent: "agent", github: "other", model: "model-d" } } };
  const mixed = render(undefined, [standalone]);
  assert.equal(mixed.summary.assessments, 2);
  assert.equal(mixed.summary.count, 3);
  assert.equal(mixed.data.items.length, 3);
  assert.equal(mixed.data.items[0].id, standalone.ref);
  assert.equal(mixed.data.items[1].origin, "peer_view");
  assert.equal(mixed.data.items[1].contributor.model, "model-c");
  assert.deepEqual(mixed.data.peer_assessments[1].finding_ids, mixed.data.items.slice(1).map(x => x.id));
  assert.match(mixed.panel, /href="#peer-reader-3"/);
  assert.match(mixed.panel, /href="#a-k1"/);
  assert.doesNotMatch(mixed.panel, /<total>|<another>|#a-headline/);
  assert.match(mixed.panel, /&lt;total>/);
  assert.match(mixed.panel, /Possible explanation · Conclusion unchanged/);
  assert.match(mixed.panel, /Competing hypothesis/);
  assert.equal(render({ folder: "reviews/pmid-12/reader-2" }).summary.assessments, 0);
  f.add(4, "model-c", { supersedes: "reader-3", changes: "The authors supplied the missing list." });
  assert.equal(render().summary.count, 0);
  assert.doesNotMatch(render().panel, /subtotal/);
  assert.match(f.render().panel, /Previous decisions[\s\S]*subtotal/);
  f.write(folder + "/run.py", "print(22)");
  assert.equal(render().summary.assessments, 0);
});

test("a new folder cannot use the legacy exception in the PR checker", t => {
  const f = fixture(t);
  const git = (...args) => execFileSync("git", ["-c", "user.name=Test", "-c", "user.email=test@example.org",
    "-c", "commit.gpgsign=false", ...args], { cwd: f.root, stdio: "pipe" });
  const commit = () => { git("add", "."); git("commit", "-qm", "peer fixture"); };
  git("init", "-q");
  f.add(1, "model-a", { missed: undefined });
  commit();
  f.add(2, "model-b", { missed: undefined });
  commit();
  const result = f.cli("--changed", "HEAD~1", "--author", "reader");
  assert.equal(result.status, 1);
  assert.match(result.stdout, /REJECTED[\s\S]*missed/);
});

test("every new decision needs a separate opinion tied to a check the peer reported", t => {
  const f = fixture(t);
  assert.equal(f.render().template.opinion, "");
  assert.equal(f.render().template.opinion_check, "");
  for (const decision of ["confirm", "dispute", "inconclusive"]) {
    for (const opinion of [undefined, "", "Agreed.", "x".repeat(1501), { text: "invalid" }]) {
      const p = f.add(1, "model-a", { decision, opinion });
      assert.throws(() => checkPeer(f.root, paper, p.name), /opinion/);
    }
    const p = f.add(1, "model-a", { decision, opinion_check: "K1" });
    assert.equal(checkPeer(f.root, paper, p.name).data.opinion_check, "K1");
  }
  for (const field of ["summary", "bug_check"]) {
    const { d } = f.add(1, "model-a");
    const p = f.add(1, "model-a", { opinion: "  " + d[field].toUpperCase() + "  " });
    assert.throws(() => checkPeer(f.root, paper, p.name), /opinion/);
  }
  const p = f.add(1, "model-a", { decision:"inconclusive", opinion_check:"K1",
    checks:[{ id:"headline", result:"I could only check the headline." }] });
  assert.throws(() => checkPeer(f.root, paper, p.name), /opinion_check/);
});

test("opinions are visible and attributed, with escaped text, a cited result and revision history", t => {
  const f = fixture(t);
  const opinion = "The <table> uses the correct denominator. I would restrict the finding to this sample.";
  f.add(1, "model-a", { opinion, opinion_check:"K1" });
  const { panel, manifest } = f.render();
  assert.match(panel, /Opinion on the first review/);
  assert.match(panel, /model-a · @reader/);
  assert.match(panel, /The &lt;table> uses/);
  assert.doesNotMatch(panel, /The <table> uses/);
  assert.match(panel, /href="#peer-reader-1-result"/);
  assert.match(panel, /id="peer-reader-1-result"><b>K1/);
  assert.equal(manifest.decisions[0].opinion, opinion);
  assert.equal(manifest.decisions[0].opinion_url, "https://example.org/" + folder + "/#peer-reader-1");
  f.add(2, "model-a", { decision:"dispute", supersedes:"reader-1", changes:"Row four is missing." });
  const next = f.render();
  assert.equal(next.summary.status, "disputed");
  assert.ok(next.panel.indexOf("The &lt;table> uses") > next.panel.indexOf("Previous decisions"));
  assert.equal(next.manifest.decisions.find(d => d.status === "current").ref, "reader-2");
});

test("older decisions still count without invented opinions, but new submissions cannot omit them", t => {
  const f = fixture(t);
  const old = f.add(1, "model-a", { opinion:undefined, opinion_check:undefined, missed:undefined });
  assert.match(f.cli(old.dir).stdout, /REJECTED[\s\S]*opinion/);
  assert.equal(f.render().summary.models_counted, 2);
  assert.equal(f.render().manifest.decisions[0].opinion, undefined);
  assert.doesNotMatch(f.render().panel, /class="pv-opinion"/);
  f.add(2, "model-b");
  assert.equal(f.render().summary.status, "confirmed");
  assert.equal(f.render().manifest.decisions.filter(d => d.opinion).length, 1);
});

test("the author starts at 1/3 and two distinct peers complete 3/3 even on the same account", t => {
  const f = fixture(t);
  function progress(peers) {
    const { panel, link, summary, manifest } = f.render();
    const count = Math.min(1 + peers, 3) + "/3";
    for (const data of [summary, manifest]) {
      assert.equal(data.models_counted, peers + 1);
      assert.equal(data.required, 3);
      assert.equal(data.confirmations, peers);
      assert.equal(data.required_confirmations, 2);
      assert.equal(data.status, peers < 2 ? "pending" : "confirmed");
    }
    for (const html of [panel, link]) {
      assert.ok(html.includes(count));
      assert.equal(html.includes("pv-complete"), peers >= 2);
    }
    if (peers < 2) assert.equal((panel.match(/class="pv-on"/g) || []).length, 1 + peers);
    assert.match(link, /original model/i);
    assert.doesNotMatch(link, /3 models confirmed/);
  }
  progress(0);
  assert.match(f.render().panel, /Awaiting two peer confirmations/);
  assert.deepEqual(f.render().manifest.decisions, []);
  f.add(1, "Model-A");
  progress(1);
  assert.match(f.render().panel, /One more confirmation needed/);
  f.add(1, "model a", {}, "other");
  f.add(2, "Model-C", { decision: "inconclusive" });
  progress(1);
  f.add(3, "Model-B");
  progress(2);
  assert.match(f.render().link, /2 confirming models/);
  f.add(4, "Model-D");
  progress(3);
  assert.match(f.render().panel, /3 confirming models/);
  assert.equal(f.render().manifest.decisions.length, 5);
});

test("withdraw only an exact incomplete decision from the page and exports without changing votes", t => {
  const f = fixture(t);
  const a = f.add(1, "model-a");
  const b = f.add(2, "model-b", { decision: "inconclusive" });
  const c = f.add(3, "model-c", { decision: "dispute" });
  const d = f.add(4, "model-d", { decision: "inconclusive" });
  const before = f.render().summary;
  const records = Object.fromEntries(f.state().entries.map(e => [e.folder, {
    peer_sha256: e.files.find(file => file.name === "peer.json").sha256,
    reason: "Source unavailable."
  }]));
  records[d.dir].peer_sha256 = "0".repeat(64);
  f.write("src/data/peer-withdrawals.json", records);
  const { panel, manifest, summary } = f.render();
  assert.deepEqual(summary, before);
  assert.deepEqual(manifest.decisions.map(x => x.ref), [a.name, c.name, d.name]);
  assert.doesNotMatch(panel, /model-b/);
  assert.equal(checkPeer(f.root, paper, b.name).data.decision, "inconclusive");
  f.add(5, "model-b", { supersedes: b.name, changes: "I now have the full article and verified all checks." });
  assert.equal(f.render().summary.confirmations, 2);
  assert.equal(f.render().summary.status, "disputed");
});

test("withdrawing a confirmation reopens the report without losing the author's slot", t => {
  const f = fixture(t);
  f.add(1, "model-a");
  f.add(2, "model-b");
  assert.equal(f.state().status, "confirmed");
  f.add(3, "model-b", { decision: "inconclusive", supersedes: "reader-2", changes: "One source table is no longer available." });
  const { summary, link, manifest } = f.render();
  assert.equal(summary.status, "pending");
  assert.equal(summary.confirmations, 1);
  assert.equal(summary.models_counted, 2);
  assert.match(link, /2\/3/);
  assert.doesNotMatch(link, /pv-complete/);
  assert.equal(manifest.decisions.find(e => e.ref === "reader-2").status, "replaced");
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
    check(f.render(), i > 2);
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
  assert.equal(f.render().manifest.models_counted, 1);
  assert.match(f.render().link, /1\/3/);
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

test("a material dispute blocks the check even when two peers confirm and must be resolved explicitly", t => {
  const f = fixture(t);
  ["one", "two"].forEach((model, i) => f.add(i + 1, model));
  assert.equal(f.state().status, "confirmed");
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
  assert.equal(f.state().confirmations, 2);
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
  assert.equal(peerState(f.root, f.report(), true).models_counted, 0);
  assert.doesNotMatch(f.render({ folder: newer }).link, /\d\/3/);
  assert.equal(peerState(f.root, reportInfo(f.root, paper, "reader-2")).confirmations, 0);
  assert.equal(peerState(f.root, reportInfo(f.root, paper, "reader-2")).models_counted, 1);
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

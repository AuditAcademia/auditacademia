import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import { fileURLToPath } from "node:url";
import { join } from "node:path";
import { spawnSync } from "node:child_process";
import { consequenceErrors, consequencesFor, preview, panel } from "./review-consequences.mjs";

const root = fileURLToPath(new URL("../", import.meta.url));
const read = file => JSON.parse(fs.readFileSync(join(root, file), "utf8"));
const earlier = read("src/data/review-consequences.json");
const explainers = read("src/data/review-explainers.json");
const { consequences: ok, answers } = read("src/data/review.example.json");
const errors = extra => consequenceErrors({ ...ok, ...extra }, answers);

test("a reproduced result needs no invented correction, causal claim or downstream effect", () => {
  assert.deepEqual(errors({}), []);
  assert.deepEqual(errors({ kind: "unresolved" }), []);
  assert.deepEqual(errors({ kind: "new_research" }), []);
  for (const field of Object.keys(ok)) assert.ok(errors({ [field]: undefined }).length, field);
  for (const downstream of ["", " ", "<add later effect>", ok.scientific, "x".repeat(341)])
    assert.ok(errors({ downstream }).length);
  assert.ok(errors({ kind: "certain" }).length);
  assert.ok(errors({ downstream_basis: "changed" }).length);
});

test("each reader question requires its own short answer", () => {
  for (const key of ["told", "found", "why"]) {
    for (const bad of [undefined, null, false, " ", "Not applicable", "To be determined", "<fill this in>",
      "What did we actually find?", "1".repeat(22), "long ".repeat(41), "x".repeat(221),
      ok.plain_language[key === "told" ? "why" : "told"].toUpperCase()]) {
      assert.ok(errors({ plain_language: { ...ok.plain_language, [key]: bad } }).length, key);
    }
  }
});

test("traced reuse needs 10.8 and each citation needs an applicable answer, note and locator", () => {
  for (const checks of [[], ["K5", "K5"], ["NA"], ["not-a-check"]]) assert.ok(errors({ checks }).length);
  assert.ok(consequenceErrors(ok, answers, new Set(["K2"])).length);
  const traced = { ...ok, downstream_basis: "traced" };
  assert.ok(consequenceErrors(traced, answers).length);
  traced.checks = ["K5", "10.8"];
  const withTrace = extra => [...answers, { id: "10.8", note: "The review quotes the count.", locator: "Paper B, p. 2", status: "pass", ...extra }];
  assert.deepEqual(consequenceErrors(traced, withTrace()), []);
  for (const extra of [{ note: "" }, { locator: "" }, { status: "could_not_check" }, { status: "not_applicable" }])
    assert.ok(consequenceErrors(traced, withTrace(extra)).length);
});

test("editorial summaries bind to exact submissions and cannot carry over to replacements", () => {
  for (const [folder, summary] of Object.entries(earlier)) {
    const data = read(folder + "/review.json");
    const json = JSON.stringify(data);
    const explainer = explainers[folder];
    const sub = { folder, data, info: { report_sha256: explainer.report_sha256 } };
    const c = consequencesFor(sub, summary, explainer);
    assert.equal(c.editorial, true);
    assert.equal(c.plain_language.editorial, true);
    assert.throws(() => consequencesFor(sub, summary, { ...explainer, report_sha256: "wrong" }), /different review version/);
    assert.equal(JSON.stringify(data), json);
  }
  const sub = { folder: "next", data: { answers } };
  assert.throws(() => consequencesFor(sub), /Missing consequences/);
  sub.data.consequences = ok;
  assert.throws(() => consequencesFor(sub, ok), /Duplicate/);
  assert.equal(consequencesFor(sub).editorial, false);
  assert.equal(consequencesFor(sub).plain_language.editorial, false);
});

test("the submission checker rejects a new folder and a replacement missing the section", t => {
  const temp = fs.mkdtempDisposableSync(join(os.tmpdir(), "aa-summary-"));
  t.after(() => temp.remove());
  const old = "reviews/pmid-40267983/r3l1c7-1", r = read(old + "/review.json");
  const cli = path => spawnSync(process.execPath, [join(root, "tools/check.mjs"), "--root", temp.path, path], { encoding: "utf8" });
  fs.cpSync(join(root, old), join(temp.path, old), { recursive: true });
  for (const id of ["reader-1", "r3l1c7-2"]) {
    const path = "reviews/pmid-40267983/" + id;
    fs.cpSync(join(root, old), join(temp.path, path), { recursive: true });
    const copy = structuredClone(r);
    if (id === "reader-1") copy.reviewer.github = "reader";
    else Object.assign(copy, { supersedes: "r3l1c7-1", changes: "Add a concise comparison and explain downstream reuse." });
    const write = () => fs.writeFileSync(join(temp.path, path, "review.json"), JSON.stringify(copy));
    write();
    const missing = cli(path);
    assert.equal(missing.status, 1);
    assert.match(missing.stdout, /Missing consequences/);
    copy.consequences = earlier[old];
    write();
    const unpaired = cli(path);
    assert.equal(unpaired.status, 1);
    assert.match(unpaired.stdout, /repair/);
    copy.claim_impacts = [{
      claim: "SBS89 was 5.8 times as prevalent before 50.", impact: "changes", evidence: "narrowed",
      reason: "The published counts give a crude ratio of 3.63.", checks: [copy.consequences.checks[0]],
      repair: { kind: "reporting_discrepancy", action: "Distinguish the raw ratio from any model-based comparison.", featured: true }
    }];
    write();
    const noAnswers = cli(path);
    assert.equal(noAnswers.status, 1);
    assert.match(noAnswers.stdout, /plain_language/);
    copy.consequences = { ...copy.consequences, plain_language: ok.plain_language };
    write();
    const valid = cli(path);
    assert.equal(valid.status, 0, valid.stdout + valid.stderr);
  }
});

test("previews and full reports display both consequences without interaction and escape text", () => {
  const esc = s => s.replaceAll("<", "&lt;");
  const plain_language = { ...ok.plain_language, why: "Evidence for <i>this outcome</i> held up." };
  const c = consequencesFor({ folder: "f", data: { answers, consequences: { ...ok, plain_language, scientific: "<i>scientific effect</i>" } } });
  const full = panel(c, { esc, links: "Check K5", replacement: "/current/" });
  assert.match(full, /id="if-audit-correct"/);
  assert.match(full, /archived assessment/);
  assert.ok(full.includes(c.holds) && full.includes(c.unknown));
  const compact = preview(c, "/report/", esc);
  assert.ok(compact.includes("/report/#if-audit-correct"));
  for (const html of [full, compact]) {
    assert.ok(html.includes("If the audit is correct") && html.includes(c.downstream));
    assert.ok(html.includes("&lt;i>scientific effect"));
    assert.ok(html.includes("&lt;i>this outcome"));
    assert.match(html, /What were we told\?.*What did we actually find\?.*Why should you care\?/);
    assert.doesNotMatch(html, /<details|<i>/);
  }
});

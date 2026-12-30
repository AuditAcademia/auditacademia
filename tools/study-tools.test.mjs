import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { execFileSync, spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { inventoryErrors, inventoryOf, findingErrors } from "./study-tools.mjs";
import { reportInfo } from "./peer-view.mjs";
import { toolPages } from "./study-tool-pages.mjs";

const root = fileURLToPath(new URL("../", import.meta.url));
const read = file => JSON.parse(fs.readFileSync(join(root, file), "utf8"));
const tool = { id: "calc", name: "Calc", role: "Sums the scores", locator: "Methods p. 7",
  source: "open_source", source_url: "https://example.org/calc", license: "MIT", version: "2.0" };
const inventory = { status: "listed", checked: "Methods and all appendices", items: [tool] };
const answer = { id: "2.11", status: "pass", locator: "Methods p. 7" };
const folder = "reviews/pmid-22460905/r3l1c7-2";
const digest = value => createHash("sha256").update(value).digest("hex");
const source = { url: tool.source_url, commit: "b".repeat(40) };
const minimal = "score\n1\n2\n";
const finding = {
  tool_id: "calc", study_version: "2.0", version_match: "exact", version_evidence: "The archived workflow pins this commit.",
  source, location: "sum.R line 23", suspicion: "The sum omits the first row of the input.", could_affect: "Sum in table 1",
  on_minimal_input: { original: 2, fixed: 3 }, minimal_input: { file: "input.csv", sha256: digest(minimal), expected: 3, expected_from: "1 + 2 = 3" },
  control: "With a leading zero both calculations agree.", commands: ["run original", "run changed"], environment: "environment.txt", fix: "test.diff",
  on_study_data: { available: true, inputs_sha256: digest("study"), locator: "Table 1", reported: 9, headline_before: 9, headline_after: 10 },
  result: "The total increased by one.", outcome: "confirmed_result_changes"
};
function setup(t) {
  const temp = fs.mkdtempDisposableSync(join(os.tmpdir(), "aa-tools-"));
  t.after(() => temp.remove());
  const cwd = temp.path;
  const write = (path, value) => {
    const dest = join(cwd,path);
    fs.mkdirSync(join(dest, ".."), { recursive: true });
    fs.writeFileSync(dest, typeof value === "string" ? value : JSON.stringify(value));
  };
  write("src/data/claim-impacts.json", {});
  const cli = (...args) => spawnSync(process.execPath, [join(root, "tools/check.mjs"), "--root", cwd, ...args], {encoding:"utf8"});
  return { cwd, write, cli };
}

test("the study tools inventory stays required on later checklists when building the directory", () => {
  for (const version of ["0.6.0", "0.7.0"]) {
    assert.throws(() => inventoryOf("example", { checklist_version: version, answers: [answer] }), /study_tools/);
  }
  assert.equal(inventoryOf("example", { checklist_version: "0.5.0" }).status, "not_inventoried");
});

test("inventory covers each named tool, explicit absences and incomplete searches", () => {
  const validate = (changes, status = "pass") => inventoryErrors({ study_tools: { ...inventory, ...changes }, answers: [{ ...answer, status }] });
  assert.deepEqual(validate({}), []);
  assert.deepEqual(validate({ items: [], status: "none_named" }, "not_reported"), []);
  assert.deepEqual(validate({ items: [], status: "could_not_check" }, "could_not_check"), []);
  for (const items of [[], [tool,tool], [null], ...["locator","version","id","name","role","license","source_url"].map(k => [{ ...tool, [k]:"" }])])
    assert.ok(validate({items}).length);
  assert.ok(validate({status:"none_named"}).length);
  assert.ok(validate({}, "not_applicable").length);
  assert.ok(validate({ items: [{ ...tool, source_url: "javascript:alert(1)" }] }).length);
  assert.ok(validate({ items: [{ ...tool, id: "../x" }] }).length);
});

test("real checker requires the new inventory and answer while retaining old reviews", t => {
  const { cli, cwd, write } = setup(t);
  const paper = join(root,folder,"..");
  fs.cpSync(paper, join(cwd,folder,".."), { recursive: true });
  assert.equal(cli(folder).status, 0);
  const r=read(folder + "/review.json");
  const update = () => { write(folder + "/review.json",r); return cli(folder); };
  r.checklist_version = "0.6.0";
  assert.match(update().stdout, /different review version/);
  r.consequences = { ...read("src/data/review-consequences.json")[folder],
    plain_language: read("src/data/review.example.json").consequences.plain_language };
  assert.match(update().stdout, /study_tools/);
  r.study_tools = inventory;
  assert.match(update().stdout, /2\.11/);
  r.answers.push(answer);
  const ok = update();
  assert.equal(ok.status, 0, ok.stdout + ok.stderr);
  r.code_findings = [{ ...finding, material:"not-found", tool_id:"other" }];
  assert.match(update().stdout, /tool_id/);
});

test("a code discrepancy cannot stand in for a study effect", () => {
  const files = [{name:"input.csv",sha256:digest(minimal)}, {name:"environment.txt"}, {name:"test.diff"}];
  const run = changes => findingErrors({...finding,...changes}, [tool], source, files);
  assert.deepEqual(run({}), []);
  assert.deepEqual(run({ version_match: "unknown", on_study_data: undefined, outcome: "confirmed_effect_unknown" }), []);
  assert.deepEqual(run({ outcome:"confirmed_no_change", on_study_data:{...finding.on_study_data,headline_after:9} }), []);
  for (const patch of [{version_match:"different"}, {study_version:"1.0"}, {control:""}, {outcome:"confirmed_no_change"},
    {on_study_data:null}, {minimal_input:{...finding.minimal_input,sha256:digest("other")}},
    ...[{headline_before:8},{headline_after:9},{inputs_sha256:""},{available:false}].map(x => ({on_study_data:{...finding.on_study_data,...x}}))])
    assert.ok(run(patch).length,JSON.stringify(patch));
});

test("a standalone audit binds one inventory, version, author and new folder", t => {
  const { cwd, write, cli } = setup(t);
  const report="reviews/pmid-12/reader-1", dir="tool-audits/pmid-12/tester-1";
  const notes="An example for the checker. The numbers 1 and 2 add up to 3.";
  write(report + "/review.json", { reviewer:{model:"author-model"}, study_tools:inventory, answers:[answer] });
  write(report + "/README.md",notes);
  write(report + "/math.md",notes);
  const audit = {...finding, report, report_sha256:reportInfo(cwd,"pmid-12","reader-1").report_sha256,
    contributor:{github:"tester",agent:"Test fixture",model:"test-model"}, tool_checklist_version:"0.1.0"};
  const git = (...args) => execFileSync("git",args,{cwd});
  const commit = () => { git("add","."); git("-c","user.name=test","-c","user.email=test@example.org","commit","-qm","fixture"); };
  git("init","-q");commit();
  for (const [f,v] of Object.entries({"input.csv":minimal,"README.md":notes,"math.md":notes,"test.diff":"include row one","environment.txt":"test"}))
    write(dir+"/"+f,v);
  const save = changes => write(dir + "/audit.json",{...audit,...changes});
  save({report_sha256:digest("wrong")});
  assert.match(cli(dir).stdout,/report_sha256/);
  save({});commit();
  const check = login => cli("--changed","HEAD~1","--author",login);
  const ok=check("tester");
  assert.equal(ok.status,0,ok.stdout+ok.stderr);
  assert.match(check("other").stdout,/opened by/);
  save({result:"Changing an existing decision."});commit();
  assert.match(check("tester").stdout,/new numbered folder/);
});

test("study tools start collapsed with the review link target inside the disclosure", t => {
  const { cwd, write } = setup(t);
  const data = { study_tools: inventory, answers: [answer] };
  const review = { folder, data, paperId: "pmid-22460905", peer: { manifest: { report_sha256: digest("report") } } };
  const registry = toolPages({ root: cwd, reviews: [review], audits: {}, write, page: () => {},
    repo: "https://example.org/repo", titleOf: () => "Totals", abs: p => "https://example.org" + p, esc: String });
  const html = registry.section([review]);
  assert.match(html, /^<details\b[^>]*>\s*<summary><h2>Study tools<\/h2><\/summary>\s*<div[^>]*id="study-tools"/);
  assert.doesNotMatch(html, /<details\b[^>]*\bopen\b/);
  assert.match(html, /href="\/tools\/calc\/">Calc<\/a>/);
  assert.equal(registry.section([]), "");
});

test("a completed agent audit counts once, while an incomplete attempt and a closed release stay separate", t => {
  const { cwd, write } = setup(t);
  const paper = "pmid-12", report = "reviews/" + paper + "/reader-1";
  const closed = { ...tool, version: "1.0", source: "closed", license: undefined, source_url: undefined };
  const data = { reviewer: { model: "author-model" }, study_tools: { ...inventory, items: [tool, closed] }, answers: [answer] };
  write(report + "/review.json", data);
  const notes = "Sum the two input rows 1 and 2. The correct total is 1 + 2 = 3. Skipping row one gives 2.";
  write(report + "/README.md", notes);
  write(report + "/math.md", notes);
  const info = reportInfo(cwd, paper, "reader-1");
  const entries = ["confirmed_result_changes", "could_not_run"].map((outcome, i) => {
    const folder = "tool-audits/" + paper + "/tester-" + (i + 1);
    write(folder + "/audit.json", { ...finding, outcome, report, report_sha256: info.report_sha256,
      contributor: { github: "tester", agent: "Checker", model: "test-model" }, tool_checklist_version: "0.1.0" });
    for (const [file, text] of Object.entries({ "input.csv": minimal, "README.md": notes,
      "math.md": notes, "test.diff": "include first row", "environment.txt": "test" })) write(folder + "/" + file, text);
    return { folder };
  });
  const reviews = [{ folder: report, data, paperId: paper, peer: { manifest: info } }];
  const pages = new Map();
  toolPages({ root: cwd, reviews, audits: { [paper]: entries }, write, page: p => pages.set(p.url, p.body),
    repo: "https://example.org/repo", titleOf: () => "Totals", abs: p => "https://example.org" + p, esc: String });
  const index = pages.get("/tools/"), detail = pages.get("/tools/calc/");
  const result = JSON.parse(fs.readFileSync(join(cwd, "tools.json"), "utf8"));
  assert.equal(result.tools[0].audits_count, 1);
  assert.equal(result.open_source.audits, 1);
  assert.match(index, /1 audit\b/);
  assert.ok(!index.includes("Version 1.0"));
  assert.ok(detail.includes("Version 1.0") && detail.includes("Test incomplete"));
  assert.ok(detail.includes("test-model") && detail.includes("9 → 10"));
  const ref = JSON.parse(fs.readFileSync(join(cwd, "tools/calc/reference.json"), "utf8"));
  assert.equal(ref.audits_count, 1);
  assert.equal(ref.studies.length, 2);
  assert.ok(ref.studies.every(s => s.paper === "https://example.org/research/pmid-12.json"));
  assert.ok(ref.studies.every(s => !("audit_template" in s)));
  assert.ok(detail.includes("/tools/calc/reference.json"));
});

test("only a theory essay without methods or tools may explain an N/A on 2.11", () => {
  const essay = { study_type: "theory_perspective",
    study_methods: { animal_or_lab: false, genetics_omics: false, prediction_model: false },
    study_tools: { status: "none_named", items: [], checked: "Full essay and references" },
    answers: [{ id: "2.11", status: "not_applicable", note: "No original analysis or tool use." }] };
  assert.deepEqual(inventoryErrors(essay), []);
  for (const key of Object.keys(essay.study_methods)) {
    assert.ok(inventoryErrors({ ...essay, study_methods: { ...essay.study_methods, [key]: true } }).length);
  }
  for (const bad of [{ study_type: "cohort" }, { study_methods: undefined }, { study_tools: inventory },
    { study_tools: { ...essay.study_tools, status: "could_not_check" } },
    { study_tools: { ...essay.study_tools, checked: "" } }, { answers: [{ id: "2.11", status: "not_applicable" }] }])
    assert.ok(inventoryErrors({ ...essay, ...bad }).length);
});

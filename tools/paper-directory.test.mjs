import test from "node:test";
import assert from "node:assert/strict";
import { citationPanel, directoryPage, network } from "./paper-directory.mjs";
import { researchFiles } from "./research.mjs";

const abs = p => "https://example.org" + p;
const esc = s => String(s).replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll('"', "&quot;");
const works = ["11","22","33","44"].map(pmid =>
  ({ pmid, title: "Paper <" + pmid + ">", url: abs("/p/pmid-" + pmid + "/") }));
const snapshot = { checked: "2026-12-20", papers: {
  11: { cited_by: ["22","33"], explore: true }, 22: { cited_by: ["33"] }, 33: { cited_by: [] }
} };
const report = { folder: "reviews/pmid-11/reader-1", data: { work: works[0],
  answers: [{ id:"10.8", note:"Reused two observations", locator:"Table 2" }] } };
const check = { source: report.folder, citing: "pmid-22", check: "10.8", label: "Shared data", note:"Two rows <shared>." };
const graph = network(snapshot, [check], works, [report], abs);

test("A check travels in both directions only along its documented edge", () => {
  const source = graph.get("11"), later = graph.get("22"), third = graph.get("33");
  assert.deepEqual(source.cited_by.map(x => x.pmid), ["22","33"]);
  assert.equal(source.cites.length, 0);
  const assessment = source.cited_by[0].assessment;
  assert.equal(assessment.evidence, abs("/" + report.folder + "/#a-10-8"));
  assert.equal(assessment.locator, "Table 2");
  assert.deepEqual(later.cites[0].assessment, assessment);
  assert.equal(later.cited_by[0].assessment, null);
  assert.deepEqual(third.cites.map(c => c.assessment), [null,null]);
  assert.equal(graph.get("44").checked, null);
  assert.equal(graph.get("44").linked_discoveries, null);
});

test("A citation check needs an exact report version, its locator and a matching edge", () => {
  const build = (checks, reports = [report]) => network(snapshot, checks, works, reports, abs);
  for (const change of [{source: report.folder+"2"}, {check:"1.1"}, {citing:"pmid-44"}, {note:""}])
    assert.throws(() => build([{...check, ...change}]), /Check citation evidence/);
  assert.throws(() => build([check,check]), /Check citation evidence/);
  assert.throws(() => build([check], [{...report, data:{...report.data, answers:[]}}]), /Check citation evidence/);
  assert.throws(() => build([{...check, citing:"pmid-11"}],
    [{...report, data:{...report.data, work:works[1]}}]), /Check citation evidence/);
});

test("Bad links cannot inflate citation counts", () => {
  for (const cited_by of [["11"],["22","22"],["55"]]) {
    assert.throws(() => network({papers:{11:{cited_by}}}, [], works, [], abs), /Self-citation|Unmatched target/);
  }
  assert.throws(() => network(snapshot, [], [...works,works[0]], [], abs), /Duplicate PMID/);
});

test("Separate evidence from citation-only links and discovery suggestions", () => {
  const html = citationPanel(graph.get("11"), [], esc);
  assert.match(html, /Paper &lt;22>/);
  assert.match(html, /Two rows &lt;shared>/);
  assert.match(html, /Citation only · reliance unverified/);
  assert.match(html, /linkeddiscoveries\.ncbi\.nlm\.nih\.gov\/11\//);
  assert.equal(html.match(/Check 10\.8/g).length, 1);
  assert.doesNotMatch(citationPanel(graph.get("44"), [], esc), /Linked Discoveries/);
  assert.doesNotMatch(citationPanel(undefined, [], esc), /href=.*pubmed/);
});

test("One paper can have many aliases without implying that notices were checked", () => {
  const files = new Map();
  const record = { work: {...works[0], doi: "10.1234/abc", pmcid: "PMC12345"}, paper_ids:["pmid-11"], record:false,
    addresses:{page:works[0].url,by_id:["paper.json"]}, citations:graph.get("11"), recomputed:[], notes:{count:0} };
  const refs = researchFiles({entries:[{record, reviews:[], tasks:[]}], tools:[], abs, cite:()=>"", date:snapshot.checked,
    write:(key,value) => files.set(key,value) });
  for (const id of ["11","PMC12345","10.1234/abc"]) {
    assert.equal(files.get("research/" + id + ".json"), files.get("research/pmid-11.json"));
    assert.match(files.get("research/" + id + ".txt"), /Editorial citation check/);
  }
  const rows = JSON.parse(files.get("research.json")).papers;
  assert.equal(rows.length, 1);
  assert.equal(rows[0].notices, null);
  assert.equal(rows[0].cited_by_here, 2);
  assert.equal(refs[0].json, abs("/research/pmid-11.json"));
});

test("Filters reflect reviews, confirmations, notices and assessments independently", () => {
  const entries = works.map((w, i) => ({
    ref:{paper:w, record_page:w.url, paper_ids:["pmid-"+w.pmid], reviews:[], traces:[], arithmetic:i === 2 ? [{what:"Fraction"}] : [],
      official_notices:i === 2 ? [{type:"correction"}] : [], citations:graph.get(w.pmid),
      text:abs("/research/"+w.pmid+".txt"), json:abs("/research/"+w.pmid+".json")},
    reviews:i ? [] : [{...report, lead:{headline:"Headline"}, peer:{summary:{status:"confirmed"}}}]
  }));
  const html = directoryPage(entries, {esc, abs, rank:new Map([[report.folder,0]]), badge:()=>"", effect:()=>"", impact:()=>""});
  assert.equal(html.match(/class="paper-row"/g).length, 4);
  assert.match(html, /data-tags="all reviewed confirmed reliance"/);
  assert.match(html, /data-tags="all unreviewed notices numbers"/);
  assert.match(html, /data-view="numbers"[^>]*>Recalculations <span>1<\/span>/);
  assert.match(html, /href="\/p\/pmid-33\/#numbers"/);
  assert.equal(html.match(/data-tags="all unreviewed"/g).length, 2);
  assert.match(html, /href="\/p\/pmid-11\/#downstream"/);
  assert.doesNotMatch(html, /Paper <33>/);
});

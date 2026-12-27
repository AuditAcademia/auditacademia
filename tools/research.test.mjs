import test from "node:test";
import assert from "node:assert/strict";
import { lookupIds, researchFiles } from "./research.mjs";

const abs = path => "https://example.org" + path;
const paper = { title: "Study", authors: "Example A", year: "2020", doi: "10.1234/Bib/Paper.1",
  pmid: "123456", pmcid: "PMC9000", source: "https://doi.org/10.1234/Bib/Paper.1" };
const record = {
  paper_ids: ["pmid-123456","doi-10-1234-bib-paper-1"], work: paper,
  source_checks: [{ provider:"PubMed", status:"notice_found", checked_at:"2026-01-01", source:"https://example.org/pubmed" }],
  notices: [{ type:"retraction", date:"2025-11-05", source:"https://example.org/notice" }],
  recomputed: [], notes: { count:0 }, addresses:{ page:abs("/r/study/"), by_id:[abs("/paper/pmid-123456.json")] }
};
const sub = { data: { reviewer:{model:"fixture"}, answers:[{id:"6.17",locator:"Table 1",note:"One of four."}],
    claim_change:{ finding:"One event.", retained:"Totals agree.", resolve:"Check the supplement." } },
  who:"reader", folder:"reviews/pmid-123456/reader-2", lead:{headline:"A finding",check:"6.17"},
  impacts:[{claim:"A claim", impact:"changes", reason:"Reason", scope:"Only one arm"}],
  peer: {summary:{ status:"pending", models_counted:2, required:3, disputes:1 }},
  concerns:{summary:{count:0}} };
const entry = {record, reviews:[{...sub,replacedBy:sub,folder:"reviews/pmid-123456/reader-1"},sub],
  tasks:[{kind:"Trace reuse",id:"example",title:"The citation"}, {kind:"Recompute",id:"unrelated"}]};
function files(entries = [entry]) {
  const files = new Map();
  researchFiles({ entries, write:(file,value)=>files.set(file,value), tools:[], abs, repo:"https://example.org/code",
    date:"2026-01-02", cite:w=>w.authors, aId:id=>"a-"+id.replaceAll(".","-"),
    inventory:()=>({status:"not_inventoried",items:[]}) });
  return files;
}

test("agent briefs distinguish a source check from a repeated calculation", () => {
  const check = { checked_by:"Audit Academia with AI assistance", note:"The table counts visits.",
    source:"https://example.org/paper", location:"Table 2", counts_as_repeat:false };
  const recomputed = [{ what:"Follow-up", where:"Table 2", reported:"25", computed:"27",
    result:"does_not_follow", source:"https://example.org/entry", mismatch_standing:"unverified",
    maintainer_source_check:check }];
  const f = files([{...entry, record:{...record, recomputed}}]);
  assert.deepEqual(JSON.parse(f.get("research/123456.json")).arithmetic[0].maintainer_source_check, check);
  assert.match(f.get("research/123456.txt"), /The table counts visits\.[\s\S]+does not count as a repeat/);
});

test("one index entry and one brief per paper across all ID aliases and formats", () => {
  const f=files();
  const index=JSON.parse(f.get("research.json"));
  assert.equal(index.papers.length,1);
  assert.equal(index.papers[0].text,abs("/research/123456.txt"));
  for (const ext of ["txt","json"]) {
    const expected=f.get("research/123456."+ext);
    assert.ok(expected);
    for (const name of ["pmid-123456","PMC9000","pmc9000","10.1234/bib/paper.1","10.1234/Bib/Paper.1","doi-10-1234-bib-paper-1"])
      assert.equal(f.get("research/"+name+"."+ext),expected);
  }
  assert.throws(()=>files([entry,entry]),/Duplicate research identifier/);
  for (const doi of ["10.1234/../path","10.1234/x\\z","10.1234/./a","10.1234/x?bad","10.1234/aux"])
    assert.ok(!lookupIds({...record,work:{doi}}).includes(doi));
});

test("dated official notices and current reviewer evidence stay distinct", () => {
  const f=files(), r=JSON.parse(f.get("research/123456.json")), text=f.get("research/123456.txt");
  assert.deepEqual(r.official_notices,record.notices);
  assert.deepEqual(r.source_checks,record.source_checks);
  assert.equal(r.reviews.length,1);
  const [v]=r.reviews;
  assert.equal(v.status,"unverified");
  assert.equal(v.peer_view.disputes,1);
  assert.equal(v.evidence.url,abs("/"+sub.folder+"/#a-6-17"));
  assert.equal(v.claims[0].url,abs("/"+sub.folder+"/#impact-0"));
  assert.equal(v.claims[0].scope,"Only one arm");
  assert.deepEqual(r.traces.map(t=>t.url),[abs("/t/example/")]);
  for (const s of ["retraction","2025-11-05","Table 1","Totals agree.","Check the supplement.","2/3","A finding"])
    assert.ok(text.includes(s),s);
  assert.doesNotMatch(text,/reader-1|join\.txt|audit_template|unrelated/);
});

test("submissions without an official record do not become a notice check", () => {
  const f=files([{record:{...record,record:false,paper_ids:["pmid-123456"],work:undefined,
    notices:undefined,source_checks:undefined}, reviews:[],tasks:[]}]);
  const r=JSON.parse(f.get("research/pmid-123456.json"));
  assert.equal(r.record,false);
  assert.equal(r.as_of,null);
  assert.equal(r.paper,null);
  assert.equal(JSON.parse(f.get("research.json")).papers[0].notices,null);
  assert.match(f.get("research/pmid-123456.txt"),/No official notice lookup/);
  assert.ok(!f.has("research/PMC9000.json"));
});

test("research briefs include current omission assessments, supporting evidence and the independent input", () => {
  const missed = { assessment: "I looked for excluded observations in the table of visit counts.", check: "6.17",
    findings: [{ concern: "An extra row is listed.", impact: "unchanged", locator: "Table 3", source_url: "https://example.org/paper" }] };
  const peer = { status: "current", contributor: { github: "example", model: "another-model" },
    opinion: "The calculation in the initial review matches the published result.", opinion_check: "6.17",
    decision: "confirm", missed, missed_url: abs("/" + sub.folder + "/#missed-example-2") };
  const decisions = [peer, { ...peer, status: "outdated", missed: { ...missed, assessment: "Old issue." } }];
  const input = abs("/" + sub.folder + "/peer-view-input.json");
  const f = files([{ ...entry, reviews: [{ ...sub, peer: { summary: { ...sub.peer.summary, input }, manifest: { decisions } } }] }]);
  const p = JSON.parse(f.get("research/123456.json")).reviews[0].peer_view;
  assert.equal(p.input, input);
  assert.deepEqual(p.opinions[0].missed, missed);
  assert.equal(p.opinions[0].missed_url, peer.missed_url);
  const brief = f.get("research/123456.txt");
  assert.ok(brief.includes(missed.assessment) && brief.includes(missed.findings[0].source_url));
  assert.doesNotMatch(brief, /Old issue/);
});

test("research briefs attribute current opinions without carrying over replaced judgments", () => {
  const peer = { status: "current", contributor: { github: "example", model: "another-model" },
    opinion: "The result holds only for the rows the reviewer was able to check.",
    opinion_check: "6.17", decision: "inconclusive", opinion_url: abs("/" + sub.folder + "/#peer-example-2") };
  const decisions = [peer, { ...peer, status: "replaced", opinion: "Older assessment" }];
  const f = files([{ ...entry, reviews: [{ ...sub, peer: { ...sub.peer, manifest: { decisions } } }] }]);
  const value = JSON.parse(f.get("research/123456.json")).reviews[0].peer_view;
  assert.deepEqual(value.opinions, [{ reviewer: "example", model: "another-model", decision: "inconclusive",
    opinion: peer.opinion, check: "6.17", url: peer.opinion_url }]);
  assert.equal(value.models_counted, 2);
  assert.match(f.get("research/123456.txt"), /Peer opinion · another-model · @example · inconclusive/);
});

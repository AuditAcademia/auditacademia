import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import { buildOncology, oncologyPage, oncologyCsv } from "./oncology.mjs";

const data = JSON.parse(fs.readFileSync(new URL("../src/data/oncology-priorities.json", import.meta.url)));
const blank = { liveReviews: [], records: [], tasks: [], abs: p => "https://example.org"+p, headlineOf: r => r.headline };
const esc = s => String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll('"',"&quot;");

test("oncology list reconciles the candidate sets, exclusions, citation links and 100 study questions", () => {
  const built = buildOncology(data, blank);
  assert.deepEqual(built.counts, { papers:100, reviewed:0, open:100, nci_cited:43, linked_notice:12 });
  assert.equal(new Set(built.papers.map(p => p.first_question)).size,100);
  assert.equal(new Set(built.papers.map(p => p.section)).size,10);
  for (const p of built.papers) assert.ok(!p.reviews.length && p.status === "open");
  for (const change of [{rank:3}, {pmid:data.papers[1].pmid}, {article:"https://example.org"},
    {trial_search_rank:250}, {first_question:"A proven defect"}, {notice_link:"file:///local"}]) {
    const bad=structuredClone(data);
    Object.assign(bad.papers[0],change);
    assert.throws(() => buildOncology(bad,blank));
  }
});

test("oncology review and trace links require a current report for the right PMID or DOI", () => {
  const [a,b,c] = data.papers;
  const rev = { folder:"reviews/pmid-"+a.pmid+"/test-2", data:{work:{pmid:a.pmid}}, headline:"Review test < & >" };
  const second={...rev, folder:rev.folder.replace("test-2","test-3")};
  const other={...rev, folder:"reviews/doi-other/test-1",data:{work:{doi:c.doi.toUpperCase()}}};
  const built = buildOncology(data,{...blank, liveReviews:[rev,second,other],
    records:[{work:{pmid:b.pmid},slug:"unreviewed"}],
    tasks:[{report:{folder:rev.folder}, id:"result"},{report:{folder:"different"},id:"wrong"}]});
  assert.equal(built.counts.reviewed,2);
  assert.equal(built.papers[0].reviews.length,2);
  assert.equal(built.papers[0].reviews[0].trace,"https://example.org/t/result/");
  assert.equal(built.papers[0].reviews[1].trace,null);
  assert.equal(built.papers[1].status,"open");
  assert.equal(built.papers[1].record,"https://example.org/r/unreviewed/");
  assert.equal(built.papers[2].status,"reviewed");
  assert.equal(built.papers[2].reviews[0].trace,null);
  const html = oncologyPage(built,esc);
  assert.equal((html.match(/<article class="onco-row"/g)||[]).length,100);
  assert.ok(html.includes("Review test &lt; &amp; >") && !html.includes("/t/wrong/"));
  for (const p of built.papers) assert.ok(html.includes('id="rank-'+p.rank+'"'));
  assert.ok(!html.includes("undefined"));
  assert.ok(oncologyCsv(built).includes("https://example.org/t/result/"));
});

test("oncology CSV is a public source list with escaped fields and no private archive paths", () => {
  const snapshot=buildOncology(data,blank);
  snapshot.papers[0].title='A "quoted" title, with a comma';
  const csv=oncologyCsv(snapshot);
  assert.equal(csv.trim().split("\r\n").length,101);
  assert.ok(csv.includes('"A ""quoted"" title, with a comma"'));
  for (const output of [csv, JSON.stringify(snapshot)]) assert.doesNotMatch(output,/file:\/\/|[a-z]:[\\/]{1,2}(?:Users|AuditAcademia)\b|_sources\//i);
  snapshot.papers[0].title="=bad";
  assert.throws(()=>oncologyCsv(snapshot));
});

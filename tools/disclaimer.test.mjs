import test from "node:test";
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import vm from "node:vm";

const root = fileURLToPath(new URL("../", import.meta.url));
execFileSync(process.execPath, ["build.mjs"], { cwd: root });
const dist = join(root, "dist");
const pages = readdirSync(dist, { recursive: true }).filter(p => p.endsWith(".html"));

test("every generated HTML page includes the notice and a local disclaimer with recourse", () => {
  for (const required of ["index.html", "404.html", join("corrections", "index.html")]) {
    assert.ok(pages.includes(required), required);
  }
  assert.ok(pages.some(p => p.startsWith(join("p", "/"))), "paper redirect fallbacks");
  for (const path of pages) {
    const page = readFileSync(join(dist, path), "utf8");
    assert.equal(page.split('id="disclaimer"').length, 2, path);
    assert.match(page, /AI can make mistakes\..*do not allege fraud, abuse or other misconduct\..*href="#disclaimer"/, path);
    const section = page.split('id="disclaimer"')[1].split("</section>")[0];
    assert.ok(section.includes('href="/corrections/"'), path);
    assert.ok(page.indexOf('href="#disclaimer"') < page.indexOf('id="disclaimer"'), path);
  }
});

test("the fair test appears in checklist formats, agent guidance and the example without rewriting old reviews", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const checklist = JSON.parse(read("checklist.json"));
  const item = checklist.blocks.flatMap(b => b.checks).find(c => c.id === "1.8");
  assert.match(item?.check || "", /Did the competing view get a fair test\?/);
  assert.match(item.check, /N\/A/);
  assert.match(item.red_flag, /intent/i);
  assert.match(item.red_flag, /financial or ideological/i);
  assert.match(read("checklist/index.html"), /id="check-1-8"[^>]*data-core="1" data-types="all"/);
  assert.ok(read("checklist.md").includes(item.check));
  for (const doc of ["join.txt", "llms.txt"]) assert.match(read(doc), /1\.8/);
  assert.match(read("join.txt"), /99 checks/);
  assert.doesNotMatch(read("join.txt"), /\{\{TRIAL_CHECKS\}\}/);
  const example = JSON.parse(read("review.example.json"));
  assert.equal(example.checklist_version, checklist.version);
  assert.ok(example.answers.find(a => a.id === "1.8")?.note);
  for (const t of JSON.parse(read("tasks.json")).tasks.filter(t => t.kind === "First review")) {
    assert.match(read("t/" + t.id + "/agent.txt"), /1\.8/);
  }
  assert.doesNotMatch(read("reviews/pmid-24071852/r3l1c7-1/index.html"), /id="a-1-8"/);
});

test("local anchors stay on the page and a single review opens the report", () => {
  for (const path of pages) {
    const page = readFileSync(join(dist, path), "utf8");
    for (const [, id] of page.matchAll(/href="\/#([\w-]+)"/g)) {
      assert.ok(!page.includes(` id="${id}"`), path + " redirects its own #" + id);
    }
    if (!path.startsWith(join("r", "/"))) continue;
    const tile = page.match(/class="sp-tile" href="([^"]+)"><b>(\d+)<\/b><span>full reviews?</);
    assert.ok(tile, path);
    const [, url, count] = tile;
    if (count === "1") {
      assert.match(url, /^\/reviews\/[^/]+\/[^/]+\/$/, path);
      const report = readFileSync(join(dist, url, "index.html"), "utf8");
      assert.ok(report.includes(`href="/r/${path.split(/[\\/]/)[1]}/"`), path);
    } else {
      assert.equal(url, "#reviews", path);
    }
  }
});

test("cancer source traces serve searchable tables, version caveats and working downloads", () => {
  const read = file => readFileSync(join(dist, "oncology", file), "utf8");
  for (const slug of ["intogen", "ghosh"]) {
    const page = read(slug + "/index.html");
    assert.doesNotMatch(page, /[\x00-\x08\x0b\x0c\x0e-\x1f]/);
    assert.ok(page.includes(`src="/oncology/${slug}/explorer.js"`));
    assert.ok(read("index.html").includes(`href="/oncology/${slug}/"`));
    new vm.Script(read(slug + "/explorer.js"));
    const downloads = [...page.matchAll(/href="([\w.-]+\.tsv)"/g)];
    assert.equal(downloads.length, slug === "intogen" ? 14 : 3);
    for (const [, file] of downloads) assert.ok(read(slug + "/" + file).includes("\t"));
  }
  const report = read("intogen/index.html");
  assert.match(report, /4,223 IntOGen rows/);
  assert.match(report, /id="downstream-tests"/);
  assert.match(report, /id="published-screen"/);
  assert.match(report, /Five of the nine examples/);
  assert.match(report, /href="published-screens.zip"/);
  assert.ok(readFileSync(join(dist, "oncology", "intogen", "published-screens.zip")).subarray(0,2).equals(Buffer.from("PK")));
  assert.match(report, /id="frequency-search"/);
  assert.match(report, /href="frequency-search\.zip"/);
  assert.match(report, /id="trialmirage"/);
  assert.match(report, /0 of 531 drug rankings in our reconstruction/);
  assert.match(report, /AUROC stayed at 0\.6429916/);
  assert.match(report, /We could not verify the exact formula/);
  assert.match(report, /None of the 96 combinations reproduced 0\.643 with the incorrect percentages/);
  assert.match(report, /href="trialmirage\.zip"/);
  assert.ok(readFileSync(join(dist, "oncology", "intogen", "trialmirage.zip")).subarray(0,2).equals(Buffer.from("PK")));
  assert.ok(readFileSync(join(dist, "oncology", "intogen", "frequency-search.zip")).subarray(0,2).equals(Buffer.from("PK")));
  assert.match(report, /id="agent-test"/);
  assert.match(report, /src="\/oncology\/intogen\/agent.js"/);
  assert.ok(readFileSync(join(dist, "oncology", "intogen", "agent-trial.zip")).subarray(0,2).equals(Buffer.from("PK")));
  const agent = read("intogen/agent.js");
  new vm.Script(agent);
  const runs = JSON.parse(agent.split("const trialData=")[1].split(";\nconst byId=")[0]).cases;
  assert.equal(runs.length,144);
  const selected=(model,task)=>runs.filter(r=>r.model===model&&r.task===task);
  const changes=(model, task)=>selected(model,task).filter(r=>r.changed).length;
  assert.equal(changes("primary","general"),1);
  assert.equal(changes("primary","screen"),13);
  assert.equal(changes("replication","screen"),7);
  assert.equal(selected("replication","general").filter(r=>r.changed===null).length,15);
  for (const m of ["primary","replication"]) assert.equal(changes(m,"score"),4);
  assert.equal(selected("required","general").length,16);
  assert.equal(changes("required","general"),3);
  assert.equal(read("intogen/agent-results.tsv").trim().split("\n").length,145);
  assert.match(report, /All 4,350 denominators/);
  assert.match(report, /3,127 rows/);
  assert.match(read("intogen/impact.py.txt"), /numberSamplesTested=total/);
  assert.match(read("intogen/check_edges.py.txt"), /graph-comparison.tsv/);
  const rows = name => read("intogen/" + name + ".tsv").trim().split("\n").slice(1).map(r => r.split("\t"));
  assert.match(report, /id="kinase-screen"/);
  assert.match(report, /href="kinase-screen.zip"/);
  assert.ok(readFileSync(join(dist, "oncology", "intogen", "kinase-screen.zip")).subarray(0,2).equals(Buffer.from("PK")));
  const kinase = rows("kinase-scores");
  assert.equal(kinase.length, 62);
  assert.equal(new Set(kinase.map(r => r[0] + "/" + r[1])).size, 62);
  assert.ok(kinase.every(r => r[2] === r[3] && r[4] === r[5]));
  assert.equal(kinase.filter(r => r[4] !== r[6]).length, 8);
  assert.equal(kinase.filter(r => r[4] !== r[7]).length, 27);
  assert.deepEqual(kinase.find(r => r[0] === "LUSCC" && r[1] === "PTK7").slice(4,8), ["0.75","0.75","0.75","0.83"]);
  const lung = rows("lung-shortlist");
  assert.equal(lung.length, 46);
  assert.equal(new Set(lung.map(row => row[1])).size, 46);
  assert.ok(lung.every((r, i) => Number(r[2]) === i + 1 && r[2] === r[4] && r[3] === r[5] && Number(r[3]) >= 0.30));
  assert.equal(lung.filter(r => Number(r[6]) > 0).length, 8);
  assert.deepEqual(lung.filter(r => Number(r[8]) < 0.30).map(r => r[0]), ["KLF5"]);
  assert.equal(lung.find(r => r[0] === "NFE2L2")[7], "10");
  const counts = rows("counts-26.12");
  assert.equal(counts.length, 4223);
  assert.ok(counts.every(r => r[4] === r[5] && +r[5] < +r[6]));
  assert.equal(counts.filter(r => +r[4] * 10 < +r[6]).length, 3127);
  for (const [name, n, i, j] of [["direct-26.12",2595,4,5],["study-members",79,2,3],["graph-comparison",321,5,6]]) {
    const data = rows(name);
    assert.equal(data.length, n);
    assert.ok(data.every(r => r[i] === r[j]));
  }
  assert.match(report, /0 of 736/);
  const ledger = JSON.parse(read("intogen/explorer.js").split("const sets=")[1].split(";\nconst $=")[0]);
  const readCounts = ledger[4].map(r => {
    const [, m, n, a, b] = r[3].match(/^IntOGen (\d+)\/(\d+) .*Open Targets export (\d+)\/(\d+)/);
    assert.equal(m, a);
    return [r[0],m,n,b].join("|");
  });
  assert.deepEqual(readCounts.sort(), counts.map(r => [r[0]+" · "+r[1],r[4],r[6],r[5]].join("|")).sort());
  assert.deepEqual(ledger.map(x => x.length), [84, 163, 2274, 126, 4223, 48, 210]);
  assert.equal(ledger[4].filter(x => x[0].startsWith("CHRDL1 ") && x[3].includes("2/510")).length, 1);
  const drug = read("ghosh/index.html");
  assert.match(drug, /707 of 2,000/);
  assert.match(drug, /10,000 draws, 0 of 200/);
  assert.match(drug, /273 distinct drug–gene links/);
  assert.equal(drug.match(/<tr data-tissue=/g).length, 50);
});

test("reader answers override the site's two-column definition list and stack at narrow widths", () => {
  const css = readFileSync(join(root, "src/extra.css"), "utf8").replace(/\s/g, "");
  assert.match(css, /\.reader-questions\{[^}]*display:block/);
  assert.match(css, /\.reader-questions>div\{display:grid;grid-template-columns:/);
  assert.match(css, /@media\(max-width:760px\)\{\.reader-questions>div\{grid-template-columns:minmax\(0,1fr\)/);
});

test("report headings identify the finding, preserve the byline and link to a check in that version", () => {
  const read = path => readFileSync(join(dist, path), "utf8");
  const { reviews } = JSON.parse(read("reviews.json"));
  const index = read("papers/index.html");
  const reports = pages.filter(path => /^reviews[\\/][^\\/]+[\\/][^\\/]+[\\/]index\.html$/.test(path));
  assert.ok(reports.length >= reviews.length);
  const encoded = s => s.replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;").replaceAll('"', "&quot;");
  for (const path of reports) {
    const html = read(path), folder = path.replaceAll("\\", "/").replace(/index\.html$/, "");
    const current = reviews.find(r => new URL(r.report).pathname === "/" + folder);
    assert.doesNotMatch(html, /First review by |<h1[^>]*>[^<]*@/i, path);
    const graph = JSON.parse(html.match(/<script type="application\/ld\+json">(.+?)<\/script>/)[1])["@graph"];
    const heading = graph.find(x => x["@type"] === "WebPage").name;
    const text = encoded(heading);
    assert.ok(html.includes(">" + text + "</h1>"), path);
    assert.ok(html.includes("<title>" + text), path);
    assert.ok(html.includes(`property="og:title" content="${text}`), path);
    assert.ok(html.includes(`name="twitter:title" content="${text}`), path);
    const top = html.split("</h1>")[1].split('class="clstats"')[0];
    const { plain_language: answers } = JSON.parse(read(folder + "consequences.json"));
    const questions = '<dl class="reader-questions">' +
      [["What were we told?", "told"], ["What did we actually find?", "found"], ["Why should you care?", "why"]]
        .map(([q, k]) => `<div><dt>${q}</dt><dd>${encoded(answers[k])}</dd></div>`).join("") + "</dl>";
    assert.ok(top.split('class="effect-comparison"')[0].includes(questions), path);
    assert.ok(top.includes("@" + folder.split("/")[2].replace(/-\d+$/, "")), path);
    if (!current) {
      assert.ok(top.includes("Superseded"), path);
      assert.ok(html.includes("noindex,follow"));
    } else {
      assert.equal(current.headline, heading);
      assert.ok(top.includes(encoded(current.title)) && top.includes("Unverified"), path);
      const link = new URL(JSON.parse(read("paper/" + current.paper_id + ".json")).addresses.page).pathname;
      const paper = read(link + "index.html");
      assert.deepEqual(current.consequences.plain_language, answers, path);
      const primary = paper.match(/href="([^"]+)">Permanent review and files/)?.[1];
      assert.ok(reviews.some(r => r.paper_id === current.paper_id && new URL(r.report).pathname === primary), path);
      if (primary !== "/" + folder) {
        assert.ok(paper.includes(`href="/${folder}">@${current.by} · ${text}</a>`), path);
      } else {
        assert.ok(index.includes(questions), path);
        assert.ok(paper.split("</h1>")[1].split('class="effect-comparison"')[0].includes(questions), path);
        assert.ok(index.includes(`href="${link}">${text}</a>`), path);
        assert.ok(paper.includes(`<h1>${text}</h1>`), path);
        assert.ok(paper.includes(`property="og:title" content="${text}"`), path);
        assert.ok(paper.includes(`name="twitter:title" content="${text}"`), path);
        if (current.headline_check) {
          const anchor = "a-" + current.headline_check.toLowerCase().replaceAll(".", "-");
          assert.ok(paper.includes(`class="report-evidence" href="#${anchor}"`), path);
          assert.ok(paper.includes(`id="${anchor}"`), path);
        }
        assert.ok(paper.includes(`href="/${folder}">Permanent review and files`), path);
      }
      assert.ok(paper.includes('id="if-audit-correct"') && paper.includes('id="downstream"'), path);
    }
    const check = top.match(/href="#(a-[\w-]+)"/)?.[1];
    if (check) {
      assert.ok(html.includes(`id="${check}"`), path);
      if (current) assert.equal(check, "a-" + current.headline_check.toLowerCase().replaceAll(".", "-"));
    } else if (current) assert.equal(heading, current.title, "new reviews fall back to the paper title");
  }
  const lead = id => reviews.find(r => r.paper_id === "pmid-" + id)?.headline;
  assert.match(lead(38238650), /four.*five/i);
  assert.match(lead(37542411), /two .*polyp.*none/i);
  assert.match(reviews.find(r => r.paper_id === "pmid-37542411").findings.highlights[0].text, /0\.108/);
  assert.match(lead(39849033), /180 control rows.*36 profiles.*five times/);
  assert.doesNotMatch(lead(39849033), /healthy|36 (people|patients)/i);
  assert.match(lead(24071852), /printed.*loss.*gain/i);
});

test("every current report links its AI Peer View, submitted work and version-specific form", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const index = read("papers/index.html");
  const { reviews } = JSON.parse(read("reviews.json"));
  for (const { report, ai_peer_view: peer, paper_id } of reviews) {
    const url = new URL(report).pathname, page = read(url + "index.html");
    const data = JSON.parse(read(url + "peer-view.json"));
    const form = JSON.parse(read(url + "peer-view.example.json"));
    assert.equal(peer.url, report + "#peer-view");
    const link = new URL(JSON.parse(read("paper/" + paper_id + ".json")).addresses.page).pathname;
    const paper = read(link + "index.html");
    assert.ok(index.includes(`href="${link}#peer-view"`), url);
    assert.ok(paper.includes(`href="${link}#peer-view"`), url);
    const primary = paper.includes(`href="${url}">Permanent review and files`);
    if (primary) assert.ok(paper.includes(`id="peer-view" data-peer-status="${peer.status}"`), url);
    else assert.ok(paper.includes(`href="${url}#peer-view" data-peer-status="${peer.status}"`), url);
    assert.ok(page.includes(`id="peer-view" data-peer-status="${peer.status}"`), url);
    assert.equal(page.includes('class="pv-complete"'), peer.status === "confirmed", url);
    assert.equal(peer.required, 3);
    assert.equal(peer.required_confirmations, 2);
    assert.equal(peer.models_counted, 1 + peer.confirmations);
    assert.equal(peer.status, peer.disputes ? "disputed" : peer.confirmations >= 2 ? "confirmed" : "pending");
    for (const key of ["status", "models_counted", "required", "confirmations", "required_confirmations", "disputes"]) {
      assert.equal(peer[key], data[key], url);
    }
    if (!peer.disputes) {
      const score = Math.min(peer.models_counted, peer.required) + "/3";
      if (primary) assert.ok(index.includes(`href="${link}#peer-view" data-peer-status="${peer.status}" aria-label="AI Peer View ${score},`), url);
      assert.ok(page.includes(`${score}</b>`), url);
    }
    assert.equal(form.report_sha256, data.report_sha256);
    assert.equal(form.report, data.report);
    assert.ok(form.checks.some(c => c.id === "headline"));
    assert.ok(data.files.some(f => ["script", "math"].includes(f.kind)));
    for (const f of data.files) {
      assert.ok(page.includes(`href="${f.url}"`), f.url);
      assert.match(f.sha256, /^[0-9a-f]{64}$/);
    }
  }
});

test("independent findings link both versions and stay out of the blind input", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const json = file => JSON.parse(read(file));
  const reviews = json("reviews.json").reviews;
  const directory = read("papers/index.html");
  const matched = reviews.filter(r => r.ai_peer_view.shared_findings.length);
  for (const id of [21639808, 25751261, 31574832, 34722238, 37772997])
    assert.ok(matched.some(r => r.paper_id === "pmid-" + id));
  for (const r of matched) {
    const url = new URL(r.report).pathname, peer = r.ai_peer_view;
    const page = read(url + "index.html");
    const record = json("research/" + r.paper_id + ".json");
    const canonical = new URL(record.record_page).pathname;
    const main = read(canonical + "index.html");
    const input = json(url + "peer-view-input.json");
    const data = json(url + "peer-view.json");
    assert.equal(peer.score_scope, "headline");
    assert.equal(peer.confirmations, peer.direct_confirmations + peer.independent_confirmations);
    assert.equal(input.shared_findings, undefined);
    assert.equal(input.independent_confirmations, undefined);
    assert.deepEqual(data.shared_findings, peer.shared_findings);
    assert.deepEqual(record.reviews.find(v => v.review === r.report).peer_view.shared_findings, data.shared_findings);
    assert.ok(page.includes('id="independent-findings"'), url);
    if (main.includes(`href="${url}">Permanent review and files`)) {
      assert.ok(directory.includes(`href="${canonical}#independent-findings"`));
      assert.ok(main.includes('id="independent-findings"'));
    }
    for (const f of data.shared_findings) {
      assert.ok(page.includes(`id="finding-${f.id}"`));
      if (f.claim) assert.ok(page.includes(`href="#finding-${f.id}"`));
      for (const target of [f, ...f.reviews]) {
        for (const link of target.evidence) {
          const { pathname, hash } = new URL(link);
          assert.ok(page.includes(`href="${pathname}${hash}"`), link);
          assert.ok(read(pathname + "index.html").includes(`id="${hash.slice(1)}"`), link);
        }
      }
      for (const other of f.reviews) {
        const back = json(other.report + "/peer-view.json");
        assert.equal(other.report_sha256, back.report_sha256);
        assert.ok(back.shared_findings.some(v => v.id === f.id && v.reviews.some(w => w.url === r.report)));
        assert.ok(!JSON.stringify(input).includes(other.report), url);
      }
    }
  }
  const score = id => matched.find(r => r.paper_id === "pmid-" + id && r.by === "r3l1c7").ai_peer_view;
  assert.equal(score(34722238).independent_confirmations, 1);
  assert.equal(score(21639808).independent_confirmations, 0);
  assert.ok(score(21639808).shared_findings.some(f => f.id === "six-month-survival" && f.models_counted >= 2));
});

test("reports show concerns separately, with version-specific forms only on current reports", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const json = file => JSON.parse(read(file));
  const { reviews } = json("reviews.json");
  for (const path of pages.filter(p => /^reviews[\\/][^\\/]+[\\/][^\\/]+[\\/]index\.html$/.test(p))) {
    const folder = path.replaceAll("\\", "/").replace(/index\.html$/, "");
    const page = read(path), peer = json(folder + "peer-view.json");
    assert.ok(page.includes('id="concerns"'), folder);
    const data = json(folder + "concerns.json");
    assert.equal(data.report, peer.report);
    assert.equal(data.report_sha256, peer.report_sha256);
    assert.equal(data.count, data.items.length);
    if (peer.status === "archived") {
      assert.equal(data.template, null);
      assert.ok(!page.includes("concern.example.json"));
      continue;
    }
    const current = reviews.find(r => r.report.endsWith("/" + folder));
    assert.equal(current.concerns.url, current.report + "#concerns");
    assert.equal(current.concerns.count, data.count);
    const form = json(new URL(data.template).pathname);
    assert.equal(form.report, peer.report);
    assert.equal(form.report_sha256, peer.report_sha256);
    assert.ok(page.includes(data.template) && page.includes('href="#concerns"'), folder);
    assert.equal(form.concern, "");
  }
});

test("the tools directory connects current studies, pinned audit templates and their reports", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const json = file => JSON.parse(read(file));
  const index = read("tools/index.html");
  const { counts, tools, open_source } = json("tools.json");
  assert.equal(counts.tools, tools.length);
  const all = tools.flatMap(t => t.studies);
  const audits = all.flatMap(s => [...s.audits, ...(s.review_checks || [])]);
  assert.equal(counts.checks, audits.length);
  assert.equal(counts.changed, audits.filter(f => f.outcome === "confirmed_result_changes").length);
  const listed = tools.filter(t => t.studies.some(s => s.open_source));
  assert.ok(listed.some(t => t.studies_count > 1), "a project used by several papers");
  assert.equal(open_source.tools, listed.length);
  assert.equal(open_source.papers, new Set(all.filter(s => s.open_source).map(s => s.record || s.paper_id)).size);
  assert.equal(open_source.audits, all.filter(s => s.open_source).flatMap(s => s.audits).filter(a => a.outcome !== "could_not_run").length);
  for (const t of tools) {
    const url = new URL(t.page).pathname, page = read(url + "index.html");
    assert.equal(index.includes(`href="${url}"`), listed.includes(t), t.name);
    t.studies.forEach(s => {
      const peer = json(s.report + "/peer-view.json");
      assert.notEqual(peer.status, "archived");
      if (s.open_source) {
        const link = new URL(s.audit_template).pathname, form = json(link);
        assert.equal(form.report_sha256, peer.report_sha256);
        assert.equal(form.report, s.report);
        assert.equal(form.tool_id, t.id);
        assert.equal(form.study_version, s.study_version);
        assert.equal(form.source.url, s.open_source.url);
        assert.equal(form.source.license, s.open_source.license);
        assert.equal(form.outcome, "");
        for (const html of [index, page]) {
          assert.ok(html.includes(`href="${link}"`), link);
          assert.ok(html.includes(s.audit_template), "agent prompt with the exact form URL");
        }
      }
      assert.ok(read(s.report + "/index.html").includes(`href="${url}"`));
      if (s.record) assert.ok(read(new URL(s.record).pathname + "index.html").includes(`href="${url}"`));
      for (const a of [...s.audits, ...s.review_checks]) {
        if (a.outcome === "confirmed_effect_unknown") assert.equal(a.study_result, null);
        if (a.study_result) assert.equal(a.version_match, "exact");
      }
    });
  }
  const checklist = json("checklist.json");
  const starters = json("tasks.json").tasks.filter(t => t.kind === "First review" && t.file);
  assert.ok(starters.length);
  for (const t of starters) {
    assert.match(t.file.path, /^reviews\/(?:<paper-id>|pmid-\d+|doi-[a-z0-9-]+)\//);
    const form = JSON.parse(t.file.template);
    assert.equal(form.checklist_version, checklist.version);
    assert.ok(form.study_tools);
  }
  for (const legacy of ["records", "research", "reviews"]) {
    const target = "/papers/" + (legacy === "reviews" ? "?view=reviewed" : "");
    const redirect = read(legacy + "/index.html");
    assert.ok(redirect.includes(`content="0;url=${target}"`) && redirect.includes(`href="${target}"`));
  }
  for (const path of ["index.html","checklist/index.html","papers/index.html"]) {
    assert.ok(read(path).includes('href="/tools/">Tools</a>'));
  }
});

test("the directory lists source projects with their papers and preserves review findings separately", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const index = read("tools/index.html");
  const { tools } = JSON.parse(read("tools.json"));
  for (const id of ["ncounter", "illumina-human-1", "sas-enterprise-guide", "signaturetoolslib", "pam50"]) {
    assert.ok(!index.includes(`href="/tools/${id}/"`), id);
  }
  const article = id => {
    const card = index.split("<article ").slice(1).map(s => s.split("</article>")[0]).find(s => s.includes(`href="/tools/${id}/"`));
    assert.ok(card, id);
    return card;
  };
  const r = article("r");
  assert.ok(r.includes('href="https://svn.r-project.org/R/trunk/"'));
  for (const slug of ["zack-2013", "tomasetti-2015-b", "palmer-2018", "priego-2025"]) {
    assert.ok(r.includes(`href="/r/${slug}/"`), slug);
  }
  const sam = article("samtools");
  assert.equal(sam.split('href="/r/priego-2025/"').length - 1, 1);
  assert.ok(sam.includes("0.1.19") && sam.includes("1.14"));
  assert.ok(article("gistic").includes("github.com/broadinstitute/gistic2"));
  const music = tools.find(t => t.id === "music");
  assert.equal(music.studies[0].review_checks.length, 2);
  assert.ok(read("tools/music/index.html").includes(music.studies[0].review_checks[0].location));
  const n = music.studies.flatMap(s => s.audits).filter(a => a.outcome !== "could_not_run").length;
  assert.equal(music.audits_count, n);
  assert.ok(article("music").includes(n + " audit"));
});

test("tool search distinguishes R from a single letter in a citation and combines with audit status", () => {
  const rows = [
    { dataset: { tool: "r", search: "R Palmer 2018", checked: "true", changed: "false" } },
    { dataset: { tool: "ascat", search: "ASCAT Van Loo 2010", checked: "true", changed: "true" } },
    { dataset: { tool: "trails", search: "TRAILS Yoo 2025 Nature", checked: "false", changed: "false" } }
  ];
  const controls = Object.fromEntries(["search", "query", "filter", "count", "empty"].map(k => ["tool-" + k,
    { value: "", addEventListener(event, fn) { this[event] = fn; } }]));
  const document = { getElementById: id => controls[id], addEventListener() {},
    querySelectorAll: selector => selector === ".tool-row" ? rows : [] };
  vm.runInNewContext(readFileSync(join(root, "src/app.js"), "utf8"), { document, window: { addEventListener() {} } });
  const search = (q, mode = "") => {
    controls["tool-query"].value = q;
    controls["tool-filter"].value = mode;
    controls["tool-query"].input();
    return rows.filter(row => !row.hidden).map(row => row.dataset.tool);
  };
  assert.deepEqual(search(" R "), ["r"]);
  assert.deepEqual(search("van 2010"), ["ascat"]);
  assert.deepEqual(search("", "waiting"), ["trails"]);
  assert.deepEqual(search("", "changed"), ["ascat"]);
  assert.deepEqual(search("Yoo", "checked"), []);
  assert.ok(controls["tool-empty"].hidden === false);
});

test("audit templates use the matching release where available and leave the version match undecided", () => {
  const read = file => JSON.parse(readFileSync(join(dist, file), "utf8"));
  const { tools } = read("tools.json");
  for (const [id, version, tag] of [
    ["r", "3.0.3", "/tags/R-3-0-3/"], ["r", "4.1.1", "/tags/R-4-1-1/"],
    ["samtools", "0.1.19", "/tree/0.1.19"], ["samtools", "1.14", "/tree/1.14"],
    ["fastqc", "0.11.9", "/tree/v0.11.9"], ["sigprofilerassignment", "0.0.13", "/tree/v0.0.13"]
  ]) {
    const use = tools.find(t => t.id === id).studies.find(s => s.study_version === version);
    const template = read(new URL(use.audit_template).pathname);
    assert.ok(template.source.url.endsWith(tag), template.source.url);
    assert.equal(template.version_match, "unknown");
  }
});

test("the CCLE feature links the active review and displays the archived plate medians", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const home = read("index.html");
  const report = "/reviews/pmid-22460905/r3l1c7-2/";
  const active = JSON.parse(read("reviews.json")).reviews.some(r => new URL(r.report).pathname === report);
  const feature = home.match(/<section [^>]*id="ccle"[^>]*>([\s\S]*?)<\/section>/);
  assert.equal(Boolean(feature), active);
  if (!active) return;
  const trace = "/t/barretina-2012.reuse.ccle/";
  for (const [url, anchors] of [[trace, ["plate-runs", "reuse-2015"]], [report, ["a-7-15", "a-10-8", "peer-view"]]]) {
    const page = read(url + "index.html");
    for (const id of anchors) {
      assert.ok(feature[1].includes(`href="${url}#${id}"`), id);
      assert.ok(page.includes(`id="${id}"`), id);
    }
  }
  const firstDose = readFileSync(join(root, report, "kms11_groups.csv"), "utf8").split(/\r?\n/)[1];
  const [, earlier, later, gap] = firstDose.split(",").map(Number);
  for (const value of [earlier, later]) {
    const percent = value.toFixed(2) + "%";
    assert.ok(feature[1].includes(`width:${percent}"`));
    assert.ok(feature[1].includes(`<b>${percent}</b>`));
  }
  assert.ok(feature[1].includes(`${gap.toFixed(2)} points`));
});

test("each impact scale has all four levels in order and a single visible selection", () => {
  const { reviews } = JSON.parse(readFileSync(join(dist, "reviews.json"), "utf8"));
  for (const { report, claim_impacts } of reviews) {
    const page = readFileSync(join(dist, new URL(report).pathname, "index.html"), "utf8");
    const scales = [...page.matchAll(/<ol class="impact-scale"[^>]*>([\s\S]*?)<\/ol>/g)];
    assert.equal(scales.length, claim_impacts?.length || 0, report);
    scales.forEach(([, scale], i) => {
      assert.deepEqual([...scale.matchAll(/data-impact="([^"]+)"/g)].map(m => m[1]),
        ["strengthens", "barely_affects", "changes", "opposite"]);
      assert.equal(scale.match(/aria-current="true"/g)?.length, 1);
      assert.ok(scale.includes(`data-impact="${claim_impacts[i].impact}" aria-current="true"`));
      assert.ok(scale.includes("✓"));
    });
  }
});

test("the public checklist filter exposes the same theory track to readers and agents", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const html = read("checklist/index.html");
  assert.match(html, /<option value="theory_perspective">Theory \/ perspective<\/option>/);
  const rows = [...html.matchAll(/id="check-([^"]+)"[^>]*data-types="([^"]*)"/g)];
  const selected = rows.filter(([, , types]) => types === "all" || types.split(" ").includes("theory_perspective")).map(([, id]) => id);
  assert.equal(selected.length, 23); // Includes four questions marked as conditional on an outside claim.
  for (const id of ["1-8", "9-40", "9-44", "10-8"]) assert.ok(selected.includes(id));
  for (const id of ["1-1", "2-5", "3-1", "6-1", "6-16"]) assert.ok(!selected.includes(id));
  for (const file of ["join.txt", "checklist.md"]) assert.match(read(file), /theory_perspective/);
  assert.doesNotMatch(read("reviews/pmid-959840/r3l1c7-2/index.html"), /9i\. Theory and perspective/);
});

test("the causal evidence rule travels with the checklist, agent instructions and review form", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const rules = JSON.parse(read("checklist.json")).if_audit_correct;
  assert.match(rules.rule, /No unearned causal credit/);
  for (const name of ["join.txt", "llms.txt", "checklist.md", "checklist/index.html", "t/review.any-paper/agent.txt", "r/nowell-1976/agent.txt"]) {
    assert.ok(read(name).includes(rules.rule), name);
    assert.ok(read(name).includes(rules.direction), name);
  }
  assert.match(read("checklist/index.html"), /id="claim-rule"/);
  assert.doesNotMatch(read("join.txt"), /\{\{CLAIM_/);
  const form = JSON.parse(read("review.example.json"));
  assert.equal(form.claim_impacts[0].evidence, "untested");
  assert.equal(form.claim_impacts[0].impact, "changes");
  assert.match(form.claim_change.abstract.proposed, /untested/);
});

test("editorial updates agree across reports, the index and research briefs without changing peer targets", () => {
  const text = path => readFileSync(join(dist, path), "utf8");
  const json = path => JSON.parse(text(path));
  const revisions = JSON.parse(readFileSync(join(root, "src/data/claim-revisions.json"), "utf8")).reviews;
  const reports = new Map(json("reviews.json").reviews.map(r => [new URL(r.report).pathname.slice(1, -1), r]));
  for (const [folder, update] of Object.entries(revisions)) {
    const r = reports.get(folder);
    const dir = folder + "/";
    const peer = json(dir + "peer-view.json"), report = json(dir + "review.json");
    const html = text(dir + "index.html");
    if (!r) {
      assert.equal(peer.status, "archived", folder);
      assert.ok(!report.claim_revision && !html.includes("Editorial assessment"), folder);
      continue;
    }
    const original = readFileSync(join(root, dir, "review.json"), "utf8").replaceAll("\r\n", "\n");
    assert.equal(text(dir + "submitted-review.json"), original, folder);
    assert.equal(peer.report_sha256, update.report_sha256, folder);
    assert.deepEqual(report.answers, JSON.parse(original).answers, folder);
    assert.deepEqual(report.claim_revision, r.claim_revision);
    assert.equal(peer.coverage, r.claim_revision.peer_scope);
    assert.ok(html.includes(peer.coverage) && html.includes('href="/' + dir + 'submitted-review.json"'), folder);
    assert.ok(html.includes("Editorial assessment") && html.includes("Editorial proposal"), folder);
    assert.deepEqual(report.claim_change, update.claim_change);
    // Editorial repairs and additional claims must leave each previous rating intact.
    assert.deepEqual(r.claim_impacts.filter(c => !c.editorial).map(({ repair, ...item }) => item), update.claim_impacts.toSorted((a,b) =>
      Number(b.impact === "opposite") - Number(a.impact === "opposite")));
    const key = "research/" + r.paper_id;
    const brief = json(key + ".json").reviews.find(x => x.review === r.report);
    assert.deepEqual(brief.claim_revision, r.claim_revision);
    assert.deepEqual(brief.claims.map(c => [c.evidence, c.impact]), r.claim_impacts.map(c => [c.evidence, c.impact]));
    for (const part of ["abstract", "conclusion"]) {
      assert.deepEqual(brief.if_audit_correct[part], report.claim_change[part]);
      assert.ok(text(key + ".txt").includes(report.claim_change[part].proposed), folder);
    }
  }
});

test("trial results travel with shared headlines, permanent reports, paper pages and research briefs", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const trials = JSON.parse(read("reviews.json")).reviews.filter(r => r.study_type === "randomized_trial" && r.headline_check);
  assert.ok(trials.length);
  for (const trial of trials) {
    const result = trial.headline_result;
    const path = new URL(trial.report).pathname;
    const ref = JSON.parse(read("research/" + trial.paper_id + ".json"));
    const item = ref.reviews.find(r => r.review === trial.report);
    assert.ok(trial.headline.includes(result.text), path);
    assert.equal(item.headline_result.text, result.text);
    assert.equal(item.headline_result.check, result.check);
    assert.ok(read("research/" + trial.paper_id + ".txt").includes(item.headline_result.url));
    for (const url of [path, new URL(ref.record_page).pathname]) {
      const page = read(url + "index.html");
      const anchor = new URL(item.headline_result.url).hash;
      if (url !== path && !page.includes(`href="${path}">Permanent review and files`)) {
        assert.ok(page.includes(`class="report-evidence" href="${path}${anchor}"`), url);
        continue; // The linked second review owns this anchor.
      }
      assert.ok(page.includes(`class="report-evidence" href="${anchor}"`), url);
      assert.ok(page.includes(`id="${anchor.slice(1)}"`), url);
    }
  }
  const romond = trials.find(r => r.paper_id === "pmid-16236738");
  assert.match(romond.headline, /text swaps.+favors trastuzumab.+91\.4%.*86\.6%/);
  for (const file of ["checklist/index.html", "join.txt", "llms.txt", "checklist.json"]) {
    assert.ok(read(file).includes("Match the headline to the impact"), file);
    assert.ok(read(file).includes("five-second headline"), file);
    assert.ok(read(file).includes("consequences.plain_language"), file);
    assert.ok(read(file).includes("eighth-grade"), file);
  }
});

test("Numbers bookmarks keep the calculations while both headers point to Papers", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const canonical = read("recomputes/index.html");
  assert.match(canonical, /href="\/papers\/\?view=numbers"/);
  assert.match(canonical, /class="poirow"/);
  for (const alias of ["numbers/index.html", "numbers.html"]) assert.ok(read(alias) === canonical, alias);
  for (const path of pages) {
    const page = read(path);
    if (!page.includes('<header class="top">')) continue;
    const menus = [...page.matchAll(/<nav[^>]*aria-label="Sections(?:, phone)?"[^>]*>([\s\S]*?)<\/nav>/g)];
    assert.equal(menus.length, 2, path);
    for (const [, menu] of menus) {
      assert.match(menu, /href="\/papers\/">Papers</, path);
      assert.doesNotMatch(menu, /href="\/(?:numbers|recomputes)[\/".]|>Numbers</, path);
    }
  }
});

test("current and archived versions publish both axes without changing the peer target", () => {
  const get = file => JSON.parse(readFileSync(join(dist, file), "utf8"));
  const feed = get("reviews.json").reviews;
  const pinned = JSON.parse(readFileSync(join(root, "src/data/review-repairs.json"), "utf8"));
  const index = readFileSync(join(dist, "papers/index.html"), "utf8");
  assert.ok(index.includes('id="paper-repair"') && index.includes('id="paper-impact"'));
  for (const [folder, { report_sha256 }] of Object.entries(pinned)) {
    const ratings = get(folder + "/ratings.json"), peer = get(folder + "/peer-view.json");
    const page = readFileSync(join(dist, folder, "index.html"), "utf8");
    assert.equal(ratings.report_sha256, report_sha256);
    assert.equal(peer.report_sha256, report_sha256);
    assert.equal(ratings.archived, peer.status === "archived");
    const claims = ratings.claim_impacts;
    assert.equal(claims.filter(c => c.repair.featured).length, 1);
    assert.equal(page.match(/class="repair-note"/g)?.length, claims.length);
    assert.ok(claims.every(c => c.repair.editorial && ratings.repair_types[c.repair.kind] && c.repair.action));
    const row = feed.find(r => r.report === ratings.report);
    if (ratings.archived) {
      assert.equal(row, undefined);
      continue;
    }
    assert.deepEqual(row.claim_impacts, claims);
    assert.equal(row.consequences.featured_claim.claim, claims.find(c => c.repair.featured).claim);
    for (const h of row.findings.highlights) assert.ok(claims[h.claim_index]?.repair, h.text);
    const brief = get("research/" + row.paper_id + ".json").reviews.find(r => r.review === row.report);
    assert.deepEqual(brief.claims.map(c => c.repair), claims.map(c => c.repair));
  }
  const find = id => get("reviews/" + id + "/ratings.json").claim_impacts;
  const oral = find("doi-10-32948-ajo-2022-12-24/r3l1c7-1");
  assert.ok(oral.every(c => c.repair.kind === "comparison_not_established" && c.impact === "changes"));
  const sign = find("pmid-36385528/r3l1c7-1").find(c => c.claim.includes("CD3E"));
  assert.equal(sign.impact, "opposite");
  assert.equal(sign.repair.kind, "reporting_discrepancy");
  assert.equal(find("pmid-20668451/r3l1c7-1")[0].repair.kind, "specification_dependent");
  assert.equal(find("pmid-25535351/r3l1c7-1")[1].repair.kind, "not_identified");
});

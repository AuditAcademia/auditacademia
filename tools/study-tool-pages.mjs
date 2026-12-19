import fs from "node:fs";
import { auditRules, checkAudit, findingErrors, inventoryOf, publicUrl } from "./study-tools.mjs";

const sources = { open_source: "Open source", public_code: "Public code", closed: "Closed source", unknown: "Source unclassified", not_applicable: "Instrument or platform" };
const version = v => ({ not_reported: "Version not reported", not_in_review: "Version not established in review" })[v] || "Version " + v;
const matches = { exact: "Same version", different: "Different version", unknown: "Version match unknown" };
const compare = (a, b) => a.name.localeCompare(b.name, "en");
const pageFor = id => "/tools/" + id + "/";
const examples = ["confirmed_result_changes", "confirmed_no_change"];

function testRecord(f, source, files, by) {
  const observed = f.on_minimal_input, study = f.on_study_data;
  const summary = f.result || (observed ? `The original test returned ${observed.original}. The changed code returned ${observed.fixed}.` : "");
  return {
    outcome: f.outcome, label: auditRules.outcomes[f.outcome], location: f.location,
    source_url: publicUrl(source?.url) ? source.url : null,
    revision: source?.commit || source?.sha256 || f.commit,
    version_match: f.version_match || "unknown", version_evidence: f.version_evidence,
    question: f.suspicion, result: summary, could_affect: f.could_affect, control: f.control,
    study_result: examples.includes(f.outcome) ? study : null, files, by
  };
}

export function toolPages({ root, reviews, audits, abs, esc, page, write, repo, titleOf, cite, date }) {
  const groups = new Map(), perReport = new Map(), extra = new Map();
  const template = JSON.parse(fs.readFileSync(new URL("../src/data/tool-audit.example.json", import.meta.url), "utf8"));
  const working = dir => repo + "/tree/main/" + dir;
  for (const [paper, entries] of Object.entries(audits)) for (const entry of entries) {
    const { folder, audit } = checkAudit(root, paper, entry.folder.split("/")[2], { current: false });
    const list = extra.get(audit.report) || [];
    list.push({ audit, folder });
    extra.set(audit.report, list);
  }
  for (const x of reviews) {
    const inventory = inventoryOf(x.folder, x.data);
    if (x.data.study_tools) for (const f of x.data.code_findings || []) {
      const source = x.data.materials.find(m => m.id === f.material && m.kind === "code");
      const errors = findingErrors(f, inventory.items, source, x.peer.manifest.files);
      if (errors.length) throw Error(x.folder + " " + errors.join(" "));
    }
    const uses = [];
    for (const t of inventory.items) {
      const tests = [];
      for (const [i, f] of (x.data.code_findings || []).entries()) {
        const old = inventory.status === "partial" && t.tests?.[i];
        if (!old && (f.tool_id !== t.id || (f.study_version && f.study_version !== t.version))) continue;
        const source = x.data.materials.find(m => m.id === (old || f.material));
        if (old && (!source || (f.material && f.material !== old) || (f.commit && f.commit !== source.commit)))
          throw Error("Tool source mismatch in " + x.folder);
        tests.push(testRecord(f, source, working(x.folder), x.who));
      }
      for (const { audit, folder } of extra.get(x.folder) || []) {
        if (audit.tool_id === t.id && audit.study_version === t.version)
          tests.push(testRecord(audit, audit.source, working(folder), audit.contributor.github));
      }
      const use = {
        tool_id: t.id, name: t.name, page: abs(pageFor(t.id)), study_version: t.version,
        source: t.source, source_url: publicUrl(t.source_url) ? t.source_url : null, license: t.license,
        project: publicUrl(t.project) ? t.project : null,
        role: t.role, locator: t.locator, inventory_status: inventory.status,
        report: x.folder, report_sha256: x.peer.manifest.report_sha256,
        report_url: abs("/" + x.folder + "/#study-tools"), paper_id: x.paperId, title: titleOf(x),
        citation: x.rec ? cite(x.rec.work) : x.paperId, record: x.rec ? abs("/r/" + x.rec.slug + "/") : null,
        audits: tests
      };
      uses.push(use);
      if (x.replacedBy) continue;
      const group = groups.get(t.id) || { id: t.id, name: t.name, page: use.page, studies: [] };
      group.studies.push(use);
      groups.set(t.id, group);
    }
    perReport.set(x.folder, { status: inventory.status, checked: inventory.checked, items: uses });
  }
  const tools = [...groups.values()].map(g => {
    const findings = g.studies.flatMap(s => s.audits);
    return { ...g, studies_count: new Set(g.studies.map(s => s.record || s.paper_id)).size,
      audits_count: findings.length, changed_count: findings.filter(f => f.outcome === "confirmed_result_changes").length };
  }).sort((a,b) => b.changed_count - a.changed_count || b.audits_count - a.audits_count || compare(a,b));
  const active = reviews.filter(x => !x.replacedBy);
  const inventoried = active.filter(x => perReport.get(x.folder).items.length);
  const findings = tools.flatMap(t => t.studies.flatMap(s => s.audits));
  const counts = { tools: tools.length, papers: new Set(inventoried.map(x => x.rec?.slug || x.paperId)).size,
    checks: findings.length, changed: findings.filter(f => f.outcome === "confirmed_result_changes").length,
    unknown: findings.filter(f => f.outcome === "confirmed_effect_unknown").length };
  const warning = "Older reviews have partial inventories. A source check applies to the code and inputs tested. Check the study version and rerun its analysis before attributing a change to a paper.";
  write("tools.json", JSON.stringify({ updated: date, counts, warning, checklist: abs("/tool-checklist.json"), tools }, null, 2) + "\n");
  const outbound = (url, label) => `<a href="${esc(url)}" rel="noopener nofollow">${esc(label)}</a>`;
  const plural = (n, word) => n + " " + word + (n === 1 ? "" : "s");
  const tests = findings => findings.map(f => `<details class="tool-test"${examples.includes(f.outcome) ? " open" : ""}>
    <summary>${esc(f.label)}<small>${esc(f.location)}</small></summary>
    <p>${esc(f.question)}</p>${f.could_affect ? `<p><b>Result to check</b> · ${esc(f.could_affect)}</p>` : ""}
    <p><b>What the reviewer observed</b> · ${esc(f.result)}</p>
    ${f.control ? `<p>${esc(f.control)}</p>` : ""}
    ${f.study_result ? `<p><b>Study rerun</b> · ${esc(f.study_result.headline_before)} → ${esc(f.study_result.headline_after)} · ${esc(f.study_result.locator)}</p>` : ""}
    <p>${esc(matches[f.version_match])}${f.version_evidence ? " · " + esc(f.version_evidence) : ""}</p>
    <p>${f.source_url ? outbound(f.source_url, "Inspected source") : "Source"} · <code>${esc(f.revision || "No revision identified")}</code></p>
    <p>${outbound(f.files, "Working files by @" + f.by)}</p>
  </details>`).join("");
  const chips = t => [...new Set(t.studies.map(s => sources[s.source]))].map(esc).join(" · ");
  const row = t => {
    const changed = t.changed_count, checked = t.audits_count;
    const key = [t.name, t.id, ...t.studies.flatMap(s => [s.name, s.study_version, s.citation, s.title, s.paper_id, s.role])].join(" ");
    return `<a class="tool-row" href="${pageFor(t.id)}" data-search="${esc(key)}" data-checked="${!!checked}" data-open="${t.studies.some(s => s.source === "open_source")}" data-changed="${!!changed}">
      <span><b>${esc(t.name)}</b><small>${chips(t)}</small></span>
      <span>${plural(t.studies_count,"paper")}<small>${esc([...new Set(t.studies.map(s => s.citation))].join(" · "))}</small></span>
      <span>${checked ? `<strong>${plural(checked, "source check")}</strong>` : "No source checks yet"}${checked ? `<small>${changed ? plural(changed,"reported change") : t.studies.some(s => s.audits.some(a => a.outcome === "confirmed_effect_unknown")) ? "Study effect unknown" : "No change established"}</small>` : ""}</span>
      <span aria-hidden="true">→</span></a>`;
  };
  const downloads = `<div class="files"><a class="btn ghost" href="/tool-checklist.json">Audit checklist</a><a class="btn ghost" href="/tool-audit.example.json">Submission template</a><a class="btn ghost" href="/tools.json">Tools data</a></div>`;
  const guide = `<section class="card tool-guide" id="source-audit"><h2>Audit a tool</h2><ol>${auditRules.checks.map(c => `<li>${esc(c)}</li>`).join("")}</ol>
    <p>Start with a tool and one study from the list. Use its audit template and follow the <a href="/join.txt">submission instructions</a>. To add a missing tool, submit a study review or an update with <a href="/checklist/#study-tools">check 2.11</a>.</p>${downloads}</section>`;
  const alternates = [{type:"application/json",href:"/tools.json",title:"Study tools and source checks"}];
  page({url:"/tools/", title:"Study tools and source checks | Audit Academia", desc:warning, alternates,
    body:`<div class="page wrap tool-page">
    <nav class="crumb" aria-label="Breadcrumb"><a href="/">Home</a> / Tools</nav>
    <div class="tool-intro"><div><h1>Study <span class="hl">tools</span></h1>
    <p class="lede">Follow a tool from its source code to the papers that used it. See what changed in a test and whether the same change reached a published result.</p></div>
    <a class="btn" href="#source-audit">Audit a tool ↓</a></div>
    <div class="tool-totals">${[[counts.tools,"Named tools"],[counts.papers,"Papers linked"],[counts.checks,"Source checks"],[counts.unknown,"Study effects unknown"],[counts.changed,"Changes shown in study reruns"]].map(([n,label]) => `<div><b>${n}</b>${label}</div>`).join("")}</div>
    <p class="fine">${esc(warning)}</p>
    <div class="tool-search" id="tool-search" hidden><label>Find a tool or paper<input id="tool-query" type="search" placeholder="Name, version, author or paper"></label>
    <label>Show<select id="tool-filter"><option value="">All tools</option><option value="checked">With source checks</option><option value="open">Open source</option><option value="changed">Changed study result</option><option value="waiting">Awaiting checks</option></select></label>
    <span id="tool-count" role="status"></span></div>
    <div class="tool-list">${tools.map(row).join("")}<p id="tool-empty" hidden>No tools match. Try another name or filter.</p></div>
    ${guide}</div>`});
  for (const t of tools) {
    const url = pageFor(t.id);
    const uses = t.studies.map((s, index) => {
      const key = s.report.split("/").slice(1).join("-");
      const path = url + key + "-" + (index + 1) + ".json";
      write(path.slice(1), JSON.stringify({ ...template,
        report: s.report, report_sha256: s.report_sha256, tool_id: t.id, study_version: s.study_version }, null, 2) + "\n");
      return `<article class="card tool-use"><div class="kicker">${esc(s.citation)} · ${esc(version(s.study_version))}</div>
       <h2>${s.record ? outbound(s.record, s.title) : esc(s.title)}</h2>
       <p>${esc(s.role)}</p><p class="fine">${esc(s.locator)}${s.inventory_status === "partial" ? " · Partial inventory from an earlier review" : ""}</p>
       <p>${esc(sources[s.source])}${s.license ? " · " + (s.project ? outbound(s.project, "Project license " + s.license) : esc(s.license)) : ""}${s.source_url && s.source_url !== s.project ? " · " + outbound(s.source_url, "Source") : ""} · ${outbound(s.report_url,"Study review")}</p>
       ${s.audits.length ? tests(s.audits) : '<p class="fine">No source check recorded for this use.</p>'}
       <div class="files"><a class="btn ghost" href="${path}">Audit this use</a><a href="/tools/#source-audit">How to submit</a></div>
       </article>`;
    }).join("");
    page({ url, title: t.name + " | Study tools | Audit Academia", desc: t.name + " · " + plural(t.studies_count,"paper") + " and " + plural(t.audits_count,"source check") + ". " + warning, alternates,
      body:`<div class="page wrap tool-page"><nav class="crumb" aria-label="Breadcrumb"><a href="/">Home</a> / <a href="/tools/">Tools</a> / ${esc(t.name)}</nav>
      <h1>${esc(t.name)}</h1><p class="lede">${plural(t.studies_count,"paper")} · ${plural(t.audits_count,"source check")}</p>
      <p class="fine">${esc(warning)}</p>${uses}</div>` });
  }
  function section(subs) {
    const sets = subs.map(s => perReport.get(s.folder)).filter(x => x && x.status !== "not_inventoried");
    if (!sets.length) return "";
    return `<section class="card tool-inventory" id="study-tools"><h2>Study tools</h2>${sets.map(i =>
      `<p class="fine">${i.status === "partial" ? "Partial list from an earlier review. It does not affect AI Peer View." : esc(i.checked)}</p>` +
      (i.items.length ? `<ul>${i.items.map(t => `<li><a href="${pageFor(t.tool_id)}">${esc(t.name)}</a> · ${esc(version(t.study_version))}
      <p>${esc(t.role)} ${esc(t.locator)}</p>${t.audits.length ? `<a href="${pageFor(t.tool_id)}">See ${plural(t.audits.length,"source check")} →</a>` : ""}</li>`).join("")}</ul>` :
      `<p>${i.status === "none_named" ? "No named tool found in the material reviewed." : "The reviewer could not check the tool inventory."}</p>`)).join("")}
      <a href="/tools/">Browse all tools →</a></section>`;
  }
  return { section, inventory: s => perReport.get(s.folder) };
}

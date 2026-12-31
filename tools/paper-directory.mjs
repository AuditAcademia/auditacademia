import { IMPACT_SCALE } from "./claim-change.mjs";
import { REPAIRS } from "./claim-repairs.mjs";
import { lookupIds } from "./research.mjs";

// The citation network is limited to papers in this build. A link carries a
// reviewer's interpretation only when the exact report and check are supplied.
export function network(snapshot, checks, entries, reviews, abs) {
  const byId = new Map(), byFolder = new Map(reviews.map(s => [s.folder, s]));
  for (const item of entries) {
    if (!item.pmid) continue;
    if (byId.has(item.pmid)) throw new Error("Duplicate PMID " + item.pmid);
    byId.set(item.pmid, item);
  }
  const annotated = new Map();
  for (const item of checks) {
    const sub = byFolder.get(item.source), source = sub?.data?.work?.pmid;
    const target = item.citing.replace(/^pmid-/, "");
    const key = source + "/" + target;
    const answer = sub?.data?.answers.find(a => a.id === item.check);
    if (!answer?.note || !answer.locator || item.check !== "10.8" ||
        !byId.has(source) || !snapshot.papers[source]?.cited_by.includes(target) || !byId.has(target) ||
        !item.note || !item.label || annotated.has(key)) throw new Error("Check citation evidence " + key);
    annotated.set(key, { label: item.label, note: item.note, locator: answer.locator,
      evidence: abs("/" + item.source + "/#a-10-8") });
  }
  const graph = new Map();
  for (const pmid of byId.keys()) {
    const data = snapshot.papers[pmid];
    graph.set(pmid, {
      checked: data ? snapshot.checked : null,
      pubmed: "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/#citedby",
      linked_discoveries: data?.explore ? "https://linkeddiscoveries.ncbi.nlm.nih.gov/" + pmid + "/" : null,
      cited_by: [], cites: []
    });
  }
  for (const [source, info] of graph) {
    const targets = snapshot.papers[source]?.cited_by || [];
    if (targets.includes(source) || new Set(targets).size !== targets.length)
      throw new Error("Self-citation or duplicate paper link for " + source);
    for (const target of targets) {
      if (!byId.has(target)) throw new Error("Unmatched target " + target);
      const assessment = annotated.get(source + "/" + target) || null;
      info.cited_by.push({ ...byId.get(target), assessment });
      graph.get(target).cites.push({ ...byId.get(source), assessment });
    }
  }
  return graph;
}

export function citationPanel(info, traces, esc) {
  const list = rows => rows.toSorted((a,b) => Number(!!b.assessment) - Number(!!a.assessment) ||
    Number(b.year) - Number(a.year)).map(row => {
      const a = row.assessment;
      return `<li><a href="${esc(row.url)}">${esc(row.title)}</a>
      <span class="fine">${esc([row.authors, row.year].filter(Boolean).join(" · "))}</span>
      ${a ? `<p><b>${esc(a.label)}</b> · ${esc(a.note)} <a href="${esc(a.evidence)}">Check 10.8 →</a></p>`
        : '<span class="fine">Citation only · reliance unverified</span>'}</li>`;
    }).join("");
  const incoming = info?.cited_by || [], outgoing = info?.cites || [];
  const checked = incoming.filter(x => x.assessment);
  return `<section class="paper-trail" id="downstream" aria-labelledby="trail-title">
    <h2 id="trail-title">What did later papers rely on?</h2>
    ${traces.map(t => `<article class="trail-report"><a href="/t/${esc(t.id)}/">${esc(t.title)}&nbsp;→</a><p>${esc(t.one)}</p></article>`).join("")}
    ${checked.length ? `<h3>Where a reviewer checked the citation</h3><ul>${list(checked)}</ul>`
        : !traces.length ? "<p>No citing passage has been assessed here yet. Other follow-up may appear in the full review or outside this directory.</p>" : ""}
    ${info ? `<p class="fine">PubMed links between papers on this site${info.checked ? ", checked " + esc(info.checked) : " have not been collected for this paper"}. Coverage is partial. A citation alone does not show that a later result depends on the claim.</p>
    <div class="trail-lists">
    ${[[checked.length ? "Other citing papers" : "Citing papers on this site", incoming.filter(x => !x.assessment)], ["References on this site", outgoing]].filter(([,rows]) => rows.length)
       .map(([title,rows]) => `<details><summary>${title} (${rows.length})</summary><ul>${list(rows)}</ul></details>`).join("")}</div>
    <div class="trail-links"><a href="${esc(info.pubmed)}">Cited by on PubMed ↗</a>
    ${info.linked_discoveries ? `<a href="${esc(info.linked_discoveries)}">NCBI Linked Discoveries ↗</a>` : ""}</div>
    ${info.linked_discoveries ? '<p class="fine"><a href="https://linkeddiscoveries.ncbi.nlm.nih.gov/userguide/">Linked Discoveries</a> also includes papers on similar topics. Look for citation arrows and read the citing passage.</p>' : ""}` : ""}
  </section>`;
}

export function directoryPage(entries, { esc, abs, rank, badge, effect, impact }) {
  const prompt = `Use ${abs("/research.txt")} to check papers you rely on. Cite original studies and link audit findings separately. Check the evidence and dates. Distinguish citations from verified reliance. Use read-only access.`;
  const score = s => rank.get(s.folder) ?? Infinity;
  const list = entries.map(({ ref, reviews }) => {
    const lead = reviews.filter(s => s.data).toSorted((a,b) => score(a)-score(b))[0];
    const notices = ref.official_notices;
    const peer = reviews.some(s => s.peer?.summary.status === "confirmed");
    const status = ["all", lead ? "reviewed" : "unreviewed", peer && "confirmed",
       notices.length && "notices", ref.arithmetic.length && "numbers", ref.citations?.cited_by.some(c => c.assessment) && "reliance"].filter(Boolean);
    return { ref, lead, notices, peer, status };
  }).sort((a,b) => (a.lead ? score(a.lead) : Infinity) - (b.lead ? score(b.lead) : Infinity) ||
    Number(!!b.notices.length)-Number(!!a.notices.length) || Number(b.ref.paper?.year || 0)-Number(a.ref.paper?.year || 0));
  const filter = (key,label) => `<button type="button" data-view="${key}" aria-pressed="${key === "all"}">${label} <span>${list.filter(x=>x.status.includes(key)).length}</span></button>`;
  const row = ({ref:r, lead, notices, status}, i) => {
    const w = r.paper || {}, key = r.paper_ids[0], url = new URL(r.record_page).pathname;
    const title = w.title || key.replace(/^pmid-/, "PMID "), headline = lead?.lead?.headline;
    const ids = lookupIds({paper_ids:r.paper_ids, work:w});
    const terms = [title, w.authors, w.journal, w.year, ...ids,
      ...r.reviews.flatMap(v => [v.headline, v.reviewer, v.evidence?.note, v.finding, v.consequences?.scientific,
       v.consequences?.plain_language?.told, v.consequences?.plain_language?.found, v.consequences?.plain_language?.why,
       v.consequences?.downstream, ...v.claims.map(c => c.claim), ...v.tools.flatMap(t => [t.id,t.name])]),
      ...r.traces.map(t => t.title), ...notices.map(n => n.type), ...r.arithmetic.map(a => a.what)].join(" ");
    const pairs = r.reviews.flatMap(v => v.claims.toSorted((a,b) => Number(!!b.repair?.featured) - Number(!!a.repair?.featured)).flatMap(({ claim, impact, repair, url: target }) =>
      repair ? [{ claim, impact, kind: repair.kind, editorial: !!repair.editorial,
        href: (lead?.folder && target.includes("/" + lead.folder + "/") ? url : new URL(target).pathname) + new URL(target).hash }] : []));
    const refs = r.citations?.cited_by || [], n = refs.filter(x => x.assessment).length;
    return `<article class="paper-row" data-pairs="${esc(JSON.stringify(pairs))}" data-tags="${status.join(" ")}" data-order="${i}" data-year="${esc(w.year || 0)}"
      data-terms="${esc(terms)}" data-ids="${esc(ids.join(" "))}" data-citing="${refs.length}">
      <div class="paper-summary">
        <div class="paper-meta">${notices.map(o => `<a href="${esc(url)}#official" class="paper-warning">${esc(o.type.replaceAll("_", " "))}</a>`).join("")}
          ${lead ? impact(lead) : '<span>No full review</span>'}
          <span>${esc([w.journal, w.year].filter(Boolean).join(" · "))}</span>
        </div>
        <h2><a href="${esc(url)}">${esc(headline || title)}</a></h2>
        ${lead ? effect(lead.consequences, url, esc) : ""}
        ${headline ? `<p class="paper-original">${esc(title)}</p>` : ""}
        <p class="fine">${esc([w.authors, w.pmid && "PMID " + w.pmid, !w.pmid && w.doi].filter(Boolean).join(" · "))}</p>
        <div class="paper-actions">
          <a href="${esc(url)}">${lead ? "Read paper audit" : "View paper"} →</a>
          ${lead?.peer?.summary.shared_findings?.length ? `<a href="${esc(url)}#independent-findings">Compare ${lead.peer.summary.shared_findings.length} shared ${lead.peer.summary.shared_findings.length === 1 ? "finding" : "findings"} →</a>` : ""}
          ${refs.length || r.traces.length ? `<a href="${esc(url)}#downstream">${n ? n + " citation " + (n===1?"check":"checks") + " · " : ""}${refs.length ? refs.length + (refs.length===1 ? " citing paper here" : " citing papers here") : "Citation trace"}</a>` : ""}
          ${r.arithmetic.length ? `<a href="${esc(url)}#numbers">${r.arithmetic.length} recalculated</a>` : ""}
          <a href="${esc(new URL(r.text).pathname)}">Brief</a><a href="${esc(new URL(r.json).pathname)}">JSON</a>
          <span hidden id="copy-${esc(key)}">${esc(r.text)}</span><button type="button" hidden data-copy="copy-${esc(key)}">Copy brief link</button>
        </div>
      </div>
      ${lead ? `<div class="paper-peer">${badge(lead,url)}</div>` : ""}
    </article>`;
  };
  return `<div class="page wrap papers">
  <div class="directory-top"><div><h1><span class="hl">Papers</span></h1>
  <p class="lede">Find the claim, see what survives the audit and follow the evidence into later papers.</p></div>
  <details id="agents-guide"><summary>For research agents</summary>
  <p id="papers-prompt">${esc(prompt)}</p><button class="sp-copy" hidden data-copy="papers-prompt">Copy research prompt</button>
  <p><a href="/research.txt">Agent guide</a> · <a href="/research.json">Search index</a> · <a href="/openapi.json">OpenAPI</a></p></details></div>
  <form id="paper-filters" hidden>
    <div class="paper-inputs"><label>Search papers<input id="paper-query" type="search" placeholder="Title, author, finding, tool, DOI or PMID" autocomplete="off"></label>
    <label>Claim impact<select id="paper-impact"><option value="">All impacts</option>${IMPACT_SCALE.map(([key,label]) => `<option value="${key}">${esc(label)}</option>`).join("")}</select></label>
    <label>Evidence repair<select id="paper-repair"><option value="">All repairs</option>${Object.entries(REPAIRS).map(([key,[label]]) => `<option value="${key}">${esc(label)}</option>`).join("")}</select></label>
    <label>Sort by<select id="paper-sort"><option value="findings">Findings first</option><option value="newest">Newest first</option><option value="oldest">Oldest first</option><option value="citing">Most cited here</option></select></label></div>
    <div class="paper-filters" role="group" aria-label="Show papers">
    ${filter("all","All papers")}${filter("reviewed","Reviewed")}${filter("confirmed","AI Peer Viewed ✓")}${filter("unreviewed","Unreviewed")}${filter("numbers","Recalculations")}${filter("notices","Corrections & retractions")}${filter("reliance","Citation checked")}</div>
    <div class="paper-results"><span id="paper-count" role="status"></span><button type="reset">Clear filters</button></div>
  </form>
  <details class="directory-help"><summary>How to read the findings and the 3/3 check</summary>
  <p>Filter by impact and repair together to find a single claim meeting both criteria. The preview prefers the featured claim when it matches. The repair describes what would settle that claim. A reversed label can coexist with a result that holds.</p>
  <p>Findings first prioritizes reversals beyond reporting discrepancies. Ratings apply to individual claims. A design limit can leave a question open even when the numbers reproduce.</p>
  <p>AI Peer View counts distinct models. An independent review adds credit only where the findings agree. A headline score covers the lead finding. A green 3/3 requires no unresolved dispute. Editorial additions sit outside that vote. Official notices come from publishers and indexes. A missing notice gives no assurance of validity.</p>
  <p>“Recalculations” shows papers with at least one machine-checked calculation. Open the count on a paper to see the working, or <a href="/recomputes/">browse all calculations</a>.</p>
  <p>“Most cited here” counts PubMed links within this directory. “Citation checked” shows papers with a reviewed citing passage in another indexed paper. A citation alone cannot establish that a later conclusion depends on the result.</p></details>
  <p class="directory-links"><a href="/oncology/">Oncology 100 →</a> <a href="/oncology/interventions/">Compare intervention studies →</a> <a href="/#lookup">Look up another paper →</a></p>
  <div id="papers-list">${list.map(row).join("\n")}</div>
  <p id="paper-empty" hidden>No matching papers. Clear the filters or search <a href="https://pubmed.ncbi.nlm.nih.gov/">PubMed</a>.</p>
  </div>`;
}

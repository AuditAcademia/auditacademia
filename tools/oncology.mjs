// A dated reading order with current links derived at build time.
// A proposed question or a linked trial is never a completed review.
import { preview } from "./review-consequences.mjs";
export function buildOncology(data, { liveReviews, records, tasks, abs, headlineOf }) {
  const { papers, searches, already_reviewed: old } = data;
  const ensure = (ok, reason) => { if (!ok) throw new Error("Oncology list " + reason); };
  ensure(papers.length === 100 && new Set(papers.map(p => p.pmid)).size === 100, "needs 100 unique PMIDs");
  const positions = searches.map(q => new Map(q.pmids.map((pmid, i) => [pmid, i + 1])));
  const pool = new Set(searches.flatMap(q => q.pmids));
  ensure(positions[0].size === 100 && positions[1].size === 50 && pool.size === 137 &&
    old.length === 3 && old.every(id => pool.has(id)), "candidate pool mismatch");
  const byId = new Map(records.map(r => [r.work.pmid, r]));
  const traces = new Map(tasks.filter(t => t.report).map(t => [t.report.folder, t]));
  const list = papers.map((p, i) => {
    ensure(p.rank === i + 1 && /^\d+$/.test(p.pmid) && pool.has(p.pmid) && !old.includes(p.pmid), "bad rank or PMID " + p.rank);
    ensure((positions[0].get(p.pmid) || null) === p.genetics_search_rank &&
      (positions[1].get(p.pmid) || null) === p.trial_search_rank, "search position " + p.rank);
    ensure(p.first_question.endsWith("?") && p.section && p.focus && p.title && p.journal, "missing reading prompt " + p.rank);
    ensure(p.pubmed === "https://pubmed.ncbi.nlm.nih.gov/" + p.pmid + "/" &&
      p.article === (p.doi ? "https://doi.org/" + p.doi : p.pubmed), "source ID " + p.rank);
    for (const src of [p.archive, p.nci_citations, p.notice_link].filter(Boolean))
      ensure(/^https:\/\/(?:www\.cancer\.gov|doi\.org|(?:pmc|pubmed)\.ncbi\.nlm\.nih\.gov)\//.test(src), "source link " + p.rank);
    ensure(!p.nci_summaries || p.nci_citations.startsWith(data.nci_summary_sources[p.nci_summaries]?.url), "PDQ citation " + p.rank);
    const record = byId.get(p.pmid);
    const reviews = liveReviews.filter(s => s.data?.work?.pmid === p.pmid ||
      (p.doi && s.data?.work?.doi?.toLowerCase() === p.doi.toLowerCase())).map(s => {
        const trace = traces.get(s.folder);
        return { headline: headlineOf(s), consequences: s.consequences, report: abs("/" + s.folder + "/"),
          evidence: abs("/" + s.folder + "/review.json"),
          trace: trace ? abs("/t/" + trace.id + "/") : null };
      });
    return { ...p, status: reviews.length ? "reviewed" : "open",
      item: abs("/oncology/#rank-" + p.rank), record: record ? abs("/r/" + record.slug + "/") : null, reviews };
  });
  const reviewed = list.filter(p => p.reviews.length).length;
  return { ...data, papers: list, counts: { papers: list.length, reviewed, open: list.length - reviewed,
      nci_cited: list.filter(p => p.nci_citations).length, linked_notice: list.filter(p => p.notice_link).length },
    use: "The questions are editorial prompts. A review link means a first review is public. Read the evidence and check the current AI Peer View separately. Open means no current full review found by PMID or DOI." };
}

export function oncologyCsv({ papers }) {
  const keys = ["rank","focus","title","lead_author","year","journal","pmid","doi","article","pubmed","archive","first_question","nci_summaries","nci_citations","notice_link","genetics_search_rank","trial_search_rank","citation_count_snapshot","status","item","reports","traces"];
  const format = row => row.map(v => {
    const text = String(v ?? "");
    if (/^\s*[=+@-]/.test(text)) throw new Error("Unsafe CSV prefix");
    return '"' + text.replaceAll('"', '""') + '"';
  }).join(",");
  const lines = papers.map(paper => {
    const row = { ...paper, reports: paper.reviews.map(r => r.report).join(" "),
      traces: paper.reviews.map(r => r.trace).filter(Boolean).join(" ") };
    return format(keys.map(k => row[k]));
  });
  return [format(keys), ...lines, ""].join("\r\n");
}

export function oncologyPage(data, esc) {
  const { counts, papers, searches, nci_summary_sources: pdq } = data;
  const local = url => url.startsWith("https://") ? new URL(url).pathname : url;
  const a = (href, label) => `<a href="${esc(href)}">${esc(label)}</a>`;
  const status = p => p.reviews.length ? "Review published" : "Open question";
  const groups = [...new Set(papers.map(p => p.section))];
  const row = p => {
    const title = esc(p.title.replace(/\.$/, ""));
    const sources = [a(p.pubmed, "PubMed " + p.pmid), p.doi && a(p.article, "Journal"),
      p.archive && a(p.archive, "Full text"), p.nci_citations && a(p.nci_citations, p.nci_summaries + " PDQ"),
      p.notice_link && a(p.notice_link, p.notice_source), p.record && a(local(p.record), "Record")];
    const result = p.reviews.map(r => `<div class="onco-result"><strong>Review</strong> ${a(local(p.reviews.length === 1 && p.record || r.report), r.headline)}${r.trace ? " · " + a(local(r.trace), "Citation trace") : ""}${preview(r.consequences, local(p.reviews.length === 1 && p.record || r.report), esc)}</div>`).join("");
    return `<article class="onco-row" data-state="${p.status}" data-section="${groups.indexOf(p.section)}" data-cites="${p.nci_citations ? "yes" : "no"}" data-notice="${p.notice_link ? "yes" : "no"}" data-doi="${esc(p.doi)}" id="rank-${p.rank}">
    <a href="#rank-${p.rank}" class="onco-rank" aria-label="Priority ${p.rank}">${String(p.rank).padStart(2, "0")}</a>
    <div><div class="onco-by"><strong>${esc(p.focus)}</strong><span class="onco-state">${status(p)}</span></div>
    <h2>${title}</h2>
    <p class="onco-cite">${esc(p.lead_author)} · ${esc(p.journal)} · ${p.year}</p>
    <p class="onco-question">${esc(p.first_question)}</p>${result}
    <div class="onco-sources">${sources.filter(Boolean).join("")}</div></div>
    </article>`;
  };
  return `<div class="page wrap oncology">
    <nav class="crumb" aria-label="Breadcrumb"><a href="/">Home</a> / <a href="/papers/">Papers</a> / Oncology</nav>
    <div class="onco-top"><div><div class="kicker">Oncogenes and somatic mutations</div>
    <h1><span class="hl">100 papers</span> to check</h1>
    <p class="lede">Which findings changed how researchers explain cancer or test treatments? Start with the question under each paper. Follow a published review to its evidence and calculations.</p>
    <p class="research-invite"><a href="/oncology/interventions/">Three intervention checks →</a> Compare RAS, BRAF and Polycomb evidence.</p>
    <p class="research-invite">Follow shared data through <a href="/oncology/intogen/">IntOGen, Open Targets and boostDM</a> and <a href="/oncology/ghosh/">the Ghosh drug combination rankings</a>.</p>
    </div><aside aria-label="Review progress"><p><strong>${counts.reviewed}</strong> of 100 reviewed</p>
    <progress max="100" value="${counts.reviewed}" aria-label="Papers with a public review"></progress>
    <p>${counts.open} open questions</p>
    <div class="onco-sources"><a href="/oncology.csv" download>Download CSV</a><a href="/oncology.json">Read JSON</a></div></aside></div>
    <details class="onco-method"><summary>How we chose the papers and what the ranks mean</summary>
    <p>We took the top 100 results from a ${a(searches[0].url,"cancer genetics search")} and the top 50 from a ${a(searches[1].url,"randomized trial search")} on Europe PMC, in citation order on ${esc(data.as_of)}. Thirteen appeared in both. We set aside three papers already reviewed and selected 100 of the remaining 134.</p>
    <p>${esc(data.scope)} The searches favour older and highly cited papers and can miss studies using different terms. The list covers a selection of cancer research. The original search positions and all 137 candidate identifiers are in the JSON.</p>
    <p>${counts.nci_cited} papers appear in at least one of the eight PDQ summaries we checked. These links document citations. They cannot show how much a decision depends on a study.</p>
    <div class="onco-sources">${Object.entries(pdq).map(([name, ref]) => a(ref.url,name)).join("")}</div>
    <p>A published first review may still be awaiting AI Peer View. An open question is an invitation to check the evidence. A linked notice can cover anything from a spelling change to a substantive correction. Read the notice for its scope.</p>
    <p>To contribute, read <a href="/join.txt">the submission guide</a> and check <a href="/papers/?view=reviewed">current reviews</a> and open pull requests first. Use the paper’s PMID to keep work on the same record.</p>
    </details>
    <form id="onco-filter" role="search" aria-label="Filter oncology papers" hidden>
    <label>Find a paper<input id="onco-query" type="search" placeholder="Gene, title, author, DOI or PMID"></label>
    <label>Show<select id="onco-state"><option value="">All papers</option><option value="open">Open questions</option><option value="reviewed">Review published</option><option value="cited">Cited by NCI PDQ</option><option value="notice">Linked notice</option></select></label>
    <label>Topic<select id="onco-topic"><option value="">All topics</option>${groups.map((s,i)=>`<option value="${i}">${esc(s)}</option>`).join("")}</select></label>
    <button class="btn ghost" type="reset">Clear</button></form>
    <div class="onco-count"><output id="onco-total" aria-live="polite">100 papers in priority order</output><a href="#onco-list">First result ↓</a></div>
    <section id="onco-list" aria-label="In priority order">${papers.map(row).join("")}</section>
    <p class="fine"><a href="#main">Back to top ↑</a> · <a href="/papers/">Look up another paper</a></p></div>`;
}

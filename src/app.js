// Progressive enhancement only. Every page is complete and readable with this file switched off.
(() => {
  const $ = id => document.getElementById(id);
  document.querySelectorAll("button[data-copy][hidden]").forEach(button => { button.hidden = false; });
  function openCheckGroup() {
    const target = $(location.hash.slice(1));
    if (!target) return;
    let opened = false;
    for (let el = target; el; el = el.parentElement) {
      if (el.matches("details:not([open])")) { el.open = true; opened = true; }
    }
    if (opened) target.scrollIntoView();
  }
  if (document.querySelectorAll("details.check-group[id], details.paper-evidence, details.paper-lookup").length) {
    openCheckGroup();
    window.addEventListener("hashchange", openCheckGroup);
  }
  // Keep the paper list usable from saved URLs. Do not change the PureCN table filters.
  if ($("paper-filters")) {
    const form = $("paper-filters"), input = $("paper-query"), sort = $("paper-sort"), list = $("papers-list");
    const normalize = s => s.normalize("NFKD").toLowerCase().replace(/\p{M}/gu, "")
      .replace(/[^\p{L}\p{N}]+/gu, " ").trim();
    const impact = $("paper-impact"), repair = $("paper-repair");
    const buttons = [...form.querySelectorAll("[data-view]")];
    const rows = [...list.querySelectorAll(".paper-row")].map(row => {
      const data = row.dataset;
      const pair = row.querySelector(".claim-pair");
      return { row, pair, current: "", original: pair?.cloneNode(true), pairs: JSON.parse(data.pairs), tags: data.tags.split(" "), ids: data.ids.toLowerCase().split(" "),
        terms: normalize(data.terms), year: Number(data.year), citing: Number(data.citing), order: Number(data.order) };
    });
    let view = "all", order = "findings";
    function refresh(save = true) {
      let q = input.value.trim();
      try { q = decodeURIComponent(q); } catch { /* Literal percent signs can be part of a finding. */ }
      q = q.replace(/^https?:\/\/(?:(?:dx\.)?doi\.org\/|pubmed\.ncbi\.nlm\.nih\.gov\/|(?:pmc|www)\.ncbi\.nlm\.nih\.gov\/(?:pmc\/)?articles\/)([^?#]+).*$/i, "$1")
        .replace(/^(?:PMID|PMCID|DOI)(?:\s*:\s*|\s+)/i, "").replace(/\/$/, "").toLowerCase();
      const exact = /^(?:10\.\d{4,9}\/\S+|pmc\d+|(?:pmid|doi)-\S+|\d{6,})$/.test(q);
      const words = normalize(q).split(" ").filter(Boolean);
      if (order !== sort.value) {
        order = sort.value;
        rows.sort((a,b) => {
          const delta = order === "citing" ? b.citing - a.citing :
            order === "newest" ? b.year - a.year :
            order === "oldest" ? (a.year || Infinity) - (b.year || Infinity) : 0;
          return delta || a.order - b.order;
        });
        list.replaceChildren(...rows.map(r => r.row));
      }
      let count = 0;
      for (const r of rows) {
        const filterPair = impact.value || repair.value;
        const found = filterPair && r.pairs.find(p => (!impact.value || p.impact === impact.value) &&
          (!repair.value || p.kind === repair.value));
        const match = (!filterPair || found) && r.tags.includes(view) && (exact ? r.ids.includes(q) : words.every(t => t.length === 1 || /^\d{1,2}$/.test(t) ? r.terms.split(" ").includes(t) : r.terms.includes(t)));
        r.row.hidden = !match;
        if (match && r.pair && r.current !== (found?.href || "")) {
          r.current = found?.href || "";
          const p = r.original.cloneNode(true);
          if (found) {
            const a = p.querySelector("a"), direction = p.querySelector("[data-direction]"), kind = p.querySelector("[data-repair]");
            a.href = found.href;
            a.textContent = found.claim;
            direction.dataset.direction = found.impact;
            direction.textContent = impact.querySelector('option[value="' + found.impact + '"]').textContent;
            kind.dataset.repair = found.kind;
            kind.textContent = repair.querySelector('option[value="' + found.kind + '"]').textContent;
            p.querySelector("small").textContent = found.editorial ? "Matching claim · editorial repair assessment outside the peer vote" : "Matching claim · reviewer’s assessment";
          }
          r.pair.replaceWith(p);
          r.pair = p;
        }
        if (match) count++;
      }
      for (const b of buttons) b.setAttribute("aria-pressed", String(b.dataset.view === view));
      $("paper-count").textContent = count + " of " + rows.length + " papers";
      $("paper-empty").hidden = count > 0;
      if (save) {
        const url = new URL(location.href);
        for (const [name,value] of [["view",view === "all" ? "" : view],["sort",order === "findings" ? "" : order],["q",input.value.trim()],["impact",impact.value],["repair",repair.value]]) {
          if (value) url.searchParams.set(name,value); else url.searchParams.delete(name);
        }
        history.replaceState(null, "", url);
      }
    }
    function restore() {
      const params = new URLSearchParams(location.search);
      view = buttons.some(b => b.dataset.view === params.get("view")) ? params.get("view") : "all";
      input.value = params.get("q") || "";
      impact.value = params.get("impact") || "";
      repair.value = params.get("repair") || "";
      sort.value = params.get("sort") || "findings";
      if (!sort.value) sort.value = "findings";
      refresh(false);
    }
    for (const b of buttons) b.addEventListener("click", () => { view = b.dataset.view; refresh(); });
    form.addEventListener("submit", e => { e.preventDefault(); refresh(); });
    form.addEventListener("reset", e => {
      e.preventDefault();
      view = "all"; input.value = ""; sort.value = "findings"; repair.value = impact.value = ""; refresh(); input.focus();
    });
    input.addEventListener("input", () => refresh());
    for (const select of [sort, impact, repair]) select.addEventListener("change", () => refresh());
    window.addEventListener("pageshow", restore);
    form.hidden = false;
    restore();
  }
  if ($("onco-filter")) {
    const form = $("onco-filter"), query = $("onco-query"), state = $("onco-state"), section = $("onco-topic");
    const normalize = v => v.normalize("NFKD").toLowerCase().replace(/\p{M}/gu, "")
      .replace(/[^\p{L}\p{N}]+/gu," ").trim();
    const rows = [...document.querySelectorAll(".onco-row")].map(row => {
      const data = row.dataset;
      const text = normalize([row.textContent, data.doi, section.options[1+Number(data.section)].textContent].join(" "));
      return { row, text, data };
    });
    function filterOncology() {
      const words = normalize(query.value.replace(/^https?:\/\/(?:dx\.)?doi\.org\//i,"")).split(" ");
      let shown = 0;
      for (const { row, text, data } of rows) {
        const keep = (!state.value || (state.value === "cited" ? data.cites === "yes" :
          state.value === "notice" ? data.notice === "yes" : state.value === data.state)) &&
          (!section.value || section.value === data.section) && words.every(word => text.includes(word));
        row.hidden = !keep;
        if (keep) shown++;
      }
      $("onco-total").textContent = shown ? shown + " of " + rows.length + " in priority order" :
        "No matches. Clear the filters or try another term.";
    }
    form.hidden = false;
    query.addEventListener("input", filterOncology);
    for (const field of [state,section]) field.addEventListener("change",filterOncology);
    form.addEventListener("reset", () => { query.value = state.value = section.value = ""; filterOncology(); query.focus(); });
    form.addEventListener("submit", event => { event.preventDefault(); filterOncology(); });
    filterOncology();
  }
  // The reference catalog is rendered in full. Filtering never requires a lookup service.
  if ($("ref-filter")) {
    const input = $("ref-query");
    const normal = s => s.normalize("NFKD").toLowerCase().replace(/\p{M}/gu, "")
      .replace(/[^\p{L}\p{N}]+/gu, " ").trim();
    const rows = [...document.querySelectorAll(".ref-row")].map(row =>
      [row, normal(row.dataset.terms), row.dataset.ids.toLowerCase().split(" ")]);
    const filter = () => {
      let q = input.value.trim();
      try { q = decodeURIComponent(q); } catch { /* A literal percent sign is fine. */ }
      q = q.replace(/^https?:\/\/(?:(?:dx\.)?doi\.org\/|pubmed\.ncbi\.nlm\.nih\.gov\/|(?:pmc|www)\.ncbi\.nlm\.nih\.gov\/(?:pmc\/)?articles\/)([^?#]+).*$/i, "$1")
        .replace(/^(?:PMID|PMCID|DOI)(?:\s*:\s*|\s+)/i, "").replace(/\/$/, "").toLowerCase();
      const identifier = /^(?:10\.\d{4,9}\/\S+|pmc\d+|(?:pmid|doi)-\S+|\d{6,})$/.test(q);
      const terms = normal(q).split(" ");
      let found = 0;
      for (const [row, text, ids] of rows) {
        row.hidden = identifier ? !ids.includes(q) : !terms.every(term => text.includes(term));
        if (!row.hidden) found++;
      }
      const count = $("ref-count");
      count.textContent = `${found} of ${rows.length} ${count.dataset.unit || "papers"}`;
      $("ref-empty").hidden = found > 0;
    };
    input.addEventListener("input", filter);
    window.addEventListener("pageshow", filter);
    $("ref-filter").hidden = false;
    filter();
  }
  if ($("tool-search")) {
    const rows = [...document.querySelectorAll(".tool-row")];
    const search = $("tool-query"), filter = $("tool-filter");
    const refresh = () => {
      const query = search.value.trim().toLowerCase(), mode = filter.value;
      const words = query.split(/\s+/), exact = rows.some(row => row.dataset.tool === query);
      let count = 0;
      for (const row of rows) {
        const match = !mode || (mode === "waiting" ? row.dataset.checked === "false" : row.dataset[mode] === "true");
        const relevant = exact ? row.dataset.tool === query : words.every(w => row.dataset.search.toLowerCase().includes(w));
        row.hidden = !match || !relevant;
        if (!row.hidden) count++;
      }
      $("tool-count").textContent = count + " of " + rows.length + " tools";
      $("tool-empty").hidden = count > 0;
    };
    search.addEventListener("input", refresh);
    filter.addEventListener("change", refresh);
    window.addEventListener("pageshow", refresh);
    $("tool-search").hidden = false;
    refresh();
  }
  const esc = s => String(s == null ? "" : s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  const copy = (b, text) => {
    const label = b.textContent;
    const done = ok => { b.textContent = ok ? "Copied" : "Could not copy"; setTimeout(() => { b.textContent = label; }, 1600); };
    try { navigator.clipboard.writeText(text).then(() => done(true), () => done(false)); } catch (e) { done(false); }
  };

  // Home: task filter
  let dec = "";
  const filterTasks = () => {
    const list = $("list"); if (!list) return;
    const q = ($("f-q").value || "").trim().toLowerCase();
    let n = 0;
    list.querySelectorAll(".tcard").forEach(c => {
      const ok = (!dec || c.dataset.dec === dec) && (!q || c.dataset.text.includes(q));
      c.hidden = !ok; if (ok) n++;
    });
    $("list-empty").hidden = n > 0;
    document.querySelectorAll("#tabs [data-dec]").forEach(b => b.setAttribute("aria-pressed", String(b.dataset.dec === dec)));
  };

  // Home: paper lookup. Asks PubMed and Crossref directly, from the visitor's browser.
  const EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils";
  const PUBMED_NOTICE = { ErratumIn: "correction", RetractionIn: "retraction", ExpressionOfConcernIn: "expression of concern", CorrectedandRepublishedIn: "corrected and republished", RetractedandRepublishedIn: "retracted and republished", PartialRetractionIn: "partial retraction", UpdateIn: "update" };
  const getJson = async url => { const r = await fetch(url); if (r.status === 404) return null; if (!r.ok) throw new Error(r.status); return r.json(); };
  const text = (node, sel) => { const e = node && node.querySelector(sel); return e ? e.textContent.replace(/\s+/g, " ").trim() : ""; };

  const askPubmed = async pmid => {
    const r = await fetch(`${EUTILS}/efetch.fcgi?db=pubmed&retmode=xml&id=${pmid}`);
    if (!r.ok) throw new Error(r.status);
    const art = new DOMParser().parseFromString(await r.text(), "application/xml").querySelector("PubmedArticle");
    if (!art) return null;
    const authors = [...art.querySelectorAll("AuthorList > Author")].map(a => text(a, "CollectiveName") || [text(a, "LastName"), text(a, "Initials")].filter(Boolean).join(" ")).filter(Boolean);
    return {
      title: text(art, "ArticleTitle").replace(/\.$/, ""), authors, journal: text(art, "ISOAbbreviation") || text(art, "Journal > Title"),
      year: text(art, "JournalIssue Year") || (text(art, "JournalIssue MedlineDate").match(/\d{4}/) || [""])[0],
      doi: text(art, 'ArticleIdList > ArticleId[IdType="doi"]'),
      notices: [...art.querySelectorAll("CommentsCorrections")].filter(c => PUBMED_NOTICE[c.getAttribute("RefType")]).map(c => ({
        type: PUBMED_NOTICE[c.getAttribute("RefType")], citation: text(c, "RefSource"), source: text(c, "PMID") ? `https://pubmed.ncbi.nlm.nih.gov/${text(c, "PMID")}/` : "", provider: "PubMed" })),
    };
  };
  const askCrossref = async doi => {
    const j = await getJson(`https://api.crossref.org/works/${encodeURIComponent(doi)}`);
    if (!j) return null;
    const m = j.message, seen = new Set();
    return {
      title: (m.title || [""])[0], journal: (m["container-title"] || [""])[0], year: String(((m.issued || {})["date-parts"] || [[""]])[0][0] || ""),
      authors: (m.author || []).map(a => a.name || [a.family, (a.given || "").split(/\s+/).map(x => x[0]).join("")].filter(Boolean).join(" ")),
      citedBy: m["is-referenced-by-count"],
      notices: (m["updated-by"] || []).filter(u => { const k = u.type + u.DOI; if (seen.has(k)) return false; seen.add(k); return true; }).map(u => ({
        type: String(u.type).replace(/_/g, " "), date: (((u.updated || {})["date-parts"] || [[]])[0] || []).map(n => String(n).padStart(2, "0")).join("-"), source: "https://doi.org/" + u.DOI, provider: "Crossref" })),
    };
  };

  // PubMed has no DOI for some older papers. Crossref is then asked by title, and only an exact match is taken.
  const plain = s => String(s || "").toLowerCase().normalize("NFKD").replace(/[^a-z0-9]+/g, " ").trim();
  const doiByTitle = async pm => {
    if (!pm.title || !pm.year) return "";
    const y = Number(pm.year);
    const j = await getJson("https://api.crossref.org/works?" + new URLSearchParams({ "query.bibliographic": pm.title, filter: "from-pub-date:" + (y - 1) + ",until-pub-date:" + (y + 1), rows: "5", select: "DOI,title,issued,author" }));
    const surname = plain((pm.authors[0] || "").split(" ").slice(0, -1).join(" "));
    const hits = ((j && j.message.items) || []).filter(i => plain((i.title || [""])[0]) === plain(pm.title) && Math.abs((((i.issued || {})["date-parts"] || [[0]])[0][0] || 0) - y) <= 1 && (!surname || !(i.author || []).length || plain(i.author[0].family) === surname));
    return hits.length === 1 ? String(hits[0].DOI).toLowerCase() : "";
  };
  let lookupRun = 0;
  const lookup = async raw => {
    const out = $("lk-out"); if (!out) return;
    const run = ++lookupRun;
    const data = JSON.parse($("lk-data").textContent);
    const q = raw.trim().replace(/^https?:\/\/(dx\.)?doi\.org\//i, "").replace(/^https?:\/\/pubmed\.ncbi\.nlm\.nih\.gov\//i, "").replace(/^pmid:?\s*/i, "").replace(/^doi:?\s*/i, "").replace(/[/?#]+$/, "");
    if (!q) { out.innerHTML = ""; return; }
    const isDoi = /^10\.\d{4,9}\/\S+$/.test(q), isPmid = /^\d{1,9}$/.test(q);
    if (!isDoi && !isPmid) { out.innerHTML = "<h3>That does not look like a DOI or a PMID.</h3><p>A DOI starts with 10. and has a slash in it. A PMID is a number of up to eight digits.</p>"; return; }
    out.innerHTML = "<p>Asking PubMed and Crossref…</p>";

    let pm = null, cr = null, pmid = isPmid ? q : "", doi = isDoi ? q : "";
    const status = { PubMed: "unavailable", Crossref: "unavailable" };
    try {
      if (!pmid) { const s = await getJson(`${EUTILS}/esearch.fcgi?db=pubmed&retmode=json&term=${encodeURIComponent(doi + "[doi]")}`); const ids = (s && s.esearchresult && s.esearchresult.idlist) || []; pmid = ids.length === 1 ? ids[0] : ""; }
      pm = pmid ? await askPubmed(pmid) : null;
      if (pm && !doi) doi = pm.doi;
      status.PubMed = !pm ? "not_indexed" : pm.notices.length ? "notice_found" : "no_linked_notice";
    } catch (e) { /* stays unavailable */ }
    try {
      if (!doi && pm) doi = await doiByTitle(pm);
      cr = doi ? await askCrossref(doi) : null;
      status.Crossref = !doi ? "not_checked" : !cr ? "not_indexed" : cr.notices.length ? "notice_found" : "no_linked_notice";
    } catch (e) { /* stays unavailable */ }
    if (run !== lookupRun) return;

    const when = new Date().toISOString().slice(0, 16).replace("T", " ") + " UTC";
    const label = { notice_found: "notice found", no_linked_notice: "no linked notice", not_indexed: "not indexed there", not_checked: "not checked, because no DOI is known for this paper", unavailable: "could not be reached" };
    const checks = `<p class="fine" style="margin:0">PubMed: ${label[status.PubMed]}. Crossref: ${label[status.Crossref]}. Checked ${when}, from your browser.</p>`;
    const w = pm || cr;
    if (!w) {
      out.innerHTML = (status.PubMed === "unavailable" || status.Crossref === "unavailable")
        ? "<h3>The notice check is unavailable right now.</h3><p>One of the sources could not be reached, so this is not an answer about the paper. Try again in a minute.</p>" + checks
        : "<h3>" + (isDoi ? "DOI " : "PMID ") + esc(q) + ' <span class="state none">Not found</span></h3><p>Neither PubMed nor Crossref has a record with that identifier. Check it for typos.</p>' + checks;
      return;
    }
    const a = w.authors || [], authors = a.length > 3 ? a.slice(0, 3).join(", ") + ", et al." : a.join(", ");
    const merged = new Map();
    for (const n of [...((cr && cr.notices) || []), ...((pm && pm.notices) || [])]) {
      const k = n.type; if (merged.has(k)) merged.get(k).providers.push(n.provider); else merged.set(k, Object.assign({ providers: [n.provider] }, n));
    }
    const notices = [...merged.values()];
    const known = data.records.find(r => (doi && r.doi === doi.toLowerCase()) || (pmid && r.pmid === pmid));
    const bad = notices.some(n => /retract/.test(n.type));
    const answered = ["PubMed", "Crossref"].filter(k => status[k] === "notice_found" || status[k] === "no_linked_notice");
    // A paper with no record page can still have numbers redone, notes or a first review here.
    const heldIds = [pmid && "pmid-" + pmid, doi && "doi-" + doi.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/-+$/, "")].filter(Boolean);
    const other = known ? null : (data.others || []).find(o => heldIds.includes(o.id));
    const count = (n, word) => n + " " + word + (n === 1 ? "" : "s");
    const held = o => [o.redone && count(o.redone, "number") + " redone by machine", o.reviews && count(o.reviews, "first review") + " submitted", o.notes && count(o.notes, "note")].filter(Boolean).join(", ");
    out.innerHTML =
      "<h3>" + esc(w.title) + (notices.length ? ` <span class="state"${bad ? ' style="background:var(--red);color:#fff"' : ""}>${esc(notices.map(n => n.type).join(", "))}</span>` : ' <span class="state none">No linked notice</span>') + "</h3>" +
      "<p>" + esc([authors.replace(/\.$/, ""), [w.journal, w.year].filter(Boolean).join(" ")].filter(Boolean).join(". ")) + "." + (cr && cr.citedBy != null ? " Cited by " + Number(cr.citedBy).toLocaleString("en-US") + " works, by Crossref's count." : "") + "</p>" +
      (notices.length
        ? '<ul class="dash">' + notices.map(n => "<li><b>" + esc(n.type) + "</b>" + (n.date ? ", " + esc(n.date) : "") + (n.citation ? ". " + esc(n.citation) : "") + ". Reported by " + esc(n.providers.join(" and ")) + '. <a href="' + esc(n.source) + '" rel="noopener">Read the notice ↗</a></li>').join("") + "</ul>"
        : "<p>" + (answered.length === 2 ? "Neither source links" : answered.length ? answered[0] + " does not link" : "Neither source could be checked for") + " a correction, retraction or expression of concern to this paper." + (answered.length === 1 ? " The other source was not checked: see below." : "") + " Publishers do not always link them, so this is not a clean bill of health.</p>") +
      (data.bare ? "" : known
        ? "<p><b>On this site:</b> no claim accepted as checked yet. " + known.reviews + " first review" + (known.reviews === 1 ? "" : "s") + " submitted. " + (known.redone ? count(known.redone, "number") + " redone by machine. " : "") + known.tasks.length + " open task" + (known.tasks.length === 1 ? "" : "s") + '.</p><p><a class="btn ghost" href="' + known.url + '">View paper →</a></p>'
        : other
        ? "<p><b>On this site:</b> " + esc(held(other)) + "." + (other.reviews ? "" : " Nobody has written its first review yet.") + "</p><p>" + (other.url ? '<a class="btn ghost" href="' + esc(other.url) + '">See what is held →</a> ' : "") + (other.reviews ? "" : '<a class="btn ghost" href="' + data.review + '">Write its first review →</a>') + "</p>"
        : '<p><b>On this site:</b> nobody has reviewed this paper yet. That is true of almost everything ever published.</p><p><a class="btn ghost" href="' + data.review + '">Write its first review →</a></p>') +
      checks;
  };

  // Checklist page: filters
  const CL = { by: "", core: false, type: "", q: "" };
  const methodInputs = [...document.querySelectorAll(".cl-methods input")];
  const filterChecks = () => {
    const root = $("cl-list"); if (!root) return;
    const selected = new Set([CL.type, ...methodInputs.filter(m => m.checked).map(m => m.value)].filter(Boolean));
    let shown = 0;
    root.querySelectorAll(".cblock").forEach(block => {
      let n = 0;
      block.querySelectorAll(".crow").forEach(r => {
        const types = r.dataset.types.split(" ");
        const ok = (!CL.by || r.dataset.by === CL.by) && (!CL.core || r.dataset.core === "1") &&
          (!selected.size || types.includes("all") || types.some(t => selected.has(t))) && (!CL.q || r.dataset.text.includes(CL.q));
        r.hidden = !ok; if (ok) n++;
      });
      block.hidden = n === 0;
      const badge = block.querySelector(".cb-n"); if (badge) badge.textContent = n;
      shown += n;
    });
    const c = $("cl-count");
    c.textContent = shown + " of " + c.dataset.total + " checks shown · version " + c.dataset.version;
    $("cl-empty").hidden = shown > 0;
    document.querySelectorAll("#cl-tabs [data-by]").forEach(b => b.setAttribute("aria-pressed", String(b.dataset.by === CL.by)));
    const core = $("cl-core"); if (core) core.setAttribute("aria-pressed", String(CL.core));
  };

  document.addEventListener("click", e => {
    const t = e.target;
    const d = t.closest("[data-dec]");
    if (d && $("list")) { dec = d.dataset.dec; filterTasks(); return; }
    const tr = t.closest("[data-try]");
    if (tr) { $("lk-q").value = tr.dataset.try; lookup(tr.dataset.try); return; }
    const tf = t.closest("[data-file]");
    if (tf) {
      document.querySelectorAll(".tf").forEach(b => b.setAttribute("aria-pressed", String(b === tf)));
      $("term-llms").hidden = tf.dataset.file !== "llms"; $("term-join").hidden = tf.dataset.file !== "join";
      return;
    }
    if (t.closest("#copy-term")) { copy($("copy-term"), ($("term-llms").hidden ? $("term-join") : $("term-llms")).textContent); return; }
    const by = t.closest("#cl-tabs [data-by]");
    if (by) { CL.by = by.dataset.by; filterChecks(); return; }
    if (t.closest("#cl-core")) { CL.core = !CL.core; filterChecks(); return; }
    const b = t.closest("button[data-copy]");
    if (b) copy(b, $(b.dataset.copy).textContent);
  });
  if ($("f-q")) $("f-q").addEventListener("input", filterTasks);
  if ($("lookup")) $("lookup").addEventListener("submit", e => { e.preventDefault(); lookup($("lk-q").value); });
  // The page of a paper that has no record yet: look it up as soon as the page opens.
  const live = $("lk-out");
  if (live?.dataset.paper) {
    const details = live.closest("details");
    const loadNotices = () => lookup(live.dataset.paper);
    if (!details || details.open) loadNotices();
    else details.addEventListener("toggle", loadNotices, { once: true });
  }
  if ($("cl-q")) $("cl-q").addEventListener("input", e => { CL.q = e.target.value.trim().toLowerCase(); filterChecks(); });
  if ($("cl-type")) {
    // Deep links and filtered results must clear the toolbar, even when it wraps.
    const bar = document.querySelector(".clbar"), list = $("cl-list"), header = document.querySelector("header.top");
    const alignChecks = () => {
      bar.style.top = header.offsetHeight + "px";
      list.style.setProperty("--filter-height", (bar.offsetHeight + header.offsetHeight - 64) + "px");
    };
    alignChecks();
    if (typeof ResizeObserver !== "undefined") {
      const observer = new ResizeObserver(alignChecks);
      observer.observe(header);
      observer.observe(bar);
    }
    const revealChecks = () => {
      const bottom = bar.getBoundingClientRect().bottom;
      if (bottom > 0 && list.getBoundingClientRect().top < bottom - 1)
        list.scrollIntoView({ block: "start", behavior: "instant" });
    };
    bar.addEventListener("input", revealChecks);
    bar.addEventListener("click", e => { if (e.target.closest("button")) revealChecks(); });
    const selectType = () => {
      CL.type = $("cl-type").value;
      for (const input of methodInputs) {
        if (input.disabled) input.checked = input.dataset.added === "yes";
        input.disabled = input.value === CL.type;
        if (input.disabled) {
          input.dataset.added = input.checked ? "yes" : "no";
          input.checked = true;
        }
      }
      filterChecks();
    };
    $("cl-type").addEventListener("change", selectType);
    methodInputs.forEach(input => input.addEventListener("change", filterChecks));
    selectType();
  }

  // The 2017 trace. The static text explains both endpoints without JavaScript.
  const demo = $("driver-allocation");
  if (demo) {
    demo.innerHTML = `
      <div class="da-controls">
        <label for="da-range">Spread 87 environmental events</label>
        <output for="da-range" id="da-count"></output>
        <input type="range" id="da-range" min="29" max="87" step="1" value="42" aria-describedby="da-help">
        <div class="da-presets">
          <button type="button" value="29">29 cases</button>
          <button type="button" value="42">42 cases</button>
          <button type="button" value="87">87 cases</button>
        </div>
        <span id="da-help">Each box is one hypothetical person. Blue boxes contain at least one E. Removing E prevents those cases in this example.</span>
        <span id="da-totals"></span>
      </div>
      <div class="da-grid" aria-hidden="true"></div>`;
    const range = $("da-range"), grid = demo.querySelector(".da-grid");
    const presets = demo.querySelectorAll("button");
    const drawCases = () => {
      const n = Number(range.value);
      let remaining = 87;
      const boxes = Array.from({length: 100}, (_, i) => {
        // Distribute as evenly as possible among the first n people.
        const e = i < n ? Math.ceil(remaining / (n - i)) : 0;
        remaining -= e;
        const h = i >= 85 ? 1 : 0;
        const box = document.createElement("span");
        box.textContent = "E".repeat(e) + "H".repeat(h) + "R".repeat(3 - e - h);
        if (e) box.className = "da-exposed";
        return box;
      });
      grid.replaceChildren(...boxes);
      const events = grid.textContent;
      const count = letter => events.split(letter).length - 1;
      const affected = boxes.filter(box => box.textContent.includes("E")).length;
      $("da-count").textContent = affected + " of 100 cases prevented";
      range.setAttribute("aria-valuetext", affected + " cases with E");
      const r = count("R"), share = 100 * r / events.length;
      $("da-totals").textContent = r + " R · " + count("E") + " E · " + count("H") + " H (" + share + "% R)";
      for (const button of presets) button.setAttribute("aria-pressed", button.value === range.value);
    };
    range.addEventListener("input", drawCases);
    for (const button of presets) button.addEventListener("click", () => {
      range.value = button.value;
      drawCases();
    });
    drawCases();
  }

  // Refit Armitage and Doll's ten male rectum points, using the table on the page.
  const ageFit = $("age-fit");
  if (ageFit) {
    const source = $("age-source"), skip = $("age-skip");
    const table = Array.from($("age-data").rows, row => Array.from(row.cells, c => Number(c.textContent)));
    const dots = ageFit.querySelectorAll("circle");
    const px = x => 56 + (x - 1.4) * 960;
    const py = y => 314 - y * 84;
    const drawFit = () => {
      const points = table.map(([age, plotted, logRate, national]) => {
        if (source.value === "scan") return [plotted, logRate];
        if (source.value === "rounded") {
          const fixed = v => Math.round(100 * Math.log10(v)) / 100;
          return [fixed(age), fixed(Math.round(national))];
        }
        return [Math.log10(age), source.value === "national" ? Math.log10(national) : logRate];
      });
      const omit = Number(skip.value);
      const used = points.filter((p, i) => i !== omit);
      const avg = f => used.reduce((s, [x, y]) => s + f(x, y), 0) / used.length;
      const mx = avg(x => x), my = avg((x, y) => y);
      const slope = avg((x, y) => (x - mx) * (y - my)) / avg(x => (x - mx) ** 2);
      const line = (id, b) => {
        const el = $(id);
        el.setAttribute("y1", py(my + b * (1.42 - mx)));
        el.setAttribute("y2", py(my + b * (1.88 - mx)));
      };
      line("age-free", slope);
      line("age-print", 5.62);
      dots.forEach((dot, i) => {
        dot.setAttribute("cx", px(points[i][0]));
        dot.setAttribute("cy", py(points[i][1]));
        dot.classList.toggle("excluded", i === omit);
      });
      $("age-result").textContent = slope.toFixed(4);
      $("age-gap").textContent = used.length + " points · " + (slope - 5.62).toFixed(4) + " above Table I";
    };
    source.addEventListener("change", drawFit);
    skip.addEventListener("change", drawFit);
    drawFit();
    $("age-controls").hidden = false;
  }

  // Palmer, Dataset S1. Rescaling incidence shifts mean log rate by log(factor).
  const unitTest = $("incidence-units");
  if (unitTest) {
    const site = $("incidence-site");
    const fits = Array.from(site.options, option => option.value.split(",").map(Number));
    const score = ([n, rss, mixed, gap], delta) =>
      1 - rss / (mixed + n * delta * (delta - 2 * gap));
    const rescore = () => {
      const shift = Math.log(Number(unitTest.value) / 100000);
      const count = fits.filter(fit => score(fit, shift) > .95).length;
      const row = fits[site.selectedIndex];
      $("incidence-count").textContent = count;
      $("incidence-bar").style.width = (100 * count / fits.length) + "%";
      $("incidence-label").textContent = site.selectedOptions[0].textContent;
      $("incidence-mixed").textContent = score(row, shift).toFixed(5);
      $("incidence-standard").textContent = row[4].toFixed(5);
    };
    unitTest.addEventListener("change", rescore);
    site.addEventListener("change", rescore);
    rescore();
    $("incidence-inputs").hidden = false;
  }

  // Knudson, Table 1b. Count cases diagnosed strictly after the selected month.
  const monthInput = $("kn-age");
  if (monthInput) {
    const ages = monthInput.dataset.ages.split(",").map(Number);
    const rate = ages.length / ages.reduce((sum, t) => sum + t * t, 0);
    const pct = fraction => (100 * fraction).toFixed(2) + "%";
    const showMonth = () => {
      const t = Number(monthInput.value);
      const later = ages.filter(age => age > t).length;
      const printed = 10 ** (-.00004 * t * t);
      const label = t + (t === 1 ? " month" : " months");
      monthInput.setAttribute("aria-valuetext", label);
      $("kn-month").textContent = label;
      $("kn-print").textContent = pct(printed);
      $("kn-guess").textContent = pct(10 ** (-.0004 * t * t));
      $("kn-fit").textContent = pct(Math.exp(-rate * t * t));
      $("kn-count").textContent = later + "/" + ages.length + " · " + Math.round(100 * later / ages.length) + "%";
      $("kn-cursor").setAttribute("transform", "translate(" + (62 + 7 * t) + " 0)");
      $("kn-dot").setAttribute("cy", 22 + 245 * (1 - later / ages.length));
      $("kn-formula-dot").setAttribute("cy", 22 + 245 * (1 - printed));
    };
    monthInput.addEventListener("input", showMonth);
    $("kn-reset").addEventListener("click", () => {
      monthInput.value = "50";
      showMonth();
    });
    showMonth();
    $("kn-control").hidden = false;
  }

  // Tomasetti and Vogelstein (2015). Fit log risk on log divisions with an intercept.
  const scalingPlot = $("tv-scale");
  if (scalingPlot) {
    const rows = $("tv-rows"), weighting = $("tv-weight"), omit = $("tv-omit"), lower = $("tv-lower");
    const points = Array.from(scalingPlot.querySelectorAll("circle[data-id]"), node => ({
      node, id: Number(node.dataset.id), x: Number(node.dataset.x), y: Number(node.dataset.y),
      pooled: node.dataset.pooled === undefined ? null : Number(node.dataset.pooled)
    }));
    const redraw = () => {
      const group = rows.value, power = Number(weighting.value);
      const active = [];
      for (const p of points) {
        const pooled = group !== "original";
        const skip = (omit.checked && p.id === 2)
          || (pooled && [5, 6, 8, 13, 15, 17].includes(p.id))
          || (group === "total" && p.id >= 21 && p.id <= 24)
          || (group === "sites" && p.id === 20);
        p.node.setAttribute("display", skip ? "none" : "inline");
        if (skip) continue;
        const y = (pooled ? p.pooled ?? p.y : p.y) - (lower.checked ? 1 : 0);
        p.node.setAttribute("cy", 22 - 55 * y);
        active.push({id: p.id, x: p.x, y, w: 10 ** (power * y)});
      }
      const sum = fn => active.reduce((s, p) => s + p.w * fn(p), 0);
      const total = sum(() => 1);
      const mx = sum(p => p.x) / total, my = sum(p => p.y) / total;
      const b = sum(p => (p.x - mx) * (p.y - my)) / sum(p => (p.x - mx) ** 2);
      const a = my - b * mx;
      const r2 = 1 - sum(p => (p.y - a - b * p.x) ** 2) / sum(p => (p.y - my) ** 2);
      const bcc = active.find(p => p.id === 2);
      const line = $("tv-line");
      line.setAttribute("y1", 22 - 55 * (a + 6 * b));
      line.setAttribute("y2", 22 - 55 * (a + 13 * b));
      $("tv-n").textContent = active.length;
      $("tv-b").textContent = b.toFixed(4);
      $("tv-multiple").textContent = (100 ** b).toFixed(2) + "×";
      $("tv-r2").textContent = (100 * r2).toFixed(2) + "%";
      $("tv-share").textContent = bcc ? (100 * bcc.w / total).toFixed(2) + "%" : "Omitted";
      $("tv-intercept").textContent = a.toFixed(4);
    };
    for (const input of [rows, weighting, omit, lower]) input.addEventListener("change", redraw);
    $("tv-reset").addEventListener("click", () => {
      rows.value = "original";
      weighting.value = "0";
      omit.checked = lower.checked = false;
      redraw();
    });
    redraw();
    $("tv-controls").hidden = false;
  }

  // Refit the Figure 2 split, then solve the separate BRAF example at score zero.
  const omission = $("mel-omit");
  if (omission) {
    const entries = Array.from(omission.options).slice(1).map(option => ({
      id: Number(option.value), name: option.textContent, score: Number(option.dataset.score)
    })).sort((a, b) => a.score - b.score);
    const mean = rows => rows.reduce((sum, row) => sum + row.score, 0) / rows.length;
    const error = (rows, m) => rows.reduce((sum, row) => sum + (row.score - m) ** 2, 0);
    const fit = id => {
      const rows = entries.filter(row => row.id !== id);
      let best = Infinity, offset, low;
      // A minimum for two groups in one dimension splits the sorted list.
      for (let i = 1; i < rows.length; i++) {
        if (rows[i - 1].score === rows[i].score) continue;
        const a = rows.slice(0, i), b = rows.slice(i);
        const left = mean(a), right = mean(b);
        const sse = error(a, left) + error(b, right);
        if (sse < best) {
          best = sse;
          offset = -(left + right) / 2;
          low = i;
        }
      }
      const divisions = 10 ** (-offset / Math.log10(0.01015));
      const pct = 100 * (divisions + 2) / (162 * 3.8e9);
      return {offset, pct, low, high: rows.length - low};
    };
    const baseline = fit(0);
    const melanoma = entries.find(row => row.id === 19);
    const ring = $("mel-ring");
    const show = () => {
      const id = Number(omission.value);
      const {offset, pct, low, high} = id ? fit(id) : baseline;
      const lower = pct < baseline.pct;
      $("mel-name").textContent = id ? "Omitted · " + entries.find(row => row.id === id).name : "All 31 entries";
      $("mel-pct").textContent = pct.toFixed(4) + "%";
      $("mel-compare").textContent = id
        ? (lower ? "Lower" : "Higher") + " · " + (pct / baseline.pct).toFixed(4) + "× baseline"
        : "Baseline";
      $("mel-compare").dataset.direction = id ? (lower ? "lower" : "higher") : "full";
      $("mel-offset").textContent = offset.toFixed(6);
      $("mel-groups").textContent = low + " R / " + high + " D";
      $("mel-label").textContent = id === melanoma.id
        ? "Melanoma is outside the fit. Its fixed inputs still define the BRAF example."
        : "The original melanoma entry " + (melanoma.score + offset > 0 ? "moves from R to D." : "stays in R.");
      if (id) {
        const dot = $("mel-dot-" + id);
        ring.setAttribute("cx", dot.getAttribute("cx"));
        ring.setAttribute("cy", dot.getAttribute("cy"));
      }
      ring.setAttribute("display", id ? "inline" : "none");
    };
    const select = id => { omission.value = String(id); show(); };
    omission.addEventListener("change", show);
    $("mel-min").addEventListener("click", () => select(30));
    $("mel-max").addEventListener("click", () => select(5));
    $("mel-reset").addEventListener("click", () => select(0));
    for (const row of entries) {
      $("mel-dot-" + row.id).addEventListener("click", () => select(row.id));
    }
    show();
    $("mel-controls").hidden = false;
  }

  // Zack et al., Online Methods p. 9. Compare the printed raw expression
  // with a known input before any floor, log scale or event classification.
  const isar = $("isar-controls");
  if (isar) {
    const purity = $("isar-purity"), ploidy = $("isar-ploidy"), copies = $("isar-copies");
    const show = () => {
      const a = Number(purity.value) / 100, t = Number(ploidy.value), q = Number(copies.value);
      const normal = 2 * (1 - a), mean = a * t + normal;
      const raw = (a * q + normal) / mean;
      const target = q / t;
      const printed = raw / a - normal / (a * t);
      const side = v => Math.abs(v - 1) < 1e-10 ? 0 : Math.sign(v - 1);
      const label = v => v < -1e-10 ? "invalid" : ["loss", "neutral", "gain"][side(v) + 1];
      const format = v => Math.abs(v) < 1e-10 ? "0.000" : v.toFixed(3);
      $("isar-pct").textContent = purity.value + "%";
      purity.setAttribute("aria-valuetext", purity.value + "%");
      $("isar-mean").textContent = t.toFixed(1);
      $("isar-count").textContent = copies.value;
      $("isar-observed").textContent = format(raw);
      $("isar-target").textContent = format(target) + " · " + label(target);
      $("isar-printed").textContent = format(printed) + " · " + label(printed);
      const reversed = side(target) * side(printed) === -1 && printed >= 0;
      $("isar-printed").dataset.reverse = String(reversed);
      $("isar-outcome").textContent = printed < -1e-10
        ? "A negative ratio is impossible for a copy count."
        : reversed ? "The two answers fall on opposite sides of one."
        : Math.abs(printed - target) < 1e-10 ? "The two answers agree for these inputs."
        : side(target) === side(printed) ? "The ratios differ but stay on the same side of one."
        : "One answer is neutral and the other is not.";
    };
    const preset = (t, q) => {
      purity.value = "50";
      ploidy.value = String(t);
      copies.value = String(q);
      show();
    };
    isar.addEventListener("input", show);
    $("isar-reverse").addEventListener("click", () => preset(1.5, 2));
    $("isar-reset").addEventListener("click", () => preset(4, 3));
    show();
    isar.hidden = false;
  }
})();

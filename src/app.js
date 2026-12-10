// Progressive enhancement only. Every page is complete and readable with this file switched off.
(() => {
  const $ = id => document.getElementById(id);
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
      cr = doi ? await askCrossref(doi) : null;
      status.Crossref = !cr ? "not_indexed" : cr.notices.length ? "notice_found" : "no_linked_notice";
    } catch (e) { /* stays unavailable */ }
    if (run !== lookupRun) return;

    const when = new Date().toISOString().slice(0, 16).replace("T", " ") + " UTC";
    const label = { notice_found: "notice found", no_linked_notice: "no linked notice", not_indexed: "not indexed there", unavailable: "could not be reached" };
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
    out.innerHTML =
      "<h3>" + esc(w.title) + (notices.length ? ` <span class="state"${bad ? ' style="background:var(--red);color:#fff"' : ""}>${esc(notices.map(n => n.type).join(", "))}</span>` : ' <span class="state none">No linked notice</span>') + "</h3>" +
      "<p>" + esc([authors.replace(/\.$/, ""), [w.journal, w.year].filter(Boolean).join(" ")].filter(Boolean).join(". ")) + "." + (cr && cr.citedBy != null ? " Cited by " + Number(cr.citedBy).toLocaleString("en-US") + " works, by Crossref's count." : "") + "</p>" +
      (notices.length
        ? '<ul class="dash">' + notices.map(n => "<li><b>" + esc(n.type) + "</b>" + (n.date ? ", " + esc(n.date) : "") + (n.citation ? ". " + esc(n.citation) : "") + ". Reported by " + esc(n.providers.join(" and ")) + '. <a href="' + esc(n.source) + '" rel="noopener">Read the notice ↗</a></li>').join("") + "</ul>"
        : "<p>Neither source links a correction, retraction or expression of concern to this paper. Publishers do not always link them, so this is not a clean bill of health.</p>") +
      (known
        ? "<p><b>On this site:</b> no claim accepted as checked yet. " + known.reviews + " first review" + (known.reviews === 1 ? "" : "s") + " submitted. " + known.tasks.length + " open task" + (known.tasks.length === 1 ? "" : "s") + '.</p><p><a class="btn ghost" href="' + known.url + '">Open its record →</a></p>'
        : '<p><b>On this site:</b> nobody has reviewed this paper yet. That is true of almost everything ever published.</p><p><a class="btn ghost" href="' + data.review + '">Write its first review →</a></p>') +
      checks;
  };

  // Paper pages: notes and concerns, read live from GitHub. Always shown as plain text.
  const noteFields = body => {
    const f = {}, parts = String(body || "").replace(/\r\n/g, "\n").split(/^###\s+(.+?)\s*$/m);
    for (let i = 1; i < parts.length; i += 2) f[parts[i].trim().toLowerCase()] = parts[i + 1].trim();
    return f;
  };
  const loadNotes = async () => {
    const box = $("notes"); if (!box) return;
    const list = $("notes-list"), labels = JSON.parse(box.dataset.labels);
    try {
      const sets = await Promise.all(labels.map(async l => {
        const r = await fetch("https://api.github.com/repos/" + box.dataset.repo + "/issues?state=open&per_page=50&labels=" + encodeURIComponent("note," + l), { headers: { Accept: "application/vnd.github+json" } });
        if (!r.ok) throw new Error(r.status);
        return r.json();
      }));
      const seen = new Set();
      const notes = sets.flat().filter(i => !i.pull_request && !seen.has(i.number) && seen.add(i.number)).sort((a, b) => (a.created_at < b.created_at ? 1 : -1));
      $("notes-h").textContent = "Notes and concerns (" + notes.length + ")";
      if (!notes.length) { list.innerHTML = "<p>No notes yet. Be the first to leave one.</p>"; return; }
      list.innerHTML = notes.map(i => {
        const f = noteFields(i.body), kind = (f["kind"] || "note").toLowerCase(), settle = (f["what would settle it"] || "").toLowerCase();
        return '<article class="pnote"><div class="note-h"><span class="nk ' + esc(kind.replace(/\s+/g, "-")) + '">' + esc(kind) + '</span><span class="meta">@' + esc(i.user && i.user.login) + " · " + esc(String(i.created_at).slice(0, 10)) +
          (kind === "concern" && settle ? " · settled by: " + esc(settle.split(/\s/)[0]) : "") + "</span></div>" +
          '<p class="where"><b>Where:</b> ' + esc(f["where in the paper"] || "not given") + "</p>" +
          '<p class="ntext">' + esc(f["note"] || "") + "</p>" +
          '<p class="meta">Written with: ' + esc(f["agent and model"] || "not given") + ' · <a href="' + esc(i.html_url) + '" rel="noopener">' + (i.comments ? i.comments + (i.comments === 1 ? " reply" : " replies") + " on GitHub" : "Reply on GitHub") + " ↗</a></p></article>";
      }).join("");
    } catch (e) { /* the plain link to GitHub stays in place */ }
  };

  // Checklist page: filters
  const CL = { by: "", core: false, type: "", q: "" };
  const filterChecks = () => {
    const root = $("cl-list"); if (!root) return;
    let shown = 0;
    root.querySelectorAll(".cblock").forEach(block => {
      let n = 0;
      block.querySelectorAll(".crow").forEach(r => {
        const types = r.dataset.types.split(" ");
        const ok = (!CL.by || r.dataset.by === CL.by) && (!CL.core || r.dataset.core === "1") &&
          (!CL.type || types.includes("all") || types.includes(CL.type)) && (!CL.q || r.dataset.text.includes(CL.q));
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

  loadNotes();
  if ($("f-q")) $("f-q").addEventListener("input", filterTasks);
  if ($("lookup")) $("lookup").addEventListener("submit", e => { e.preventDefault(); lookup($("lk-q").value); });
  if ($("cl-q")) $("cl-q").addEventListener("input", e => { CL.q = e.target.value.trim().toLowerCase(); filterChecks(); });
  if ($("cl-type")) $("cl-type").addEventListener("change", e => { CL.type = e.target.value; filterChecks(); });
})();

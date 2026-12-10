// Progressive enhancement only. Every page is complete and readable with this file switched off.
(() => {
  const $ = id => document.getElementById(id);
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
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

  // Home: paper lookup
  const lookup = raw => {
    const out = $("lk-out"); if (!out) return;
    const data = JSON.parse($("lk-data").textContent);
    const q = raw.trim().toLowerCase().replace(/^https?:\/\/(dx\.)?doi\.org\//, "").replace(/^https?:\/\/pubmed\.ncbi\.nlm\.nih\.gov\//, "").replace(/^pmid:?\s*/, "").replace(/^doi:?\s*/, "").replace(/\/+$/, "");
    const fine = '<p class="fine" style="margin-top:4px">Early preview: this box only knows the first few papers. A full lookup will also check PubMed and Crossref for corrections and retractions.</p>';
    if (!q) { out.innerHTML = ""; return; }
    const isDoi = /^10\.\d{4,9}\/\S+$/.test(q), isPmid = /^\d{1,9}$/.test(q);
    if (!isDoi && !isPmid) { out.innerHTML = "<h3>That does not look like a DOI or a PMID.</h3><p>A DOI starts with 10. and has a slash in it. A PMID is a number of up to eight digits.</p>"; return; }
    const hit = data.known.find(k => k.keys.includes(q));
    if (hit) {
      out.innerHTML = "<h3>" + esc(hit.name) + '<span class="state">On the record</span></h3><p>No check has been accepted yet. ' + hit.tasks.length + " open task" + (hit.tasks.length === 1 ? "" : "s") + " on this paper:</p>" +
        '<ul class="dash">' + hit.tasks.map(t => '<li><a href="' + t.url + '">' + esc(t.title) + "</a></li>").join("") + "</ul>" + fine;
    } else {
      out.innerHTML = "<h3>" + (isDoi ? "DOI " : "PMID ") + esc(q) + '<span class="state none">Not reviewed</span></h3><p>Nobody has checked this study here. That is true of almost everything ever published. You can be the first.</p>' +
        '<p><a class="btn ghost" href="' + data.review + '">Write its first review →</a></p>' + fine;
    }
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
    const fix = t.closest("#fix");
    if (fix) {
      const on = $("travel").classList.toggle("fixed");
      fix.setAttribute("aria-pressed", String(on));
      fix.textContent = on ? "Undo the correction" : "Apply the authors' correction";
      return;
    }
    const b = t.closest("button[data-copy]");
    if (b) copy(b, $(b.dataset.copy).textContent);
  });

  if ($("f-q")) $("f-q").addEventListener("input", filterTasks);
  if ($("lookup")) $("lookup").addEventListener("submit", e => { e.preventDefault(); lookup($("lk-q").value); });
  if ($("cl-q")) $("cl-q").addEventListener("input", e => { CL.q = e.target.value.trim().toLowerCase(); filterChecks(); });
  if ($("cl-type")) $("cl-type").addEventListener("change", e => { CL.type = e.target.value; filterChecks(); });
})();

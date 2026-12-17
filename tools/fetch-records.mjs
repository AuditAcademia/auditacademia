// Fetches the real bibliographic record and the linked official notices for every paper
// in src/data/papers.json, from PubMed (NCBI E-utilities) and Crossref, and writes
// src/data/records.json. Run it by hand and commit the result:
//
//   node tools/fetch-records.mjs          every paper, checked again
//   node tools/fetch-records.mjs --new    only papers that have no record yet; the others are left as they are
//
// A paper that reached the site through a merged submission (a folder under recomputes/, reviews/ or notes/) and is
// not in src/data/papers.json is added to that file here, with a slug made from its first author and year.
//
// Nothing here is typed in by a person. If a source cannot be reached, the record says
// "unavailable" for that source rather than guessing.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), "..");
const papers = JSON.parse(fs.readFileSync(path.join(root, "src/data/papers.json"), "utf8"));
const outFile = path.join(root, "src/data/records.json");
const previous = fs.existsSync(outFile) ? JSON.parse(fs.readFileSync(outFile, "utf8")) : [];
const UA = { "User-Agent": "static-site-build/0.1" };
const EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils";
const onlyNew = process.argv.includes("--new");
const doiKey = d => "doi-" + d.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/-+$/, "");
const idsOf = w => [w?.pmid && "pmid-" + w.pmid, w?.doi && doiKey(w.doi)].filter(Boolean);
// Papers that have a merged submission and no entry in papers.json. A pmid- folder names its paper. The DOI behind a
// doi- folder is taken from a submission in it, and only when it gives that same folder name.
const covered = new Set([...previous.flatMap(r => idsOf(r.work)), ...papers.flatMap(p => idsOf(p))]);
const FILES = { recomputes: "recompute.json", reviews: "review.json", notes: "note.json" };
const found = [];
for (const [dir, file] of Object.entries(FILES)) {
  const base = path.join(root, dir);
  if (!fs.existsSync(base)) continue;
  for (const id of fs.readdirSync(base)) {
    if (!/^(pmid-\d{1,9}|doi-10-[a-z0-9-]+)$/.test(id) || covered.has(id) || !fs.statSync(path.join(base, id)).isDirectory()) continue;
    let entry = id.startsWith("pmid-") ? { pmid: id.slice(5) } : null;
    if (!entry) for (const sub of fs.readdirSync(path.join(base, id))) {
      try { const d = String(JSON.parse(fs.readFileSync(path.join(base, id, sub, file), "utf8")).work?.doi || ""); if (/^10\.\d{4,9}\/\S+$/.test(d) && doiKey(d) === id) { entry = { doi: d }; break; } } catch (e) { /* not a submission file */ }
    }
    if (!entry) { console.log(`${id}: no DOI in its submissions gives this folder name, so it cannot be looked up. Skipped.`); continue; }
    covered.add(id);
    found.push({ slug: null, ...entry, from: "submission", folder: id });
  }
}
papers.push(...found);
const sleep = ms => new Promise(r => setTimeout(r, ms));
const now = () => new Date().toISOString().replace(/\.\d+Z$/, "Z");
const decode = s => s.replace(/<[^>]+>/g, "").replace(/&amp;/g, "&").replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/&quot;/g, '"').replace(/&#x?[0-9a-f]+;/gi, m => String.fromCodePoint(m[2] === "x" ? parseInt(m.slice(3, -1), 16) : parseInt(m.slice(2, -1), 10))).replace(/\s+/g, " ").trim();
const tag = (xml, name) => { const m = xml.match(new RegExp("<" + name + "(?: [^>]*)?>([\\s\\S]*?)</" + name + ">")); return m ? decode(m[1]) : ""; };

async function get(url, as = "text") {
  for (let i = 0; i < 3; i++) {
    try {
      const r = await fetch(url, { headers: UA });
      if (r.status === 404) return null;
      if (r.ok) return as === "json" ? await r.json() : await r.text();
    } catch (e) { /* retry */ }
    await sleep(1200 * (i + 1));
  }
  throw new Error("unreachable: " + url);
}

const PUBMED_NOTICE = { ErratumIn: "correction", RetractionIn: "retraction", ExpressionOfConcernIn: "expression of concern", CorrectedandRepublishedIn: "corrected and republished", RetractedandRepublishedIn: "retracted and republished", PartialRetractionIn: "partial retraction", UpdateIn: "update" };

async function pmidFor(term) {
  const j = await get(`${EUTILS}/esearch.fcgi?db=pubmed&retmode=json&term=${encodeURIComponent(term)}`, "json");
  await sleep(400);
  const ids = j?.esearchresult?.idlist || [];
  return ids.length === 1 ? ids[0] : null;
}

async function pubmed(pmid) {
  const xml = await get(`${EUTILS}/efetch.fcgi?db=pubmed&retmode=xml&id=${pmid}`);
  await sleep(400);
  if (!xml || !xml.includes("<PubmedArticle>")) return null;
  const art = xml.match(/<Article [\s\S]*?<\/Article>/)?.[0] || "";
  const authors = [...art.matchAll(/<Author [\s\S]*?<\/Author>/g)].map(a => tag(a[0], "CollectiveName") || [tag(a[0], "LastName"), tag(a[0], "Initials")].filter(Boolean).join(" ")).filter(Boolean);
  const ji = art.match(/<JournalIssue[\s\S]*?<\/JournalIssue>/)?.[0] || "";
  const idList = xml.match(/<ArticleIdList>[\s\S]*?<\/ArticleIdList>/)?.[0] || "";
  const id = t => idList.match(new RegExp('<ArticleId IdType="' + t + '">([^<]+)<'))?.[1] || "";
  const refs = [...xml.matchAll(/<CommentsCorrections RefType="([^"]+)">([\s\S]*?)<\/CommentsCorrections>/g)].map(m => ({ ref: m[1], source: tag(m[2], "RefSource"), pmid: tag(m[2], "PMID") }));
  return {
    title: tag(art, "ArticleTitle").replace(/\.$/, ""), authors, journal: tag(art, "ISOAbbreviation") || tag(art, "Title"),
    year: tag(ji, "Year") || (tag(ji, "MedlineDate").match(/\d{4}/) || [""])[0], volume: tag(ji, "Volume"), issue: tag(ji, "Issue"), pages: tag(art, "MedlinePgn"),
    doi: id("doi"), pmcid: id("pmc"), types: [...art.matchAll(/<PublicationType[^>]*>([^<]+)</g)].map(m => m[1]),
    notices: refs.filter(r => PUBMED_NOTICE[r.ref]).map(r => ({ type: PUBMED_NOTICE[r.ref], citation: r.source, date: (r.source.match(/\b(19|20)\d{2}\b/) || [""])[0], source: r.pmid ? `https://pubmed.ncbi.nlm.nih.gov/${r.pmid}/` : "", provider: "PubMed" })),
    isNoticeFor: refs.filter(r => /Of$|For$/.test(r.ref) && !/Comment|Update/.test(r.ref)).map(r => ({ ref: r.ref, citation: r.source, pmid: r.pmid })),
    comments: refs.filter(r => r.ref === "CommentIn").length,
  };
}

async function crossref(doi) {
  const j = await get(`https://api.crossref.org/works/${encodeURIComponent(doi)}`, "json");
  await sleep(300);
  if (!j) return null;
  const m = j.message, date = p => (p?.["date-parts"]?.[0] || []).map(n => String(n).padStart(2, "0")).join("-");
  const seen = new Set();
  return {
    title: decode((m.title || [""])[0]), journal: decode((m["container-title"] || [""])[0]), year: String(m.issued?.["date-parts"]?.[0]?.[0] || ""),
    volume: m.volume || "", issue: m.issue || "", pages: m.page || "", type: m.type || "",
    authors: (m.author || []).map(a => a.name || [a.family, (a.given || "").split(/\s+/).map(x => x[0]).join("")].filter(Boolean).join(" ")),
    citedBy: m["is-referenced-by-count"] ?? null,
    notices: (m["updated-by"] || []).filter(u => { const k = u.type + u.DOI; if (seen.has(k)) return false; seen.add(k); return true; })
      .map(u => ({ type: String(u.type).replace(/_/g, " "), date: date(u.updated), citation: "", source: "https://doi.org/" + u.DOI, provider: "Crossref" })),
  };
}

// PubMed has no DOI for some older papers. Crossref is then asked for the paper by its title, and the DOI is taken
// only when the title is the same word for word, the year is within one, and the first author's surname agrees.
const plain = s => String(s || "").toLowerCase().normalize("NFKD").replace(/<[^>]+>/g, "").replace(/[^a-z0-9]+/g, " ").trim();
async function doiByTitle(pm) {
  if (!pm.title || !pm.year) return null;
  const y = Number(pm.year), q = new URLSearchParams({ "query.bibliographic": pm.title, filter: `from-pub-date:${y - 1},until-pub-date:${y + 1}`, rows: "5", select: "DOI,title,issued,author" });
  const j = await get("https://api.crossref.org/works?" + q, "json");
  await sleep(300);
  const surname = plain((pm.authors[0] || "").split(" ").slice(0, -1).join(" "));
  const hits = (j?.message?.items || []).filter(i => plain((i.title || [""])[0]) === plain(pm.title) && Math.abs((i.issued?.["date-parts"]?.[0]?.[0] || 0) - y) <= 1 && (!surname || !i.author?.length || plain(i.author[0].family) === surname));
  return hits.length === 1 ? String(hits[0].DOI).toLowerCase() : null;
}

const out = [];
for (const p of papers) {
  if (onlyNew && p.slug && previous.some(r => r.slug === p.slug)) { out.push(previous.find(r => r.slug === p.slug)); continue; }
  const rec = { slug: p.slug, work: {}, source_checks: [], notices: [], review_coverage: "no_claims_reviewed", reviewed_claims: [], pending_proposals: [] };
  let pm = null, cr = null, pmid = p.pmid || null, doi = p.doi || null, byTitle = false;
  const check = (provider, status, source) => rec.source_checks.push({ provider, checked_at: now(), status, source });
  try {
    if (!pmid) pmid = await pmidFor(p.doi ? `${p.doi}[doi]` : p.pmcid);
    pm = pmid ? await pubmed(pmid) : null;
    if (pm && !doi) doi = pm.doi || null;
    check("PubMed", !pm ? "not_indexed" : pm.notices.length ? "notice_found" : "no_linked_notice", pmid ? `https://pubmed.ncbi.nlm.nih.gov/${pmid}/` : "https://pubmed.ncbi.nlm.nih.gov/");
  } catch (e) { check("PubMed", "unavailable", "https://pubmed.ncbi.nlm.nih.gov/"); }
  try {
    if (!doi && pm) { doi = await doiByTitle(pm); if (doi) byTitle = true; }
    cr = doi ? await crossref(doi) : null;
    // With no DOI there is nothing to ask Crossref about: that is "not checked", which is different from "not indexed".
    check("Crossref", !doi ? "not_checked" : !cr ? "not_indexed" : cr.notices.length ? "notice_found" : "no_linked_notice", doi ? `https://api.crossref.org/works/${doi}` : "https://api.crossref.org/");
  } catch (e) { check("Crossref", "unavailable", "https://api.crossref.org/"); }
  const a = pm?.authors?.length ? pm.authors : cr?.authors || [];
  rec.work = {
    title: pm?.title || cr?.title || "", authors: a.length > 3 ? a.slice(0, 3).join(", ") + ", et al." : a.join(", "), author_count: a.length,
    journal: pm?.journal || cr?.journal || "", year: pm?.year || cr?.year || "", volume: pm?.volume || cr?.volume || "", issue: pm?.issue || cr?.issue || "", pages: pm?.pages || cr?.pages || "",
    doi: doi || "", ...(byTitle ? { doi_found_by: "Crossref, by an exact match of title, year and first author" } : {}), pmid: pmid || "", pmcid: pm?.pmcid || p.pmcid || "", source: doi ? "https://doi.org/" + doi : pmid ? `https://pubmed.ncbi.nlm.nih.gov/${pmid}/` : "",
  };
  const merged = new Map();
  for (const n of [...(cr?.notices || []), ...(pm?.notices || [])]) {
    const k = n.type + "|" + (n.date || "").slice(0, 4);
    if (merged.has(k)) { const m = merged.get(k); m.providers.push(n.provider); m.citation ||= n.citation; if (n.provider === "PubMed" && n.source) m.also = n.source; }
    else merged.set(k, { type: n.type, date: n.date, citation: n.citation, source: n.source, providers: [n.provider] });
  }
  rec.notices = [...merged.values()].sort((x, y) => x.date.localeCompare(y.date));
  if (!p.slug) {
    // A paper found through a submission: name it after its first author and year, as the others are.
    if (!pm && !cr) { console.log(`${p.folder}: neither PubMed nor Crossref returned it. No record made; run this again later.`); p.skip = true; continue; }
    const first = String(a[0] || "").split(/\s+/).slice(0, -1).join("-") || String(a[0] || ""), base = (first.normalize("NFKD").replace(/[^A-Za-z-]/g, "").toLowerCase() || p.folder) + (rec.work.year ? "-" + rec.work.year : "");
    let slug = base, n = 1;
    while (papers.some(x => x.slug === slug)) slug = base + "-" + String.fromCharCode(97 + n++);
    p.slug = rec.slug = slug;
    rec.work.pmid && (p.pmid = rec.work.pmid);
  }
  rec.cited_by_crossref = cr?.citedBy ?? null;
  rec.pubmed_comments = pm?.comments ?? null;
  // The revision only moves when the work or its notices change, never for a new check time.
  const old = previous.find(r => r.slug === p.slug);
  const sig = r => JSON.stringify([r.work, r.notices, r.review_coverage]);
  rec.revision = old ? (sig(old) === sig(rec) ? old.revision : old.revision + 1) : 1;
  out.push(rec);
  console.log(`${p.slug.padEnd(16)} ${rec.work.year} ${String(rec.work.journal).slice(0, 22).padEnd(22)} notices: ${rec.notices.map(n => n.type + " " + n.date).join("; ") || "none"} | ${rec.source_checks.map(c => c.provider + ":" + c.status).join(" ")}`);
}
fs.writeFileSync(outFile, JSON.stringify(out, null, 2) + "\n");
if (found.some(p => p.slug)) {
  const line = p => "  {" + Object.entries(p).filter(([k]) => !["folder", "skip"].includes(k)).map(([k, v]) => `"${k}": ${JSON.stringify(v)}`).join(", ") + "}";
  fs.writeFileSync(path.join(root, "src/data/papers.json"), "[\n" + papers.filter(p => p.slug).map(line).join(",\n") + "\n]\n");
  console.log(`Added to src/data/papers.json: ${found.filter(p => p.slug).map(p => p.slug).join(", ")}`);
}
console.log(`\nWrote ${out.length} records to src/data/records.json`);

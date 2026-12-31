// The paper's own text, fetched by the checker, so that nobody has to be trusted to have
// copied a number correctly. No dependencies.
//
//   node tools/paper-text.mjs pmid-2473403            print the text the checker reads
//   node tools/paper-text.mjs doi-10-1038-s41586-025-08816-3 --doi 10.1038/s41586-025-08816-3
//
// One source, the U.S. National Library of Medicine (PubMed and PubMed Central), asked by
// PMID or DOI only. A submission never supplies an address to fetch. A paper whose text
// PubMed Central serves gives its full text; any other paper on PubMed gives its abstract;
// a paper PubMed does not hold gives nothing, and its numbers stay typed.
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";

const NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils", TOOL = "&tool=auditacademia-checker";
const MAX_BYTES = 40 * 1024 * 1024;
export const sha256 = s => crypto.createHash("sha256").update(s).digest("hex");

async function get(url) {
  let last;
  for (let attempt = 0; attempt < 3; attempt++) {
    try {
      const r = await fetch(url, { signal: AbortSignal.timeout(45000), redirect: "error", headers: { "user-agent": "audit-academia-checker" } });
      if (r.status === 200) { const b = Buffer.from(await r.arrayBuffer()); if (b.length > MAX_BYTES) throw new Error("the file is larger than 40 MB"); return { ok: true, body: b, type: r.headers.get("content-type") || "" }; }
      last = `HTTP ${r.status}`; if (r.status === 400 || r.status === 404) break;
    } catch (e) { last = e.message; }
    await new Promise(f => setTimeout(f, 1500 * (attempt + 1)));
  }
  return { ok: false, why: last };
}

// Characters that print differently in different copies of the same sentence.
const SUP = { "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9" };
const chars = s => String(s).replace(/[⁰¹²³⁴-⁹]+/g, m => "^" + [...m].map(c => SUP[c]).join("")).normalize("NFKC")
  .replace(/[‐-―−﹘﹣－]/g, "-").replace(/[‘’‚′]/g, "'").replace(/[“”„″]/g, '"')
  .replace(/(?<=\d)[·∙⋅](?=\d)/g, ".").replace(/[­​-‍⁠﻿]/g, "");
// What two copies are compared on: the same characters, one space between words, no table bars, case ignored.
export const canon = s => chars(s).replace(/\|/g, " ").replace(/\s+/g, " ").trim().toLowerCase();

const NAMED = { amp: "&", lt: "<", gt: ">", quot: '"', apos: "'", nbsp: " ", ndash: "-", mdash: "-", minus: "-", middot: "·", times: "×", plusmn: "±", le: "≤", ge: "≥", deg: "°", micro: "µ", thinsp: " ", hellip: "…" };
const entities = s => s.replace(/&(#x[0-9a-f]+|#\d+|[a-z]+\d*);/gi, (m, e) => { if (e[0] === "#") { const n = e[1] === "x" || e[1] === "X" ? parseInt(e.slice(2), 16) : parseInt(e.slice(1), 10); return n > 0 && n < 0x110000 ? String.fromCodePoint(n) : " "; } return NAMED[e.toLowerCase()] ?? m; });

// Marked-up text (a JATS article, or an abstract with a few tags in it) to plain lines.
// Table cells are separated by " | " and each row is a line, so columns cannot run together.
export function plain(xml) {
  const t = xml.replace(/<!--[\s\S]*?-->|<\?[\s\S]*?\?>|<!DOCTYPE[^>]*>/g, " ")
    .replace(/<(tex-math|object-id|ref-list)\b[\s\S]*?<\/\1>/g, " ")
    .replace(/<xref\b[^>]*ref-type="bibr"[^>]*>[\s\S]*?<\/xref>/g, " ")
    .replace(/<sup\b[^>]*>/g, "^").replace(/<sub\b[^>]*>/g, "_")
    .replace(/<\/?(italic|bold|underline|sc|monospace|roman|sans-serif|styled-content|named-content|strike|overline|ext-link|uri|i|b|u|em|strong|sup|sub)\b[^>]*>/g, "")
    .replace(/<\/(td|th)>/g, " | ").replace(/<\/(tr|p|title|caption|sec|li|list-item|label|abstract|table-wrap|fig|h[1-6]|AbstractText|ArticleTitle)>|<break\s*\/>|<br\s*\/?>/g, "\n")
    .replace(/<[^>]+>/g, " ");
  return chars(entities(t)).replace(/\^(?=[\s,.;:)\]]|$)/gm, "").split("\n").map(l => l.replace(/[^\S\n]+/g, " ").replace(/(?:\s*\|)+\s*$/, "").trim()).filter(Boolean).join("\n");
}
// The parts of an article that are the paper: its title, abstract, body, tables and figures,
// and the back matter without the reference list. Journal and author details are left out,
// so a change to them does not change the hash.
function articleParts(xml) {
  const one = re => (xml.match(re) || [""])[0], all = re => (xml.match(re) || []).join("\n");
  return [one(/<title-group\b[\s\S]*?<\/title-group>/), all(/<abstract\b[\s\S]*?<\/abstract>/g), one(/<body\b[\s\S]*?<\/body>/), one(/<floats-group\b[\s\S]*?<\/floats-group>/), one(/<back\b[\s\S]*?<\/back>/).replace(/<ref-list\b[\s\S]*?<\/ref-list>/g, "")].join("\n");
}

const cleanPmid = w => /^\d{1,9}$/.test(String(w?.pmid ?? "")) ? String(w.pmid) : null;
const cleanDoi = w => /^10\.\d{4,9}\/[^\s"<>\[\]]+$/.test(String(w?.doi ?? "")) ? String(w.doi).toLowerCase() : null;
const again = (what, why) => ({ error: `${what} could not be reached (${why}). Run the check again.` });

// Returns { part: "full_text" | "abstract" | "none", id, sha256, text, why } or { error }.
// sha256 is of the marked-up text exactly as served (the article's own parts, or the abstract),
// so it pins what was read and does not depend on how this file turns markup into lines.
export async function paperText(work) {
  let pmid = cleanPmid(work); const doi = cleanDoi(work);
  if (!pmid && !doi) return { part: "none", why: "the paper has no PMID or DOI to look up" };
  if (!pmid) {
    const s = await get(`${NCBI}/esearch.fcgi?db=pubmed&retmode=json&term=${encodeURIComponent(doi + "[AID]")}${TOOL}`);
    if (!s.ok) return again("PubMed", s.why);
    let ids; try { ids = JSON.parse(s.body.toString("utf8")).esearchresult?.idlist || []; } catch { return again("PubMed", "unreadable answer"); }
    if (ids.length !== 1 || !/^\d{1,9}$/.test(ids[0])) return { part: "none", why: "PubMed has no record of this DOI" };
    pmid = ids[0];
  }
  const p = await get(`${NCBI}/efetch.fcgi?db=pubmed&retmode=xml&id=${pmid}${TOOL}`);
  if (!p.ok) return again("PubMed", p.why);
  const rec = p.body.toString("utf8"), art = (rec.match(/<PubmedArticle\b[\s\S]*?<\/PubmedArticle>/) || [""])[0];
  if (!art || (art.match(/<PMID\b[^>]*>(\d+)<\/PMID>/) || [])[1] !== pmid) return { part: "none", why: "PubMed has no record of this paper" };
  const idOf = t => (art.match(new RegExp(`<ArticleId IdType="${t}">([^<]+)</ArticleId>`)) || [])[1]?.trim();
  if (!cleanPmid(work) && String(idOf("doi") || "").toLowerCase() !== doi) return { part: "none", why: "PubMed has no record of this DOI" };
  const abstract = () => { const a = (art.match(/<Abstract>[\s\S]*?<\/Abstract>/) || [""])[0]; const text = plain((art.match(/<ArticleTitle\b[\s\S]*?<\/ArticleTitle>/) || [""])[0] + "\n" + a);
    return a.length < 60 ? { part: "none", why: "PubMed holds no abstract for this paper and PubMed Central does not serve its text" } : { part: "abstract", id: "PMID " + pmid, sha256: sha256(a), text }; };
  const pmcid = idOf("pmc");
  if (!/^PMC\d+$/.test(pmcid || "")) return abstract();
  const f = await get(`${NCBI}/efetch.fcgi?db=pmc&retmode=xml&id=${pmcid.slice(3)}${TOOL}`);
  if (!f.ok) return again("PubMed Central", f.why);
  const xml = f.body.toString("utf8");
  const ids = Object.fromEntries([...xml.matchAll(/<article-id pub-id-type="(pmid|doi)">([^<]+)<\/article-id>/g)].map(m => [m[1], m[2].trim().toLowerCase()]));
  if (ids.pmid !== pmid) return /<article\b/.test(xml) ? { error: `The file PubMed Central served for ${pmcid} does not carry PMID ${pmid}.` } : abstract();
  const parts = articleParts(xml), text = plain(parts);
  // A publisher can keep its text out of this service; then there is a record but no body.
  return !/<body\b/.test(xml) || text.length < 2000 ? abstract() : { part: "full_text", id: pmcid, sha256: sha256(parts), text };
}

// Is the quote in the text, word for word, without starting or ending inside a word or a number?
export function findQuote(textCanon, quote) {
  const q = canon(quote); if (!q) return false;
  const inside = (a, b) => a !== undefined && b !== undefined && (/[\p{L}\d]/u.test(a) && /[\p{L}\d]/u.test(b) || /\d/.test(a) && /[.,]/.test(b) || /[.,]/.test(a) && /\d/.test(b));
  for (let i = textCanon.indexOf(q); i >= 0; i = textCanon.indexOf(q, i + 1)) {
    const j = i + q.length;
    const cutStart = inside(textCanon[i - 1], q[0]) && !(/[.,]/.test(textCanon[i - 1]) && !/\d/.test(textCanon[i - 2] ?? ""));
    const cutEnd = inside(q[q.length - 1], textCanon[j]) && !(/[.,]/.test(textCanon[j]) && !/\d/.test(textCanon[j + 1] ?? ""));
    if (!cutStart && !cutEnd) return true;
  }
  return false;
}

const UNITS = { zero: 0, one: 1, two: 2, three: 3, four: 4, five: 5, six: 6, seven: 7, eight: 8, nine: 9, ten: 10, eleven: 11, twelve: 12, thirteen: 13, fourteen: 14, fifteen: 15, sixteen: 16, seventeen: 17, eighteen: 18, nineteen: 19 };
const TENS = { twenty: 20, thirty: 30, forty: 40, fifty: 50, sixty: 60, seventy: 70, eighty: 80, ninety: 90 };
// One whole number written in words. "and" goes on with it only after a hundred or a thousand, and a comma only after a
// thousand ("one thousand, two hundred and six"). Anywhere else they stand between two numbers: "three, four and five
// patients" prints 3, 4 and 5, not 12, and "three (6%) and five (9%)" prints 3 and 5, not 8.
const oneOf = words => `(?:${words.join("|")})(?![a-z])`;
const TO_99 = `(?:${oneOf(Object.keys(TENS))}(?:[- ]${oneOf(Object.keys(UNITS).slice(1, 10))})?|${oneOf(Object.keys(UNITS))})`;
const TAIL = `(?:[- ]and)?[- ]${TO_99}`; // the "and four" of "one hundred and four"
const HUNDREDS = `${TO_99}[- ]hundred(?![a-z])(?:${TAIL}(?![- ]hundred))?`;
const THOUSANDS = `(?:${HUNDREDS}|${TO_99})[- ]thousand(?![a-z])(?:(?:,? (?:and )?${HUNDREDS}|${TAIL}(?![- ]hundred))(?![- ]thousand))?`;
const IN_WORDS = new RegExp(`(?<![a-z])(?:${THOUSANDS}|${HUNDREDS}|${TO_99})`, "g");
function valueOf(words) {
  let total = 0, cur = 0;
  for (const w of words.match(/[a-z]+/g)) if (w === "hundred") cur *= 100; else if (w === "thousand") { total += cur * 1000; cur = 0; } else if (w !== "and") cur += UNITS[w] ?? TENS[w];
  return total + cur;
}
// Every number printed in a passage, as text with thousands separators removed. Whole numbers
// written as words ("fifty-six", "one hundred and four") are included, up to 999,999.
// A number never runs from one table cell into the next: "22 | 190" is not 22,190.
export function numbersIn(passage) {
  const out = new Set();
  for (const q of String(passage).split("|").map(canon)) {
    for (const m of q.matchAll(/(?<![\d.,])(?:\d{1,3}(?:,\d{3})+|\d+)?(?:\.\d+)?(?![\d]|[.,]\d)/g)) if (/\d/.test(m[0])) out.add(m[0].replace(/,/g, "").replace(/^\./, "0."));
    for (const m of q.matchAll(/(?<![\d.,])\d{1,3}(?: \d{3})+(?![\d]|[.,]\d)/g)) out.add(m[0].replace(/ /g, ""));
    for (const m of q.matchAll(IN_WORDS)) out.add(String(valueOf(m[0])));
  }
  return out;
}
// Does the passage print this number? A reported number must match as printed ("7.70" is not "7.7").
// An input is compared by value, sign ignored, because the sign is often carried by a word.
export const printsReported = (passage, reported) => numbersIn(passage).has(String(reported).trim().replace(/^-/, "").replace(/^\./, "0."));
// Every number printed in digits in a text, as numbers. Used to ask whether another printed number would make a mismatch follow.
export const plainNumbers = text => [...new Set([...canon(text).matchAll(/(?<![\d.,])(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?![\d]|[.,]\d)/g)].map(m => Number(m[0].replace(/,/g, ""))))];
export const printsValue = (passage, value) => [...numbersIn(passage)].some(t => Number(t) === Math.abs(value));

if (process.argv[1] && fileURLToPath(import.meta.url) === process.argv[1]) {
  const a = process.argv.slice(2), id = a[0] || "", di = a.indexOf("--doi");
  const work = /^pmid-\d+$/.test(id) ? { pmid: id.slice(5) } : di >= 0 ? { doi: a[di + 1] } : /^10\./.test(id) ? { doi: id } : null;
  if (!work) { console.error("Usage: node tools/paper-text.mjs pmid-<number> | <doi> | <paper-id> --doi <doi>"); process.exit(2); }
  const t = await paperText(work);
  if (t.error) { console.error(t.error); process.exitCode = 1; }
  else if (t.part === "none") console.error(`Nothing to read: ${t.why}. Numbers from this paper are typed by the submitter.`);
  else { console.error(`${t.part === "full_text" ? "PubMed Central " + t.id + ", full text" : "PubMed abstract, " + t.id + " (the full text is not served)"}, sha256 ${t.sha256}. Copy your quotes from the text below.\n`);
  console.log(t.text); }
}

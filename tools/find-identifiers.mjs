// Finds the dataset, registry and code identifiers printed in each paper on the site, by
// machine, and writes src/data/identifiers.json. Run it by hand and commit the result:
//
//   node tools/find-identifiers.mjs
//
// It reads the same text the checker reads (tools/paper-text.mjs: the full text when PubMed
// Central serves it, otherwise the abstract) and looks for identifiers a machine can resolve.
// Nothing is typed in by a person. "Mentioned" is all it claims: a paper may have produced
// the dataset, used it, or only cited it. Two papers that mention one identifier are worth a
// look before they are counted as separate evidence; a link submission says what they share.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { paperText } from "./paper-text.mjs";

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), "..");
const records = JSON.parse(fs.readFileSync(path.join(root, "src/data/records.json"), "utf8"));
const outFile = path.join(root, "src/data/identifiers.json");

// type matches the types a link submission uses for a shared source.
export const PATTERNS = [
  ["dataset", "GEO", /\bGSE\d{3,8}\b/g],
  ["dataset", "BioProject", /\bPRJ(?:NA|EB|DB)\d{3,8}\b/g],
  ["dataset", "SRA", /\b[SED]RP\d{5,9}\b/g],
  ["dataset", "ArrayExpress", /\bE-[A-Z]{4}-\d{1,6}\b/g],
  ["dataset", "dbGaP", /\bphs\d{6}\b/g],
  ["dataset", "EGA", /\bEGA[SD]\d{11}\b/g],
  ["dataset", "GenBank assembly", /\bGC[AF]_\d{9}\.\d+\b/g],
  ["dataset", "Zenodo", /\b10\.5281\/zenodo\.\d+\b/gi],
  ["dataset", "Dryad", /\b10\.5061\/dryad\.[a-z0-9]+\b/gi],
  ["dataset", "Figshare", /\b10\.6084\/m9\.figshare\.\d+\b/gi],
  // An OSF project, by its address or its DOI (10.17605/osf.io/<id>). Five characters, so osf.io/collections/... is not one.
  ["dataset", "OSF", /\b(?:10\.17605\/)?osf\.io\/[a-z0-9]{5}(?![a-z0-9])/gi],
  ["registry_entry", "ClinicalTrials.gov", /\bNCT\d{8}\b/g],
  ["registry_entry", "ISRCTN", /\bISRCTN\d{8}\b/g],
  ["code", "GitHub", /\bgithub\.com\/[A-Za-z0-9][A-Za-z0-9-]*\/[A-Za-z0-9._-]+/gi],
];
export function identifiersIn(text) {
  const out = new Map();
  for (const [type, registry, re] of PATTERNS) for (const m of text.matchAll(re)) {
    let id = m[0].replace(/[.,;:)\]]+$/, "").replace(/\.git$/i, "");
    if (registry === "OSF") id = id.toLowerCase().replace(/^10\.17605\//, ""); else if (registry === "GitHub") id = id.toLowerCase(); else if (/^10\./.test(id)) id = id.toLowerCase();
    out.set(registry + " " + id, { type, registry, id });
  }
  return [...out.values()].sort((a, b) => (a.registry + a.id).localeCompare(b.registry + b.id));
}
const paperId = w => w.pmid ? "pmid-" + w.pmid : w.doi ? "doi-" + String(w.doi).toLowerCase().replace(/[^a-z0-9]+/g, "-") : null;

if (process.argv[1] && fileURLToPath(import.meta.url) === process.argv[1]) {
  const papers = {};
  for (const r of records) {
    const id = paperId(r.work); if (!id) continue;
    const t = await paperText(r.work);
    if (t.error) { console.error(`${id}: ${t.error}`); process.exitCode = 1; continue; }
    papers[id] = t.part === "none" ? { read: { part: "none", why: t.why }, identifiers: [] } : { read: { part: t.part, id: t.id, sha256: t.sha256 }, identifiers: identifiersIn(t.text) };
    console.log(`${id}: ${t.part}${t.part === "none" ? "" : ", " + papers[id].identifiers.length + " identifiers"}`);
    await new Promise(f => setTimeout(f, 700));
  }
  if (!process.exitCode) fs.writeFileSync(outFile, JSON.stringify({ as_of: new Date().toISOString().replace(/\.\d+Z$/, "Z"), how: "Found by machine in the text the U.S. National Library of Medicine serves for each paper: the full text where PubMed Central has it, otherwise the abstract. Run tools/find-identifiers.mjs to repeat it.",
    meaning: "Mentioned in the text. A paper may have produced the dataset, used it, or only cited it. A paper read from its abstract alone will be missing most of its identifiers.", papers }, null, 2) + "\n");
}

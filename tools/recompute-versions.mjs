// Maintainer comparisons of specific manuscript rows with the journal version.
// Use the exact file read by the checker. Never infer a correction from the arithmetic alone.
const comparisons = [
  {
    pmid: "39461792", pmc: "PMC7619756",
    sha256: "5c73e59c7579b9cac80078aeeab094c4d9674a725c6ec8939fc788f57c186e79",
    journal: "The Lancet", location: "Table 3, p. 1653",
    url: "https://doi.org/10.1016/S0140-6736(24)01749-5",
    rows: [
      ["Table 3, row HELLP syndrome, placebo column", 1, 6, "167", "16.7"],
      ["Table 3, row Shock haemorrhagic, placebo column", 1, 6, "167", "16.7"]
    ]
  },
  {
    pmid: "39383454", pmc: "PMC7616701",
    sha256: "befa84e043db17c05e5b0338973cf4fbedbe499cb4b25f021195a3a7c15f2e0f",
    journal: "NEJM", location: "Results, reinterventions at two years",
    url: "https://www.nejm.org/doi/full/10.1056/NEJMoa2312631",
    rows: [
      ["Results, the sentence on re-interventions up to two years", 26, 178, "8.0", "14.6"],
      ["Results, the sentence on re-interventions up to two years", 5, 149, "1.7", "3.4"]
    ]
  }
];

export function compareVersions(d) {
  const stamp = d.read_by_checker;
  if (d.kind !== "percentage" || stamp?.source !== "ncbi" || stamp.part !== "full_text") return;
  const match = comparisons.find(c => c.pmid === d.work?.pmid && c.pmc === stamp.id && c.sha256 === stamp.sha256);
  const row = match?.rows.find(([where, n, total, printed]) =>
    d.locator === where && d.inputs.numerator === n && d.inputs.denominator === total && d.reported === printed);
  if (!row) return;
  const [, n, total, printed, published] = row;
  return {
    manuscript: "https://pmc.ncbi.nlm.nih.gov/articles/" + match.pmc + "/",
    journal: match.url, location: match.location, journal_percentage: published,
    summary: `The PMC manuscript gives ${printed}%. ${match.journal} reports ${published}%, which agrees with ${n} of ${total}.`
  };
}

// The register includes citations and inaccessible records, separate from the
// list of verified tools in full reviews. Only copy public evidence, never inputs.
export function purecnTrace({ read, write, page, esc }) {
  const url = "/tools/purecn-power/";
  const get = file => read("traces/purecn/" + file);
  const files = ["pitt.csv", "strata.csv", "plasma.csv", "tcga.csv", "versions.csv",
    "contamination.csv", "cutoffs.csv", "verify.txt", "inputs.json", "queries.json",
    "supplements.csv", "projects.csv", "records.json", "reference.json"];
  for (const file of files) write(url.slice(1) + file, get(file));

  const records = JSON.parse(get("records.json"));
  const reference = JSON.parse(get("reference.json"));
  if (new Set(records.map(r => r.id)).size !== reference.scope.records ||
      records.length !== reference.scope.records) throw Error("Check PureCN record IDs");
  const register = records.map(r => {
    const ids = [r.doi, r.pmid, r.pmcid, r.id].filter(Boolean);
    const terms = [r.author, r.year, r.title, r.category, r.assessment, ...ids].join(" ");
    if (!/^https:\/\/(doi\.org|openalex\.org|pubmed\.ncbi\.nlm\.nih\.gov|www\.semanticscholar\.org)\//.test(r.url))
      throw Error("Unexpected citation URL for " + r.id);
    const label = r.section ? `<a href="#${esc(r.section)}">${esc(r.category)}</a>` : esc(r.category);
    return `<article class="ref-row" id="paper-${esc(r.id)}" data-ids="${esc(ids.join(" "))}" data-terms="${esc(terms)}">
      <div><p class="fine">${label} · ${esc([r.author, r.year, r.doi || r.pmcid || r.id].filter(Boolean).join(" · "))}</p>
      <h3><a href="${esc(r.url)}">${esc(r.title)}</a></h3>
      <p class="ref-finding">${esc(r.assessment)}</p></div></article>`;
  }).join("\n");

  // This generated table has a label followed by numeric fields and no quoted cells.
  const [columns, ...rows] = get("plasma.csv").trim().split("\n");
  const plasma = rows.map(row => {
    const values = row.split(",");
    const keys = columns.split(",");
    const pct = key => {
      const f = Number(values[keys.indexOf(key)]);
      if (!Number.isFinite(f) || f < 0 || f > 1) throw Error("Invalid plasma threshold");
      return (100 * f).toFixed(2) + "%";
    };
    return `<tr><th scope="row">${esc(values[0])}</th><td>${pct("plot90")}</td><td>${pct("fixed_90")}</td><td>${pct("fixed_low")}–${pct("fixed_high")}</td></tr>`;
  }).join("\n");
  const body = read("src/content/purecn.html").replace("{{PLASMA_ROWS}}", () => plasma)
    .replace("{{REGISTER}}", () => register);
  page({ url, title: "Which studies used PureCN’s detection formula? | Audit Academia",
    desc: "Three estimates cross the cutoff in Pitt et al. Explore 295 records, the corrected calculations and the limits of the evidence.",
    alternates: [{ type: "application/json", href: url + "reference.json", title: "PureCN findings" },
      { type: "application/json", href: url + "records.json", title: "Search register" }],
    body });
}

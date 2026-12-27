import { createHash } from "node:crypto";

// Bind each editorial note to exactly the contribution read, including its quoted
// text and original source digest. It supplies context only, never a second vote.
export function sourceContext(entries, folder, raw) {
  const row = entries[folder];
  if (!row) return;
  const digest = createHash("sha256").update(raw.replace(/\r\n/g, "\n")).digest("hex");
  if (row.sha256 !== digest) return;
  const pmc = JSON.parse(raw).read_by_checker?.id;
  if (!/^PMC\d+$/.test(pmc)) return;
  return {
    ...row, source: "https://pmc.ncbi.nlm.nih.gov/articles/" + pmc + "/",
    checked_by: "Audit Academia with AI assistance", counts_as_repeat: false
  };
}

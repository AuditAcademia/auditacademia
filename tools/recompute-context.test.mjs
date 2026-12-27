import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import test from "node:test";
import { sourceContext } from "./recompute-context.mjs";

const folder = "recomputes/pmid-1234/check-1";
const source = '{\n  "reported": "70", "read_by_checker":{"id":"PMC123"}\n}\n';
const rows = raw => ({ [folder]: {
  sha256: createHash("sha256").update(raw).digest("hex"),
  location: "Table 1", note: "The other arm uses a different denominator."
} });

test("source notes follow only the checked document and do not repeat a submission", () => {
  const records = rows(source);
  const found = sourceContext(records, folder, source);
  assert.equal(found.source, "https://pmc.ncbi.nlm.nih.gov/articles/PMC123/");
  assert.equal(found.counts_as_repeat, false);
  assert.equal(found.note, records[folder].note);
  assert.deepEqual(sourceContext(records, folder, source.replaceAll("\n", "\r\n")), found);
  assert.equal(sourceContext(records, folder + "0", source), undefined);
  assert.equal(sourceContext(records, folder, source.replace("70", "75")), undefined);
  assert.equal(sourceContext(records, folder, source.replace("PMC123", "PMC321")), undefined);
  const malformed = source.replace("PMC123", "other");
  assert.equal(sourceContext(rows(malformed), folder, malformed), undefined);
});

test("maintainer source notes have a location, document digest and plain text", () => {
  const data = JSON.parse(readFileSync(new URL("../src/data/recompute-context.json", import.meta.url)));
  for (const [path, row] of Object.entries(data)) {
    assert.match(path, /^recomputes\/pmid-\d+\/[a-zA-Z0-9-]+-\d+$/);
    assert.match(row.sha256, /^[a-f0-9]{64}$/);
    assert.ok(row.note.trim().length > 15 && row.location.trim());
    assert.doesNotMatch(row.note + row.location, /[<>]/);
    if ("clarifies_submission" in row) assert.equal(typeof row.clarifies_submission, "boolean");
  }
});

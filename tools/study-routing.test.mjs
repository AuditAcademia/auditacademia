import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { spawnSync } from "node:child_process";
import { studyRouting } from "./study-routing.mjs";

const root = fileURLToPath(new URL("../", import.meta.url));
const read = file => JSON.parse(fs.readFileSync(join(root, file), "utf8"));
const list = read("src/data/checklist.json");
const folder = "reviews/pmid-22460905/r3l1c7-1";
const old = read(folder + "/review.json");
const all = { animal_or_lab: true, genetics_omics: true, prediction_model: true };
const screen = { ...old, checklist_version: list.version, study_methods: all };
const route = r => studyRouting(list, r);

test("lab, omics and prediction apply together regardless of the primary label", () => {
  for (const study_type of Object.keys(all)) {
    const result = route({ ...screen, study_type });
    assert.deepEqual(result.errors, []);
    for (const block of ["9d", "9f", "9h"]) assert.ok(result.blocks.has(block));
    for (const block of ["4", "5", "8a", "8b"]) assert.ok(!result.blocks.has(block));
    const ids = result.due.map(c => c.id);
    assert.equal(ids.length, 83);
    assert.equal(new Set(ids).size, ids.length);
    for (const id of ["9.18", "9.35", "9.36", "9.37", "9.26", "9.38", "9.39", "9.32"]) assert.ok(ids.includes(id));
  }
});

test("individual methods are additive and preserve topic and external claim rules", () => {
  const single = route({ ...screen, study_methods: { ...all, genetics_omics: false, animal_or_lab: false } });
  assert.equal(single.due.length, 71);
  assert.ok(!single.blocks.has("9d") && !single.blocks.has("9f"));
  const human = route({ ...screen, study_type: "cohort", topics: ["nutrition_lifestyle"], external_claim: null });
  for (const id of ["4", "5", "8a", "8b", "9d", "9e", "9f", "9h"]) assert.ok(human.blocks.has(id));
  assert.ok(human.due.every(c => c.needs !== "external_claim"));
  assert.equal(route({ ...screen, study_type: "randomized_trial", study_methods: { animal_or_lab: false, genetics_omics: false, prediction_model: false }, external_claim: null }).due.length, 97);
});

test("new submissions must declare methods and cannot fall back to legacy routing", () => {
  assert.equal(route(old).due.length, 71);
  assert.deepEqual(route(old).errors, []);
  assert.ok(studyRouting(list, old, { newSubmission: true }).errors.length);
  for (const methods of [undefined, {}, { ...all, animal_or_lab: "yes" }, { ...all, prediction_model: false }, { ...all, typo: false }])
    assert.ok(route({ ...screen, study_methods: methods }).errors.length);
  for (const b of list.blocks) for (const c of b.checks) assert.ok(Object.hasOwn(list.by_values, c.by));
});

test("the real submission checker rejects omitted lab and omics answers and excluded blocks", t => {
  const temp = fs.mkdtempDisposableSync(join(os.tmpdir(), "aa-study-"));
  t.after(() => temp.remove());
  fs.cpSync(join(root, folder), join(temp.path, folder), { recursive: true });
  fs.writeFileSync(join(temp.path, folder, "review.json"), JSON.stringify(screen));
  const result = spawnSync(process.execPath, [join(root, "tools/check.mjs"), "--root", temp.path, folder], { encoding: "utf8" });
  assert.equal(result.status, 1);
  assert.match(result.stdout, /block 9d applies/);
  assert.match(result.stdout, /block 9f applies/);
  assert.match(result.stdout, /12 of the 83 checks/);
  assert.match(result.stdout, /9\.36, 9\.37/);
  assert.match(result.stdout, /9\.38, 9\.39/);
});

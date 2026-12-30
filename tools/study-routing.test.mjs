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
// Modified fixtures must provide their own answers instead of inheriting a pinned summary.
const withAnswers = id => ({ ...read("src/data/review-consequences.json")[id],
  plain_language: read("src/data/review.example.json").consequences.plain_language });
const screen = { ...old, checklist_version: list.version, study_methods: all, consequences: withAnswers(folder) };
const route = r => studyRouting(list, r);

test("every new study addresses the competing view even without an outside claim", () => {
  for (const study_type of list.study_types) {
    const study_methods = Object.fromEntries(Object.keys(all).map(key => [key, key === study_type]));
    const review = { study_type, study_methods, checklist_version: list.version };
    for (const external_claim of [null, "A competing explanation is ruled out."]) {
      const result = route({ ...review, external_claim });
      assert.deepEqual(result.errors, []);
      const questions = result.due.filter(c => c.id === "1.8");
      assert.equal(questions.length, 1, study_type);
      assert.ok(questions[0].core);
      assert.equal(questions[0].by, "reviewer");
    }
    const prior = { ...review, checklist_version: "0.6.0" };
    if (study_type === "theory_perspective") assert.match(route(prior).errors.join(), /0\.8\.0/);
    else assert.deepEqual(route(prior).errors, []);
    assert.equal(route(prior).due.some(c => c.id === "1.8"), false);
    assert.ok(studyRouting(list, prior, { newSubmission: true }).errors.length);
  }
});

test("a fair test needs a reason, a flag needs a fair retest, and a justified N/A is valid", t => {
  const temp = fs.mkdtempDisposableSync(join(os.tmpdir(), "aa-fair-"));
  t.after(() => temp.remove());
  const path = "reviews/pmid-24071852/r3l1c7-1";
  fs.cpSync(join(root, path), join(temp.path, path), { recursive: true });
  const r = read(path + "/review.json");
  r.consequences = withAnswers(path);
  const run = (answer, ok, message) => {
    const copy = { ...r, checklist_version: list.version, answers: answer ? [...r.answers, answer] : r.answers };
    fs.writeFileSync(join(temp.path, path, "review.json"), JSON.stringify(copy));
    const result = spawnSync(process.execPath, [join(root, "tools/check.mjs"), "--root", temp.path, path], { encoding: "utf8" });
    assert.equal(result.status, ok ? 0 : 1, result.stdout + result.stderr);
    if (message) assert.match(result.stdout, message);
  };
  run(null, false, /no answer: 1\.8/);
  const id = "1.8", locator = "Methods, section 2";
  run({ id, status: "not_applicable" }, false, /why this check does not apply/);
  run({ id, status: "not_applicable", note: "The paper lists counts without comparing treatments or excluding an explanation." }, true);
  run({ id, status: "not_reported", locator }, true);
  run({ id, status: "could_not_check", locator, note: "The prespecified protocol was unavailable." }, true);
  run({ id, status: "pass", locator }, false, /1\.8.*note/);
  run({ id, status: "pass", locator, note: "Both models predicted different outcomes on the same held-out data and either could lose." }, true);
  const flag = { id, status: "flag", locator, settle_by: "reviewer", note: "The study observes only week one, before the competing prediction differs at week four." };
  run(flag, false, /1\.8.*proposed_task/);
  run({ ...flag, proposed_task: "Compare the two predictions against the same week-four observations." }, true);
});

test("lab, omics and prediction apply together regardless of the primary label", () => {
  for (const study_type of Object.keys(all)) {
    const result = route({ ...screen, study_type });
    assert.deepEqual(result.errors, []);
    for (const block of ["9d", "9f", "9h"]) assert.ok(result.blocks.has(block));
    for (const block of ["4", "5", "8a", "8b"]) assert.ok(!result.blocks.has(block));
    const ids = result.due.map(c => c.id);
    assert.equal(ids.length, 85);
    assert.equal(new Set(ids).size, ids.length);
    for (const id of ["9.18", "9.35", "9.36", "9.37", "9.26", "9.38", "9.39", "9.32"]) assert.ok(ids.includes(id));
  }
});

test("individual methods are additive and preserve topic and external claim rules", () => {
  const single = route({ ...screen, study_methods: { ...all, genetics_omics: false, animal_or_lab: false } });
  assert.equal(single.due.length, 73);
  assert.ok(!single.blocks.has("9d") && !single.blocks.has("9f"));
  const human = route({ ...screen, study_type: "cohort", topics: ["nutrition_lifestyle"], external_claim: null });
  for (const id of ["4", "5", "8a", "8b", "9d", "9e", "9f", "9h"]) assert.ok(human.blocks.has(id));
  assert.ok(human.due.every(c => c.needs !== "external_claim"));
  assert.equal(route({ ...screen, study_type: "randomized_trial", study_methods: { animal_or_lab: false, genetics_omics: false, prediction_model: false }, external_claim: null }).due.length, 99);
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
  assert.match(result.stdout, /14 of the 85 checks/);
  assert.match(result.stdout, /9\.36, 9\.37/);
  assert.match(result.stdout, /9\.38, 9\.39/);
});

test("perspectives examine evidence and scope without trial or statistics blocks", () => {
  const essay = { study_type: "theory_perspective", checklist_version: list.version,
    study_methods: { animal_or_lab: false, genetics_omics: false, prediction_model: false } };
  const result = route(essay);
  assert.deepEqual(result.errors, []);
  assert.deepEqual([...result.blocks], ["K", "1", "2", "9i", "10"]);
  const ids = result.due.map(c => c.id);
  assert.deepEqual(ids, "K1 K6 1.8 2.1 2.4 2.6 2.7 2.10 2.11 9.40 9.41 9.42 9.43 9.44 10.1 10.3 10.5 10.7 10.8".split(" "));
  assert.deepEqual(route({ ...essay, external_claim: "A general cure." }).due.filter(c => !ids.includes(c.id)).map(c => c.id), ["1.6", "1.7", "10.6", "10.9"]);
  assert.ok(route({ ...essay, topics: ["nutrition_lifestyle"] }).blocks.has("9e"));
  assert.ok(route({ ...essay, checklist_version: "0.7.0" }).errors.length);
  const mixed = route({ ...essay, study_methods: all });
  for (const block of ["6", "7", "9i", "9d", "9f", "9h"]) assert.ok(mixed.blocks.has(block));
  assert.equal(new Set(mixed.due.map(c => c.id)).size, mixed.due.length);
  assert.equal(route(read("reviews/pmid-959840/r3l1c7-2/review.json")).due.length, 76);
  assert.deepEqual(new Set(list.type_groups.empirical), new Set(list.study_types.filter(t => t !== essay.study_type)));
});

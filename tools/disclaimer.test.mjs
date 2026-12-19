import test from "node:test";
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { fileURLToPath } from "node:url";

const root = fileURLToPath(new URL("../", import.meta.url));
execFileSync(process.execPath, ["build.mjs"], { cwd: root });
const dist = join(root, "dist");
const pages = readdirSync(dist, { recursive: true }).filter(p => p.endsWith(".html"));

test("every generated HTML page includes the notice and a local disclaimer with recourse", () => {
  for (const required of ["index.html", "404.html", join("corrections", "index.html")]) {
    assert.ok(pages.includes(required), required);
  }
  assert.ok(pages.some(p => p.startsWith(join("p", "/"))), "paper redirect fallbacks");
  for (const path of pages) {
    const page = readFileSync(join(dist, path), "utf8");
    assert.equal(page.split('id="disclaimer"').length, 2, path);
    assert.match(page, /AI can make mistakes\..*do not allege fraud, abuse or other misconduct\..*href="#disclaimer"/, path);
    const section = page.split('id="disclaimer"')[1].split("</section>")[0];
    assert.ok(section.includes('href="/corrections/"'), path);
    assert.ok(page.indexOf('href="#disclaimer"') < page.indexOf('id="disclaimer"'), path);
  }
});

test("local anchors stay on the page and a single review opens the report", () => {
  for (const path of pages) {
    const page = readFileSync(join(dist, path), "utf8");
    for (const [, id] of page.matchAll(/href="\/#([\w-]+)"/g)) {
      assert.ok(!page.includes(` id="${id}"`), path + " redirects its own #" + id);
    }
    if (!path.startsWith(join("r", "/"))) continue;
    const tile = page.match(/class="sp-tile" href="([^"]+)"><b>(\d+)<\/b><span>full reviews?</);
    assert.ok(tile, path);
    const [, url, count] = tile;
    if (count === "1") {
      assert.match(url, /^\/reviews\/[^/]+\/[^/]+\/$/, path);
      const report = readFileSync(join(dist, url, "index.html"), "utf8");
      assert.ok(report.includes(`href="/r/${path.split(/[\\/]/)[1]}/"`), path);
    } else {
      assert.equal(url, "#reviews", path);
    }
  }
});

test("every current report links its AI Peer View, submitted work and version-specific form", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const index = read("reviews/index.html");
  const { reviews } = JSON.parse(read("reviews.json"));
  for (const { report, ai_peer_view: peer, record } of reviews) {
    const url = new URL(report).pathname, page = read(url + "index.html");
    const data = JSON.parse(read(url + "peer-view.json"));
    const form = JSON.parse(read(url + "peer-view.example.json"));
    assert.equal(peer.url, report + "#peer-view");
    assert.ok(index.includes(`href="${url}#peer-view"`), url);
    if (record) assert.ok(read(new URL(record).pathname.replace(/record\.json$/, "index.html")).includes(`href="${url}#peer-view"`), url);
    assert.ok(page.includes(`id="peer-view" data-peer-status="${peer.status}"`), url);
    assert.equal(page.includes('class="pv-complete"'), peer.status === "confirmed", url);
    assert.equal(peer.required, 3);
    assert.equal(form.report_sha256, data.report_sha256);
    assert.equal(form.report, data.report);
    assert.ok(form.checks.some(c => c.id === "headline"));
    assert.ok(data.files.some(f => ["script", "math"].includes(f.kind)));
    for (const f of data.files) {
      assert.ok(page.includes(`href="${f.url}"`), f.url);
      assert.match(f.sha256, /^[0-9a-f]{64}$/);
    }
  }
});

test("the CCLE feature links the active review and displays the archived plate medians", () => {
  const read = file => readFileSync(join(dist, file), "utf8");
  const home = read("index.html");
  const report = "/reviews/pmid-22460905/r3l1c7-2/";
  const active = JSON.parse(read("reviews.json")).reviews.some(r => new URL(r.report).pathname === report);
  const feature = home.match(/<section [^>]*id="ccle"[^>]*>([\s\S]*?)<\/section>/);
  assert.equal(Boolean(feature), active);
  if (!active) return;
  const trace = "/t/barretina-2012.reuse.ccle/";
  for (const [url, anchors] of [[trace, ["plate-runs", "reuse-2015"]], [report, ["a-7-15", "a-10-8", "peer-view"]]]) {
    const page = read(url + "index.html");
    for (const id of anchors) {
      assert.ok(feature[1].includes(`href="${url}#${id}"`), id);
      assert.ok(page.includes(`id="${id}"`), id);
    }
  }
  const firstDose = readFileSync(join(root, report, "kms11_groups.csv"), "utf8").split(/\r?\n/)[1];
  const [, earlier, later, gap] = firstDose.split(",").map(Number);
  for (const value of [earlier, later]) {
    const percent = value.toFixed(2) + "%";
    assert.ok(feature[1].includes(`width:${percent}"`));
    assert.ok(feature[1].includes(`<b>${percent}</b>`));
  }
  assert.ok(feature[1].includes(`${gap.toFixed(2)} points`));
});

test("each impact scale has all four levels in order and a single visible selection", () => {
  const { reviews } = JSON.parse(readFileSync(join(dist, "reviews.json"), "utf8"));
  for (const { report, claim_impacts } of reviews) {
    const page = readFileSync(join(dist, new URL(report).pathname, "index.html"), "utf8");
    const scales = [...page.matchAll(/<ol class="impact-scale"[^>]*>([\s\S]*?)<\/ol>/g)];
    assert.equal(scales.length, claim_impacts?.length || 0, report);
    scales.forEach(([, scale], i) => {
      assert.deepEqual([...scale.matchAll(/data-impact="([^"]+)"/g)].map(m => m[1]),
        ["strengthens", "barely_affects", "changes", "opposite"]);
      assert.equal(scale.match(/aria-current="true"/g)?.length, 1);
      assert.ok(scale.includes(`data-impact="${claim_impacts[i].impact}" aria-current="true"`));
      assert.ok(scale.includes("✓"));
    });
  }
});

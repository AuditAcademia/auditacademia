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

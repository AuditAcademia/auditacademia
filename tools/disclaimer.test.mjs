import test from "node:test";
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { fileURLToPath } from "node:url";

test("every generated HTML page includes the notice and a local disclaimer with recourse", () => {
  const root = fileURLToPath(new URL("../", import.meta.url));
  execFileSync(process.execPath, ["build.mjs"], { cwd: root });
  const dist = join(root, "dist");
  const pages = readdirSync(dist, { recursive: true }).filter(p => p.endsWith(".html"));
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

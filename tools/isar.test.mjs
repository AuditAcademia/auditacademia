import assert from "node:assert/strict";
import fs from "node:fs";
import test from "node:test";
import vm from "node:vm";

const read = name => fs.readFileSync(new URL("../src/" + name, import.meta.url), "utf8");

test("Zack trace compares the printed ratio to the known input across the full control range", () => {
  const task = JSON.parse(read("data/tasks.json")).find(t => t.id === "zack-2013.reuse.isar");
  const elements = new Map();
  for (const match of task.claim.matchAll(/<[^>]+id="(isar-[^"]+)"[^>]*>/g)) {
    const [tag,id] = match;
    assert.ok(!elements.has(id));
    elements.set(id, { value: tag.match(/value="([^"]+)"/)?.[1], hidden: tag.includes(" hidden"),
      dataset: {}, addEventListener(k, fn) { this[k] = fn; }, setAttribute(k, v) { this[k] = v; } });
  }
  const get = key => elements.get("isar-" + key);
  assert.ok(get("controls").hidden);
  const document = { getElementById: id => elements.get(id), addEventListener() {}, querySelectorAll: () => [] };
  vm.runInNewContext(read("app.js"), { document });
  assert.equal(get("controls").hidden, false);
  assert.equal(get("printed").textContent, "1.167 · gain");
  assert.equal(get("target").textContent, "0.750 · loss");
  get("reverse").click();
  assert.equal(get("target").textContent, "1.333 · gain");
  assert.equal(get("printed").textContent, "0.952 · loss");
  // The residual and its sign are independent checks on the UI's direct formula.
  for (let pct=10; pct<=100; pct+=5) for (let t10=15; t10<=50; t10++) for (let q=0; q<=6; q++) {
    const t=t10/10, a=pct/100, raw=(pct*q+2*(100-pct))/(pct*t+2*(100-pct));
    const printed=q/t+raw*(1-a)*(t-2)/(a*t);
    get("purity").value=String(pct);
    get("ploidy").value=String(t);
    get("copies").value=String(q);
    get("controls").input();
    for (const [field,expected] of [["target",q/t],["printed",printed],["observed",raw]]) {
      assert.ok(Math.abs(parseFloat(get(field).textContent)-expected)<0.00050001);
    }
    const sign = x => Math.abs(x-1)<1e-10 ? 0 : Math.sign(x-1);
    const reverse = printed>=0 && sign(q/t)*sign(printed)===-1;
    assert.equal(get("printed").dataset.reverse, String(reverse));
    if (printed < -1e-10) assert.match(get("printed").textContent, /invalid/);
  }
  get("reset").click();
  assert.equal(get("purity")["aria-valuetext"], "50%");
  assert.equal(get("printed").textContent, "1.167 · gain");
});

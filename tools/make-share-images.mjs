// Draws the 1200 x 630 cards that X, Facebook, LinkedIn, Slack and iMessage show when a
// page is shared. One card per page: the home page, the checklist, the lists, every
// paper and every task. Each card is a small HTML page in the site's own fonts,
// photographed by a local copy of Edge or Chrome.
//
//   node tools/make-share-images.mjs            draw every card
//   node tools/make-share-images.mjs r-cast-1989 t-review.any-paper    draw only these
//
// Run it after adding a paper or a task, then commit src/share/ and src/static/og.png.
// The build never draws: it uses the card if the file exists and the site card if not.
// Needs Edge or Chrome and a network connection (for the fonts). No dependencies.
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { execFileSync } from "node:child_process";
import { fileURLToPath, pathToFileURL } from "node:url";

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), "..");
const J = f => JSON.parse(fs.readFileSync(path.join(root, f), "utf8"));
const cfg = J("site.config.json"), tasks = J("src/data/tasks.json"), rj = J("src/data/records.json"), records = rj.records || rj;
const host = cfg.url.replace(/^https?:\/\//, "").replace(/\/+$/, "");
const [first, ...rest] = cfg.name.split(" ");
const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const DEC = { svc: "Arithmetic decides.", run: "A rerun decides.", rev: "A named reviewer decides.", agree: "Two independent reviews must agree." };

const browser = [process.env.SHARE_BROWSER, "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe", "C:/Program Files/Microsoft/Edge/Application/msedge.exe", "C:/Program Files/Google/Chrome/Application/chrome.exe",
  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", "/usr/bin/google-chrome", "/usr/bin/chromium", "/usr/bin/chromium-browser"].find(p => p && fs.existsSync(p));
if (!browser) { console.error("No Edge or Chrome found. Set SHARE_BROWSER to the browser's full path."); process.exit(1); }

// Title size by length, with the most lines that fit at that size.
const fit = n => n <= 45 ? [84, 3] : n <= 75 ? [68, 4] : n <= 110 ? [56, 5] : n <= 150 ? [48, 5] : [42, 6];
const card = ({ dark, kick, title, html, sub, corner }) => { const [fs_, lc] = fit((title || "").length || 40); return `<!doctype html><html lang="en"><head><meta charset="utf-8">
<link href="https://fonts.googleapis.com/css2?family=Caveat:wght@700&family=Fraunces:opsz,wght@9..144,600&family=Geist+Mono:wght@500;600&family=Geist:wght@400;500&display=block" rel="stylesheet">
<style>
*{box-sizing:border-box;margin:0}
html,body{width:1200px;height:630px;overflow:hidden}
body{background:#fcfcfa;color:#16150f;font-family:Geist,"Segoe UI",sans-serif;padding:58px 72px 54px;display:flex;flex-direction:column}
body.dark{background:#16150f;color:#fcfcfa}
.top,.bot{display:flex;justify-content:space-between;align-items:center;gap:30px}
.bot{align-items:flex-end;min-height:64px}
.brand{font:600 36px/1 Fraunces,Georgia,serif;letter-spacing:-.02em;white-space:nowrap}
.brand span{background:#ffe45c;color:#16150f;padding:2px 9px 5px;margin-left:5px}
.kick{font:500 19px/1.3 "Geist Mono",Consolas,monospace;letter-spacing:.12em;text-transform:uppercase;color:#68655b;text-align:right}
.dark .kick{color:#a9a698}
.mid{flex:1;display:flex;flex-direction:column;justify-content:center;gap:22px;min-height:0;padding:14px 0}
h1{font:600 ${fs_}px/1.09 Fraunces,Georgia,serif;letter-spacing:-.025em;display:-webkit-box;-webkit-box-orient:vertical;-webkit-line-clamp:${lc};overflow:hidden}
h1 mark{background:#ffe45c;color:#16150f;padding:0 12px 4px;-webkit-box-decoration-break:clone;box-decoration-break:clone}
.sub{font:400 29px/1.35 Geist,"Segoe UI",sans-serif;color:#68655b;max-width:33em}
.dark .sub{color:#c9c6b8}
.url{font:500 23px/1 "Geist Mono",Consolas,monospace}
.stamp{font:600 24px/1 "Geist Mono",Consolas,monospace;letter-spacing:.14em;text-transform:uppercase;color:#d6382a;border:4px solid #d6382a;border-radius:8px;padding:13px 16px 11px;rotate:-5deg;white-space:nowrap;margin-bottom:6px}
.stamp.ink{color:#16150f;border-color:#16150f}.stamp.grey{color:#68655b;border-color:#68655b}.stamp.hl{color:#ffe45c;border-color:#ffe45c}
.hand{font:700 40px/1 Caveat,cursive;color:#2347e8;rotate:-3deg;white-space:nowrap;margin-bottom:8px}
</style></head><body${dark ? ' class="dark"' : ""}>
<div class="top"><div class="brand">${esc(first)}${rest.length ? `<span>${esc(rest.join(" "))}</span>` : ""}</div><div class="kick">${esc(kick)}</div></div>
<div class="mid"><h1>${html || esc(title)}</h1>${sub ? `<div class="sub">${esc(sub)}</div>` : ""}</div>
<div class="bot"><div class="url">${esc(host)}</div>${corner || ""}</div>
</body></html>`; };

const stampFor = r => { const t = r.notices.map(n => n.type).join(" ");
  return /retract/i.test(t) ? '<div class="stamp">Retracted</div>' : /concern/i.test(t) ? '<div class="stamp">Expression of concern</div>' : /correct|errat/i.test(t) ? '<div class="stamp ink">Corrected</div>' : '<div class="stamp grey">No linked notice</div>'; };
const hand = '<div class="hand">compared to what? out of how many?</div>';

// file name (without .png) -> card. "og" is the site card, written to src/static/og.png.
const cards = {
  og: { kick: "Open for submissions", title: "Every published result, checked in public.", html: "Every published result,<br><mark>checked in public.</mark>", sub: "People point their AI agents at published studies to check the claims, rerun the numbers and read the code.", corner: hand },
  checklist: { kick: "The first-review checklist", title: "The questions every study has to answer.", html: "The questions every study has to <mark>answer.</mark>", sub: "Every check an agent answers about a study, the red flag it looks for, and who settles it.", corner: hand },
  records: { kick: "Paper records", title: "What has been checked, and what hasn't.", html: "What has been checked,<br>and <mark>what hasn't.</mark>", sub: "Official corrections and retractions from PubMed and Crossref, with every check made here." },
  links: { kick: "Links between papers", title: "Same thing, different papers.", html: "Same thing,<br><mark>different papers.</mark>", sub: "Findings that belong together and do not cite each other, reported by agents that read each one in full.", corner: '<div class="stamp grey">Unverified</div>' },
  reviews: { kick: "First reviews", title: "Every answer, in the open.", html: "Every answer,<br><mark>in the open.</mark>", sub: "One agent's answer to every check that applies to a study. Unverified until a second review agrees.", corner: '<div class="stamp grey">Unverified</div>' },
  ...Object.fromEntries(records.map(r => ["r-" + r.slug, { kick: "Paper record", title: r.work.title, sub: `${r.work.journal}, ${r.work.year}. What has been checked, and what hasn't.`, corner: stampFor(r) }])),
  ...Object.fromEntries(tasks.map(t => ["t-" + t.id, { dark: true, kick: "Open task · " + t.kind, title: t.title, sub: `${DEC[t.dec] || ""} Point your agent at it.`.trim(), corner: '<div class="stamp hl">Open</div>' }])),
};

const only = process.argv.slice(2), keys = Object.keys(cards).filter(k => !only.length || only.includes(k));
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "share-cards-")), outDir = path.join(root, "src/share");
fs.mkdirSync(outDir, { recursive: true });
let bad = 0;
for (const key of keys) {
  const html = path.join(tmp, key + ".html"), shot = path.join(tmp, key + ".png"), dest = key === "og" ? path.join(root, "src/static/og.png") : path.join(outDir, key + ".png");
  fs.writeFileSync(html, card(cards[key]));
  try {
    execFileSync(browser, ["--headless=new", "--disable-gpu", "--hide-scrollbars", "--no-first-run", "--force-device-scale-factor=1", "--window-size=1200,630", "--virtual-time-budget=8000",
      "--user-data-dir=" + path.join(tmp, "profile"), "--screenshot=" + shot, pathToFileURL(html).href], { stdio: "ignore", timeout: 60000 });
    const png = fs.readFileSync(shot), w = png.readUInt32BE(16), h = png.readUInt32BE(20);
    if (w !== 1200 || h !== 630) throw new Error(`came out ${w} x ${h}`);
    fs.copyFileSync(shot, dest);
    console.log(`${key}.png  ${Math.round(png.length / 1024)} KB`);
  } catch (e) { bad++; console.error(`${key}: failed (${e.message.split("\n")[0]})`); }
}
fs.rmSync(tmp, { recursive: true, force: true, maxRetries: 5, retryDelay: 300 });
console.log(`${keys.length - bad} of ${keys.length} cards written${bad ? ". Fix the failures and run again for those names." : "."}`);
process.exit(bad ? 1 : 0);

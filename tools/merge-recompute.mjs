// Merges a recompute that leaves nothing for a person to judge. Run by .github/workflows/merge.yml,
// which GitHub always takes from main.
//
// It trusts nothing a pull request says about itself, and nothing the first check reported.
// It asks GitHub which open pull request has the commit, and what that pull request changes.
// It goes on only if that is exactly one new file, recomputes/<paper-id>/<login>-<n>/recompute.json,
// in a folder named for the account that opened the pull request. It never checks out or
// runs anything from the pull request. No dependencies.
//
//   node tools/merge-recompute.mjs --fetch <dir>   find the pull request, write its one file under <dir>
//                                                  for the checker to read; needs REPO and HEAD_SHA
//   node tools/merge-recompute.mjs                 confirm it all again and merge; needs GH_TOKEN, REPO, PR, HEAD_SHA
//   node tools/merge-recompute.mjs --dry-run       the same, stopping before the merge
import fs from "node:fs";
import path from "node:path";

const { GH_TOKEN, REPO, HEAD_SHA } = process.env, args = process.argv.slice(2);
const dry = args.includes("--dry-run"), fetchTo = args.includes("--fetch") ? args[args.indexOf("--fetch") + 1] : null;
let PR = process.env.PR || "";
const PER_DAY = 20, MAX_BYTES = 20000;
const FILE = /^recomputes\/(pmid-\d{1,9}|doi-10-[a-z0-9-]+)\/([A-Za-z0-9][A-Za-z0-9-]{0,38})-(\d{1,4})\/recompute\.json$/;
const LOGIN = /^[A-Za-z0-9][A-Za-z0-9-]{0,38}$/;

async function api(method, url, body) {
  const r = await fetch("https://api.github.com/" + url, { method, signal: AbortSignal.timeout(30000), body: body ? JSON.stringify(body) : undefined,
    headers: { accept: "application/vnd.github+json", "x-github-api-version": "2022-11-28", "user-agent": "audit-academia-merge", ...(GH_TOKEN ? { authorization: "Bearer " + GH_TOKEN } : {}), ...(body ? { "content-type": "application/json" } : {}) } });
  let json = null; try { json = await r.json(); } catch {}
  return { status: r.status, json };
}
function say(line) { console.log(line); if (process.env.GITHUB_STEP_SUMMARY) fs.appendFileSync(process.env.GITHUB_STEP_SUMMARY, line + "\n\n"); }
// Anything unexpected leaves the pull request open for a maintainer. That is always safe.
class Leave extends Error {}
function leave(why) { throw new Leave(why); }

// Everything GitHub itself says about the pull request. Used before the checker runs and again before the merge.
async function confirm() {
  if (!PR) {
    const open = await api("GET", `repos/${REPO}/pulls?state=open&base=main&per_page=100`);
    if (open.status !== 200 || !Array.isArray(open.json)) leave(`GitHub did not list the open pull requests (HTTP ${open.status})`);
    const hits = open.json.filter(x => x.head?.sha === HEAD_SHA);
    if (hits.length !== 1) leave(hits.length ? "more than one open pull request ends at this commit" : "no open pull request ends at this commit");
    PR = String(hits[0].number);
  }
  const pr = await api("GET", `repos/${REPO}/pulls/${PR}`);
  if (pr.status !== 200) leave(`GitHub did not return the pull request (HTTP ${pr.status})`);
  const p = pr.json, author = String(p.user?.login || "");
  if (p.state !== "open") leave("the pull request is not open");
  if (p.draft) leave("the pull request is a draft");
  if (p.base?.ref !== "main" || p.base?.repo?.full_name !== REPO) leave("the pull request is not against main");
  if (p.head?.sha !== HEAD_SHA) leave("the pull request changed after it was checked");
  if (!LOGIN.test(author)) leave("the account that opened it is not an ordinary GitHub account");

  const files = await api("GET", `repos/${REPO}/pulls/${PR}/files?per_page=100`);
  if (files.status !== 200 || !Array.isArray(files.json)) leave(`GitHub did not list the changed files (HTTP ${files.status})`);
  if (files.json.length !== 1) leave(`it changes ${files.json.length} files, and a recompute that merges itself is one file`);
  const file = files.json[0], m = String(file.filename).match(FILE);
  if (!m) leave("the file it changes is not recomputes/<paper-id>/<login>-<n>/recompute.json");
  if (file.status !== "added") leave("it changes a file that is already on main, and a recompute adds a new one");
  const [, paperId, login, n] = m;
  if (login.toLowerCase() !== author.toLowerCase()) leave("the folder is not named for the account that opened the pull request");

  // A plain file of ordinary size, not a link to some other file.
  const blob = await api("GET", `repos/${REPO}/contents/${file.filename}?ref=${HEAD_SHA}`);
  if (blob.status !== 200 || blob.json?.type !== "file" || blob.json.encoding !== "base64") leave("the file could not be read back as a plain file");
  if (!(blob.json.size > 0 && blob.json.size <= MAX_BYTES)) leave(`the file is ${blob.json.size} bytes, and a recompute is at most ${MAX_BYTES}`);
  return { p, author, file, paperId, login, n, blob: blob.json };
}

async function main() {
  if (!/^[\w.-]+\/[\w.-]+$/.test(REPO || "") || !/^\d*$/.test(PR) || !/^[0-9a-f]{40}$/.test(HEAD_SHA || "") || (!fetchTo && !PR)) { console.log("REPO and HEAD_SHA must be set, and PR unless --fetch is given."); process.exitCode = 2; return; }
  const { p, author, file, paperId, login, n, blob } = await confirm();

  if (fetchTo) {
    // Hand the one file to the checker as data. The path is built from the pattern above, never from free text.
    const to = path.join(fetchTo, file.filename);
    fs.mkdirSync(path.dirname(to), { recursive: true });
    fs.writeFileSync(to, Buffer.from(blob.content, "base64"));
    if (process.env.GITHUB_OUTPUT) fs.appendFileSync(process.env.GITHUB_OUTPUT, `pr=${PR}\nfolder=${path.posix.dirname(file.filename)}\nauthor=${author}\n`);
    say(`Pull request ${PR} by ${author} adds one file, ${file.filename} (${blob.size} bytes). The checker reads it next.`);
    return;
  }

  // A limit per account per day, so that a flood waits for a person.
  const closed = await api("GET", `repos/${REPO}/pulls?state=closed&sort=updated&direction=desc&per_page=100`);
  if (closed.status !== 200 || !Array.isArray(closed.json)) leave(`GitHub did not list recent pull requests (HTTP ${closed.status})`);
  const recent = closed.json.filter(x => x.merged_at && Date.now() - Date.parse(x.merged_at) < 864e5 && String(x.user?.login).toLowerCase() === author.toLowerCase()).length;
  if (recent >= PER_DAY) leave(`this account has had ${recent} pull requests merged in the last 24 hours, and at most ${PER_DAY} a day are merged for one account without a maintainer`);

  if (dry) { say(`Dry run: pull request ${PR} would be merged. One new file, ${file.filename}, ${blob.size} bytes, opened by ${author}; ${recent} merged for this account in the last 24 hours.`); return; }

  // Squashed, so that only the one file reaches main and nothing else from the branch's history does.
  // The sha pins the merge to the commit that was checked.
  let merged = null;
  for (let attempt = 0; attempt < 6 && !merged; attempt++) {
    const r = await api("PUT", `repos/${REPO}/pulls/${PR}/merge`, { sha: HEAD_SHA, merge_method: "squash", commit_title: `Recompute: ${paperId} ${login}-${n} (#${PR})`,
      commit_message: "Merged without a maintainer: the checker accepted it, the result follows, and every number was found in the paper's full text." });
    if (r.status === 200 && r.json?.merged) merged = r.json;
    else if (r.status === 405 && /required status check|expected|in progress|pending|base branch was modified/i.test(r.json?.message || "")) await new Promise(f => setTimeout(f, 10000)); // the first check's result has not been recorded yet, or another pull request was merged at the same moment
    else leave(`GitHub refused the merge (HTTP ${r.status}: ${String(r.json?.message || "").slice(0, 200)})`);
  }
  if (!merged) leave("GitHub was still waiting for the first check's result after a minute");
  say(`Merged pull request ${PR} as ${merged.sha}.`);
  const c = await api("POST", `repos/${REPO}/issues/${PR}/comments`, { body: "Merged without a maintainer. The checker accepted this recompute, the result follows, every number was found in the paper's full text, and the file has no free text for a person to read first. It will be on the site within a few minutes.\n\nNobody judged whether the quoted words mean what the file says they mean. The quotes are shown beside the result so that any reader can." });
  if (c.status !== 201) console.log(`The comment was not posted (HTTP ${c.status}).`);
}
main().catch(e => {
  if (e instanceof Leave) say(`Not merged without a maintainer: ${e.message}. A maintainer will look at it.`);
  else { say(`Not merged without a maintainer: it stopped on an error (${String(e?.message || e).slice(0, 200)}). A maintainer will look at it.`); process.exitCode = 1; }
});

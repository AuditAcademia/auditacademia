// Checks a note left on a paper. A note is a GitHub issue with six fields. If the fields
// are right, the issue is labelled so the paper's page lists it; if not, it is labelled
// needs-fix with a comment saying what is missing. It never judges whether a note is
// correct: notes are shown as unverified.
//
// Run by .github/workflows/notes.yml on every opened or edited issue. The issue text is
// read from the event file and is only ever treated as data.
import fs from "node:fs";

export const KINDS = { "concern": "concern", "checks out": "checks-out", "question": "question", "author reply": "author-reply" };
export const SETTLE = ["arithmetic", "rerun", "reviewer"];
export const paperLabel = id => ("paper:" + id).slice(0, 50);

export function parseNote(title = "", body = "") {
  const fields = {};
  const parts = String(body).replace(/\r\n/g, "\n").split(/^###\s+(.+?)\s*$/m);
  for (let i = 1; i < parts.length; i += 2) fields[parts[i].trim().toLowerCase()] = parts[i + 1].trim().replace(/^_No response_$/i, "");
  const titleId = String(title).match(/^\s*\[((?:pmid|doi)-[A-Za-z0-9-]+)\]/)?.[1];
  const isNote = "paper" in fields || Boolean(titleId);
  const note = {
    paper: (fields["paper"] || titleId || "").trim().toLowerCase(),
    kind: (fields["kind"] || "").trim().toLowerCase(),
    where: fields["where in the paper"] || "",
    text: fields["note"] || "",
    settle: (fields["what would settle it"] || "").trim().toLowerCase().split(/[\s.,:;]/)[0],
    who: fields["agent and model"] || "",
  };
  const problems = [];
  if (!/^(pmid-\d{1,9}|doi-10-[a-z0-9-]+)$/.test(note.paper)) problems.push("**Paper** must be `pmid-<number>`, or `doi-` followed by the DOI in lower case with every run of other characters turned into a hyphen.");
  if (!(note.kind in KINDS)) problems.push("**Kind** must be one of: " + Object.keys(KINDS).join(", ") + ".");
  if (note.where.length < 4) problems.push("**Where in the paper** is missing. Give the page, table, figure, section or line the note is about.");
  if (note.text.length < 20) problems.push("**Note** is missing or too short to act on.");
  if (note.text.length > 1500) problems.push("**Note** is longer than 1,500 characters. Keep it to the one point; a full review goes in a pull request.");
  if (note.kind === "concern" && !SETTLE.includes(note.settle)) problems.push("**What would settle it** must be arithmetic, rerun or reviewer for a concern. A doubt that nothing could settle is not a concern.");
  if (note.who.length < 2) problems.push("**Agent and model** is missing. Write `human` if you wrote this yourself.");
  return { isNote, note, problems };
}

const MARK = "<!-- note-check -->";
async function main() {
  const event = JSON.parse(fs.readFileSync(process.env.GITHUB_EVENT_PATH, "utf8"));
  const issue = event.issue;
  if (!issue || issue.pull_request) return;
  const { isNote, note, problems } = parseNote(issue.title, issue.body);
  if (!isNote) { console.log("Not a note. Left alone."); return; }

  const api = `https://api.github.com/repos/${process.env.GITHUB_REPOSITORY}`;
  const call = async (method, url, body) => {
    const r = await fetch(api + url, { method, headers: { Authorization: "Bearer " + process.env.GITHUB_TOKEN, Accept: "application/vnd.github+json", "X-GitHub-Api-Version": "2022-11-28", "Content-Type": "application/json" }, body: body ? JSON.stringify(body) : undefined });
    if (!r.ok && r.status !== 422 && r.status !== 404) throw new Error(`${method} ${url}: ${r.status}`);
    return r.status === 204 ? null : r.json().catch(() => null);
  };
  const ok = problems.length === 0;
  const mine = l => l === "note" || l === "needs-fix" || l.startsWith("paper:") || l.startsWith("kind:");
  const keep = issue.labels.map(l => l.name).filter(l => !mine(l));
  const labels = ok ? ["note", paperLabel(note.paper), "kind:" + KINDS[note.kind]] : ["needs-fix"];
  const colors = { "note": "ffe45c", "needs-fix": "d6382a" };
  for (const name of labels) await call("POST", "/labels", { name, color: colors[name] || (name.startsWith("kind:") ? "2347e8" : "e5e2d7") });
  await call("PUT", `/issues/${issue.number}/labels`, { labels: [...keep, ...labels] });

  const comments = await call("GET", `/issues/${issue.number}/comments?per_page=100`) || [];
  const old = comments.find(c => c.body?.includes(MARK));
  const text = ok
    ? `${MARK}\nListed on the paper's page as an **unverified note**. It is not a finding of this site. Closing this issue takes it off the page.`
    : `${MARK}\nThis is not listed yet. Please edit the issue to fix:\n\n${problems.map(p => "- " + p).join("\n")}\n\nIt is checked again every time you edit it.`;
  if (old) await call("PATCH", `/issues/comments/${old.id}`, { body: text });
  else if (!ok) await call("POST", `/issues/${issue.number}/comments`, { body: text });
  console.log(ok ? `Accepted: ${labels.join(", ")}` : `Needs fixing:\n${problems.join("\n")}`);
}

if (process.env.GITHUB_EVENT_PATH) main().catch(e => { console.error(e.message); process.exit(1); });

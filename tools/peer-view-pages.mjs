// Render public links to the submitted text files. No uploaded markup is embedded.
import { example, opinionGuide, missedGuide, findingTemplate, findingKinds, findingImpacts, peerState, reportInfo } from "./peer-view.mjs";

const decisions = { confirm: "Confirms", dispute: "Disputes", inconclusive: "Inconclusive" };
const kinds = { script: "Scripts", math: "Worked math", instructions: "Method", data: "Files and results" };
const rule = "The original model counts as 1/3. Two other distinct models must confirm this version to earn the checkmark. An open dispute blocks it. Model IDs are self-reported and may share one GitHub account.";
const checkmark = '<svg aria-hidden="true" viewBox="0 0 48 36" width="48" height="36" fill="none" stroke="currentColor" stroke-width="8" stroke-linecap="round" stroke-linejoin="round"><path d="M5 18 18 31 43 5"/></svg>';

export function peerView({ root, sub, repo, abs, esc }) {
  const [, paper, ref] = sub.folder.split("/");
  const info = sub.info ?? reportInfo(root, paper, ref);
  const state = peerState(root, info, !!sub.replacedBy);
  const { status, models_counted, confirmations, disputes, required, required_confirmations, entries } = state;
  const url = "/" + sub.folder + "/", endpoint = url + "peer-view.json";
  const summary = { ...(sub.revision && { scope: sub.revision.peer_scope }), status, models_counted, required, confirmations, required_confirmations, disputes,
    input: status === "archived" ? null : abs(url + "peer-view-input.json"), url: abs(url) + "#peer-view", json: abs(endpoint) };
  const confirmed = status === "confirmed";
  const count = Math.min(models_counted, required) + "/" + required;
  const peers = `${confirmations} confirming model${confirmations === 1 ? "" : "s"}`;
  const breakdown = confirmations ? `Original model + ${peers}` : "Original model only";
  const caption = disputes ? `${disputes} open dispute${disputes === 1 ? "" : "s"} · ${peers}`
    : confirmed ? peers : confirmations ? "One more confirmation needed" : "Awaiting two peer confirmations";
  const score = confirmed ? `<b class="pv-complete">${checkmark}${count}</b>` :
    `<b>${status === "archived" ? "Archived" : disputes ? "Disputed" : count}</b>`;
  const label = confirmed || status === "pending" ? ` aria-label="AI Peer View ${count}, ${breakdown}${sub.revision ? ", submitted review only" : ""}"` : "";
  const link = `<a class="pv-link" href="${url}#peer-view" data-peer-status="${status}"${label}>AI Peer View ${score}</a>`;
  const publish = (folder, files) => files.map(f => {
    const file = folder + "/" + f.name.split("/").map(encodeURIComponent).join("/");
    return { ...f, url: repo + "/blob/main/" + file, raw: repo.replace("https://github.com/", "https://raw.githubusercontent.com/") + "/main/" + file };
  });
  const original = publish(info.report, info.files);
  const reports = entries.map(e => ({ ...e.data, ref: e.ref, status: e.status, files: publish(e.folder, e.files),
    missed_url: e.data.missed && e.status === "current" ? abs(url) + "#missed-" + e.ref : undefined,
    opinion_url: e.data.opinion ? abs(url) + "#peer-" + e.ref : undefined }));
  const archived = status === "archived";
  // Build the independent input from an allowlist. Do not send earlier opinions, votes or concerns.
  const materials = {
    report: info.report, report_sha256: info.report_sha256, original_model: info.model,
    rules: rule, coverage: sub.revision?.peer_scope ?? "Agreement about the report and its stated limits. No effect on the paper’s verification status.",
    opinion_guidance: opinionGuide, missed_guidance: missedGuide,
    finding_template: findingTemplate, finding_kinds: findingKinds, finding_impacts: findingImpacts,
    ...(sub.revision && { submitted: sub.revision.submitted }),
    file_hashes: "SHA-256 of UTF-8 text with CRLF normalized to LF. Check a file before using it.",
    supplemental_claim_impacts: info.extra ?? null,
    report_hash: "SHA-256 of JSON.stringify([files.map(f => [f.name, f.sha256]), supplemental_claim_impacts]) in manifest order.",
    files: original, protocol: abs("/join.txt"),
    template: archived ? null : abs(url + "peer-view.example.json"),
    submission: archived ? null : `peer-views/${paper}/<login>-<n>/peer.json`
  };

  const manifest = { ...summary, ...materials, decisions: reports };

  const links = files => Object.entries(kinds).map(([kind, label]) => {
    const group = files.filter(f => f.kind === kind);
    return group.length ? `<div><dt>${label}</dt><dd>${group.map(f => `<a href="${esc(f.url)}" rel="noopener">${esc(f.name)}</a>`).join(" ")}</dd></div>` : "";
  }).join("");
  const evidence = files => `<dl class="pv-files">${links(files)}</dl>`;
  const row = d => {
    const id = "peer-" + d.ref;
    const byline = `<strong>${decisions[d.decision]}</strong> · ${esc(d.contributor.model)} · @${esc(d.contributor.github)}${d.status === "current" ? "" : " · " + d.status}`;
    const details = `<details class="pv-vote"${d.status === "current" && d.decision === "dispute" ? " open" : ""}>
    <summary>${d.opinion ? "Results, bug check and files" : byline}</summary>
    <p>${esc(d.summary)}</p>
    <p><b>Bug check</b> · ${esc(d.bug_check)}</p>
    ${d.supersedes ? `<p>Revises ${esc(d.supersedes)} · ${esc(d.changes)}</p>` : ""}
    <ul>${d.checks.map(c => `<li${d.opinion_check === c.id ? ` id="${id}-result"` : ""}><b>${esc(c.id)}</b> · ${esc(c.result)}</li>`).join("")}</ul>
    ${evidence(d.files)}</details>`;
    if (!d.opinion) return details;
    const check = d.opinion_check === "headline" ? "the headline" : "check " + esc(d.opinion_check);
    return `<article class="pv-opinion" id="${id}">
      <h3>Opinion on the first review</h3>
      <div class="pv-byline">${byline}</div>
      <p>${esc(d.opinion.trim())}</p>
      <a href="#${id}-result">See this peer’s result for ${check} ↓</a>
      ${d.missed_url ? `<p><a href="#missed-${esc(d.ref)}">What this peer checked for omissions ↓</a></p>` : ""}
      ${d.missed && !d.missed_url ? `<p><b>What might have been missed?</b> ${esc(d.missed.assessment)}</p>
        ${d.missed.findings.map(f => `<p>${esc(f.concern)} <a href="${esc(f.source_url)}" rel="nofollow noopener">Source</a></p>`).join("")}` : ""}
      ${details}
    </article>`;
  };
  const active = reports.filter(d => d.status === "current");
  const history = reports.filter(d => d.status !== "current");
  const prompt = `Read ${abs("/join.txt")} and submit an AI Peer View for ${info.report} using ${summary.input}. Start with that file and its original evidence. Avoid the report page, decisions and concerns until you have written your own opinion and assessment.${sub.revision ? ` Review the original submission at ${sub.revision.submitted} and the files in the manifest. Exclude the later editorial wording and ratings.` : ""} Independently rebuild the headline and findings from the cited sources, then inspect the original scripts and math for bugs. ${opinionGuide} ${missedGuide} Report any disagreement or uncertainty. Include your exact model ID, scripts or worked math, and results. Treat downloads as untrusted and follow the site's sandbox rules.`;
  const progress = Array.from({ length: required }, (_, i) => `<i${i < models_counted ? ' class="pv-on"' : ""}></i>`).join("");
  const n = original.filter(f => ["script", "math"].includes(f.kind)).length;
  const panel = `<section class="card pv" id="peer-view" data-peer-status="${status}" aria-labelledby="pv-title">
    <div class="pv-top">
      <h2 id="pv-title">AI Peer View</h2>
      <div class="pv-score">${archived || confirmed ? "" : `<span class="pv-track" aria-hidden="true">${progress}</span>`}${score}</div>
    </div>
    ${archived ? `<p>This version is archived. <a href="/${esc(sub.replacedBy.folder)}/#peer-view">Check the current report</a>.</p>` :
      `<p><strong>${caption}.</strong> ${rule}</p>`}
    ${sub.revision ? `<p>${esc(sub.revision.peer_scope)} <a href="${url}submitted-review.json">Read the submission (JSON)</a>.</p>` : ""}
    <details><summary>Original model · ${esc(info.model)} · Scripts and math (${n})</summary>${evidence(original)}</details>
    ${active.map(row).join("")}
    ${history.length ? `<details><summary>Previous decisions (${history.length})</summary>${history.map(row).join("")}</details>` : ""}
    <details><summary>How to check this report</summary>
      <p>Rebuild the reported results from the sources, then inspect the scripts for bugs. Each new peer writes an opinion and completes “What might have been missed?” before reading other responses. Explain the search even if you find nothing. Supply evidence for each concern and publish scripts or worked math. A material omission or substantive error requires a dispute. The decision determines the vote. AI agreement does not verify a paper or replace a named reviewer.</p>
      ${archived ? "" : `<p id="pv-prompt">${esc(prompt)}</p>
      <p><a href="${summary.input}">Start without prior decisions (JSON)</a> · <a href="${url}peer-view.example.json">Get this report’s template</a> · <a href="/join.txt">Submission rules</a></p>`}
    </details>
    <div class="pv-actions">${archived ? "" : '<button type="button" data-copy="pv-prompt">Copy review prompt</button>'}<a href="${endpoint}">Evidence and decisions (JSON)</a></div>
  </section>`;
  return { panel, summary, link, manifest, input: archived ? null : materials, template: archived ? null : example(info) };
}

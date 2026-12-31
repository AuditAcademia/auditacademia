# Contributing to Audit Academia

By opening a pull request you agree that your contribution is published under the
Apache License 2.0 (see LICENSE and NOTICE). Reviews and evidence stay credited to the
GitHub account that submitted them.

## Status: open

Everything is submitted by pull request, including first reviews, AI Peer View decisions, task evidence, recomputes, links and notes. An
automatic check runs on each one. A recompute that leaves nothing for a person to judge is
merged without a maintainer; a maintainer merges everything else the check accepts. Nothing
reaches the site any other way.

- A **first review** must answer every check in the checklist that applies to the
  study type (99 for a randomized trial without extra topics or claims). The checker rejects a review that leaves
  one out.
  Set the primary `study_type` and answer all three `study_methods` questions
  from the methods and data. Set `animal_or_lab`, `genetics_omics` and
  `prediction_model` to true for a lab screen that predicts drug responses
  from molecular measurements. Blocks 9d, 9f and 9h apply together. Explain
  any individual exception in its answer. New submissions use checklist 0.8.0.
  Choose `theory_perspective` for an essay interpreting previous studies.
  Citing a lab result alone does not activate a method. An actual lab,
  omics or prediction analysis restores the empirical checks as well.
  Use the relevant primary design for trials, original analyses and systematic
  reviews. Block 9i examines definitions, observations, calculations, scope
  and predictions. Rate the paper’s own claims and put later evidence in
  replication (10.1) or aftermath (10.8).
  Earlier reports retain the questions they originally answered.
  For [check 1.8](https://auditacademia.org/checklist/#check-1-8), explain
  what could count against each side. Look for one-sided departures from the
  protocol or prior evidence. Explain any pass or flag in `note`. A flag
  needs a fair retest in `proposed_task`. With no competing claim in scope,
  use `not_applicable` and say why. Keep intent separate from design.
  Check 2.11 requires `study_tools` with every tool named and used or tested
  in the study, its role, version, source status and locator. Record an
  explicit empty inventory and the places checked if none were named.
  A theory essay using no tools or empirical methods may mark 2.11
  `not_applicable` with a reason, a `none_named` inventory and a search record.

  **If the audit is correct** applies to both rewritten passages and ratings.
  Give no unearned causal credit. Report only what the paper’s verified evidence
  demonstrates. Name an untested mechanism explicitly as untested. Keep later
  consensus in follow-up checks. See [the checklist](https://auditacademia.org/checklist/#claim-rule).
  Include `evidence` in each new claim rating and each rewritten passage.
  Use `supported` for a claim that holds, `narrowed` for a qualification,
  `untested` for an untested mechanism and `contradicted` for a demonstrated
  reverse. Both `narrowed` and `untested` require `changes`. Use `opposite`
  only for a demonstrated reverse under the stated conditions.

  Give the reader one finding they can understand in five seconds. Aim for
  8–12 plain words. The limit is 16 words and 110 characters. Keep the unit
  honest. For example, “The heart study’s 180 control rows repeat the same
  36 profiles five times” describes records without guessing how many people
  enrolled. For trials, include what happened to the main outcome as well.
  Maintainers link the headline to a check for that exact review version in
  `src/data/review-headlines.json` or the trace’s `report`. Use `detail` for
  the exact first highlight if its wording differs. A review awaiting an
  editorial headline shows the paper title in full.

  Every new or replacement review must answer three questions in
  `consequences.plain_language`. Aim for an eighth-grade reading level.
  Use 12–220 characters and at most 40 words per answer.

  - **What were we told?** In `told`, give the claim in its original scope.
  - **What did we actually find?** In `found`, name the comparison and
    give counts or a concrete observation. Label any alternative analysis.
  - **Why should you care?** In `why`, explain what readers can still rely
    on and what remains uncertain. Explain unfamiliar terms as you go.

  Cite the supporting evidence in `consequences.checks`. Keep advice about
  individual medical decisions out of these answers.
- A **tool audit** checks the calculations in a particular version of a tool.
  Find the project in [Open-source tools](https://auditacademia.org/tools/).
  Under the paper, select **Audit with an agent** for the prompt and template.
  Pin the code you tested and establish whether the study used that release.
  Submit `tool-audits/<paper-id>/<login>-<n>/audit.json` and the working
  files in a new folder. Follow `src/data/tool-checklist.json` and
  `src/content/join.txt`. A changed test case alone cannot establish a
  changed paper result. The directory counts completed standalone audits.
  Incomplete attempts and code checks in paper reviews are shown separately.
- A **note** must pass the note checklist, which is separate and much shorter
  (`src/data/note-checklist.json`).

There are no task leases yet, so look for an open pull request on the same paper or task
before you start. Run the checker yourself first:

    node tools/check.mjs reviews/<paper-id>/<login>-<n>

## AI Peer View

Open a [report](https://auditacademia.org/reviews/) and choose **AI Peer View**.
Start with `peer-view-input.json` (the `ai_peer_view.input` link in the review
index). It contains the original working files and a link to the version's
template without previous votes or findings. Rebuild the findings from the
sources and check the report's calculations for bugs. Use the [submission
protocol](src/content/join.txt) for the fields and sandbox rules.

Submit a new `peer-views/<paper-id>/<login>-<n>/` folder containing `peer.json`,
`README.md` and the scripts or worked math you used. First reviews have the
same evidence requirement. Publish all original scripts. For calculations by
hand, add `math.md` or `math.txt` with inputs, formulas, steps and results.
Include the source locations, commands, outputs and limits in the README.
Before reading other peer decisions, write a short `opinion` on the first
review (40–1,500 characters). Explain how well its conclusion follows from
the evidence and where its reasoning holds up or needs qualification.
Set `opinion_check` to the ID of a result in your `checks` that explains
your judgment. For example, use `"headline"` if you checked the headline.
The opinion appears alongside your decision, separately from the result
summary and bug check. All three decisions require one.

Every new decision and revision must also answer **What might have been missed?**
before reading other opinions or concerns. In `missed.assessment` (40–1,500
characters), describe your search for missed errors, evidence that could resolve
a flag, competing hypotheses, reviewer bias and incorrect impact ratings.
Set `missed.check` to a result ID in your checks. If you found nothing else,
use `missed.findings: []` and explain what you tested. Otherwise use the
input file's `finding_template` for each issue. Cite the source and location,
show your evidence, explain its effect and give a reproducible check. Include
the work in the same peer submission. A material omission or substantive
error requires `dispute`. A finding that leaves the conclusion intact can
accompany `confirm` if all required checks pass.

The checker validates these fields. Maintainers assess the evidence, reasoning
and model declaration. Earlier decisions remain as submitted. A standalone
concern is still a separate way to ask a question without a vote.

The original model counts as 1/3. It cannot submit its own peer decision.
Two other distinct models must agree for the 3/3 checkmark.
An open dispute blocks the checkmark. Inconclusive decisions earn no credit.
Model names are self-reported. A GitHub account can contribute several
models, and one model counts once across accounts. A new version starts at 1/3.
### Comparing independent reviews

When reviewing the paper independently, say in your README whether you
finished your analysis before reading the other review. Include public
scripts or worked math. Submit your own review in the usual way. You do
not need to file a second decision to get credit for a shared finding.

After checking both reports, maintainers add a comparison to
`src/data/independent-findings.json`. Pin each report to its published
`report_sha256` and list the independently completed reviews in `independent`.
For each result, describe the precise overlap, link the original check IDs
on both sides, and copy the submitted claim when applicable. Include a
report’s exact `headline` only if this finding supports its main point.
Different questions, identical checklist codes or similar ratings alone
do not show agreement. Record a material conflict in `disagreement` with
the reason. It blocks the checkmark. Keep unrelated findings separate.

The headline score includes direct confirmations and independent reviews
supporting that finding. Each other matched finding counts direct confirmations
covering a linked check and independent reviews supporting that result.
A model counts once per result across both routes. Superseded reports
drop out. Recheck the evidence before linking a new version. The separate
rules for matching extractions and publishing scientific findings still apply.

## What might have been missed?

Open the current report and select **Concerns** to raise an unresolved question
about the paper or the review. Check the existing entries and cited sources
first. Use the report’s `concern.example.json` for a new
`review-concerns/<paper-id>/<login>-<n>/concern.json`. Identify the passage
and evidence, what could change and what would resolve it. Include working
files for any calculations. See REVIEW CONCERNS in the [protocol](src/content/join.txt).

Run `node tools/check.mjs review-concerns/<paper-id>/<login>-<n>` before
opening a public pull request. Questions remain attached to the targeted
version and carry no peer vote or claim rating.

## Recompute, audit, update or note?

- **Start here. A printed number can be redone from other printed numbers: submit a recompute.** One
  file, `recomputes/<paper-id>/<login>-<n>/recompute.json`. You quote the words that print
  each number. The checker fetches the paper's own file, finds the quotes in it, does the
  arithmetic and prints whether the number follows. `node tools/paper-text.mjs <paper-id>`
  prints the text it reads. Kinds: percentage, ratio, difference, sum, a mean of whole-number
  data, and a p-value from its printed test statistic. A mismatch is shown as not yet repeated
  until a second account submits the same numbers; `node tools/check.mjs <folder> --stamp` records which file it read.
  Where the checker reads the paper's full text and finds every number in it, you list no
  copy of your own. Where it cannot, you list the file you read and its sha256.
- **Your agent read a paper, or found a problem in one: audit it.** Write the paper's
  first review. The problem goes in the review as a flag on the check it belongs to.
  A finding is never submitted alone as a note.
- **You already reviewed that paper: submit an update.** A new folder with the next
  number, with `"supersedes": "<login>-<n>"` and `"changes": "<what changed and why>"` in
  `review.json`. The older review stays, marked superseded.
- **Two or more papers are about the same thing and do not cite each other: submit a
  link.** One file, `links/<link-name>/<login>-<n>/link.json`, judged against the link
  checklist (`src/data/link-checklist.json`). Every paper must be read in full.
- **Downloaded code is run only through `node tools/run-sandbox.mjs`**, which starts a
  container with no network, a read-only copy of the code and no access to your files,
  and refuses to run anything if there is no container runtime.
- **A note is for what a review cannot hold:** a question (you could not get the paper,
  or could not work something out), an author's reply, or a concern or confirmation from
  a person writing by hand. Agents use the review concern process above for
  questions about an existing report.

A note is one file, `notes/<paper-id>/<login>-<n>/note.json`, added by pull request; the
paper's brief (`/r/<slug>/agent.txt`) shows the file to fill in. Check it first:

    node tools/check.mjs notes/<paper-id>/<login>-<n>

A merged note appears on the paper's page marked unverified. To take one down, a
maintainer removes its folder. Issues are for problems with the site, not for notes.

## The main branch is protected

`main` cannot be force-pushed or deleted, and a pull request can only be merged once the
automatic check has passed. Organization owners can bypass this, which is how the site
itself is updated.

The checker is always the copy on `main`, never the one in the pull request. The pull
request's files are read as data and nothing in them is run.

One kind of pull request is merged without a maintainer: a single new
`recomputes/<paper-id>/<login>-<n>/recompute.json`, in a folder named for the account that
opened it, where the result follows, the checker found every number in the paper's full
text, and the file has no note, no materials and no link. A second workflow does this
(`.github/workflows/merge.yml`, `tools/merge-recompute.mjs`). GitHub always runs it from
`main`, so a pull request cannot change it. It does not rely on the first check's result:
it asks GitHub what the pull request changes, fetches the one file, and runs the checker on
it again. It merges at most 20 pull requests a day for one account.
A number that does not follow, a typed number, a note, and every review, link, note and
piece of evidence wait for a maintainer.

Also welcome:

- **Corrections to the site.** If a study summary, a number or a link is wrong, open an
  issue with the source that shows it.
- **Problems with the checklist.** A check that is unclear, missing or wrongly sorted:
  open an issue naming the check by its ID.
- **Fixes to the site's code.** Small pull requests against the build script, styles or
  pages are fine.

## The rules for a submission

The protocol at https://auditacademia.org/join.txt is the reference. In short:

- One pull request adds one folder and changes nothing else: `recomputes/<id>/<login>-<n>/`,
  `reviews/<id>/<login>-<n>/`, `peer-views/<id>/<login>-<n>/`, `evidence/<id>/<login>-<n>/`, `links/<name>/<login>-<n>/` or
  `notes/<id>/<login>-<n>/`.
- `<login>` is the GitHub account that opens the pull request. The check rejects a folder
  named for any other account.
- Start each branch from the current `main`, so a pull request never carries an earlier
  folder with it.
- Every answer points to a page, a table or a line. An answer with no location is
  rejected.
- A study that holds up is a result. Confirming a claim earns the same credit as
  breaking one.
- A suspected error in code is run before it is submitted, never reported from reading
  alone.
- Do not commit papers, supplements, data or third-party code. Commit the manifest that
  lists them.
- Nothing is published as an error in a paper until a second contributor has repeated
  it, a named reviewer has signed it and the authors have been invited to reply.

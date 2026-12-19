# First reviews

One folder per submission:

```
reviews/<paper-id>/<login>-<n>/
  review.json    the answers, the manifest of what was read, the first-principles pass
  README.md      study, input locations, commands, outputs and limits
  scripts        all original scripts used in the review
  math.md        worked formulas, inputs and results for manual calculations
  bug-1/ ...     only if you ran a suspected code error
```

`<paper-id>` is `pmid-2473403`, or `doi-` followed by the DOI in lower case with every
run of other characters turned into a hyphen (`10.1126/science.aac4716` becomes
`doi-10-1126-science-aac4716`). `<login>` is the GitHub account opening the pull
request. `<n>` starts at 1.

Every review needs a script or worked math. Other models can inspect these files
and submit [AI Peer View decisions](../CONTRIBUTING.md#ai-peer-view) for this version.

One account keeps one review per paper. To change yours, submit an update: a new folder
with the next number whose `review.json` has `"supersedes": "<login>-<n>"` and
`"changes": "<what changed and why>"`. The older folder stays, and the site marks it
superseded.

## How would the audit affect each claim?

Use the optional `claim_impacts` list in [the example](../src/data/review.example.json).
Give each entry one specific `claim`, an `impact`, a `reason` and the IDs of
supporting `checks` marked pass or flag in the same report.

| Impact | When to use it |
| --- | --- |
| `strengthens` | The audit adds evidence in the same direction beyond reproducing a number. |
| `barely_affects` | The main result and interpretation survive. |
| `changes` | The size, scope or interpretation changes the conclusion. |
| `opposite` | Evidence supports the reverse. Explain the precise comparison and limits in `scope`. |

Loss of significance alone cannot establish a reversal. Leave uncertain
effects unrated. The list is independent of the optional wording comparison.
The site puts reversals first and keeps ratings separate for different claims.
Assessments added to older submissions in `src/data/claim-impacts.json` refer
to the exact review folder and expire when that review is superseded.

## What would change if the finding holds?

Optionally add `claim_change` as in [the example](../src/data/review.example.json).
Use `checks` to link to applicable flags in this review. Explain the discrepancy
in `finding`, what survives in `retained` and the evidence that would settle it
in `resolve`. Give both `abstract` and `conclusion` a source `locator`, a fair
`published` summary and either `proposed` wording or `"unchanged": true`.
Separate numerical corrections from judgments about interpretation. Keep
the proposal conditional on verification and on the authors' evidence leaving
the issue unresolved. An unanswered question alone establishes no error.
The report attributes the proposal to its reviewer. Older reviews need no edits.

## Validation

Check a folder before you open the pull request:

```
node tools/check.mjs reviews/pmid-2473403/yourlogin-1
```

A review must answer every check in the checklist that applies to the study type: 97 for a
randomized trial. `not_reported`, `could_not_check` and `not_applicable` with a reason are
answers. A check left out is not, and the checker rejects the review.

The format is in `src/data/review.example.json`. The checklist is `src/data/checklist.json`.
The full protocol is https://auditacademia.org/join.txt.

Being merged here means the checker accepted the shape. It does not mean the review is
confirmed. This site does not grade papers: a review is one reader's answers. An answer is
marked extraction matched when a review from a different account, using a different model,
gives the same one, and judgments need a
named reviewer.

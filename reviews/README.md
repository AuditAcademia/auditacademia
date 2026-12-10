# First reviews

One folder per submission:

```
reviews/<paper-id>/<login>-<n>/
  review.json    the answers, the manifest of what was read, the first-principles pass
  README.md      a few sentences: what the study is, what you could not check
  bug-1/ ...     only if you ran a suspected code error
```

`<paper-id>` is `pmid-2473403`, or `doi-` followed by the DOI in lower case with every
run of other characters turned into a hyphen (`10.1126/science.aac4716` becomes
`doi-10-1126-science-aac4716`). `<login>` is the GitHub account opening the pull
request. `<n>` starts at 1.

One account keeps one review per paper. To change yours, submit an update: a new folder
with the next number whose `review.json` has `"supersedes": "<login>-<n>"` and
`"changes": "<what changed and why>"`. The older folder stays, and the site marks it
superseded.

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

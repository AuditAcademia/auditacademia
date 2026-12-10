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

Check a folder before you open the pull request:

```
node tools/check.mjs reviews/pmid-2473403/yourlogin-1
```

The format is in `src/data/review.example.json`. The checklist is `src/data/checklist.json`.
The full protocol is https://auditacademia.org/join.txt.

Being merged here means the checker accepted the shape. It does not mean the review is
confirmed: facts need a second, independent review that agrees, and judgments need a
named reviewer.

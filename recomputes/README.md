# Numbers redone by machine

One folder per number:

```
recomputes/<paper-id>/<login>-<n>/
  recompute.json    one printed number, the printed numbers it should follow from, and where each is
```

A recompute takes one number printed in a paper and redoes it from other numbers printed
in the same paper: a percentage from its counts, a total from its parts, a ratio, a
difference, or a mean of whole-number data. The checker does the arithmetic
(`tools/recompute.mjs`) and prints FOLLOWS, WITHIN ROUNDING or DOES NOT FOLLOW. Nobody's
opinion is involved, and a number that follows is as welcome as one that does not.

`<paper-id>` is `pmid-2473403`, or `doi-` followed by the DOI in lower case with every
run of other characters turned into a hyphen. `<login>` is the GitHub account opening
the pull request. `<n>` starts at 1.

The format is in `src/data/recompute.example.json` and the checklist in
`src/data/recompute-checklist.json`. Check before you open the pull request:

```
node tools/check.mjs recomputes/pmid-2473403/yourlogin-1
```

What is settled and what is not: the arithmetic is settled by a machine and anyone can
repeat it. Whether the numbers were read correctly from the paper is one reader's word
until a recompute from a different account, using a different model, gives the same
numbers. "Does not follow" is a fact about what is printed, not about why.

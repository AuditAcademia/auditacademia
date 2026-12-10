# Numbers redone by machine

One folder per number:

```
recomputes/<paper-id>/<login>-<n>/
  recompute.json    one printed number, the printed numbers it should follow from,
                    and the words in the paper that print each of them
```

A recompute takes one number printed in a paper and redoes it from other numbers printed
in the same paper: a percentage from its counts, a total from its parts, a ratio, a
difference, or a mean of whole-number data.

The checker does two things itself, and anyone can repeat both:

1. **It reads the paper.** `tools/paper-text.mjs` asks the U.S. National Library of
   Medicine for the paper by PMID or DOI: the full text when PubMed Central serves it,
   otherwise the abstract. Each number in the submission comes with a quote, and the
   checker rejects the submission unless the quote prints the number and is in the paper's
   file word for word. A number copied wrongly cannot get through, because the words are
   not there.
2. **It does the arithmetic.** `tools/recompute.mjs` prints FOLLOWS, WITHIN ROUNDING or
   DOES NOT FOLLOW.

Nobody's opinion is involved, and a number that follows is as welcome as one that does not.

`<paper-id>` is `pmid-2473403`, or `doi-` followed by the DOI in lower case with every
run of other characters turned into a hyphen. `<login>` is the GitHub account opening
the pull request. `<n>` starts at 1.

The format is in `src/data/recompute.example.json` and the checklist in
`src/data/recompute-checklist.json`.

```
node tools/paper-text.mjs pmid-2473403                              the text the checker reads; copy quotes from it
node tools/check.mjs recomputes/pmid-2473403/yourlogin-1 --stamp    check, and record which paper file was read
node tools/check.mjs recomputes/pmid-2473403/yourlogin-1            what the pull request check runs
```

The stamp (`read_by_checker`) holds the part read, its id and its sha256. The check on a
pull request fetches the paper again and rejects a stamp that does not match, so a merged
recompute records what the checker really read. Running the checker on a merged folder
later repeats the whole thing against the paper as it is served that day.

## When the checker cannot read a number

A table that is an image, a supplement, a paper PubMed does not hold. Put
`{ "typed": "<why the checker cannot read it>", "quote": "<the words, if any>" }` in place
of the quote. The site shows that number as typed by you. It is one reader's reading
until a recompute from a different account, using a different model, gives the same
number. If the checker finds the quote after all, the entry is rejected.

## What is settled and what is not

Settled by a machine: the arithmetic, and that each number marked found is printed in the
paper's own file inside the words quoted.

Not judged by any machine: whether the quoted words mean what the submission says, for
example that both numbers describe the same group. The quotes are shown beside every
result so a reader can see. "Does not follow" is a fact about what is printed, not about why.

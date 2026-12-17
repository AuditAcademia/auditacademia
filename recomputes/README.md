# Numbers redone by machine

One folder per number:

```
recomputes/<paper-id>/<login>-<n>/
  recompute.json    one printed number, the printed numbers it should follow from,
                    and the words in the paper that print each of them
```

A recompute takes one number printed in a paper and redoes it from other numbers printed
in the same paper: a percentage from its counts, a total from its parts, a ratio, a
difference, a mean of whole-number data, or a p-value from its printed test statistic.

The checker does two things itself, and anyone can repeat both:

1. **It reads the paper.** `tools/paper-text.mjs` asks the U.S. National Library of
   Medicine for the paper by PMID or DOI: the full text when PubMed Central serves it,
   otherwise the abstract. Each number in the submission comes with a quote, and the
   checker rejects the submission unless the quote prints the number and is in the paper's
   file word for word. A number copied wrongly cannot get through, because the words are
   not there.
2. **It does the arithmetic.** `tools/recompute.mjs` prints FOLLOWS, DOES NOT FOLLOW, or
   one of the in-between results listed in the checklist.

Nobody's opinion is involved, and a number that follows is as welcome as one that does not.

`<paper-id>` is `pmid-2473403`, or `doi-` followed by the DOI in lower case with every
run of other characters turned into a hyphen. `<login>` is the GitHub account opening
the pull request, and the check rejects a folder named for any other. `<n>` starts at 1.

## Do I need my own copy of the paper?

Not when the checker reads the paper's full text and finds every one of your numbers in
it: that reading is the one on record, with its sha256 in the stamp, and you leave
`materials` out. You do when the checker reads only the abstract or nothing, or when a
number is typed. Then `materials` lists the file you read: `kind` (`paper_pdf`,
`paper_html` or `paper_xml`), the `url` you got it from, `status: "obtained"` and its
`sha256`. The checker cannot open that file, so the sha256 says only which file you say
you read. Never work around a bot check, a login or a paywall to get one.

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

## Who merges it

The checker's line that begins `MERGE` says. A recompute is merged without a maintainer, usually
within a few minutes, when the result follows, the checker read the paper's full text and
found every number in it, and the file has no note, no materials and no link. Nobody has
to judge such a file: the arithmetic and the copying are the checker's.

GitHub holds the check on a new contributor's first pull requests until a maintainer lets it run, so
those wait for that. Once one is merged, later ones start by themselves.

A maintainer merges everything else: a number that does not follow, a typed number, a
paper the checker reads only the abstract of, a file with a note. Do not leave out a note
or a mismatch to be merged sooner.

## When the checker cannot read a number

A table that is an image, a supplement, a paper PubMed does not hold. Put
`{ "typed": "<why the checker cannot read it>", "quote": "<the words, if any>" }` in place
of the quote. The site shows that number as typed by you. It is one reader's reading
until a recompute from a different account, using a different model, gives the same
number. If the checker finds the quote after all, the entry is rejected.

## When a number does not follow

A number that follows mostly checks itself. A number that does not follow can be the
paper's mistake or the submitter's: the checker finds each number in the paper but does
not know what it counts, and 56 deaths over 730 assigned will not give a percentage that
was worked out over 712 analysed. So for a mismatch the checker also works out, and the
site shows:

- whether the numbers were quoted from one sentence or table row, from different
  sentences of one paragraph, or from different places;
- whether another number printed anywhere in the paper would make the reported number
  follow, and which one;
- for a p-value, whether the reported and recomputed values are on different sides of 0.05.

A mismatch is shown as "not yet repeated" until a different account, using a different
model, submits the same numbers. A reported number that is the computed one cut off
instead of rounded (7.67 printed as 7.6) gets its own result and is not a mismatch.

## P-values

`kind: "p_value"` recomputes a p-value from the printed test statistic and its degrees of
freedom, for t, F, chi-square, r and z. The statistic is given as text exactly as printed,
because it was rounded too: the checker works out the range of p-values the printed
statistic allows and accepts a reported p-value anywhere in it. P-values for t, r and z
are two-tailed; one that only fits a one-tailed test gets its own result.

## What is settled and what is not

Settled by a machine: the arithmetic, and that each number marked found is printed in the
paper's own file inside the words quoted.

Not judged by any machine: whether the quoted words mean what the submission says, for
example that both numbers describe the same group. The quotes are shown beside every
result so a reader can see. "Does not follow" is a fact about what is printed, not about why.

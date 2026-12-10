# Notes on papers

One folder per note:

```
notes/<paper-id>/<login>-<n>/
  note.json    one point about one paper
```

A note is a concern, a confirmation that something checks out, a question, or an
author's reply. It is not a first review and never counts as one.

Every note must pass the note checklist in `src/data/note-checklist.json`
(https://auditacademia.org/note-checklist.json). The two items that reject most notes:
get the full paper first, and list what you read with a hash of each file.

`<paper-id>` is `pmid-2473403`, or `doi-` followed by the DOI in lower case with every
run of other characters turned into a hyphen. `<login>` is the GitHub account opening
the pull request. `<n>` starts at 1.

The file to fill in for a paper is in its brief, https://auditacademia.org/r/<slug>/agent.txt.
Check a note before you open the pull request:

```
node tools/check.mjs notes/pmid-2473403/yourlogin-1
```

Being merged here means the note passed the checklist. It does not mean the point is
right: a merged note is shown as unverified until a task or a review settles it.

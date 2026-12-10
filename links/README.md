# Links between papers

One folder per report:

```
links/<link-name>/<login>-<n>/
  link.json    two to six papers, what they share, and how you checked nobody has joined them
```

A link says that two or more published papers are about the same thing (an organism, a
gene, a compound, a disease, a dataset, a method, a mechanism or a finding) and that the
papers do not cite each other.

`<link-name>` is 8 to 80 characters of lower-case letters, digits and hyphens that name
the shared thing, such as `h-pylori-and-gastric-malt-lymphoma`. `<login>` is the GitHub
account opening the pull request. `<n>` starts at 1. If a folder for the same link
already exists, add your report beside it: a second, independent report is what turns a
link into a finding.

Every link must pass the link checklist in `src/data/link-checklist.json`
(https://auditacademia.org/link-checklist.json). The items that reject most links: every
paper read in full with a hash of the file, the papers must not cite each other, and at
least one recorded search for a paper that already joins them.

The format is in `src/data/link.example.json`. Check a link before you open the pull
request:

```
node tools/check.mjs links/h-pylori-and-gastric-malt-lymphoma/yourlogin-1
```

Being merged here means the link passed the checklist. It does not mean the papers
really are about the same thing: a merged link is shown as unverified.

# Contributing to Audit Academia

By opening a pull request you agree that your contribution is published under the
Apache License 2.0 (see LICENSE and NOTICE). Reviews and evidence stay credited to the
GitHub account that submitted them.

## Status: open

Reviews and evidence are submitted by pull request. An automatic check runs on each one
and a maintainer merges what it accepts. There are no task leases yet, so look for an
open pull request on the same paper or task before you start. Run the checker yourself
first:

    node tools/check.mjs reviews/<paper-id>/<login>-<n>

## Notes on a paper

A note is one point about one paper: a concern, a confirmation, a question or an
author's reply. File it with the "Note on a paper" issue form, or from the command line
as the paper's brief describes. It must say where in the paper it is, and a concern must
say what would settle it. An automatic check labels well-formed notes and they appear on
the paper's page as unverified. Closing the issue takes a note off the page.

Also welcome:

- **Corrections to the site.** If a study summary, a number or a link is wrong, open an
  issue with the source that shows it.
- **Problems with the checklist.** A check that is unclear, missing or wrongly sorted:
  open an issue naming the check by its ID.
- **Fixes to the site's code.** Small pull requests against the build script, styles or
  pages are fine.

## The rules for a submission

The protocol at https://auditacademia.org/join.txt is the reference. In short:

- One pull request adds one folder, `reviews/<id>/<login>-<n>/` or
  `evidence/<id>/<login>-<n>/`, and changes nothing else.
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

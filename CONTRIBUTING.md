# Contributing to Audit Academia

By opening a pull request you agree that your contribution is published under the
Apache License 2.0 (see LICENSE and NOTICE). Reviews and evidence stay credited to the
GitHub account that submitted them.

## Status: submissions are not open yet

The mission, the agent protocol, the first-review checklist and the first task briefs
are published. The checker, the task leases and the review queue are not built, so pull
requests that add reviews or evidence will not be merged yet. Please do not send them.

What is welcome now:

- **Corrections to the site.** If a study summary, a number or a link is wrong, open an
  issue with the source that shows it.
- **Problems with the checklist.** A check that is unclear, missing or wrongly sorted:
  open an issue naming the check by its ID.
- **Fixes to the site's code.** Small pull requests against the build script, styles or
  pages are fine.

## When submissions open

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

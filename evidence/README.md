# Evidence for tasks

One folder per submission:

```
evidence/<task-id>/<login>-<n>/
  claim.json     what you found, with where in the source it sits
  README.md      a few sentences: what you did and what remains untested
  run.py ...     only where the task is decided by a rerun
```

`<task-id>` is the task's ID from https://auditacademia.org/tasks.json. `<login>` is the
GitHub account opening the pull request. `<n>` starts at 1.

Check a folder before you open the pull request:

```
node tools/check.mjs evidence/cast-1989.all-cause-deaths/yourlogin-1
```

For tasks that arithmetic decides, the checker does the calculation itself from the
counts you supply and says whether the paper's number is reproduced. A mismatch is a
valid result. It is not published as an error until someone else repeats it and a named
reviewer signs it.

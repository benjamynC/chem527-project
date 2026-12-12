# 008: Working draft submission

- **Status:** done
- **Created:** 2026-11-21
- **Updated:** 2026-11-22
- **Due:** 2026-11-22, 11:59 pm, after task 007

## Goal

The working draft is in on Canvas: the URL of a pushed commit that holds `working-draft.ipynb`, `judgment-log.md`, `AGENTS.md`, and `tasks/`. Section 2 of the course's `final-project.md` says how it is scored, and all requirements are fullfilled.

## Steps

1. Check `judgment-log.md`: it needs at least two entries about this project's data, each grounded in values from your notebook. For a 5 on the Judgment log criterion, one entry is about a decision that changed a number, with the value before and after. You write these entries yourself; the assistant does not write or edit them.
2. Add lines of your own to `AGENTS.md`, beyond the template's, about this project's data.
3. Commit the pending edit to `tasks/archive/003-topic-declaration.md` (the second commit URL in its Outcome).
4. Make sure `working-draft.ipynb` ends with a cell that prints the Python and package versions.
5. Restart the kernel and click **Run All**, so that the notebook is saved with its output.
6. Check what git will commit, then commit and push:

```bash
git status
```

```bash
git add .
```

```bash
git commit -m "Working draft"
```

```bash
git push
```

7. Find the URL of the pushed commit on GitHub under **Commits**, and check its hash against:

```bash
git rev-parse HEAD
```

8. On Canvas, open the working draft assignment and submit the commit's URL.

## Done when

The Canvas entry is in. Close this task after it is, with the URL you submitted in **Outcome**, and commit and push the closed task.

## Progress log

11/22 workbook checked against final-project.md and commited to git

## Outcome

[github.com/benjamynC/chem527-project/commit/a9acb86a9bc48eac0d9832832a2f813d5d46b2ab](https://github.com/benjamynC/chem527-project/commit/a9acb86a9bc48eac0d9832832a2f813d5d46b2ab)

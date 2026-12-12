# 016: Final submission

- **Status:** active
- **Created:** 2026-12-08
- **Updated:** 2026-12-11
- **Due:** 2026-12-09, 11:59 pm, after task 015

## Goal

The final submission is in on Canvas: the URL of a pushed commit that holds everything §4 of `final-project.md` asks for.

Step 1: notebook (`final-project.ipynb`)

1. first markdown cell: question, data sources with URL and access date, data and code availability statement
2. last markdown cell: result with its uncertainty and what it means for the question
3. seeds fixed in the Parameters cell
4. states what a reader would need that the notebook can't supply, and what these data can't answer
5. re-instates the 254 nm sensitivity fit of N. naja that doesn't converge: set `TEMP_SKIP_FREE_254_FIT = []` and delete its TEMPORARY block in the Parameters cell; the QC flag "free 254 nm case skipped" disappears
6. restart and run all from a clean start with downloads blocked, saved with output
7. ends with the versions cell

Step 2: data

1. committed as downloaded, all cleaning (including the Kazandjian proteome rule) in code

Step 3: skill

1. `.claude/skills/per-species-qc/SKILL.md` committed
2. its output tables are in the notebook
3. task 011's progress log records its uses and any flag that changed a choice, with the number before and after

Step 4: `AGENTS.md`, judgment log, tasks

1. `AGENTS.md` has project lines that steer the assistant on this data
2. `judgment-log.md`: at least four entries, two after Nov 22, each grounded, one about a decision that changed the result with the value before and after, and the paragraph on how I used AI. Written by me.
3. `tasks/`: dated entries, closed tasks archived, README index updated

Step 5: visual summary PDF from task 015 committed

Step 6: commit and submit

1. `git status`, commit, push
2. find the commit URL on GitHub under **Commits** and check its hash against `git rev-parse HEAD`
3. submit the URL on Canvas

## Progress Log

2026-12-11 judgment log including AI use section written, readme updated to be all tasks done with the exception of this one (which isnt done until submitted on canvas) 

## Done When

The Canvas entry is in. Close this task after it is, with the URL submitted in **Outcome**, and commit and push the closed task.

## Outcome

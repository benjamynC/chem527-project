# 014: Cross-species comparison of method accuracy

- **Status:** done
- **Created:** 2026-12-08
- **Updated:** 2026-12-10
- **Due:** 2026-12-09, after tasks 012 and 013 and before task 015

## Goal

Summarize how well HPLC-UV mol % PLA2 agrees with proteomic PLA2 % across species, and so answer the project question.

Step 1: set up the comparison

1. set the accuracy bar before looking, e.g. |bias| below the spread between the two references
2. keep two comparisons separate: Nguyen (independent, 4 species, no *N. naja*) and Kazandjian (5 species, not independent)
3. *N. haje* is reported as a limit of detection result (< X %) and not included in the bias

Step 2: parity plot

1. HPLC mol % with the task 012 Monte Carlo intervals vs reference with its spread, with a y = x line, a marker per species

Step 3: agreement statistics

1. mean bias with a t-based 95% CI (n = 4, df = 3, which will be wide, and say so)
2. sd of the differences, RMSE in percentage points, and relative error

Step 4: systematic or random

1. same sign of bias in every species points to the ε model; mixed signs point to co-elution or specimen differences
2. plot each species' difference vs the fraction of its PLA2 area from mixed peaks (from the QC skill table). Descriptive only at n = 4, no regression p-values.
3. state that spitting vs non-spitting can't be compared, because the only non-spitting species (*N. haje*, *N. naja*) are the two problem cases

## Progress Log

2026-12-10 statistic analysis added to notebook

## Done When

the parity plot, the agreement statistics table, and the bias vs mixed-peak plot are in the notebook, with a statement of whether the method meets the accuracy bar set in step 1

## Outcome

done when criteria met

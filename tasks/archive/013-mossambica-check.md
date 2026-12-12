# 013: Check the NAJMO file label against the N. mossambica proteome

- **Status:** removed
- **Created:** 2026-12-08
- **Updated:** 2026-12-09
- **Due:** 2026-12-09, after task 010 and before task 014

## Goal

Test whether `NAJMO.csv` is consistent with *N. nigricollis*, as the paper and data posting say, or with *N. mossambica*, as the file name says.

Step 1: decide the rule before looking

1. state what would count as distinguishable, e.g. only if |Δreference| > 2 × the combined uncertainty from task 012
2. the references are close (*N. nigricollis* 16.9 %TIC and 16.3 %mol, *N. mossambica* about 18.0 %TIC (confirm after the task 010 cleaning) and 18.3 %mol), so "not distinguishable by PLA2 %" is a possible and valid result

Step 2: ε correction with each proteome

1. correct the same NAJMO areas twice, once with the *N. nigricollis* proteome and once with the *N. mossambica* proteome (ε weights from each species' sequences)
2. compare each result with that species' references

Step 3: other evidence

1. compare the 3FTx subfamily profiles of the two species (Nguyen CTx/sNTx/lNTx, Kazandjian subtypes). The two are closely related so limited difference is a likely outcome.
2. compare the number of PLA2 proteoforms above ~1% abundance in each proteome with the 3 PLA2 fractions observed. The two are closely related so limited difference is a likely outcome.

## Progress Log

2026-12-09 this task was removed due to deadline constraints and concern that the time it takes to run the notebook is already so long that addition of this comparison will exaserbate this issue, making edits take significantly longer and running the risk of running out of time.

it is also noted that this would likely not have had a clear outcome due to the closeness in PLA2 levels between the two snakes due to their close relation and due to the very large uncertainty with all of the analysies of the chromatograms as a whole.

## Done When

a table of proteome used, ε ratio, corrected mol %, reference and difference for both species, the results of the step 3 checks, and a one sentence verdict (*N. nigricollis*, *N. mossambica*, or not distinguishable) by the rule from step 1

## Outcome

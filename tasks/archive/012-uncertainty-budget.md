# 012: Uncertainty budget and error-source assessment

- **Status:** done
- **Created:** 2026-12-08
- **Updated:** 2026-12-10
- **Due:** 2026-12-09, after task 011 and before task 014

## Goal

Give each species' mol % PLA2 an uncertainty built from named error sources, and test whether that uncertainty covers the difference from the proteomic values (e.g. 22.7 vs 16.3 mol % for *N. nigricollis*).

Step 1: list the error sources

1. Processing (from the data; the QC skill tables from task 011 hold the alternative-choice numbers):
   * peak shape (EMG vs Gaussian)
   * baseline order (k vs k - 1)
   * assignment of mixed peaks (counted each way, or the task 011 two-wavelength split if it was used)
   * fit-parameter uncertainty, from the `curve_fit` covariance or a seeded residual bootstrap
2. ε model (systematic):
   * 214 vs 220 nm: the peptide-bond absorbance falls faster from 214 to 220 nm than aromatic absorbance does, and PLA2 has more aromatics, so ε_PLA2/ε_3FTx is probably larger at 220 nm, which would push mol % down. Find the literature ε220/ε214 ratio for the peptide bond.
   * disulfides: about 7 S-S per PLA2 vs 4-5 per 3FTx. Count Cys per class from the sequences and apply the cystine vs free Cys difference as a scenario.
   * Kuipers & Gruppen's own reported prediction error for ε214
   * %TIC used as a mole proportion in the ε weights
3. Reference side: the Nguyen vs Kazandjian spread for each species, and venom specimen differences between studies.

Step 2: decide before running

1. the weights for the discrete choices (shape, baseline order, assignment)
2. the range for each ε-model source, with where each came from. If no literature value can be found for a source, state the range used as an assumption.
3. put all of these in the Parameters cell as `UPPER_SNAKE_CASE` constants with unit and reason

Step 3: Monte Carlo propagation

1. using a seeded generator from the Parameters cell, each draw picks the discrete choices by their weights, perturbs the fitted areas, scales each class ε by the ε-model draws, and computes mol %
2. report the median and the 2.5-97.5 percentile interval per species
3. one-at-a-time budget (tornado): the variance with only one source active, to show which source dominates

Step 4: test against the references

1. z = (HPLC - reference) / sqrt(u_HPLC² + u_ref²), or whether the reference falls inside the 95% interval
2. run it with the processing sources only, then with all sources
3. inverse check: solve for the ε_PLA2/ε_3FTx ratio that reproduces Nguyen's value and compare it with the calculated ratio: how big a change, and is it in the direction the 214 vs 220 nm source predicts

## Progress Log

2026-12-10 added uncertainty assesment with the help of claude to get an uncertainty interval and assess alignment with published values.

## Done When

each species has a mol % PLA2 with a 95% interval, a tornado of the sources, the z test with processing-only and all sources, and the inverse ε ratio, with a sentence on whether the known sources explain the gap

## Outcome

done when criteria met

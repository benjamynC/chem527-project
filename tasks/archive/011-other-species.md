# 011: Apply the workflow to the other four species

- **Status:** done
- **Created:** 2026-12-08
- **Updated:** 2026-12-09
- **Due:** 2026-12-09, after task 010 and before tasks 012 and 014

## Goal

Step 1: build a skill to do species-specific checks, as was done in `working-draft.ipynb` on *N. nigricollis*

1. create a file `.claude/skills/per-species-qc/SKILL.md. make the skill do the following:
   1. for the species named, run the step functions of `project.py` in order (`correct_baseline`, `offset_check`, `identify_pla2`, `fit_species`, `class_epsilons`, `species_mol_percent`), passing each the parameters it uses by name from the notebook's Parameters cell, as the notebook sections do, then `qc_report` and `print_diagnostics` on the result
   2. show the fixed checks table which includes:
      * holdout rms for each baseline order, and the order chosen
      * offset check (best offset, chance p)
      * integration-window coverage (protein area outside the window)
      * PLA2 fractions with no UV match, and those shared with another toxin
      * Gaussian vs EMG rms, and whether the shape rule is met
      * residual rms ÷ noise sd
      * components ÷ trapezoid area
      * parameters at a bound
      * area % and mol % PLA2, with the mixed peaks counted each way
   3. Flag each value outside the limits stated in the Parameters cell.
   4. Stop. Report the flags, and never change a parameter or make the choice.
2. make the limits for flags be set as `UPPER_SNAKE_CASE` parameters
3. Validation of the check will be a comparison using *N. nigricollis* demonstrating it reproduces the working draft values:
   * order 4, offset +0.005 min (p = 0.079, not applied), EMG
   * components ÷ trapezoid 1.003 (220 nm) and 1.014 (254 nm)
   * 43.1 / 45.2 area %
   * 21.6–22.5 mol %

Report outputs QC tables per species and use for species-specific decisions as in `working-draft.ipynb` for *N.nigricollis*

Step 2: peak unmixing by aromaticity for overlapping peaks of 3FTx and PLA2 (new method for final submission)

1. Calibrate the A254/A220 ratio of each peak from that run's pure PLA2 and pure 3FTx components
2. split each mixed peak by classical least squares. use only if the ratio is consistent within a class and clearly different between classes. note if not using and why

## Progress Log

2026-12-09 skill created that runs the QC on each species, which runs each data processing step on that species and logs the outcome, which is then added to the notebook as a reported check to compare with the values found in the notebook.

Additional test to see if aromaticity changing the absorbance ratio of 220/254 nm could enable seperation of overlapping PLA2 and 3FTx peaks was added but none were able to be implimented due to either insufficeint seperate peaks to establish the ratio for that chromatogram or a lack of need in the case of N. haje which has no overlapping peaks to split

2026-12-09 above statement was incorrect, N haje was not assigned any PLA2 peaks in the chromatogram, despite there being a listed retention time for PLA2 that overlaps with an unassigned peak. peak assignment was previously being done using the edge of the UV feature and is now changed to be the center of the fitted peak

## Done When

notebook runs from top to bottom. Output is a combined table of all five species, built from the skills QC tables, and noted choices for each species.

## Outcome

successful checks, skill found values match those in the notebook

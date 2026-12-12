# 010: Clean up and refactor into the final notebook

- **Status:** done
- **Created:** 2026-12-08
- **Updated:** 2026-12-08
- **Due:** 2026-12-09, after task 009 and before task 011

## Goal

1. Make a new `final-project.ipynb` to be the working notebook for the final submission. Make a `project.py` module to store functions
2. Reformat existing work to be divided up into a module containing functions applied to the data and the notebook documenting how analysis methods were applied. The module should include data processing that is applied to all species, as well as figure generation functions. All parameters go in the notebook, and each function is passed only the parameters it uses, by name, where it is called. Plot styling (line styles, markers, hatches) is set inside the plot functions.
3. Add the work done up to working draft submission into the new notebook, using analysis step headers as opposed to the previous task # headers. no longer using `FIRST_SPECIES` and instead defining one step function per analysis step (`correct_baseline`, `offset_check`, `identify_pla2`, `fit_species`, `class_epsilons`, `species_mol_percent`), each run on every species in its own section and returning species specific values (replaces the single `process_species(...)` planned here; see 2026-12-10 entry), and `qc_report(...)` which returns specific checks for all (primarily used in Task 011). Set all parameters to pre-check values for new species (checks and adjustments done in task 011)
4. ensure proteome data loading drops rows with no `ID` (blank and total % rows) and checks for blank `Toxin type`filling them in from the `ID` column. confirm each files % sums to ~100%.  record any issues as a problem found on loading, including blank `Toxin type`
5. detailed diagnostics are shown for all species, using a compact, non-crowded, clean format from a function defined in the `.py` file

## Progress Log

2026-12-08 created `final-project.ipynb`and `project.py`. load in checks were added as functions to the module and then added to `final-project.ipynb`. assisted by claude, analysis steps as done in `working-draft.ipynb` were brought into the new notebook, with functions placed in the module.

Upon running the same comparison with gaussean and EMG fits of the peaks for peak deconvolution, several species (most notably N. naja) were taking an extremely long time to run. Claude insisted that the way Scipy was doing the fit was increasing the time and that raw coding this would reduce it. Claude verified the fits were the same as Scipy reaches, and added the raw code versions so that running the notebook would not take nearly as long (even with this implimented, it takes 11 minutes)

the 254 nm sensitivity fit never converges for *N. naja* capping out at 20,000 evaluations. to speed up notebook runs, it is removed and will be re-enabled at the end. (this is added to task 016)

## Done When

a restart and run is successful and *N. nigricollis* matches the working draft

## Outcome

the notebook runs and *N. nigricollis* values match those from the working draft

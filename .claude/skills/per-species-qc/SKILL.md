---
name: per-species-qc
description: Run the fixed quality-control checks of final-project.ipynb for one snake species (or all five) and report the flags. Use when asked to check a species, run QC for a species, or see whether a species' parameters pass, in the CHEM 427/527 cobra-venom PLA2 project. Reports only; never changes a parameter or makes a choice.
---

# Per-species QC

Runs the processing steps of `project.py` for one species, the same way the sections of `final-project.ipynb` do, and reports the fixed checks with every value outside its limit flagged. It is the check that was done by hand on *N. nigricollis* in `working-draft.ipynb`, made repeatable for the other species.

## Run it

From the project folder:

```bash
uv run python .claude/skills/per-species-qc/run_qc.py "Naja pallida"   # full species name
uv run python .claude/skills/per-species-qc/run_qc.py NAJPA            # or the Arrahman file code
uv run python .claude/skills/per-species-qc/run_qc.py all              # all five, one combined table
```

Species: Hemachatus haemachatus (HEMHA), Naja haje (NAJHA), Naja nigricollis (NAJMO), Naja naja (NAJNA), Naja pallida (NAJPA). One species takes 10 s to 1 min.

`run_qc.py`:

1. reads every `UPPER_SNAKE_CASE` parameter from the **Parameters cell of `final-project.ipynb`** (it runs that cell on its own, so the notebook stays the only place a parameter is set);
2. loads the species' chromatogram (`data/Arrahman`) and proteome (`data/Kazandjian`) with the notebook's loading functions;
3. runs, in order, `correct_baseline`, `offset_check`, `identify_pla2`, `fit_species`, `class_epsilons`, `species_mol_percent`, each passed the parameters it uses by name, exactly as the notebook sections pass them;
4. prints `project.qc_report` (the fixed checks table and the flags), then `project.print_diagnostics` (the detail behind every check).

## The fixed checks table

| Step | Checks |
|---|---|
| baseline | edge-holdout rms for every order and wavelength; order chosen and order given by the holdout rule; valley check; area change one order lower |
| offset | best offset; chance p; offset applied |
| window | A220 area in the protein region but outside the integration window (%); fractions outside the integration and the fit window |
| identification | PLA2 fractions with no UV match; PLA2 fractions shared with another toxin |
| fit | Gaussian vs EMG rms and the shape chosen (rms drop in noise sd); candidates kept; convergence; residual rms ÷ noise sd; components ÷ trapezoid area; parameters at a bound |
| result | area % PLA2 (220, 254 nm) and mol % PLA2 (220 nm), with the mixed peaks counted as PLA2 and as non-PLA2; mol % range over the sensitivity cases |

## Flag limits

Every limit is a `QC_*` (or other `UPPER_SNAKE_CASE`) parameter in the notebook's Parameters cell:

- `QC_OFFSET_RESOLVABLE_MIN`: a best offset at least this large needs a decision
- `QC_CHANCE_P_MAX`: chance p above this means the fraction-table match could be chance
- `QC_OUTSIDE_AREA_MAX_PCT`: protein area outside the integration window
- `QC_COMPONENT_AREA_TOL`: components ÷ trapezoid farther than this from 1
- `QC_RESIDUAL_OVER_NOISE_MAX`: residual rms ÷ noise sd; `None` means reported only
- `BASELINE_NEG_TOL_SIGMA`: valley check
- the holdout rule (one noise sd), a PLA2 fraction with no UV match or shared with another toxin, a parameter at its bound, an unconverged or skipped fit: flagged whenever present

## Rules for the assistant

1. **Report, then stop.** Show the checks table and the flags for the species asked, and say in a few lines which flags point at a decision (block range, order, offset, fit window, which points to exclude) and which check would settle it (the anchor residual plot, the raw trace, the residuals, the units).
2. **Never change a parameter and never make the choice.** Do not edit the Parameters cell, `project.py` or the limits as part of this skill. Do not pass different values to the script. The student decides; a parameter change is a separate request.
3. If the script fails, explain what the traceback says and where it points before proposing a fix.

## Validation

With the working-draft parameters, `run_qc.py NAJMO` reproduces the *N. nigricollis* values of `working-draft.ipynb`: baseline order 4 (both wavelengths); best offset +0.005 min (chance p = 0.079, not applied); EMG; components ÷ trapezoid 1.003 (220 nm) and 1.014 (254 nm); 43.1 % (220 nm) / 45.2 % (254 nm) area PLA2 with the mixed peak counted as PLA2; 21.6–22.5 mol % PLA2.

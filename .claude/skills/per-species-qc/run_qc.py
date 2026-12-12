"""Per-species quality-control run for final-project.ipynb (skill: per-species-qc).

Runs the processing steps of project.py for one species, in the notebook's order, with every parameter taken by name
from the notebook's Parameters cell, then prints the fixed checks table (project.qc_report), the flags, and the
detailed diagnostics (project.print_diagnostics). It changes no parameter and makes no choice.

Usage, from the project folder:
    uv run python .claude/skills/per-species-qc/run_qc.py "Naja nigricollis"
    uv run python .claude/skills/per-species-qc/run_qc.py NAJMO        # an Arrahman file code also works
    uv run python .claude/skills/per-species-qc/run_qc.py all          # every species, one combined table
"""

import json
import os
import sys
import time
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parents[3]  # .claude/skills/per-species-qc/run_qc.py -> project folder
NOTEBOOK = PROJECT_DIR / "final-project.ipynb"
os.chdir(PROJECT_DIR)  # the notebook's paths are relative to its own folder
sys.path.insert(0, str(PROJECT_DIR))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import project  # noqa: E402


def notebook_parameters(notebook_path):
    """Every UPPER_SNAKE_CASE name defined by the notebook's Parameters cell (the first code cell after the
    '## Parameters' heading), executed on its own."""
    cells = json.loads(notebook_path.read_text())["cells"]
    for i, cell in enumerate(cells):
        if cell["cell_type"] == "markdown" and "".join(cell["source"]).strip().startswith("## Parameters"):
            code = next(c for c in cells[i + 1:] if c["cell_type"] == "code")
            namespace = {"Path": Path, "np": np, "pd": pd}
            exec("".join(code["source"]), namespace)
            return {k: v for k, v in namespace.items() if k.isupper()}
    raise ValueError(f"no '## Parameters' cell in {notebook_path.name}")


def resolve_species(name, species_names):
    """Full species name from a full name or an Arrahman file code."""
    by_code = {code: full for code, (full, _) in species_names.items()}
    full_names = [full for full, _ in species_names.values()]
    if name in by_code:
        return by_code[name]
    if name in full_names:
        return name
    raise SystemExit(f"unknown species '{name}'; use one of {full_names} or {list(by_code)}")


def run_species(species, P):
    """The notebook's steps for one species, each passed its parameters by name, as the notebook sections do.
    Returns the results dict in the layout project.qc_report reads."""
    code, ka_file = next((c, ka) for c, (full, ka) in P["SPECIES_NAMES"].items() if full == species)
    chromatogram, _ = project.load_chromatogram(P["AR_DIR"] / f"{code}.csv", expected_columns=P["AR_EXPECTED_COLUMNS"],
                                                time_column=P["AR_TIME_COLUMN"])
    ka_name = f"{ka_file}{P['KA_FILE_SUFFIX']}"
    proteome, _, _ = project.load_proteome(P["KA_DIR"] / ka_name, sheet_suffix=P["KA_SHEET_SUFFIX"],
                                           expected_columns=P["KA_EXPECTED_COLUMNS"], toxin_types=P["KA_TOXIN_TYPES"])
    proteome, _ = project.check_sequences(proteome, ka_name, residues=P["KG214_SIDE_CHAIN"], gap=P["KA_SEQUENCE_GAP"])

    r = {}
    r["baseline"] = project.correct_baseline(
        chromatogram, P["AR_WAVELENGTHS"], exclude_min=P["BASELINE_EXCLUDE_MIN"][species], orders=P["BASELINE_ORDERS"],
        chosen_order=P["BASELINE_ORDER"][species], noise_segment_min=P["BASELINE_NOISE_SEGMENT_MIN"],
        holdout_min=P["BASELINE_HOLDOUT_MIN"], neg_tol_sigma=P["BASELINE_NEG_TOL_SIGMA"], step_min=P["AR_EXPECTED_STEP_MIN"],
        sg_window_points=P["AR_SG_WINDOW_POINTS"], sg_polyorder=P["AR_SG_POLYORDER"], min_prominence=P["AR_PEAK_MIN_PROMINENCE"])
    r["offset"] = project.offset_check(
        r["baseline"]["time_min"], r["baseline"]["signals"]["220 nm"], P["AR_RETENTION_TIMES"][species],
        region_min=P["AR_PROTEIN_REGION_MIN"][species], anchor_min_prominence=P["AR_ANCHOR_MIN_PROMINENCE"],
        search_min=P["AR_ANCHOR_SEARCH_MIN"], scan_min=P["AR_OFFSET_SCAN_MIN"], step_min=P["AR_EXPECTED_STEP_MIN"],
        fraction_width_min=P["AR_FRACTION_WIDTH_MIN"], tolerance_min=P["AR_STEP_TOLERANCE_MIN"],
        n_shuffles=P["AR_N_SHUFFLES"], rng=np.random.default_rng(P["AR_RNG_SEED"]))
    r["identification"] = project.identify_pla2(
        species, r["baseline"]["time_min"], r["baseline"]["signals"]["220 nm"], time_offset_min=P["AR_TIME_OFFSET_MIN"][species],
        retention_times=P["AR_RETENTION_TIMES"][species], region_min=P["AR_PROTEIN_REGION_MIN"][species],
        fit_window_min=P["FIT_WINDOW_MIN"][species], min_prominence=P["AR_PEAK_MIN_PROMINENCE"],
        sg_window_points=P["AR_SG_WINDOW_POINTS"], sg_polyorder=P["AR_SG_POLYORDER"], feature_merge_min=P["FEATURE_MERGE_MIN"],
        fraction_width_min=P["AR_FRACTION_WIDTH_MIN"], tolerance_min=P["AR_STEP_TOLERANCE_MIN"])
    r["fit"] = project.fit_species(
        r["identification"]["time_min"], r["baseline"]["signals"], project.lower_order_signals(r["baseline"]),
        r["identification"]["features"], noise_sd=r["baseline"]["noise_sd"]["220 nm"],
        shapes=P["FIT_SHAPES"], shape_min_drop_sd=P["FIT_SHAPE_MIN_DROP_SD"], skip_free_254=species in P["TEMP_SKIP_FREE_254_FIT"],
        retention_times=P["AR_RETENTION_TIMES"][species], region_min=P["AR_PROTEIN_REGION_MIN"][species],
        fit_window_min=P["FIT_WINDOW_MIN"][species], integration_window_min=P["INTEGRATION_WINDOW_MIN"][species],
        fraction_width_min=P["AR_FRACTION_WIDTH_MIN"], tolerance_min=P["AR_STEP_TOLERANCE_MIN"], step_min=P["AR_EXPECTED_STEP_MIN"],
        min_prominence=P["AR_PEAK_MIN_PROMINENCE"], center_tol_min=P["FIT_CENTER_TOL_MIN"],
        sigma_bounds_min=P["FIT_SIGMA_BOUNDS_MIN"], sigma_start_min=P["FIT_SIGMA_START_MIN"],
        tau_bounds_min=P["FIT_TAU_BOUNDS_MIN"], tau_start_min=P["FIT_TAU_START_MIN"], bound_tol=P["FIT_BOUND_TOL"],
        max_nfev=P["FIT_MAX_NFEV"], candidate_height_start=P["FIT_CANDIDATE_HEIGHT_START"],
        candidate_local_margin_min=P["CANDIDATE_LOCAL_MARGIN_MIN"], candidate_min_drop_sd=P["CANDIDATE_MIN_DROP_SD"],
        fallback_window_min=P["AR_FRACTION_FALLBACK_MIN"])
    r["epsilon"] = project.class_epsilons(
        proteome, peptide_bond=P["KG214_PEPTIDE_BOND"], side_chain=P["KG214_SIDE_CHAIN"],
        pro_n_terminus=P["KG214_PRO_N_TERMINUS"], pla2_class=P["PLA2_CLASS"], non_pla2_class=P["NON_PLA2_CLASS"])
    r["mol"] = project.species_mol_percent(r["fit"], r["epsilon"]["table"], wavelength=P["EPSILON_WAVELENGTH"])
    return r


def qc(results, P):
    """project.qc_report with the QC_* limits from the Parameters cell."""
    return project.qc_report(
        results, P["AR_RETENTION_TIMES"], P["AR_PROTEIN_REGION_MIN"], fraction_width_min=P["AR_FRACTION_WIDTH_MIN"],
        offset_resolvable_min=P["QC_OFFSET_RESOLVABLE_MIN"], chance_p_max=P["QC_CHANCE_P_MAX"],
        outside_area_max_pct=P["QC_OUTSIDE_AREA_MAX_PCT"], component_area_tol=P["QC_COMPONENT_AREA_TOL"],
        residual_over_noise_max=P["QC_RESIDUAL_OVER_NOISE_MAX"])


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    P = notebook_parameters(NOTEBOOK)
    all_species = [full for full, _ in P["SPECIES_NAMES"].values()]
    species_list = all_species if sys.argv[1] == "all" else [resolve_species(sys.argv[1], P["SPECIES_NAMES"])]

    results = {}
    for species in species_list:
        start = time.perf_counter()
        results[species] = run_species(species, P)
        print(f"[{species}: steps run in {time.perf_counter() - start:.0f} s]", file=sys.stderr)

    table, flags = qc(results, P)
    print("=" * 100)
    print("FIXED CHECKS: " + ", ".join(species_list))
    print("Parameters read from the Parameters cell of", NOTEBOOK.name)
    print("=" * 100)
    with pd.option_context("display.max_colwidth", 60, "display.width", 250):
        print(table.to_string())
    print()
    print(f"FLAGS ({len(flags)}), limits from the QC_* parameters; nothing has been changed:")
    for f in flags.itertuples():
        print(f"  {f.species:24s} [{f.step}] {f.check}: {f.value}  ->  {f.reason}")
    if P["QC_RESIDUAL_OVER_NOISE_MAX"] is None:
        print("  (QC_RESIDUAL_OVER_NOISE_MAX is None: residual rms / noise sd is reported, not flagged)")
    print()
    for species in species_list:
        project.print_diagnostics(species, results[species], min_prominence=P["AR_PEAK_MIN_PROMINENCE"])


if __name__ == "__main__":
    main()

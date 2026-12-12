"""Functions for the CHEM 427/527 final project, used by final-project.ipynb.

Every expected value and threshold is passed in from the notebook's Parameters
cell; this module holds no scientific choice of its own.

Loading and checking functions return three things:
- the cleaned data (a DataFrame),
- a dict of the file's parameters (one row of a summary table),
- a list of issue records, each a dict with the keys
  file, check, found, action, so that every problem found and every fix made
  ends up in one report table.
"""

import re
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

UTF8_BOM = b"\xef\xbb\xbf"  # byte-order mark some programs write at the start of a UTF-8 file


def _issue(file, check, found, action):
    """One row of the loading report."""
    return {"file": file, "check": check, "found": found, "action": action}


# --- Directory -------------------------------------------------------------


def check_directory(directory, expected_files):
    """Compare the files in `directory` with the expected file names.

    Returns a list of issues: one for each expected file that is missing and
    one for each file present that was not expected.
    """
    directory = Path(directory)
    present = {p.name for p in directory.iterdir() if p.is_file() and not p.name.startswith(".")}
    expected = set(expected_files)
    issues = []
    for name in sorted(expected - present):
        issues.append(_issue(name, "file present", "expected file missing", "not loaded"))
    for name in sorted(present - expected):
        issues.append(_issue(name, "file present", "file not listed in the parameters", "not loaded"))
    return issues


# --- Arrahman LC-UV chromatograms (AR) ----------------------------------------


def longest_run_at_max(signal):
    """Number of consecutive points in the longest run sitting at the trace's maximum value."""
    is_max = signal == signal.max()
    runs = np.split(is_max, np.flatnonzero(np.diff(is_max)) + 1)
    return max(len(run) for run in runs if run[0])


def load_chromatogram(path, expected_columns, time_column, new_time_column="time_min"):
    """Read one AR chromatogram CSV and rename its time column.

    The file is read with utf-8-sig so that a byte-order mark does not become
    part of the first column name. Returns (df, issues).
    """
    path = Path(path)
    issues = []
    if path.read_bytes()[: len(UTF8_BOM)] == UTF8_BOM:
        issues.append(_issue(path.name, "encoding", "byte-order mark before the first column name",
                             "fixed: removed on read (utf-8-sig)"))
    df = pd.read_csv(path, encoding="utf-8-sig")
    if list(df.columns) != list(expected_columns):
        issues.append(_issue(path.name, "columns", f"columns {list(df.columns)}, expected {list(expected_columns)}",
                             "flagged: not renamed; later steps may fail"))
        return df, issues
    df = df.rename(columns={time_column: new_time_column})
    return df, issues


def check_chromatogram(df, file, wavelengths, expected_points, expected_start_min, expected_end_min,
                       expected_step_min, step_tolerance_min, saturated_points, time_column="time_min"):
    """Check one loaded chromatogram against the expected file contents.

    Checks: number of points, start and end times, even time steps, missing
    values, negative absorbance and a flat-topped (saturated) maximum at each
    wavelength. Returns (summary dict, issues).
    """
    time_min = df[time_column].to_numpy()  # min
    step_min = np.diff(time_min)  # min
    even_steps = bool(np.all(np.abs(step_min - expected_step_min) < step_tolerance_min))
    n_nan = int(df.isna().sum().sum())
    summary = {
        "file": file,
        "n_points": len(df),
        "t_start_min": time_min[0],
        "t_end_min": time_min[-1],
        "median_step_min": float(np.median(step_min)),
        "even_steps": even_steps,
        "n_nan": n_nan,
    }
    issues = []
    if len(df) != expected_points:
        issues.append(_issue(file, "point count", f"{len(df)} points, expected {expected_points}",
                             "flagged: check the run length before alignment"))
    if abs(time_min[0] - expected_start_min) > step_tolerance_min or abs(time_min[-1] - expected_end_min) > step_tolerance_min:
        issues.append(_issue(file, "time range", f"{time_min[0]}-{time_min[-1]} min, expected "
                             f"{expected_start_min}-{expected_end_min} min", "flagged: check the run length before alignment"))
    if not even_steps:
        issues.append(_issue(file, "time step", f"steps from {step_min.min():.4g} to {step_min.max():.4g} min, "
                             f"expected {expected_step_min} min", "flagged: interpolate onto an even grid before alignment"))
    if n_nan:
        issues.append(_issue(file, "missing values", f"{n_nan} NaN cells", "flagged: not filled"))

    for wl in wavelengths:
        signal = df[wl].to_numpy()  # unknown units
        n_negative = int((signal < 0).sum())
        run_at_max = longest_run_at_max(signal)
        summary[f"max_{wl}"] = signal.max()
        summary[f"min_{wl}"] = signal.min()
        summary[f"n_negative_{wl}"] = n_negative
        summary[f"run_at_max_{wl}"] = run_at_max
        if n_negative:
            issues.append(_issue(file, f"negative {wl}", f"{n_negative} of {len(signal)} points below 0",
                                 "kept: removed by baseline correction"))
        if run_at_max >= saturated_points:
            issues.append(_issue(file, f"saturation {wl}", f"maximum {signal.max()} held for {run_at_max} points",
                                 "flagged: peak area at this wavelength is a lower limit"))
    return summary, issues


def plot_raw_chromatograms(chromatograms, wavelengths, time_column="time_min",
                           y_tick_step=0.25, x_ticks_min=np.arange(10, 31, 2)):
    """One panel per species of the raw chromatogram(s), each trace scaled to its own highest point.

    chromatograms: species name -> DataFrame with `time_column` (min) and one column per wavelength.
    wavelengths: one channel name (e.g. "254 nm") or a list of them.
    y_tick_step: spacing of the A / A_max ticks (dimensionless).
    x_ticks_min: retention-time ticks (min), shared by all panels.
    Returns (fig, axes).
    """
    if isinstance(wavelengths, str):
        wavelengths = [wavelengths]  # allow a single channel, e.g. "254 nm"
    linestyles = {"220 nm": "-", "254 nm": "--"}  # solid for A220, dashed for A254, so the channels differ without color
    fig, axes = plt.subplots(len(chromatograms), 1, sharex=True, figsize=(8, 2 * len(chromatograms)))
    axes = np.atleast_1d(axes)
    for ax, (species, df) in zip(axes, chromatograms.items()):
        for wl in wavelengths:
            signal = df[wl].to_numpy()  # unknown units
            relative_signal = signal / signal.max()  # dimensionless; ratio to the highest point of this trace
            ax.plot(df[time_column], relative_signal, linestyle=linestyles[wl], color="black", linewidth=0.8,
                    label=f"A$_{{{wl[:3]}}}$")
        ax.axhline(0, color="gray", linewidth=0.5, linestyle=":")
        ax.set_ylabel("A / A$_{max}$")
        ax.yaxis.set_major_locator(ticker.MultipleLocator(y_tick_step))
        ax.set_title(species, fontsize=10, style="italic", loc="left")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[-1].set_xlabel("Retention time (min)")
    axes[-1].set_xticks(x_ticks_min)
    fig.suptitle(f"Raw RP-HPLC chromatograms at {' and '.join(wavelengths)}, each scaled to its highest point")
    fig.tight_layout()
    return fig, axes


# --- Kazandjian proteome reports (KA) -----------------------------------------


def infer_toxin_type(protein_id, toxin_types):
    """Toxin type named in a protein ID, or None.

    The ID is split at underscores and spaces; the type is returned only if
    exactly one token equals one of `toxin_types` (e.g. ">N.mossambica_..._PLA2" -> "PLA2").
    """
    tokens = set(re.split(r"[_\s]+", str(protein_id)))
    found = [t for t in toxin_types if t in tokens]
    return found[0] if len(found) == 1 else None


def load_proteome(path, sheet_suffix, expected_columns, toxin_types):
    """Read the alignment tab of one KA proteome report and clean it.

    Cleaning, each step recorded as an issue when it changes something:
    1. rows with no ID (blank rows and the total-% row) are dropped; the total
       stated in the file, if any, is kept for the % sum check;
    2. a blank "Toxin type" is filled from the toxin type named in the ID;
    3. whitespace-only "Subtype (BLAST)" cells are set to NaN.
    Returns (df, stated_total_percent or None, issues).
    """
    path = Path(path)
    issues = []
    sheets = [name for name in pd.ExcelFile(path).sheet_names if name.lower().endswith(sheet_suffix)]
    if len(sheets) != 1:
        raise ValueError(f"{path.name}: expected one tab ending in '{sheet_suffix}', found {sheets}")
    df = pd.read_excel(path, sheet_name=sheets[0])
    if list(df.columns) != list(expected_columns):
        issues.append(_issue(path.name, "columns", f"columns {list(df.columns)}, expected {list(expected_columns)}",
                             "flagged: later steps may fail"))

    # 1. rows with no ID
    no_id = df["ID"].isna() | (df["ID"].astype(str).str.strip() == "")
    stated_total = None
    if no_id.any():
        percent_in_no_id = df.loc[no_id, "%"].dropna()
        if len(percent_in_no_id) == 1:
            stated_total = float(percent_in_no_id.iloc[0])
        n_blank = int(no_id.sum()) - len(percent_in_no_id)
        found = f"{int(no_id.sum())} rows with no ID ({n_blank} blank"
        found += f", 1 total row = {stated_total:.3f} %)" if stated_total is not None else ")"
        issues.append(_issue(path.name, "rows with no ID", found, "fixed: dropped"))
        df = df.loc[~no_id].reset_index(drop=True)

    # 2. blank toxin type
    blank_type = df["Toxin type"].isna() | (df["Toxin type"].astype(str).str.strip() == "")
    if blank_type.any():
        inferred = df.loc[blank_type, "ID"].map(lambda pid: infer_toxin_type(pid, toxin_types))
        filled = inferred.dropna()
        df.loc[filled.index, "Toxin type"] = filled
        counts = ", ".join(f"{t} x{n}" for t, n in filled.value_counts().items())
        issues.append(_issue(path.name, "blank Toxin type", f"{int(blank_type.sum())} proteins",
                             f"fixed: filled from ID ({counts})" if len(filled) else "not fixed"))
        n_unresolved = int(inferred.isna().sum())
        if n_unresolved:
            issues.append(_issue(path.name, "blank Toxin type", f"{n_unresolved} IDs name no single known type",
                                 "flagged: left blank"))

    # cross-check of the fill rule: where the ID names a type, does it agree with the given type?
    named = df["ID"].map(lambda pid: infer_toxin_type(pid, toxin_types))
    disagree = named.notna() & (named != df["Toxin type"])
    if disagree.any():
        issues.append(_issue(path.name, "ID vs Toxin type", f"{int(disagree.sum())} IDs name a different type",
                             "flagged: Toxin type column kept"))

    # 3. whitespace-only subtype cells
    blank_text = df["Subtype (BLAST)"].astype("string").str.fullmatch(r"\s+").fillna(False).astype(bool)
    if blank_text.any():
        issues.append(_issue(path.name, "Subtype (BLAST)", f"{int(blank_text.sum())} whitespace-only cells",
                             "fixed: set to NaN"))
    df["Subtype (BLAST)"] = df["Subtype (BLAST)"].replace(r"^\s*$", np.nan, regex=True)
    return df, stated_total, issues


def check_proteome(df, file, stated_total, toxin_types, percent_sum_expected, percent_sum_tol):
    """Check one cleaned proteome table.

    Checks: % values present and positive, a sequence for every protein, only
    known toxin types, duplicate IDs, and the sum of % against the expected
    total (and against the total stated in the file, if it has one).
    Returns (summary dict, issues).
    """
    percent = pd.to_numeric(df["%"], errors="coerce")  # % abundance
    percent_sum = float(percent.sum())  # %
    summary = {
        "file": file,
        "n_proteins": len(df),
        "percent_sum": percent_sum,
        "stated_total": stated_total if stated_total is not None else np.nan,
        "n_types": int(df["Toxin type"].nunique()),
        "n_blank_subtype": int(df["Subtype (BLAST)"].isna().sum()),
    }
    issues = []
    n_bad_percent = int((percent.isna() | (percent <= 0)).sum())
    if n_bad_percent:
        issues.append(_issue(file, "% values", f"{n_bad_percent} missing or <= 0", "flagged"))
    if abs(percent_sum - percent_sum_expected) > percent_sum_tol:
        issues.append(_issue(file, "% sum", f"{percent_sum:.2f} %, outside {percent_sum_expected} +/- {percent_sum_tol} %",
                             "flagged: not renormalised"))
    if stated_total is not None and not np.isclose(percent_sum, stated_total):
        issues.append(_issue(file, "% sum vs stated total", f"sum {percent_sum:.4f} %, file states {stated_total:.4f} %",
                             "flagged"))
    n_no_sequence = int(df["Sequence"].isna().sum())
    if n_no_sequence:
        issues.append(_issue(file, "Sequence", f"{n_no_sequence} proteins with no sequence",
                             "flagged: no epsilon for these proteins"))
    unknown = sorted(set(df["Toxin type"].dropna()) - set(toxin_types))
    if unknown:
        issues.append(_issue(file, "Toxin type", f"types not in the parameter list: {unknown}", "flagged"))
    n_dup = int(df["ID"].duplicated().sum())
    if n_dup:
        issues.append(_issue(file, "duplicate ID", f"{n_dup} repeated IDs", "flagged"))
    return summary, issues


def percent_by_type(proteomes):
    """Table of summed % abundance per toxin type (columns) for each species (rows)."""
    return (pd.DataFrame({species: df.groupby("Toxin type")["%"].sum() for species, df in proteomes.items()})
            .T.fillna(0.0))


# --- Report ------------------------------------------------------------------


def loading_report(issues):
    """All issue records as one table, one row per issue, in file order."""
    return pd.DataFrame(issues, columns=["file", "check", "found", "action"])


def print_loading_report(report):
    """Print the issue table grouped by file: one line per issue, 'check: found -> action'."""
    if report.empty:
        print("No issues found on loading.")
        return
    width = report["check"].str.len().max()
    for file, rows in report.groupby("file", sort=False):
        print(file)
        for row in rows.itertuples():
            print(f"  {row.check:<{width}}  {row.found}  ->  {row.action}")


# =============================================================================
# Processing. Every function below is applied the same way to every species.
# Each one is passed the parameters it uses, by name, from the notebook's
# Parameters cell; plot styling is set inside the plot functions.
# =============================================================================

from collections import Counter

from scipy import special, stats
from scipy.optimize import least_squares, nnls
from scipy.signal import find_peaks, peak_widths, savgol_filter

SHOULDER_WAYS = ("mixed as PLA2", "mixed as non-PLA2")  # the two ways a PLA2 + other component is counted


# --- Sequences and extinction coefficients ------------------------------------------------


def check_sequences(df, file, residues, gap):
    """Clean and check the "Sequence" column of one proteome table (run after load_proteome).

    The alignment tab can hold the alignment gap character `gap`, which is not a residue: it is removed.
    A sequence with any other letter not in `residues` (e.g. Z, Glu or Gln) is left as it is and flagged,
    because no epsilon can be calculated for it. Returns (df, issues).
    """
    df = df.copy()
    issues = []
    seq = df["Sequence"].astype("string")
    has_gap = seq.str.contains(re.escape(gap), regex=True).fillna(False).astype(bool)
    if has_gap.any():
        n_gaps = int(seq[has_gap].str.count(re.escape(gap)).sum())
        types = ", ".join(f"{t} x{n}" for t, n in df.loc[has_gap, "Toxin type"].value_counts().items())
        issues.append(_issue(file, "Sequence gaps", f"{n_gaps} '{gap}' in {int(has_gap.sum())} sequences ({types})",
                             "fixed: removed (alignment gap, not a residue)"))
        df["Sequence"] = seq.str.replace(gap, "", regex=False)
    unknown = df["Sequence"].astype("string").str.contains(f"[^{''.join(residues)}]").fillna(False).astype(bool)
    if unknown.any():
        letters = sorted({c for sq in df.loc[unknown, "Sequence"] for c in sq if c not in residues})
        types = ", ".join(f"{t} x{n}" for t, n in df.loc[unknown, "Toxin type"].value_counts().items())
        issues.append(_issue(file, "Sequence letters", f"{int(unknown.sum())} sequences with {letters} ({types}, "
                             f"{df.loc[unknown, '%'].sum():.4f} %)", "flagged: no epsilon; left out of the class averages"))
    return df, issues


def epsilon_214(sequence, peptide_bond, side_chain, pro_n_terminus):
    """Molar absorptivity at 214 nm (M^-1 cm^-1) from a sequence, eq 2 of Kuipers & Gruppen (2007): `peptide_bond`
    for each of the n - 1 bonds, plus each residue's value in `side_chain`, with `pro_n_terminus` for a proline in
    position 1."""
    residues = sum(side_chain[aa] for aa in sequence[1:])  # M^-1 cm^-1
    first = pro_n_terminus if sequence[0] == "P" else side_chain[sequence[0]]  # M^-1 cm^-1
    return (len(sequence) - 1) * peptide_bond + first + residues  # M^-1 cm^-1


def proteome_epsilons(proteome, peptide_bond, side_chain, pro_n_terminus):
    """The proteome table with length_aa and epsilon_214 (M^-1 cm^-1) added. A sequence with a letter that has no
    value in `side_chain` gets epsilon NaN (check_sequences flags these on loading)."""
    out = proteome.copy()
    known = ~out["Sequence"].str.contains(f"[^{''.join(side_chain)}]")
    out["length_aa"] = out["Sequence"].str.len()  # residues
    out["epsilon_214"] = [epsilon_214(sq, peptide_bond, side_chain, pro_n_terminus) if ok else np.nan
                          for sq, ok in zip(out["Sequence"], known)]  # M^-1 cm^-1
    return out


def weighted_epsilon(table, toxin_types):
    """Abundance-weighted mean epsilon_214 (M^-1 cm^-1) of the proteins whose "Toxin type" is in toxin_types
    (proteins with no epsilon are left out)."""
    rows = table[table["Toxin type"].isin(toxin_types) & table["epsilon_214"].notna()]
    return np.average(rows["epsilon_214"], weights=rows["%"])


def class_epsilons(proteome, peptide_bond, side_chain, pro_n_terminus, pla2_class, non_pla2_class):
    """Epsilon_214 of every protein, and per class (PLA2, non-PLA2): number of proteins, abundance %, weighted and
    unweighted epsilon_214, and weighted length. Also the epsilon ratio, the length ratio, and the ratio with every
    non-PLA2 type counted. Returns a dict."""
    proteome_eps = proteome_epsilons(proteome, peptide_bond, side_chain, pro_n_terminus)
    table = {}
    for label, toxin_types in [("PLA2", [pla2_class]), ("non-PLA2", list(non_pla2_class))]:
        rows = proteome_eps[proteome_eps["Toxin type"].isin(toxin_types)]
        table[label] = {
            "n proteins": len(rows),
            "abundance %": rows["%"].sum(),
            "weighted epsilon_214": weighted_epsilon(proteome_eps, toxin_types),  # M^-1 cm^-1
            "unweighted epsilon_214": rows["epsilon_214"].mean(),  # M^-1 cm^-1
            "weighted length_aa": np.average(rows["length_aa"], weights=rows["%"]),  # residues
        }
    table = pd.DataFrame(table).T
    all_other = [t for t in proteome_eps["Toxin type"].dropna().unique() if t != pla2_class]
    eps_pla2 = table.loc["PLA2", "weighted epsilon_214"]
    return {
        "proteome_eps": proteome_eps, "table": table,
        "epsilon_ratio": eps_pla2 / table.loc["non-PLA2", "weighted epsilon_214"],
        "length_ratio": table.loc["PLA2", "weighted length_aa"] / table.loc["non-PLA2", "weighted length_aa"],
        "epsilon_ratio_all_other": eps_pla2 / weighted_epsilon(proteome_eps, all_other),
        "all_other_types": all_other,
    }


def class_percent(proteome, toxin_type):
    """Summed % abundance of one toxin type in a proteome table."""
    return float(proteome.loc[proteome["Toxin type"] == toxin_type, "%"].sum())


# --- Peak detection ---------------------------------------------------------------


def protein_mask(time_min, window_min):
    """True where window_min[0] <= time <= window_min[1] (min)."""
    return (time_min >= window_min[0]) & (time_min <= window_min[1])


def find_candidates(time_min, signal, region_min, sg_window_points, sg_polyorder):
    """Every local maximum of the trace and every curvature minimum (a local maximum of minus the Savitzky-Golay
    smoothed 2nd derivative, which also finds shoulders), with no prominence threshold.

    rel_prominence is the prominence as a fraction of that trace's largest value inside region_min (min):
    a local maximum is scaled by the largest signal, a curvature minimum by the largest -2nd derivative.
    Returns a DataFrame: time_min, kind, rel_prominence.
    """
    in_region = protein_mask(time_min, region_min)
    neg_curv = -savgol_filter(signal, sg_window_points, sg_polyorder, deriv=2)  # signal units per point^2
    tables = []
    for kind, trace in [("local maximum", signal), ("curvature minimum", neg_curv)]:
        idx, props = find_peaks(trace, prominence=0)
        tables.append(pd.DataFrame({
            "time_min": time_min[idx],  # min
            "kind": kind,
            "rel_prominence": props["prominences"] / trace[in_region].max(),  # dimensionless
        }))
    return pd.concat(tables, ignore_index=True)


def threshold_sensitivity(candidates, window_min, thresholds):
    """Number of local maxima and curvature minima inside window_min (min) kept at each prominence threshold."""
    inside = candidates[protein_mask(candidates["time_min"].to_numpy(), window_min)]
    kinds = ["local maximum", "curvature minimum"]
    return pd.DataFrame({
        f"{t:.1%}": inside[inside["rel_prominence"] >= t].groupby("kind").size().reindex(kinds, fill_value=0)
        for t in thresholds
    })


def fraction_table(retention_times, fraction_width_min):
    """One row per fraction-table fraction: start (min), end (min), and the toxin types listed in it."""
    toxins_at_rt = {}
    for fraction_time_min, toxin in retention_times:
        toxins_at_rt.setdefault(fraction_time_min, set()).add(toxin)
    return pd.DataFrame([{"start_min": rt, "end_min": rt + fraction_width_min, "toxins": " + ".join(sorted(tox))}
                         for rt, tox in sorted(toxins_at_rt.items())])


def in_fraction(t_min, start_min, fraction_width_min, tolerance_min):
    """True if t_min (min) lies in the fraction that starts at start_min (start to start + one fraction width)."""
    return (t_min >= start_min - tolerance_min) & (t_min <= start_min + fraction_width_min + tolerance_min)


def match_pla2_fractions(species, candidates, retention_times, min_prominence, fraction_width_min, tolerance_min):
    """One row per fraction-table fraction that holds a PLA2: the UV feature inside the fraction, its shape, and the
    other toxin types in the same fraction. Features below min_prominence are ignored.

    A local maximum is preferred over a shoulder; if neither is inside the fraction, the nearest feature is
    reported as "no match within fraction".
    """
    kept = candidates[candidates["rel_prominence"] >= min_prominence]
    peak_times = kept.loc[kept["kind"] == "local maximum", "time_min"].to_numpy()  # min
    curv_times = kept.loc[kept["kind"] == "curvature minimum", "time_min"].to_numpy()  # min

    # the fraction table lists each isoform separately, but isoforms in one 0.1 min fraction are one chromatogram peak
    toxins_at_rt = {}
    for fraction_time_min, toxin in retention_times:
        toxins_at_rt.setdefault(fraction_time_min, []).append(toxin)

    rows = []
    for fraction_time_min, toxins in toxins_at_rt.items():
        if "PLA2" not in toxins:
            continue  # only fractions that contain a PLA2 are reported
        frac_start = fraction_time_min - tolerance_min  # min
        frac_end = fraction_time_min + fraction_width_min + tolerance_min  # min
        frac_mid = fraction_time_min + fraction_width_min / 2  # min
        apex_in = peak_times[(peak_times >= frac_start) & (peak_times <= frac_end)]  # min
        curv_in = curv_times[(curv_times >= frac_start) & (curv_times <= frac_end)]  # min
        if apex_in.size:
            center_min, shape = apex_in[np.argmin(np.abs(apex_in - frac_mid))], "local maximum"
        elif curv_in.size:
            center_min, shape = curv_in[np.argmin(np.abs(curv_in - frac_mid))], "shoulder"
        else:
            all_features = np.concatenate([peak_times, curv_times])  # min
            center_min = all_features[np.argmin(np.abs(all_features - frac_mid))]
            shape = "no match within fraction"
        counts = Counter(t for t in toxins if t != "PLA2")  # the other toxins in the same fraction
        rows.append({
            "species": species,
            "reported fraction time (min)": fraction_time_min,
            "nearest chromatogram peak center (min)": round(center_min, 3),
            "peak shape": shape,
            "co-eluting toxin type": ", ".join(f"{t} x{n}" if n > 1 else t for t, n in sorted(counts.items())) or "none",
        })
    return pd.DataFrame(rows, columns=["species", "reported fraction time (min)", "nearest chromatogram peak center (min)",
                                       "peak shape", "co-eluting toxin type"])


def summarize_screen(rt_check, candidates_by_species, retention_times, protein_region_min, min_prominence):
    """One row per species: number of PLA2 fractions, their peak shapes, how many share their fraction with another
    toxin, how many fraction-table fractions hold no PLA2, and how many peak tops the protein region holds.
    retention_times and protein_region_min are dicts keyed by species."""
    rows = {}
    for species, candidates in candidates_by_species.items():
        pla2 = rt_check[rt_check["species"] == species]
        shapes = pla2["peak shape"].value_counts()
        fractions = {}
        for fraction_time_min, toxin in retention_times[species]:
            fractions.setdefault(fraction_time_min, set()).add(toxin)
        tops = candidates[(candidates["kind"] == "local maximum") & (candidates["rel_prominence"] >= min_prominence)]
        rows[species] = {
            "PLA2 fractions": len(pla2),
            "as local maximum": int(shapes.get("local maximum", 0)),
            "as shoulder": int(shapes.get("shoulder", 0)),
            "no match": int(shapes.get("no match within fraction", 0)),
            "PLA2 shares fraction": int((pla2["co-eluting toxin type"] != "none").sum()),
            "non-PLA2 fractions": sum("PLA2" not in toxins for toxins in fractions.values()),
            "chromatogram peak tops in region": int(protein_mask(tops["time_min"].to_numpy(), protein_region_min[species]).sum()),
        }
    return pd.DataFrame(rows).T


def uv_features(candidates, window_min, min_prominence, feature_merge_min):
    """UV features in window_min (min) kept at min_prominence: every local maximum, and every curvature minimum not
    within feature_merge_min (min) of a local maximum. Returns a DataFrame: center_min, shape."""
    kept = candidates[(candidates["rel_prominence"] >= min_prominence)
                      & protein_mask(candidates["time_min"].to_numpy(), window_min)]
    maxima = kept.loc[kept["kind"] == "local maximum", "time_min"].to_numpy()  # min
    curv = kept.loc[kept["kind"] == "curvature minimum", "time_min"].to_numpy()  # min
    shoulders = [t for t in curv if maxima.size == 0 or np.abs(maxima - t).min() > feature_merge_min]
    features = pd.DataFrame({"center_min": np.concatenate([maxima, shoulders]),
                             "shape": ["local maximum"] * maxima.size + ["shoulder"] * len(shoulders)})
    return features.sort_values("center_min", ignore_index=True)


def identify_pla2(species, time_min, signal, time_offset_min, retention_times, region_min, fit_window_min,
                  min_prominence, sg_window_points, sg_polyorder, feature_merge_min, fraction_width_min, tolerance_min):
    """PLA2 identification and UV features on one baseline-corrected trace, after the time offset is applied.

    time_offset_min (min) is subtracted from the UV times to put them on the fraction-table axis. Returns a dict:
    offset_min, time_min (aligned), candidates, pla2_matches, features (each with the fraction it falls in).
    """
    time_aligned = time_min - time_offset_min  # min
    candidates = find_candidates(time_aligned, signal, region_min, sg_window_points, sg_polyorder)
    pla2_matches = match_pla2_fractions(species, candidates, retention_times, min_prominence, fraction_width_min, tolerance_min)
    features = uv_features(candidates, fit_window_min, min_prominence, feature_merge_min)
    fractions = fraction_table(retention_times, fraction_width_min)
    features["fraction"] = [", ".join(f"{r.start_min:.1f} ({r.toxins})" for r in fractions[in_fraction(c, fractions["start_min"], fraction_width_min, tolerance_min)].itertuples())
                            or "none" for c in features["center_min"]]
    return {"offset_min": time_offset_min, "time_min": time_aligned, "fit_window_min": fit_window_min, "candidates": candidates,
            "pla2_matches": pla2_matches, "features": features}


# --- Baseline correction -----------------------------------------------------------


def fit_baseline(time_min, signal, order, exclude_min):
    """Polynomial of the given order through the anchors (every point outside exclude_min, min), evaluated at every
    time (session 11 method). Returns the baseline (signal units) and the anchor mask."""
    anchors = ~protein_mask(time_min, exclude_min)
    coeffs = np.polyfit(time_min[anchors], signal[anchors], order)
    return np.polyval(coeffs, time_min), anchors


def baseline_checks(time_min, signal, baseline, anchors, exclude_min, order, noise_segment_min, holdout_min,
                    neg_tol_sigma, step_min, sg_window_points, sg_polyorder, min_prominence):
    """Checks of one fitted baseline of the given order (signal units unless stated).

    noise_sd: short-term noise, sd about a straight line in each noise_segment_min stretch of anchors, pooled,
        from the raw signal so it does not depend on the baseline (the exported trace is smoothed, so first
        differences would miss most of the noise);
    max_abs_anchor_resid, at_min, rms_anchor_resid, rms_over_noise: the corrected trace in the anchors;
    edge_holdout_rms: rms misfit of the anchors within holdout_min of exclude_min when they are left out of the fit;
    longest_run_min: longest stretch of the smoothed anchor residual with one sign (a bow if minutes long);
    lowest_valley_sd: lowest corrected valley (prominence >= min_prominence of the largest corrected value) inside
        exclude_min, in noise sd; valley_ok if above -neg_tol_sigma.
    """
    corrected = signal - baseline
    segment_resid = []
    for side in (time_min < exclude_min[0], time_min > exclude_min[1]):
        for start in np.arange(time_min[side].min(), time_min[side].max(), noise_segment_min):
            seg = side & (time_min >= start) & (time_min < start + noise_segment_min)
            if seg.sum() < noise_segment_min / step_min / 2:
                continue  # a short last stretch has too few points for a fair line fit
            segment_resid.append(signal[seg] - np.polyval(np.polyfit(time_min[seg], signal[seg], 1), time_min[seg]))
    noise_sd = np.std(np.concatenate(segment_resid))
    wide_min = (exclude_min[0] - holdout_min, exclude_min[1] + holdout_min)  # min
    held_out_fit, _ = fit_baseline(time_min, signal, order, wide_min)
    held_out = anchors & protein_mask(time_min, wide_min)
    resid, t_anchor = corrected[anchors], time_min[anchors]
    smooth_sign = np.sign(savgol_filter(corrected, sg_window_points, sg_polyorder)[anchors])
    jumps_gap = np.diff(np.flatnonzero(anchors)) > 1  # neighbouring anchors on either side of the excluded stretch
    breaks = np.flatnonzero((np.diff(smooth_sign) != 0) | jumps_gap) + 1
    runs = np.split(np.arange(resid.size), breaks)
    longest = max(runs, key=len)
    inside = protein_mask(time_min, exclude_min)
    valley_idx, _ = find_peaks(-corrected[inside], prominence=min_prominence * corrected[inside].max())
    lowest_valley = corrected[inside][valley_idx].min() if valley_idx.size else np.nan
    return {
        "noise_sd": noise_sd,
        "max_abs_anchor_resid": np.abs(resid).max(),
        "at_min": t_anchor[np.abs(resid).argmax()],
        "rms_anchor_resid": np.sqrt(np.mean(resid ** 2)),
        "rms_over_noise": np.sqrt(np.mean(resid ** 2)) / noise_sd,
        "edge_holdout_rms": np.sqrt(np.mean((signal - held_out_fit)[held_out] ** 2)),
        "longest_run_min": t_anchor[longest[-1]] - t_anchor[longest[0]],
        "lowest_valley_sd": lowest_valley / noise_sd,
        "valley_ok": bool(lowest_valley >= -neg_tol_sigma * noise_sd),
    }


def correct_baseline(chromatogram, wavelengths, exclude_min, orders, chosen_order, noise_segment_min, holdout_min,
                     neg_tol_sigma, step_min, sg_window_points, sg_polyorder, min_prominence):
    """Baseline correction of one chromatogram.

    A polynomial of every order in `orders` is fitted through the anchors (outside exclude_min, min) at each
    wavelength and checked with baseline_checks; the order in chosen_order ({wavelength: order}) is subtracted.
    The total corrected area in exclude_min is given for the chosen order and the next lower one.
    Returns a dict: exclude_min, order, time_min, raw, baselines, table, signals (corrected), noise_sd,
    anchor_rms, area.
    """
    time_min = chromatogram["time_min"].to_numpy()  # min
    raw = {wl: chromatogram[wl].to_numpy() for wl in wavelengths}  # signal units
    baselines, rows = {}, []
    for wl, signal in raw.items():
        for k in orders:
            baseline, anchors = fit_baseline(time_min, signal, k, exclude_min)
            baselines[(wl, k)] = baseline
            rows.append({"wavelength": wl, "order": k, **baseline_checks(
                time_min, signal, baseline, anchors, exclude_min, k, noise_segment_min, holdout_min, neg_tol_sigma,
                step_min, sg_window_points, sg_polyorder, min_prominence)})
    table = pd.DataFrame(rows).set_index(["wavelength", "order"])
    signals = {wl: raw[wl] - baselines[(wl, chosen_order[wl])] for wl in wavelengths}  # baseline-corrected
    in_excl = protein_mask(time_min, exclude_min)
    area = {}
    for wl in wavelengths:
        a = np.trapezoid(signals[wl][in_excl], time_min[in_excl])  # signal units x min
        lower = chosen_order[wl] - 1
        a_lower = (np.trapezoid((raw[wl] - baselines[(wl, lower)])[in_excl], time_min[in_excl])
                   if (wl, lower) in baselines else np.nan)
        area[wl] = {"order": chosen_order[wl], "area": a, "area one order lower": a_lower, "change (%)": 100 * (a_lower - a) / a}
    return {
        "exclude_min": exclude_min, "order": dict(chosen_order), "time_min": time_min, "raw": raw,
        "baselines": baselines, "table": table, "signals": signals,
        "noise_sd": {wl: table.loc[(wl, chosen_order[wl]), "noise_sd"] for wl in wavelengths},
        "anchor_rms": {wl: table.loc[(wl, chosen_order[wl]), "rms_anchor_resid"] for wl in wavelengths},
        "area": pd.DataFrame(area),
    }


def lower_order_signals(baseline_result):
    """The corrected traces with the baseline one order lower than chosen at every wavelength, or None if the
    lower order was not fitted."""
    out = {}
    for wl, k in baseline_result["order"].items():
        if (wl, k - 1) not in baseline_result["baselines"]:
            return None
        out[wl] = baseline_result["raw"][wl] - baseline_result["baselines"][(wl, k - 1)]
    return out


def order_by_holdout_rule(table, wavelength):
    """The lowest order after which no higher order lowers the edge-holdout rms by more than one noise sd.

    table: baseline_checks rows indexed by (wavelength, order). Used by qc_report as a check on the chosen
    order; it does not set the order.
    """
    rows = table.loc[wavelength]
    noise_sd = rows["noise_sd"].iloc[0]
    for order in rows.index:
        higher = rows.loc[rows.index > order, "edge_holdout_rms"]
        if higher.empty or (rows.loc[order, "edge_holdout_rms"] - higher).max() < noise_sd:
            return int(order)


# --- Time-offset check -----------------------------------------------------------------


def pair_after_offset(peaks_min, fraction_starts_min, offsets, fraction_width_min, search_min):
    """Shift the UV peak tops by each offset, then pair each shifted top with the fraction whose middle is nearest,
    within search_min. Returns, for every offset (rows) and peak (columns), the shifted time minus the paired
    fraction start (min); NaN if the top is unpaired or shares its fraction with another top."""
    shifted = peaks_min[None, :] - np.atleast_1d(offsets)[:, None]  # min
    mids = fraction_starts_min + fraction_width_min / 2  # min
    nearest = np.abs(shifted[:, :, None] - mids[None, None, :]).argmin(axis=2)
    paired = np.abs(shifted - mids[nearest]) <= search_min
    # a fraction claimed by two shifted tops can't say which top is its own, so both are dropped
    claims = (nearest[:, :, None] == np.arange(mids.size)[None, None, :]) & paired[:, :, None]
    shared = np.take_along_axis(claims.sum(axis=1), nearest, axis=1) > 1
    return np.where(paired & ~shared, shifted - fraction_starts_min[nearest], np.nan)


def count_inside(residuals_min, fraction_width_min, tolerance_min):
    """Number of paired tops inside their fraction (0 to +one fraction width after its start), for every offset."""
    with np.errstate(invalid="ignore"):
        return ((residuals_min >= -tolerance_min) & (residuals_min <= fraction_width_min + tolerance_min)).sum(axis=1)


def offset_check(time_min, signal, retention_times, region_min, anchor_min_prominence, search_min, scan_min, step_min,
                 fraction_width_min, tolerance_min, n_shuffles, rng):
    """Test for a time offset between the fraction table and one UV trace.

    Large peak tops (prominence >= anchor_min_prominence of the largest value in region_min) are shifted by each
    offset in scan_min (one step_min apart) and paired with fractions; the best offset is the middle of the widest
    run of offsets that share the highest count inside a fraction. n_shuffles random fraction sets on the same grid
    (drawn from rng) give the chance of a count this high, and KS tests compare the spread across the fraction
    with an even spread. Returns a dict.
    """
    offsets_min = np.arange(scan_min[0], scan_min[1] + step_min / 2, step_min)  # min
    pair = lambda peaks, starts, offsets: pair_after_offset(peaks, starts, offsets, fraction_width_min, search_min)
    inside = lambda resid: count_inside(resid, fraction_width_min, tolerance_min)
    in_region = protein_mask(time_min, region_min)
    peak_idx, peak_props = find_peaks(signal, prominence=anchor_min_prominence * signal[in_region].max())
    in_region_peak = in_region[peak_idx]
    peaks_min = time_min[peak_idx][in_region_peak]  # min
    peak_rel_prom = peak_props["prominences"][in_region_peak] / signal[in_region].max()  # dimensionless
    starts_min = np.array(sorted({rt for rt, _ in retention_times}))  # min

    n_inside = inside(pair(peaks_min, starts_min, offsets_min))
    best = np.flatnonzero(n_inside == n_inside.max())
    best_runs = np.split(offsets_min[best], np.flatnonzero(np.diff(best) > 1) + 1)
    best_run = min(best_runs, key=lambda run: (-run.size, abs(run.mean())))  # widest run; if tied, nearest zero
    best_offset_min = round(float(best_run.mean()), 3)  # min

    resid0 = pair(peaks_min, starts_min, 0.0)[0]  # min, per peak
    resid_best = pair(peaks_min, starts_min, best_offset_min)[0]  # min, per peak
    peak_table = pd.DataFrame({
        "peak_min": peaks_min,
        "rel_prominence": peak_rel_prom.round(3),
        "start_no_offset_min": (peaks_min - resid0).round(3),
        "minus_start_no_offset_min": resid0.round(3),
        "start_best_offset_min": (peaks_min - best_offset_min - resid_best).round(3),
        "minus_start_best_offset_min": resid_best.round(3),
    })

    grid_starts_min = np.round(np.arange(region_min[0], region_min[1], fraction_width_min), 3)  # min
    null_counts = np.zeros((n_shuffles, offsets_min.size))
    for k in range(n_shuffles):
        fake_starts = np.sort(rng.choice(grid_starts_min, size=starts_min.size, replace=False))  # min
        null_counts[k] = inside(pair(peaks_min, fake_starts, offsets_min))

    resid = resid0[~np.isnan(resid0)]
    resid_shifted = resid_best[~np.isnan(resid_best)]
    return {
        "offsets_min": offsets_min, "peaks_min": peaks_min, "n_inside": n_inside,
        "n_inside_no_offset": int(n_inside[np.argmin(np.abs(offsets_min))]),
        "best_runs": best_runs, "best_run": best_run, "best_offset_min": best_offset_min,
        "plateau_min": (round(float(best_run.min()), 3), round(float(best_run.max()), 3)),
        "resid0": resid0, "resid_best": resid_best, "resid": resid, "resid_shifted": resid_shifted,
        "peak_table": peak_table, "null_counts": null_counts,
        "p_chance": float(np.mean(null_counts.max(axis=1) >= n_inside.max())),
        "ks_before": stats.kstest(resid, "uniform", args=(0, fraction_width_min)),
        "ks_after": stats.kstest(resid_shifted, "uniform", args=(0, fraction_width_min)),
    }


# --- Peak fitting ------------------------------------------------------------------------

# EMG peak top relative to its Gaussian centre, in units of sigma, as a function of K = tau / sigma. Tabulated once
# so the fit can place each EMG by its peak top (what a UV feature measures) rather than its Gaussian centre.
EMG_K_GRID = np.logspace(-4, 2, 400)  # dimensionless tau / sigma; numerical grid, not a scientific choice
_x = np.linspace(-3, 103, 200001)  # sigma units; wide enough for the largest K
EMG_MODE_OFFSET = np.array([_x[np.argmax(stats.exponnorm.pdf(_x[_x < k + 3], K=k))] for k in EMG_K_GRID])  # sigma units
del _x


def emg_mu(apex, sigma, tau):
    """Gaussian centre mu (min) of an EMG whose top is at apex (min)."""
    return apex - sigma * np.interp(np.log(tau / sigma), np.log(EMG_K_GRID), EMG_MODE_OFFSET)


def peak_curve(time_min, area, apex, sigma, tau=None):
    """One peak with the given area (signal units x min), top at apex (min) and Gaussian width sigma (min).
    With tau (min) it is an exponentially modified Gaussian (EMG); without, a Gaussian."""
    # The pdfs are written out rather than called through scipy.stats: the fit evaluates them ~10^5 times, and the
    # scipy.stats call overhead made one EMG fit take up to 90 s. Same functions (agree to ~1e-15).
    if tau is None:
        z = (time_min - apex) / sigma
        return area * np.exp(-z ** 2 / 2) / (sigma * np.sqrt(2 * np.pi))
    k = tau / sigma
    z = (time_min - emg_mu(apex, sigma, tau)) / sigma
    u = -(z - 1 / k) / np.sqrt(2)
    # exponnorm pdf = exp(1/(2K^2) - z/K) erfc(u) / (2K). For u >= 0 it is written as exp(-z^2/2) erfcx(u), for u < 0
    # as is; each form stays finite on its own side, so neither overflows (as in scipy's own implementation)
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        pdf = np.where(u >= 0, np.exp(-z ** 2 / 2) * special.erfcx(np.maximum(u, 0)),
                       np.exp(0.5 / k ** 2 - z / k) * special.erfc(np.minimum(u, 0)))
    return area * pdf / (2 * k * sigma)


def n_params(shape):
    """Parameters per component: area, apex, sigma (+ tau for EMG)."""
    return 4 if shape == "emg" else 3


def make_components(features, time_min, signal, center_tol_min, sigma_start_min, sigma_bounds_min, step_min):
    """One fit component per UV feature, centre allowed +/- center_tol_min. Starting sigma: from the half-height
    width for a local maximum of this trace (within sigma_bounds_min), sigma_start_min otherwise."""
    comps = []
    for _, f in features.iterrows():
        k = np.argmin(np.abs(time_min - f["center_min"]))
        sigma0 = sigma_start_min  # min
        if f["shape"] == "local maximum" and 0 < k < signal.size - 1 and signal[k] >= max(signal[k - 1], signal[k + 1]):
            fwhm_points = peak_widths(signal, [k], rel_height=0.5)[0][0]  # points
            sigma0 = np.clip(fwhm_points * step_min / 2.355, *sigma_bounds_min)  # min; FWHM = 2.355 sigma
        comps.append({"label": f"{f['center_min']:.3f}", "source": f"UV {f['shape']}", "center_min": f["center_min"],
                      "mu_bounds": (f["center_min"] - center_tol_min, f["center_min"] + center_tol_min),
                      "sigma0": sigma0, "height0": max(signal[k], 0.0)})
    return comps


def candidate_component(start_min, time_min, signal, fraction_width_min, sigma_start_min, height_start):
    """A fraction-table candidate: centre held inside its fraction (start to start + one fraction width), starting
    at height_start x the trace at the fraction middle, so it has to earn its area from the residual."""
    mid = start_min + fraction_width_min / 2  # min
    k = np.argmin(np.abs(time_min - mid))
    return {"label": f"frac {start_min:.1f}", "source": "fraction table", "center_min": mid,
            "mu_bounds": (start_min, start_min + fraction_width_min), "sigma0": sigma_start_min,
            "height0": height_start * max(signal[k], 0.0)}


def fit_cluster(time_min, signal, window_min, comps, shape, sigma_bounds_min, tau_bounds_min, tau_start_min,
                bound_tol, max_nfev, start=None):
    """Least-squares fit of a sum of peaks (shape 'gaussian' or 'emg') to signal inside window_min (min).

    start: optional {label: parameter array} to start some components from an earlier fit.
    Returns a dict with the parameter table, the model and residual in the window, and which parameters end
    within bound_tol (fraction of the bound range) of a bound. tau at its lower bound is the Gaussian limit (no
    tail) and is not flagged.
    """
    in_win = protein_mask(time_min, window_min)
    t, y = time_min[in_win], signal[in_win]
    scale = np.abs(y).max()  # fit in units of the window's largest value so all parameters are of order 1
    npar = n_params(shape)
    p0, lo, hi = [], [], []
    for c in comps:
        area0 = c["height0"] / scale * c["sigma0"] * np.sqrt(2 * np.pi)  # Gaussian area = height x sigma x sqrt(2 pi)
        guess = [area0, c["center_min"], c["sigma0"]] + ([tau_start_min] if shape == "emg" else [])
        if start is not None and c["label"] in start:
            guess = list(start[c["label"]][:npar])
            guess[0] /= scale
        lo_c = [0.0, c["mu_bounds"][0], sigma_bounds_min[0]] + ([tau_bounds_min[0]] if shape == "emg" else [])
        hi_c = [np.inf, c["mu_bounds"][1], sigma_bounds_min[1]] + ([tau_bounds_min[1]] if shape == "emg" else [])
        p0 += list(np.clip(guess, np.array(lo_c) + 1e-9, np.array(hi_c) - 1e-9))
        lo += lo_c
        hi += hi_c
    p0, lo, hi = np.array(p0), np.array(lo), np.array(hi)

    def model(par, tt):
        return sum(peak_curve(tt, *par[i * npar:(i + 1) * npar]) for i in range(len(comps)))

    fit = least_squares(lambda par: model(par, t) - y / scale, p0, bounds=(lo, hi), x_scale="jac", max_nfev=max_nfev)
    par = fit.x.reshape(len(comps), npar)
    par[:, 0] *= scale  # area back in signal units x min
    names = ["area", "apex_min", "sigma_min", "tau_min"][:npar]
    params = pd.DataFrame(par, columns=names)
    params.insert(0, "label", [c["label"] for c in comps])
    params.insert(1, "source", [c["source"] for c in comps])
    params.insert(2, "center_min", [c["center_min"] for c in comps])
    lo_r, hi_r, x_r = lo.reshape(len(comps), npar), hi.reshape(len(comps), npar), fit.x.reshape(len(comps), npar)
    span = np.where(np.isfinite(hi_r), hi_r - lo_r, 1.0)
    at_bound = (x_r - lo_r < bound_tol * span) | (np.isfinite(hi_r) & (hi_r - x_r < bound_tol * span))
    if shape == "emg":
        at_bound[:, 3] &= hi_r[:, 3] - x_r[:, 3] < bound_tol * span[:, 3]
    params["at_bound"] = [", ".join(n for n, b in zip(names, row) if b) for row in at_bound]
    curves = np.array([peak_curve(time_min, *row) for row in par])  # each component at every time
    params["height"] = curves.max(axis=1)
    model_win = curves[:, in_win].sum(axis=0)
    return {"params": params, "shape": shape, "window_min": window_min, "curves": curves, "in_win": in_win,
            "t": t, "y": y, "model": model_win, "resid": y - model_win, "rms": np.sqrt(np.mean((y - model_win) ** 2)),
            "success": fit.status > 0, "nfev": int(fit.nfev), "start": {lab: row for lab, row in zip(params["label"], par)}}


def local_rms(fit, window_min):
    """rms of the fit residual inside window_min (min)."""
    m = protein_mask(fit["t"], window_min)
    return np.sqrt(np.mean(fit["resid"][m] ** 2))


def assign_toxins(params, retention_times, fraction_width_min, tolerance_min, fallback_window_min):
    """Toxin types of the fraction(s) each component's fitted centre (apex_min) sits in.

    A component matches a fraction if its fitted centre is in start to start + fraction_width_min. A fraction that
    no component matches is retried with the wider window start + fallback_window_min[0] to start +
    fallback_window_min[1] (min), and each unclaimed component (one no fraction matched in the regular window) whose
    centre is in it gets that fraction's toxins; a component already matched is never reassigned. Class: 'PLA2'
    (only PLA2 listed), 'PLA2 + other' (PLA2 and another type), 'non-PLA2' (other toxins only) or 'unidentified' (no
    fraction; counted as non-PLA2). match: 'fraction', 'expanded' (matched only through the wider window) or 'none'."""
    fractions = fraction_table(retention_times, fraction_width_min)
    centers = params["apex_min"].to_numpy()  # min; fitted peak centre
    hits = [[j for j, start in enumerate(fractions["start_min"]) if in_fraction(c, start, fraction_width_min, tolerance_min)]
            for c in centers]
    match = ["fraction" if h else "none" for h in hits]
    matched = {j for h in hits for j in h}
    unclaimed = [not h for h in hits]  # matched by no fraction in the regular window
    for j, start in enumerate(fractions["start_min"]):
        if j in matched:
            continue
        lo, hi = start + fallback_window_min[0] - tolerance_min, start + fallback_window_min[1] + tolerance_min
        for i, c in enumerate(centers):
            if unclaimed[i] and lo <= c <= hi:
                hits[i].append(j)
                match[i] = "expanded"
    toxins, classes = [], []
    for h in hits:
        types = sorted({t for j in h for t in fractions["toxins"].iloc[j].split(" + ")})
        tox = " + ".join(types) if types else "none listed"
        toxins.append(tox)
        has_pla2 = "PLA2" in types
        others = any(t != "PLA2" for t in types)
        classes.append("PLA2 + other" if has_pla2 and others else "PLA2" if has_pla2 else "non-PLA2" if types else "unidentified")
    out = params.copy()
    out["toxins"], out["class"], out["match"] = toxins, classes, match
    return out


def fit_shared_shape(time_min, signal, fit):
    """Areas of every component in another channel with apex, sigma (and tau) fixed from fit: non-negative linear
    least squares over the same window. Returns the areas (signal units x min) and each component at every time."""
    npar = n_params(fit["shape"])
    cols = ["area", "apex_min", "sigma_min", "tau_min"][:npar]
    unit = np.array([peak_curve(time_min, 1.0, *row[1:npar]) for row in fit["params"][cols].to_numpy()])
    areas, _ = nnls(unit[:, fit["in_win"]].T, signal[fit["in_win"]])
    return areas, unit * areas[:, None]


def pla2_areas(assigned, areas):
    """PLA2 area with mixed PLA2 + other components counted as PLA2 and as non-PLA2."""
    cls = assigned["class"].to_numpy()
    return {"PLA2 area (mixed as PLA2)": areas[(cls == "PLA2") | (cls == "PLA2 + other")].sum(),
            "PLA2 area (mixed as non-PLA2)": areas[cls == "PLA2"].sum()}


def integrate_species(time_min, signals, features, shape, noise_sd, retention_times, region_min, fit_window_min,
                      integration_window_min, fraction_width_min, tolerance_min, step_min, min_prominence, center_tol_min,
                      sigma_bounds_min, sigma_start_min, tau_bounds_min, tau_start_min, bound_tol, max_nfev,
                      candidate_height_start, candidate_local_margin_min, candidate_min_drop_sd, fallback_window_min,
                      shared_254=True):
    """Peak fitting and integration of one species for one peak shape.

    Base fit of the UV features at 220 nm in fit_window_min; each fraction-table fraction in the window with no UV
    feature is tested on its own as an extra component and kept if its local rms (fraction +/-
    candidate_local_margin_min) falls by more than candidate_min_drop_sd noise sd, its height is at least
    min_prominence of the largest 220 nm value in region_min, it is not at a bound, and no other component is pushed
    to a new bound; refit with the kept candidates (each rechecked); 254 nm areas with the 220 nm shapes (or a free
    fit if shared_254 is False); toxin assignment by fitted centre (assign_toxins, with fallback_window_min for a
    fraction no component matches); total area over integration_window_min; PLA2 area both ways.
    signals: {wavelength: baseline-corrected trace}; noise_sd: 220 nm noise sd. Returns a dict.
    """
    fit_kw = dict(sigma_bounds_min=sigma_bounds_min, tau_bounds_min=tau_bounds_min, tau_start_min=tau_start_min,
                  bound_tol=bound_tol, max_nfev=max_nfev)
    comp_kw = dict(center_tol_min=center_tol_min, sigma_start_min=sigma_start_min, sigma_bounds_min=sigma_bounds_min,
                   step_min=step_min)
    cand_kw = dict(fraction_width_min=fraction_width_min, sigma_start_min=sigma_start_min, height_start=candidate_height_start)
    y220 = signals["220 nm"]
    window_min = fit_window_min
    region_max = y220[protein_mask(time_min, region_min)].max()
    base_comps = make_components(features, time_min, y220, **comp_kw)
    base_fit = fit_cluster(time_min, y220, window_min, base_comps, shape, **fit_kw)

    # fraction-table candidates: fractions in the window with no UV feature
    starts = fraction_table(retention_times, fraction_width_min)["start_min"].to_numpy()  # min
    centers = features["center_min"].to_numpy()  # min
    cand_starts = [float(s) for s in starts if window_min[0] <= s <= window_min[1]
                   and not in_fraction(centers, s, fraction_width_min, tolerance_min).any()]
    local = lambda s: (s - candidate_local_margin_min, s + fraction_width_min + candidate_local_margin_min)
    rows = []
    for s in cand_starts:
        cand = candidate_component(s, time_min, y220, **cand_kw)
        fit = fit_cluster(time_min, y220, window_min, base_comps + [cand], shape, start=base_fit["start"], **fit_kw)
        before, after = local_rms(base_fit, local(s)), local_rms(fit, local(s))
        cand_row = fit["params"].iloc[-1]
        pushed = [(lab, new) for lab, new, old in zip(base_fit["params"]["label"], fit["params"]["at_bound"].iloc[:-1],
                                                      base_fit["params"]["at_bound"])
                  if set(filter(None, new.split(", "))) - set(filter(None, old.split(", ")))]
        rows.append({"fraction_start_min": s, "local_rms_before": before, "local_rms_after": after,
                     "drop_in_noise_sd": (before - after) / noise_sd, "height_over_max": cand_row["height"] / region_max,
                     "candidate_at_bound": cand_row["at_bound"] or "none",
                     "others_pushed_to_bound": "; ".join(f"{lab} ({b})" for lab, b in pushed) or "none"})
    cand_table = pd.DataFrame(rows, columns=["fraction_start_min", "local_rms_before", "local_rms_after", "drop_in_noise_sd",
                                             "height_over_max", "candidate_at_bound", "others_pushed_to_bound"])
    cand_table["kept"] = ((cand_table["drop_in_noise_sd"] > candidate_min_drop_sd) & (cand_table["height_over_max"] >= min_prominence)
                          & (cand_table["candidate_at_bound"] == "none") & (cand_table["others_pushed_to_bound"] == "none"))

    kept_starts = cand_table.loc[cand_table["kept"], "fraction_start_min"].tolist()
    final_comps = base_comps + [candidate_component(s, time_min, y220, **cand_kw) for s in kept_starts]
    final_fit = (fit_cluster(time_min, y220, window_min, final_comps, shape, start=base_fit["start"], **fit_kw)
                 if kept_starts else base_fit)
    recheck = []
    for s, row in zip(kept_starts, final_fit["params"].iloc[len(base_comps):].itertuples()):
        recheck.append({"fraction_start_min": s,
                        "drop_in_noise_sd": (local_rms(base_fit, local(s)) - local_rms(final_fit, local(s))) / noise_sd,
                        "height_over_max": row.height / region_max, "at_bound": row.at_bound or "none"})
    recheck = pd.DataFrame(recheck, columns=["fraction_start_min", "drop_in_noise_sd", "height_over_max", "at_bound"])
    recheck["still_passes"] = ((recheck["drop_in_noise_sd"] > candidate_min_drop_sd)
                               & (recheck["height_over_max"] >= min_prominence) & (recheck["at_bound"] == "none"))

    assigned = assign_toxins(final_fit["params"], retention_times, fraction_width_min, tolerance_min, fallback_window_min)
    areas = {"220 nm": final_fit["params"]["area"].to_numpy()}  # signal units x min, per component
    curves = {"220 nm": final_fit["curves"]}
    free_254_success = True  # no free 254 nm fit
    if shared_254:
        areas["254 nm"], curves["254 nm"] = fit_shared_shape(time_min, signals["254 nm"], final_fit)
    else:
        free = fit_cluster(time_min, signals["254 nm"], window_min,
                           make_components(features, time_min, signals["254 nm"], **comp_kw) + final_comps[len(base_comps):],
                           shape, **fit_kw)
        areas["254 nm"], curves["254 nm"] = free["params"]["area"].to_numpy(), free["curves"]
        free_254_success = free["success"]
    assigned["area_220"], assigned["area_254"] = areas["220 nm"], areas["254 nm"]

    in_total = protein_mask(time_min, integration_window_min)
    in_win = final_fit["in_win"]
    summary = {}
    for wl in signals:
        total = np.trapezoid(signals[wl][in_total], time_min[in_total])  # signal units x min
        pla2 = pla2_areas(assigned, areas[wl])
        resid = signals[wl][in_win] - curves[wl][:, in_win].sum(axis=0)
        summary[wl] = {
            "total area": total,
            **pla2,
            "non-PLA2 area (mixed as PLA2)": total - pla2["PLA2 area (mixed as PLA2)"],
            "non-PLA2 area (mixed as non-PLA2)": total - pla2["PLA2 area (mixed as non-PLA2)"],
            "PLA2 % (mixed as PLA2)": 100 * pla2["PLA2 area (mixed as PLA2)"] / total,
            "PLA2 % (mixed as non-PLA2)": 100 * pla2["PLA2 area (mixed as non-PLA2)"] / total,
            "fit residual rms": np.sqrt(np.mean(resid ** 2)),
            "components / trapezoid in fit window": areas[wl].sum() / np.trapezoid(signals[wl][in_win], time_min[in_win]),
        }
    return {"base_fit": base_fit, "candidates": cand_table, "recheck": recheck, "final_fit": final_fit,
            "assigned": assigned, "curves": curves, "summary": pd.DataFrame(summary), "region_max": region_max,
            "free_254_success": free_254_success}


def fit_species(time_min, signals, lower_order_signals, features, noise_sd, shapes, shape_min_drop_sd, skip_free_254,
                **integrate_kw):
    """Peak fitting of one species with every shape in `shapes`, the shape rule, and the sensitivity cases.

    EMG is used if it lowers the base-fit 220 nm residual rms by more than shape_min_drop_sd noise sd, otherwise
    Gaussian. Sensitivity cases: the other shape; the baseline one order lower (lower_order_signals, skipped if
    None); 254 nm fitted freely (skipped if skip_free_254). integrate_kw: the fitting parameters of
    integrate_species, passed on unchanged. Returns a dict.
    """
    by_shape = {shape: integrate_species(time_min, signals, features, shape, noise_sd, **integrate_kw) for shape in shapes}
    shape_rms = {shape: r["base_fit"]["rms"] for shape, r in by_shape.items()}
    shape_drop_sd = (shape_rms["gaussian"] - shape_rms["emg"]) / noise_sd
    fit_shape = "emg" if shape_drop_sd > shape_min_drop_sd else "gaussian"
    other_shape = [s for s in shapes if s != fit_shape][0]
    main = by_shape[fit_shape]

    cases = {"main": main, f"other shape ({other_shape})": by_shape[other_shape]}
    if lower_order_signals is not None:
        cases["baseline one order lower"] = integrate_species(time_min, lower_order_signals, features, fit_shape, noise_sd, **integrate_kw)
    if not skip_free_254:
        cases["254 nm fitted freely"] = integrate_species(time_min, signals, features, fit_shape, noise_sd, shared_254=False, **integrate_kw)
    area_rows = {}
    for case, r in cases.items():
        area_rows[case] = {(wl, way): r["summary"].loc[f"PLA2 % ({way})", wl] for wl in signals for way in SHOULDER_WAYS}
        area_rows[case][("", "candidates kept")] = ", ".join(f"{s:.1f}" for s in r["candidates"].loc[r["candidates"]["kept"], "fraction_start_min"]) or "none"
    return {
        "fit_window_min": integrate_kw["fit_window_min"], "integration_window_min": integrate_kw["integration_window_min"],
        "time_min": time_min, "signals": signals, "noise_sd": noise_sd,
        "by_shape": by_shape, "shape_rms": shape_rms, "shape_drop_sd": shape_drop_sd, "fit_shape": fit_shape,
        "main": main, "cases": cases, "area_sensitivity": pd.DataFrame(area_rows).T,
        "area_percent": main["summary"].loc[[f"PLA2 % ({way})" for way in SHOULDER_WAYS]],
    }


# --- mol % ----------------------------------------------------------------------------------


def mol_percent(pla2_area, non_pla2_area, epsilon_pla2, epsilon_non_pla2):
    """PLA2 mol % from two class areas (signal units x min) and their molar absorptivities (M^-1 cm^-1)."""
    mol_pla2 = pla2_area / epsilon_pla2  # proportional to moles; path length and detector units cancel
    mol_non_pla2 = non_pla2_area / epsilon_non_pla2
    return 100 * mol_pla2 / (mol_pla2 + mol_non_pla2)


def corrected_mol_percent(summary, eps_table, wavelength):
    """PLA2 mol % at `wavelength`, for each way of counting a mixed component, from an integrate_species summary."""
    eps_pla2, eps_non = eps_table.loc[["PLA2", "non-PLA2"], "weighted epsilon_214"]
    return pd.Series({way: mol_percent(summary.loc[f"PLA2 area ({way})", wavelength], summary.loc[f"non-PLA2 area ({way})", wavelength],
                                       eps_pla2, eps_non) for way in SHOULDER_WAYS})


def species_mol_percent(fit_result, eps_table, wavelength):
    """mol % PLA2 at `wavelength` for the main fit and for every sensitivity case, and the range over all of them."""
    mol = corrected_mol_percent(fit_result["main"]["summary"], eps_table, wavelength)
    sens = pd.DataFrame({case: corrected_mol_percent(r["summary"], eps_table, wavelength)
                         for case, r in fit_result["cases"].items()}).T
    return {"mol_percent": mol, "mol_sensitivity": sens,
            "mol_range": (float(sens.to_numpy().min()), float(sens.to_numpy().max()))}


def load_reference_pla2(path, pla2_row, species_columns):
    """PLA2 %mol per species from the Nguyen table (rows: toxin family; columns: species). A species with no
    column (value None) gets NaN."""
    table = pd.read_excel(path, header=0, index_col=0)
    return pd.Series({species: float(table.loc[pla2_row, col]) if col is not None else np.nan
                      for species, col in species_columns.items()})


# --- Uncertainty budget, step 1: the size of each error source (task 012) ------------------
# Each function measures one source one at a time, as a change in PLA2 mol % (percentage points) from the main
# result, for each way of counting a mixed component. Nothing here chooses a weight or a range (task 012 step 2).


def mol_at_ratio(summary, epsilon_ratio, wavelength):
    """PLA2 mol % for each way of counting a mixed component, with epsilon_PLA2 / epsilon_non-PLA2 set to
    epsilon_ratio (dimensionless). Only the ratio matters, because mol % is unchanged when both epsilons are scaled."""
    return pd.Series({way: mol_percent(summary.loc[f"PLA2 area ({way})", wavelength],
                                       summary.loc[f"non-PLA2 area ({way})", wavelength], epsilon_ratio, 1.0)
                      for way in SHOULDER_WAYS})


def processing_sources(mol_result, skip_cases=("main", "254 nm fitted freely")):
    """One-at-a-time change in mol % (percentage points) from each processing sensitivity case, and the spread
    from counting a mixed component as PLA2 rather than as non-PLA2.

    mol_result: species_mol_percent output. Cases in skip_cases are left out ("254 nm fitted freely" leaves 220 nm
    unchanged). Returns a DataFrame, one row per source, one column per way of counting a mixed component; the
    mixed-assignment row holds the same value in both columns.
    """
    sens = mol_result["mol_sensitivity"]
    rows = {case: sens.loc[case] - sens.loc["main"] for case in sens.index if case not in skip_cases}
    main = mol_result["mol_percent"]
    spread = main[SHOULDER_WAYS[0]] - main[SHOULDER_WAYS[1]]  # percentage points
    rows["mixed component: as PLA2 - as non-PLA2"] = pd.Series({way: spread for way in SHOULDER_WAYS})
    return pd.DataFrame(rows).T


def fit_jacobian(fit, rel_step=1e-6):
    """Jacobian of the fitted model in the fit window (signal units per parameter unit) at the fitted parameters of a
    fit_cluster result, by central differences (the area column is exact, because the model is linear in area).
    Returns (J, names, free): names are (label, parameter) pairs and free is False for a parameter at a bound,
    which is held fixed in the covariance (a bound is not a fitted value)."""
    npar = n_params(fit["shape"])
    cols = ["area", "apex_min", "sigma_min", "tau_min"][:npar]
    p = fit["params"][cols].to_numpy(dtype=float)
    t = fit["t"]
    columns, names, free = [], [], []
    for i, (label, at_bound) in enumerate(zip(fit["params"]["label"], fit["params"]["at_bound"])):
        bound_names = set(filter(None, at_bound.split(", ")))
        for j, name in enumerate(cols):
            if j == 0:
                col = peak_curve(t, 1.0, *p[i, 1:])
            else:
                h = rel_step * max(abs(p[i, j]), 1e-3)
                up, down = p[i].copy(), p[i].copy()
                up[j] += h
                down[j] -= h
                col = (peak_curve(t, *up) - peak_curve(t, *down)) / (2 * h)
            columns.append(col)
            names.append((label, name))
            free.append(name not in bound_names)
    return np.column_stack(columns), names, np.array(free)


def fit_area_covariance(fit):
    """Covariance of the component areas ((signal units x min)^2) of a fit_cluster result, from s^2 (J^T J)^-1 over
    the free parameters (the same estimate curve_fit returns), with s^2 = residual sum of squares / (n - p).

    This assumes independent residuals. The lag-1 autocorrelation of the residual is returned with it as the check:
    near 0 the estimate holds; near 1 (ripples, baseline wander) it is a lower bound. Returns a dict.
    """
    J, names, free = fit_jacobian(fit)
    Jf = J[:, free]
    resid = fit["resid"]
    dof = resid.size - Jf.shape[1]
    s2 = np.sum(resid ** 2) / dof  # (signal units)^2
    cov_free = s2 * np.linalg.pinv(Jf.T @ Jf)
    cov = np.zeros((len(names), len(names)))
    cov[np.ix_(free, free)] = cov_free
    is_area = np.array([n == "area" for _, n in names])
    lag1 = float(np.corrcoef(resid[:-1], resid[1:])[0, 1])
    return {"area_cov": cov[np.ix_(is_area, is_area)], "labels": [lab for lab, n in names if n == "area"],
            "n_points": resid.size, "n_free": int(free.sum()), "n_at_bound": int((~free).sum()), "lag1_autocorr": lag1}


def fit_parameter_source(fit_result, epsilon_ratio, wavelength):
    """Fit-parameter uncertainty of the main fit as a change in mol % (percentage points): 1 sd of the summed PLA2
    component area from fit_area_covariance, carried to mol % with the total area held fixed (non-PLA2 = total -
    PLA2). Returns (Series of the mol % sd per way of counting a mixed component, dict of the covariance checks
    with the PLA2 area and its sd)."""
    main = fit_result["main"]
    cov = fit_area_covariance(main["final_fit"])
    cls = main["assigned"]["class"].to_numpy()
    summary = main["summary"]
    total = summary.loc["total area", wavelength]
    masks = {SHOULDER_WAYS[0]: (cls == "PLA2") | (cls == "PLA2 + other"), SHOULDER_WAYS[1]: cls == "PLA2"}
    sd_mol, checks = {}, {k: cov[k] for k in ("n_points", "n_free", "n_at_bound", "lag1_autocorr")}
    for way, mask in masks.items():
        g = mask.astype(float)
        sd_area = float(np.sqrt(max(g @ cov["area_cov"] @ g, 0.0)))  # signal units x min
        pla2 = summary.loc[f"PLA2 area ({way})", wavelength]
        up = mol_percent(pla2 + sd_area, total - pla2 - sd_area, epsilon_ratio, 1.0)
        down = mol_percent(max(pla2 - sd_area, 0.0), total - max(pla2 - sd_area, 0.0), epsilon_ratio, 1.0)
        sd_mol[way] = (up - down) / 2  # percentage points
        checks[f"PLA2 area ({way})"] = pla2
        checks[f"PLA2 area sd ({way})"] = sd_area
    return pd.Series(sd_mol), checks


def epsilon_composition(proteome_eps, class_types, peptide_bond, side_chain, pro_n_terminus, groups):
    """Where each class's epsilon_214 comes from: the abundance-weighted share (%) of the peptide bonds and of each
    residue group in `groups` ({name: residue letters}); the rest of the side chains is "other residues". Also the
    abundance-weighted Cys count per protein. class_types: {class label: list of "Toxin type" values}. Proteins
    with no epsilon are left out. Returns a DataFrame, one row per class."""
    rows = {}
    for label, toxin_types in class_types.items():
        sub = proteome_eps[proteome_eps["Toxin type"].isin(toxin_types) & proteome_eps["epsilon_214"].notna()]
        w = sub["%"].to_numpy()
        eps = sub["epsilon_214"].to_numpy()  # M^-1 cm^-1
        parts = {"peptide bonds": (sub["length_aa"].to_numpy() - 1) * peptide_bond}
        for name, letters in groups.items():
            parts[name] = np.array([sum(side_chain[aa] if not (k == 0 and aa == "P") else pro_n_terminus
                                        for k, aa in enumerate(sq) if aa in letters) for sq in sub["Sequence"]])
        parts["other residues"] = eps - sum(parts.values())
        row = {f"{name} (% of epsilon)": 100 * np.average(v / eps, weights=w) for name, v in parts.items()}
        row["Cys per protein"] = np.average(sub["Sequence"].str.count("C"), weights=w)
        row["weighted epsilon_214"] = np.average(eps, weights=w)  # M^-1 cm^-1
        rows[label] = row
    return pd.DataFrame(rows).T


def epsilon_model_sources(summary, eps_result, wavelength, ratio_step_pct):
    """One-at-a-time change in mol % (percentage points) from the epsilon-model sources that can be measured from
    the data: the abundance weighting (%TIC used as a mole proportion: unweighted minus weighted class epsilons),
    the non-PLA2 class membership (every other toxin type counted, minus 3FTx only), and the sensitivity of mol %
    to a +ratio_step_pct % change in epsilon_PLA2 / epsilon_non-PLA2 (for the sources whose size comes from the
    literature in step 2). Returns (DataFrame of changes, one row per source and one column per way; Series of the
    epsilon ratios used)."""
    table = eps_result["table"]
    ratio = eps_result["epsilon_ratio"]
    ratio_unweighted = table.loc["PLA2", "unweighted epsilon_214"] / table.loc["non-PLA2", "unweighted epsilon_214"]
    base = mol_at_ratio(summary, ratio, wavelength)
    rows = {
        "abundance weighting: unweighted - weighted": mol_at_ratio(summary, ratio_unweighted, wavelength) - base,
        "non-PLA2 class: all other types - 3FTx only": mol_at_ratio(summary, eps_result["epsilon_ratio_all_other"], wavelength) - base,
        f"per +{ratio_step_pct:g} % in epsilon ratio": mol_at_ratio(summary, ratio * (1 + ratio_step_pct / 100), wavelength) - base,
    }
    ratios = pd.Series({"weighted": ratio, "unweighted": ratio_unweighted, "all other types": eps_result["epsilon_ratio_all_other"]})
    return pd.DataFrame(rows).T, ratios


def reference_spread(reference_pla2, kazandjian_pla2):
    """Nguyen %mol and Kazandjian %TIC PLA2 per species and their difference (percentage points, Nguyen minus
    Kazandjian); NaN where a species has no Nguyen value."""
    out = pd.DataFrame({"Nguyen %mol": pd.Series(reference_pla2), "Kazandjian %TIC": pd.Series(kazandjian_pla2)})
    out["Nguyen - Kazandjian (pp)"] = out["Nguyen %mol"] - out["Kazandjian %TIC"]
    return out


# --- Uncertainty budget, steps 3-4: Monte Carlo propagation and the test against the references (task 012) ----

MC_SOURCES = ("peak shape", "baseline order", "mixed component", "fit parameters",
              "%TIC weights", "214 vs 220 nm", "disulfides", "K&G prediction error")  # every source the Monte Carlo can switch on
MC_PROCESSING_SOURCES = MC_SOURCES[:4]  # the processing sources (from the data)
MC_COMBOS = (("chosen", "k"), ("other", "k"), ("chosen", "k-1"), ("other", "k-1"))  # (shape, baseline order); index = other + 2 x lower


def mc_inputs(fit_result, other_lower_fit, eps_result, eps_parts, wavelength):
    """Everything one species' Monte Carlo needs, as arrays over MC_COMBOS (shape x baseline order).

    fit_result: fit_species output; other_lower_fit: integrate_species output for the other shape on the
    lower-order baseline (the one combination fit_species does not run). For each combination: the pure-PLA2 area,
    the mixed-component area and the total area (signal units x min), the fit covariance terms of the pure and mixed
    areas, and the residual autocorrelation inflation sqrt((1 + rho) / (1 - rho)) of an AR(1) residual. eps_result:
    class_epsilons output; eps_parts: epsilon_composition rows for "PLA2" and "non-PLA2". Returns a dict.
    """
    other_shape = [s for s in fit_result["by_shape"] if s != fit_result["fit_shape"]][0]
    fits = [fit_result["main"], fit_result["by_shape"][other_shape],
            fit_result["cases"]["baseline one order lower"], other_lower_fit]
    out = {k: np.zeros(len(fits)) for k in ("p_pure", "p_mix", "total", "v_pp", "v_pm", "v_mm", "inflation", "lag1")}
    for i, f in enumerate(fits):
        s = f["summary"]
        pure = s.loc[f"PLA2 area ({SHOULDER_WAYS[1]})", wavelength]
        out["p_pure"][i], out["p_mix"][i] = pure, s.loc[f"PLA2 area ({SHOULDER_WAYS[0]})", wavelength] - pure
        out["total"][i] = s.loc["total area", wavelength]
        cov = fit_area_covariance(f["final_fit"])
        cls = f["assigned"]["class"].to_numpy()
        g_p, g_m = (cls == "PLA2").astype(float), (cls == "PLA2 + other").astype(float)
        c = cov["area_cov"]
        out["v_pp"][i], out["v_pm"][i], out["v_mm"][i] = g_p @ c @ g_p, g_p @ c @ g_m, g_m @ c @ g_m
        rho = min(max(cov["lag1_autocorr"], 0.0), 0.9999)
        out["lag1"][i], out["inflation"][i] = rho, np.sqrt((1 + rho) / (1 - rho))
    table = eps_result["table"]
    for c, label in (("pla2", "PLA2"), ("non", "non-PLA2")):
        out[f"eps_w_{c}"] = table.loc[label, "weighted epsilon_214"]  # M^-1 cm^-1
        out[f"eps_unw_{c}"] = table.loc[label, "unweighted epsilon_214"]  # M^-1 cm^-1
        out[f"backbone_{c}"] = eps_parts.loc[label, "peptide bonds (% of epsilon)"] / 100 * eps_parts.loc[label, "weighted epsilon_214"]  # M^-1 cm^-1
        out[f"ncys_{c}"] = eps_parts.loc[label, "Cys per protein"]
    return out


def mc_mol_percent(inp, active, n_draws, rng, shape_weight, baseline_weight, mixed_range, f220_range, cys_range,
                   cys_free, kg_rel_sd, tic_range):
    """PLA2 mol % for n_draws Monte Carlo draws of one species with only the sources in `active` (names from
    MC_SOURCES) varied; every other source stays at its nominal value.

    Nominal values: chosen shape and order; mixed fraction at the middle of mixed_range; no fit noise; weighted
    epsilons (tic fraction 0); Cys epsilon = cys_free; f = 1 (214 nm values); no K&G error.
    Draws: shape and order are the chosen one with probability shape_weight / baseline_weight; the fraction u of
    the mixed component counted as PLA2 ~ U(mixed_range); fit noise ~ N(0, sd x AR(1) inflation) on the PLA2 area,
    sd from the covariance of that combination's fit; each class epsilon moves a fraction ~ U(tic_range) of the way
    from weighted to unweighted; Cys epsilon ~ U(cys_range) for every Cys; the peptide-bond part of each class
    epsilon is scaled by f ~ U(f220_range) (side chains unchanged, an assumption); each class epsilon is then scaled
    by 1 + N(0, kg_rel_sd), independently. Returns an array of mol %.
    """
    n = n_draws
    other = rng.random(n) >= shape_weight if "peak shape" in active else np.zeros(n, bool)
    lower = rng.random(n) >= baseline_weight if "baseline order" in active else np.zeros(n, bool)
    idx = other.astype(int) + 2 * lower.astype(int)
    u = rng.uniform(*mixed_range, n) if "mixed component" in active else np.full(n, np.mean(mixed_range))
    total = inp["total"][idx]
    pla2 = inp["p_pure"][idx] + u * inp["p_mix"][idx]  # signal units x min
    if "fit parameters" in active:
        var = inp["v_pp"][idx] + 2 * u * inp["v_pm"][idx] + u ** 2 * inp["v_mm"][idx]
        pla2 = pla2 + rng.standard_normal(n) * np.sqrt(np.maximum(var, 0)) * inp["inflation"][idx]
    pla2 = np.clip(pla2, 0, total)
    eps = {}
    cys = rng.uniform(*cys_range, n) if "disulfides" in active else np.full(n, float(cys_free))  # M^-1 cm^-1 per Cys
    f = rng.uniform(*f220_range, n) if "214 vs 220 nm" in active else np.ones(n)
    for c in ("pla2", "non"):
        t = rng.uniform(*tic_range, n) if "%TIC weights" in active else np.zeros(n)
        e = inp[f"eps_w_{c}"] + t * (inp[f"eps_unw_{c}"] - inp[f"eps_w_{c}"])
        e = e + inp[f"ncys_{c}"] * (cys - cys_free) - inp[f"backbone_{c}"] * (1 - f)
        if "K&G prediction error" in active:
            e = e * (1 + kg_rel_sd * rng.standard_normal(n))
        eps[c] = e
    return mol_percent(pla2, total - pla2, eps["pla2"], eps["non"])


def mc_summary(draws, interval_pct):
    """Median, interval (percentiles interval_pct), mean and sd (mol %) of Monte Carlo draws."""
    lo, hi = np.percentile(draws, interval_pct)
    return {"median": np.median(draws), "low": lo, "high": hi, "mean": draws.mean(), "sd": draws.std(ddof=1)}


def reference_test(mc, reference, u_ref):
    """z = (HPLC median - reference) / sqrt(u_HPLC^2 + u_ref^2), with u_HPLC the Monte Carlo sd, and whether the
    reference is inside the Monte Carlo interval. mc: mc_summary dict. Returns a dict (NaN if no reference)."""
    z = (mc["median"] - reference) / np.sqrt(mc["sd"] ** 2 + u_ref ** 2) if np.isfinite(reference) else np.nan
    inside = bool(mc["low"] <= reference <= mc["high"]) if np.isfinite(reference) else None
    return {"z": z, "reference inside interval": inside}


def inverse_epsilon_ratio(inp, reference_mol, mixed_fraction):
    """The epsilon_PLA2 / epsilon_non-PLA2 that turns the main-fit areas into reference_mol (mol %), with the given
    fraction of the mixed component counted as PLA2, and the peptide-bond factor f = epsilon220/epsilon214 that
    would give that ratio with every other source nominal (side chains unchanged). Returns a dict (NaN if the PLA2
    area or the reference is 0 or missing)."""
    pla2 = inp["p_pure"][0] + mixed_fraction * inp["p_mix"][0]
    non = inp["total"][0] - pla2
    if not (np.isfinite(reference_mol) and pla2 > 0 and 0 < reference_mol < 100):
        return {"ratio needed": np.nan, "ratio calculated": inp["eps_w_pla2"] / inp["eps_w_non"], "change (%)": np.nan, "f needed": np.nan}
    r_needed = pla2 * (100 - reference_mol) / (reference_mol * non)
    r_calc = inp["eps_w_pla2"] / inp["eps_w_non"]
    e_p, e_n, b_p, b_n = inp["eps_w_pla2"], inp["eps_w_non"], inp["backbone_pla2"], inp["backbone_non"]
    f_needed = (e_p - b_p - r_needed * (e_n - b_n)) / (r_needed * b_n - b_p)  # solves (e_p - b_p(1-f)) / (e_n - b_n(1-f)) = r_needed
    return {"ratio needed": r_needed, "ratio calculated": r_calc, "change (%)": 100 * (r_needed / r_calc - 1), "f needed": f_needed}


def plot_tornado(budget, interval_label="sd (pp)"):
    """One panel per species: the Monte Carlo sd of mol % (percentage points) with only one source active, one
    bar per source, largest at the top, with the value written at the bar end. budget: DataFrame, rows source,
    columns species. Returns (fig, axes)."""
    species = list(budget.columns)
    fig, axes = plt.subplots(1, len(species), figsize=(3.0 * len(species), 3.6), sharey=True)
    order = budget.max(axis=1).sort_values().index  # same row order in every panel, largest overall at the top
    for ax, sp in zip(np.atleast_1d(axes), species):
        vals = budget.loc[order, sp].to_numpy()
        y = np.arange(len(order))
        ax.barh(y, vals, color="0.6", edgecolor="black", hatch="//")
        for yi, v in zip(y, vals):
            ax.text(v, yi, f" {v:.2f}", va="center", fontsize=7)
        ax.set_yticks(y, order, fontsize=8)
        ax.set_xlabel(f"mol % PLA2 {interval_label}")
        ax.set_xlim(0, max(budget.to_numpy().max() * 1.3, 0.1))
        _species_title(ax, sp)
    fig.tight_layout()
    return fig, axes


# --- Unmixing of mixed PLA2 + 3FTx peaks by aromaticity (A254/A220) -------------------------
# A254 is mostly aromatic side chains (Trp, Tyr, Phe) and disulfides, A220 mostly the peptide backbone, so a class with
# more aromatic residues per residue has a higher A254/A220. If the pure components of one run give one ratio per
# class, a mixed component's ratio says how its 220 nm area is shared between the two classes.


def _toxin_set(toxins):
    """The set of toxin types in an assign_toxins "toxins" string (e.g. "3FTx + PLA2" -> {"3FTx", "PLA2"})."""
    return set(toxins.split(" + "))


def calibrate_ratios(assigned, pla2_toxin, other_toxin):
    """A254/A220 of every pure component of one fit: components whose fraction holds only pla2_toxin ("PLA2") or
    only other_toxin (e.g. "3FTx"). Unidentified components and fractions with any other toxin are not used.
    Returns (components: one row per calibration component, classes: n, mean, sd, rsd per class)."""
    rows = []
    for r in assigned.itertuples():
        found = _toxin_set(r.toxins)
        for label, toxin in (("PLA2", pla2_toxin), (other_toxin, other_toxin)):
            if found == {toxin}:
                rows.append({"class": label, "component": r.label, "area_220": r.area_220, "area_254": r.area_254,
                             "ratio": r.area_254 / r.area_220, "at_bound": r.at_bound or "none"})  # A254/A220, dimensionless
    components = pd.DataFrame(rows, columns=["class", "component", "area_220", "area_254", "ratio", "at_bound"])
    classes = {}
    for label in ("PLA2", other_toxin):
        ratio = components.loc[components["class"] == label, "ratio"]
        sd = ratio.std(ddof=1) if len(ratio) > 1 else np.nan  # sample sd; undefined for one component
        classes[label] = {"n": len(ratio), "mean": ratio.mean() if len(ratio) else np.nan, "sd": sd,
                          "rsd": sd / ratio.mean() if len(ratio) > 1 else np.nan}
    return components, pd.DataFrame(classes).T


def unmix_usable(classes, pla2_label, other_label, min_components, max_within_rsd, min_separation_sd):
    """Whether one run's calibration may be used to split a mixed peak, and the reasons if not.

    Usable only if each class has at least min_components pure components, each class's ratio rsd is at most
    max_within_rsd (consistent within a class), and the class means differ by at least min_separation_sd pooled
    sd (clearly different between classes). Returns (usable, reasons list, separation in pooled sd)."""
    reasons = []
    n = classes["n"]
    for label in (pla2_label, other_label):
        if n[label] < min_components:
            reasons.append(f"{n[label]:.0f} pure {label} component(s), need {min_components}")
    for label in (pla2_label, other_label):
        rsd = classes.loc[label, "rsd"]
        if np.isfinite(rsd) and rsd > max_within_rsd:
            reasons.append(f"{label} ratio not consistent (rsd {rsd:.1%} > {max_within_rsd:.0%})")
    separation = np.nan
    if (n >= 2).all():
        pooled_sd = np.sqrt(((n - 1) * classes["sd"] ** 2).sum() / (n - 1).sum())  # within-class sd, pooled
        separation = abs(classes.loc[pla2_label, "mean"] - classes.loc[other_label, "mean"]) / pooled_sd
        if separation < min_separation_sd:
            reasons.append(f"class means differ by {separation:.1f} pooled sd, need {min_separation_sd}")
    return not reasons, reasons, separation


def cls_split(area_220, area_254, ratio_pla2, ratio_other, sd_pla2=np.nan, sd_other=np.nan):
    """Classical least squares split of one mixed component.

    Model: [A220, A254] = K @ [a_PLA2, a_other], with K = [[1, 1], [ratio_pla2, ratio_other]], i.e. each class's
    220 nm area a, and its 254 nm area ratio x a. With two channels and two classes the solution is exact, and
    f = a_PLA2 / A220 = (r_mix - ratio_other) / (ratio_pla2 - ratio_other). f_sd propagates the within-class sd of
    each ratio (one protein's ratio varies like one calibration component, so the sd, not its standard error).
    Returns a dict: f (PLA2 share of the 220 nm area, not clipped), f_sd, a_pla2_220, a_other_220."""
    K = np.array([[1.0, 1.0], [ratio_pla2, ratio_other]])
    (a_pla2, a_other), *_ = np.linalg.lstsq(K, np.array([area_220, area_254]), rcond=None)
    f = a_pla2 / area_220
    f_sd = np.sqrt((f * sd_pla2) ** 2 + ((1 - f) * sd_other) ** 2) / abs(ratio_pla2 - ratio_other)
    return {"f": f, "f_sd": f_sd, "a_pla2_220": a_pla2, "a_other_220": a_other}


def unmix_case(assigned, total_area_220, pla2_toxin, other_toxin, min_components, max_within_rsd, min_separation_sd):
    """Calibration, decision and split of the mixed components of one fit (one integrate_species result).

    A mixed component is split only if the run's calibration is usable, its fraction holds only PLA2 and
    other_toxin, and its f lies in 0-1 (its ratio between the two pure ratios). If any mixed component cannot be
    split the case is not used, and the PLA2 area stays the two-way bracket. Returns a dict."""
    components, classes = calibrate_ratios(assigned, pla2_toxin, other_toxin)
    usable, reasons, separation = unmix_usable(classes, "PLA2", other_toxin, min_components, max_within_rsd, min_separation_sd)
    mixed = assigned[assigned["class"] == "PLA2 + other"]
    rows = []
    for r in mixed.itertuples():
        row = {"component": r.label, "toxins": r.toxins, "area_220": r.area_220, "area_254": r.area_254,
               "ratio": r.area_254 / r.area_220, "f": np.nan, "f_sd": np.nan, "split": False}
        if _toxin_set(r.toxins) != {pla2_toxin, other_toxin}:
            row["note"] = f"shares its fraction with {', '.join(sorted(_toxin_set(r.toxins) - {pla2_toxin}))}, not only {other_toxin}; no calibration"
        elif not np.isfinite(classes.loc[["PLA2", other_toxin], "mean"]).all():
            row["note"] = "no pure component of one class"
        else:
            split = cls_split(r.area_220, r.area_254, classes.loc["PLA2", "mean"], classes.loc[other_toxin, "mean"],
                              classes.loc["PLA2", "sd"], classes.loc[other_toxin, "sd"])
            row.update(f=split["f"], f_sd=split["f_sd"])
            if not 0 <= split["f"] <= 1:
                row["note"] = "ratio outside the two pure ratios"
            elif not usable:
                row["note"] = "calibration not usable"
            else:
                row["split"], row["note"] = True, "split"
        rows.append(row)
    splits = pd.DataFrame(rows, columns=["component", "toxins", "area_220", "area_254", "ratio", "f", "f_sd", "split", "note"])
    if mixed.empty:
        reasons = ["no mixed PLA2 + other component"]
    for r in splits.itertuples():
        if not r.split and r.note != "calibration not usable":
            reasons.append(f"{r.component}: {r.note}")
    used = bool(len(splits)) and bool(splits["split"].all())

    pure_pla2 = assigned.loc[assigned["class"] == "PLA2", "area_220"].sum()
    pla2_area = pla2_sd = np.nan
    if used:
        pla2_area = pure_pla2 + (splits["f"] * splits["area_220"]).sum()  # signal units x min
        pla2_sd = np.sqrt(((splits["f_sd"] * splits["area_220"]) ** 2).sum())  # signal units x min, from the ratio spread
    return {"components": components, "classes": classes, "separation_sd": separation, "splits": splits,
            "used": used, "reasons": reasons, "pla2_area_220": pla2_area, "pla2_area_220_sd": pla2_sd,
            "total_area_220": total_area_220}


def species_unmixing(fit_result, eps_table, pla2_toxin, other_toxin, min_components, max_within_rsd, min_separation_sd):
    """Unmixing of the main fit and of every sensitivity case of one species, each calibrated on its own
    components. Where a case is used, its PLA2 area % and mol % at 220 nm (mixed peaks split) are given; elsewhere
    NaN, and the reasons are listed. Returns a dict: by_case (unmix_case results), table (one row per case)."""
    eps_pla2, eps_non = eps_table.loc[["PLA2", "non-PLA2"], "weighted epsilon_214"]
    by_case, rows = {}, {}
    for case, r in fit_result["cases"].items():
        total = r["summary"].loc["total area", "220 nm"]
        u = unmix_case(r["assigned"], total, pla2_toxin, other_toxin, min_components, max_within_rsd, min_separation_sd)
        by_case[case] = u
        pla2 = u["pla2_area_220"]
        rows[case] = {
            "used": u["used"],
            "PLA2 ratio (n)": f"{u['classes'].loc['PLA2', 'mean']:.3f} ({u['classes'].loc['PLA2', 'n']:.0f})",
            f"{other_toxin} ratio (n)": f"{u['classes'].loc[other_toxin, 'mean']:.3f} ({u['classes'].loc[other_toxin, 'n']:.0f})",
            "separation (pooled sd)": u["separation_sd"],
            "f of mixed": ", ".join(f"{s.component} {s.f:.2f}" for s in u["splits"].itertuples() if np.isfinite(s.f)) or "none",
            "area % 220 nm": 100 * pla2 / total,
            "mol % 220 nm": mol_percent(pla2, total - pla2, eps_pla2, eps_non),
        }
    return {"by_case": by_case, "table": pd.DataFrame(rows).T, "main": by_case["main"]}


# --- Quality-control report and diagnostics --------------------------------------------------
# Each function reads the per-species results dict built in the notebook:
# results[species] = {"baseline": correct_baseline(...), "offset": offset_check(...),
#                     "identification": identify_pla2(...), "fit": fit_species(...),
#                     "epsilon": class_epsilons(...), "mol": species_mol_percent(...)}


def outside_window_area(result, region_min):
    """Corrected A220 area in region_min (min) but outside the integration window, as % of the area inside it.
    Only positive signal outside the window is counted as protein."""
    t = result["identification"]["time_min"]
    y = result["baseline"]["signals"]["220 nm"]
    inside = protein_mask(t, result["fit"]["integration_window_min"])
    outside = protein_mask(t, region_min) & ~inside
    area_in = np.trapezoid(y[inside], t[inside])
    area_out = np.trapezoid(np.where(outside, np.clip(y, 0, None), 0.0), t)
    return 100 * area_out / area_in


def fractions_outside(window_min, retention_times, fraction_width_min):
    """Fraction-table start times (min) whose fraction is not wholly inside window_min (min)."""
    lo, hi = window_min
    starts = sorted({rt for rt, _ in retention_times})
    return [s for s in starts if s < lo or s + fraction_width_min > hi]


def qc_report(results, retention_times, protein_region_min, fraction_width_min, offset_resolvable_min, chance_p_max,
              outside_area_max_pct, component_area_tol, residual_over_noise_max):
    """The fixed checks for every species, with a flag where a value is outside its limit.

    retention_times and protein_region_min are dicts keyed by species. Limits: offset_resolvable_min (min),
    chance_p_max, outside_area_max_pct (%), component_area_tol (fraction), residual_over_noise_max (noise sd;
    None = report only). Returns (table, flags): table has one row per check and one column per species (values
    as text); flags is one row per flagged value with the reason. Flags only point at a decision; nothing is changed.
    """
    rows, flags = [], []

    def add(step, check, values, flag_fn=None, why=""):
        rows.append({"step": step, "check": check, **values})
        if flag_fn is not None:
            for species, v in values.items():
                if flag_fn(species):
                    flags.append({"species": species, "step": step, "check": check, "value": v, "reason": why})

    sp = list(results)
    bl = {s: results[s]["baseline"] for s in sp}
    off = {s: results[s]["offset"] for s in sp}
    fit = {s: results[s]["fit"] for s in sp}
    wavelengths = list(bl[sp[0]]["order"])
    orders = sorted(bl[sp[0]]["table"].index.get_level_values("order").unique())
    for wl in wavelengths:
        for k in orders:
            add("baseline", f"holdout rms {wl}, order {k}", {s: f"{bl[s]['table'].loc[(wl, k), 'edge_holdout_rms']:,.0f}" for s in sp})
        rule = {s: order_by_holdout_rule(bl[s]["table"], wl) for s in sp}
        add("baseline", f"order chosen {wl} (rule)", {s: f"{bl[s]['order'][wl]} ({rule[s]})" for s in sp},
            lambda s, wl=wl, rule=rule: bl[s]["order"][wl] != rule[s], "chosen order differs from the holdout rule")
        ok = {s: bool(bl[s]["table"].loc[(wl, bl[s]["order"][wl]), "valley_ok"]) for s in sp}
        add("baseline", f"valley ok {wl}", {s: str(ok[s]) for s in sp}, lambda s, ok=ok: not ok[s], "baseline cuts into the peaks")
        add("baseline", f"area change one order lower {wl} (%)", {s: f"{bl[s]['area'].loc['change (%)', wl]:+.1f}" for s in sp})

    add("offset", "best offset (min)", {s: f"{off[s]['best_offset_min']:+.3f}" for s in sp},
        lambda s: abs(off[s]["best_offset_min"]) >= offset_resolvable_min, "offset large enough to resolve; decide whether to apply it")
    add("offset", "chance p", {s: f"{off[s]['p_chance']:.3f}" for s in sp},
        lambda s: off[s]["p_chance"] > chance_p_max, "fraction-table match could be chance")
    add("offset", "offset applied (min)", {s: f"{results[s]['identification']['offset_min']:+.3f}" for s in sp})

    out_area = {s: outside_window_area(results[s], protein_region_min[s]) for s in sp}
    add("window", "A220 area outside integration window (%)", {s: f"{out_area[s]:.1f}" for s in sp},
        lambda s: out_area[s] > outside_area_max_pct, "protein area left out of the total")
    out_int = {s: fractions_outside(fit[s]["integration_window_min"], retention_times[s], fraction_width_min) for s in sp}
    add("window", "fractions outside integration window", {s: ", ".join(f"{t:.1f}" for t in out_int[s]) or "none" for s in sp},
        lambda s: bool(out_int[s]), "an identified protein is outside the total")
    add("window", "fractions outside fit window",
        {s: ", ".join(f"{t:.1f}" for t in fractions_outside(fit[s]["fit_window_min"], retention_times[s], fraction_width_min)) or "none" for s in sp})

    def pla2_times(s, mask_fn):
        m = results[s]["identification"]["pla2_matches"]
        return m.loc[mask_fn(m), "reported fraction time (min)"].tolist()

    no_match = {s: pla2_times(s, lambda m: m["peak shape"] == "no match within fraction") for s in sp}
    shared = {s: pla2_times(s, lambda m: m["co-eluting toxin type"] != "none") for s in sp}
    add("identification", "PLA2 fractions with no UV match", {s: ", ".join(f"{t:.1f}" for t in no_match[s]) or "none" for s in sp},
        lambda s: bool(no_match[s]), "PLA2 fraction has no UV feature")
    add("identification", "PLA2 fractions shared with another toxin", {s: ", ".join(f"{t:.1f}" for t in shared[s]) or "none" for s in sp},
        lambda s: bool(shared[s]), "mixed peak; counted both ways")

    add("fit", "Gaussian rms / EMG rms (220 nm)", {s: f"{fit[s]['shape_rms']['gaussian']:,.0f} / {fit[s]['shape_rms']['emg']:,.0f}" for s in sp})
    add("fit", "shape (rms drop, noise sd)", {s: f"{fit[s]['fit_shape']} ({fit[s]['shape_drop_sd']:.1f})" for s in sp})
    add("fit", "candidates kept", {s: ", ".join(f"{t:.1f}" for t in fit[s]["main"]["candidates"].query("kept")["fraction_start_min"]) or "none" for s in sp})
    add("fit", "fit converged", {s: str(fit[s]["main"]["final_fit"]["success"]) for s in sp},
        lambda s: not fit[s]["main"]["final_fit"]["success"], "least-squares fit did not converge")
    unconverged = {s: ", ".join(case for case, c in fit[s]["cases"].items() if not c["final_fit"]["success"]
                                or not c["free_254_success"]) or "none" for s in sp}
    add("fit", "sensitivity fits not converged", unconverged, lambda s: unconverged[s] != "none",
        "a sensitivity case did not converge; its numbers are not a fitted result")
    skipped = {s: "yes" if "254 nm fitted freely" not in fit[s]["cases"] else "no" for s in sp}
    add("fit", "free 254 nm case skipped", skipped, lambda s: skipped[s] == "yes", "sensitivity case not run")
    for wl in wavelengths:
        ratio = {s: fit[s]["main"]["summary"].loc["fit residual rms", wl] / bl[s]["noise_sd"][wl] for s in sp}
        add("fit", f"residual rms / noise sd {wl}", {s: f"{ratio[s]:.1f}" for s in sp},
            None if residual_over_noise_max is None else (lambda s, r=ratio: r[s] > residual_over_noise_max),
            "fit residual well above noise")
    for wl in wavelengths:
        cov = {s: fit[s]["main"]["summary"].loc["components / trapezoid in fit window", wl] for s in sp}
        add("fit", f"components / trapezoid {wl}", {s: f"{cov[s]:.3f}" for s in sp},
            lambda s, c=cov: abs(c[s] - 1) > component_area_tol, "model area differs from the data area")
    bound = {s: "; ".join(f"{r.label} ({r.at_bound})" for r in fit[s]["main"]["assigned"].itertuples() if r.at_bound) or "none" for s in sp}
    add("fit", "components with a parameter at a bound",
        {s: str(sum(1 for r in fit[s]["main"]["assigned"].itertuples() if r.at_bound)) for s in sp})
    for s in sp:  # the full list goes in the flags, where there is room for it
        if bound[s] != "none":
            flags.append({"species": s, "step": "fit", "check": "parameters at a bound", "value": bound[s],
                          "reason": "a fitted parameter ends at its bound"})

    for wl in wavelengths:
        for way in SHOULDER_WAYS:
            add("result", f"area % PLA2 {wl}, {way}", {s: f"{fit[s]['main']['summary'].loc[f'PLA2 % ({way})', wl]:.1f}" for s in sp})
    for way in SHOULDER_WAYS:
        add("result", f"mol % PLA2 220 nm, {way}", {s: f"{results[s]['mol']['mol_percent'][way]:.1f}" for s in sp})
    add("result", "mol % range over sensitivity cases",
        {s: f"{results[s]['mol']['mol_range'][0]:.1f} - {results[s]['mol']['mol_range'][1]:.1f}" for s in sp})

    table = pd.DataFrame(rows).set_index(["step", "check"])
    return table, pd.DataFrame(flags, columns=["species", "step", "check", "value", "reason"])


def print_diagnostics(species, result, min_prominence):
    """Compact per-species detail of every step: one short block per step, numbers rounded for reading."""
    bl, off, ident, fit = result["baseline"], result["offset"], result["identification"], result["fit"]
    eps, mol = result["epsilon"], result["mol"]
    main = fit["main"]
    line = "-" * 100
    print(line)
    print(f"{species}   baseline anchors outside {bl['exclude_min'][0]}-{bl['exclude_min'][1]} min, "
          f"fit {fit['fit_window_min'][0]}-{fit['fit_window_min'][1]} min, total area "
          f"{fit['integration_window_min'][0]}-{fit['integration_window_min'][1]} min")
    print(line)

    bt = bl["table"][["rms_over_noise", "edge_holdout_rms", "longest_run_min", "valley_ok"]].unstack("wavelength")
    bt.columns = [f"{name} {wl[:3]}" for name, wl in bt.columns]
    print("Baseline (noise sd: " + ", ".join(f"{wl} {v:,.0f}" for wl, v in bl["noise_sd"].items())
          + "; chosen order: " + ", ".join(f"{wl} {k}" for wl, k in bl["order"].items()) + ")")
    fmt = {c: (lambda v: f"{v:,.0f}") if "holdout" in c else (lambda v: f"{v:.1f}") if "rms_over" in c
           else (lambda v: f"{v:.2f}") if "run" in c else str for c in bt.columns}
    print(bt.to_string(formatters=fmt))
    ba = bl["area"]
    print("  area in excluded stretch, chosen order vs one lower: "
          + "; ".join(f"{wl} {ba.loc['area', wl]:,.0f} vs {ba.loc['area one order lower', wl]:,.0f} ({ba.loc['change (%)', wl]:+.1f} %)" for wl in ba.columns))

    print(f"\nTime offset: {off['peaks_min'].size} anchor tops; no offset {off['resid'].size} paired / {off['n_inside_no_offset']} inside; "
          f"best {off['best_offset_min']:+.3f} min (run {off['plateau_min'][0]:+.3f} to {off['plateau_min'][1]:+.3f}), "
          f"{off['n_inside'].max()} inside; chance p = {off['p_chance']:.3f}; KS p {off['ks_before'].pvalue:.3f} -> {off['ks_after'].pvalue:.3f}; "
          f"applied {ident['offset_min']:+.3f} min")
    others = [f"{run.min():+.3f} to {run.max():+.3f}" for run in off["best_runs"] if run is not off["best_run"]]
    if others:
        print("  other offsets with the same count:", ", ".join(others))

    print("\nPLA2 fractions on the corrected A220:")
    print(ident["pla2_matches"].drop(columns="species").to_string(index=False) if len(ident["pla2_matches"]) else "  none")

    print(f"\nUV features in the fit window (prominence >= {min_prominence:.1%}):")
    print(ident["features"].to_string(index=False))

    print(f"\nShape: Gaussian rms {fit['shape_rms']['gaussian']:,.0f}, EMG rms {fit['shape_rms']['emg']:,.0f} "
          f"-> drop {fit['shape_drop_sd']:.1f} noise sd -> {fit['fit_shape']}")
    print("Fraction-table candidates (" + fit["fit_shape"] + "):")
    cand = main["candidates"]
    print(cand.round({"local_rms_before": 0, "local_rms_after": 0, "drop_in_noise_sd": 1, "height_over_max": 3}).to_string(index=False)
          if len(cand) else "  none")
    if len(main["recheck"]):
        print("  recheck after combined refit:")
        print(main["recheck"].round(3).to_string(index=False))

    cols = ["label", "class", "apex_min", "sigma_min"] + (["tau_min"] if fit["fit_shape"] == "emg" else []) + ["area_220", "area_254", "at_bound"]
    comp = main["assigned"][cols].copy()
    comp["A254/A220"] = comp["area_254"] / comp["area_220"]
    print(f"\nFinal {fit['fit_shape']} components (areas in unknown units x min):")
    print(comp.round({"apex_min": 3, "sigma_min": 3, "tau_min": 3, "area_220": 0, "area_254": 0, "A254/A220": 3}).to_string(index=False))
    sm = main["summary"]
    print("  " + "; ".join(f"{wl}: rms/noise {sm.loc['fit residual rms', wl] / bl['noise_sd'][wl]:.1f}, "
                           f"components/trapezoid {sm.loc['components / trapezoid in fit window', wl]:.3f}" for wl in sm.columns))

    print("\nPLA2 % of total area by case:")
    print(fit["area_sensitivity"].map(lambda v: f"{v:.1f}" if isinstance(v, float) else v).to_string())

    et = eps["table"]
    print(f"\nepsilon_214 (M^-1 cm^-1): PLA2 {et.loc['PLA2', 'weighted epsilon_214']:,.0f} "
          f"({et.loc['PLA2', 'n proteins']:.0f} proteins, {et.loc['PLA2', 'abundance %']:.2f} %), "
          f"non-PLA2 {et.loc['non-PLA2', 'weighted epsilon_214']:,.0f} ({et.loc['non-PLA2', 'n proteins']:.0f} proteins, "
          f"{et.loc['non-PLA2', 'abundance %']:.2f} %); ratio {eps['epsilon_ratio']:.3f} (length ratio {eps['length_ratio']:.3f}; "
          f"all other types {eps['epsilon_ratio_all_other']:.3f})")
    print("mol % PLA2 at 220 nm by case:")
    print(mol["mol_sensitivity"].round(1).to_string())
    print(f"  range {mol['mol_range'][0]:.1f} - {mol['mol_range'][1]:.1f} mol %")
    print()


# --- Figures: one panel (or panel pair) per species; styling is set here -------------------------


def _species_title(ax, species, text=""):
    ax.set_title(f"{species}{': ' + text if text else ''}", fontsize=9, style="italic", loc="left")


def plot_baseline_residuals(baseline_results):
    """Anchor residual (raw - baseline) for every polynomial order; one row per species, one column per wavelength.
    The chosen order is drawn thicker and the excluded stretch is hatched. Returns (fig, axes)."""
    order_linestyles = {1: ":", 2: "-.", 3: "--", 4: "-", 5: (0, (1, 4)), 6: (0, (12, 3))}  # one line style per order
    n = len(baseline_results)
    wavelengths = list(next(iter(baseline_results.values()))["order"])
    fig, axes = plt.subplots(n, len(wavelengths), sharex=True, figsize=(11, 1.9 * n + 0.6), squeeze=False)
    for row, (species, bl) in enumerate(baseline_results.items()):
        t = bl["time_min"]
        anchors = ~protein_mask(t, bl["exclude_min"])
        orders = sorted({k for _, k in bl["baselines"]})
        for col, wl in enumerate(wavelengths):
            ax = axes[row, col]
            for k in orders:
                ax.plot(t, np.where(anchors, bl["raw"][wl] - bl["baselines"][(wl, k)], np.nan), color="black",
                        linestyle=order_linestyles.get(k, "-"), linewidth=1.4 if k == bl["order"][wl] else 0.8, label=f"order {k}")
            ax.axvspan(*bl["exclude_min"], facecolor="0.92", hatch="//", edgecolor="0.7")
            ax.axhline(0, color="gray", linewidth=0.5)
            _species_title(ax, species, f"A$_{{{wl[:3]}}}$, chosen order {bl['order'][wl]} (thick)")
            if col == 0:
                ax.set_ylabel("anchor residual\n(unknown units)")
    axes[0, -1].legend(fontsize=7, ncol=3, loc="upper right")
    for ax in axes[-1]:
        ax.set_xlabel("Retention time (min)")
    fig.tight_layout()
    return fig, axes


def plot_offset_scans(offset_results):
    """Number of large peak tops inside their fraction at each offset, against the 95 % range of random fraction
    sets; one panel per species. Returns (fig, axes)."""
    n = len(offset_results)
    fig, axes = plt.subplots(n, 1, sharex=True, figsize=(8, 1.7 * n + 0.6), squeeze=False)
    for ax, (species, o) in zip(axes[:, 0], offset_results.items()):
        ax.fill_between(o["offsets_min"], *np.percentile(o["null_counts"], [2.5, 97.5], axis=0), facecolor="0.85",
                        label="random fraction sets, 95 % range")
        ax.plot(o["offsets_min"], np.median(o["null_counts"], axis=0), color="0.4", linestyle="--", label="random sets, median")
        ax.plot(o["offsets_min"], o["n_inside"], color="black", linestyle="-", label="fraction table")
        ax.axvline(o["best_offset_min"], color="black", linestyle=":", label="best offset")
        ax.set_ylabel(f"tops inside\n(of {o['peaks_min'].size})")
        _species_title(ax, species, f"best {o['best_offset_min']:+.3f} min, chance p = {o['p_chance']:.3f}")
    axes[0, 0].legend(fontsize=7, ncol=2, loc="upper left")
    axes[-1, 0].set_xlabel("Offset subtracted from UV times (min)")
    fig.tight_layout()
    return fig, axes


def plot_pla2_identifications(results, fraction_width_min):
    """Baseline-corrected A220 in each species' fit window, PLA2 fractions hatched, and the matched UV feature
    marked by its shape; one panel per species. Returns (fig, axes)."""
    shape_markers = {"local maximum": "^", "shoulder": "o", "no match within fraction": "X"}  # one marker per peak shape
    n = len(results)
    fig, axes = plt.subplots(n, 1, figsize=(8, 1.9 * n + 0.6), squeeze=False)
    for ax, (species, r) in zip(axes[:, 0], results.items()):
        t, y = r["identification"]["time_min"], r["baseline"]["signals"]["220 nm"]
        matches = r["identification"]["pla2_matches"]
        win = r["identification"]["fit_window_min"]
        m = protein_mask(t, win)
        ax.plot(t[m], y[m], color="black", linewidth=0.8)
        for fraction_time in matches["reported fraction time (min)"]:
            ax.axvspan(fraction_time, fraction_time + fraction_width_min, facecolor="0.9", hatch="//", edgecolor="0.6")
        for shape, marker in shape_markers.items():
            centers = matches.loc[matches["peak shape"] == shape, "nearest chromatogram peak center (min)"].to_numpy()
            ax.plot(centers, np.interp(centers, t, y), marker, markersize=8, markerfacecolor="white",
                    markeredgecolor="black", linestyle="none")
        ax.set_xlim(*win)
        ax.set_ylabel("A$_{220}$\n(unknown units)")
        _species_title(ax, species)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor="0.9", hatch="//", edgecolor="0.6", label="PLA2 fraction (+0.1 min)")]
    handles += [plt.Line2D([], [], marker=m, linestyle="none", markerfacecolor="white", markeredgecolor="black", label=f"UV center: {s}")
                for s, m in shape_markers.items()]
    axes[0, 0].legend(handles=handles, fontsize=7, loc="upper left")
    axes[-1, 0].set_xlabel("Retention time (min)")
    fig.tight_layout()
    return fig, axes


def plot_final_fits(results, wavelength):
    """For each species: the corrected trace in the fit window, the sum of the chosen-shape components and each
    component styled by toxin class (top), and the residual of the chosen shape (solid) and of the other shape
    (dotted, 220 nm only) with +/- noise sd (bottom). One subfigure per species keeps each fit next to its
    residual. Returns (fig, axes), axes[i] = (fit axis, residual axis) of species i."""
    # fitted components by toxin class: hatched for any PLA2, line style for the rest, so no meaning is carried by color
    class_styles = {"PLA2": {"hatch": "///"}, "PLA2 + other": {"hatch": "xxx"}, "non-PLA2": {"linestyle": "-."},
                    "unidentified": {"linestyle": ":"}}
    n = len(results)
    fig = plt.figure(figsize=(9, 3.1 * n), layout="constrained")
    subfigs = np.atleast_1d(fig.subfigures(n, 1, hspace=0.04))
    axes = []
    for sub, (species, r) in zip(subfigs, results.items()):
        f = r["fit"]
        ax, ax_res = sub.subplots(2, 1, sharex=True, height_ratios=[2.2, 1], gridspec_kw={"hspace": 0.0})
        axes.append((ax, ax_res))
        main = f["main"]
        in_win = main["final_fit"]["in_win"]
        t = f["time_min"][in_win]
        y = f["signals"][wavelength][in_win]
        curves = main["curves"][wavelength][:, in_win]
        ax.plot(t, y, color="black", linewidth=0.9, label=f"corrected A$_{{{wavelength[:3]}}}$")
        ax.plot(t, curves.sum(axis=0), color="0.45", linestyle="--", linewidth=1.0, label="sum of components")
        shown = set()
        for curve, cls in zip(curves, main["assigned"]["class"]):
            style = class_styles[cls]
            label = cls if cls not in shown else None
            shown.add(cls)
            if "hatch" in style:
                ax.fill_between(t, curve, facecolor="none", edgecolor="0.3", hatch=style["hatch"], linewidth=0.6, label=label)
            else:
                ax.plot(t, curve, color="0.3", linestyle=style["linestyle"], linewidth=1.0, label=label)
        ax.set_ylabel(f"A$_{{{wavelength[:3]}}}$\n(unknown units)")
        _species_title(ax, species, f"{f['fit_shape']} components at {wavelength}")
        ax.legend(fontsize=6.5, loc="upper left", ncol=2)
        ax_res.plot(t, y - curves.sum(axis=0), color="black", linewidth=0.7, label=f"{f['fit_shape']} residual")
        if wavelength == "220 nm":
            other = [s for s in f["by_shape"] if s != f["fit_shape"]][0]
            ax_res.plot(t, f["by_shape"][other]["final_fit"]["resid"], color="0.5", linestyle=":", linewidth=0.8,
                        label=f"{other} residual")
        for sign in (1, -1):
            ax_res.axhline(sign * r["baseline"]["noise_sd"][wavelength], color="0.4", linestyle="--", linewidth=0.6,
                           label="$\\pm$ noise sd" if sign == 1 else None)
        ax_res.axhline(0, color="gray", linewidth=0.4)
        ax_res.set_ylabel("residual")
        ax_res.set_xlim(t[0], t[-1])
        ax_res.legend(fontsize=6.5, loc="lower right", ncol=3)
    axes[-1][1].set_xlabel("Retention time (min)")
    return fig, axes


def plot_pla2_comparison(results, kazandjian_pla2, reference_pla2):
    """PLA2 % per species from the epsilon-corrected mol % (with the range over sensitivity cases as a bar),
    the Kazandjian %TIC and the Nguyen %mol, each with its own marker. Returns (fig, ax)."""
    fig, ax = plt.subplots(figsize=(9, 4.5))
    x = np.arange(len(results))
    dx = {"mol": -0.18, "ka": 0.0, "ng": 0.18}  # horizontal position of each source within a species
    way_markers = {"mixed as PLA2": "^", "mixed as non-PLA2": "v"}
    for i, (species, r) in enumerate(results.items()):
        first = i == 0
        for way, marker in way_markers.items():
            ax.plot(x[i] + dx["mol"], r["mol"]["mol_percent"][way], marker, color="black", markersize=7, linestyle="none",
                    label=f"mol % (epsilon-corrected), mixed counted {way[6:]}" if first else None)
        ax.vlines(x[i] + dx["mol"], *r["mol"]["mol_range"], color="black", linewidth=1.2,
                  label="mol % range over sensitivity cases" if first else None)
        ax.plot(x[i] + dx["ka"], kazandjian_pla2[species], "s", color="black", markerfacecolor="none", markersize=7,
                linestyle="none", label="Kazandjian (top-down, %TIC)" if first else None)
        ax.plot(x[i] + dx["ng"], reference_pla2.get(species, np.nan), "D", color="black", markersize=6,
                linestyle="none", label="Nguyen (bottom-up, %mol)" if first else None)
    ax.set_xticks(x, [s.replace(" ", "\n", 1) for s in results], fontstyle="italic")
    ax.set_xlim(-0.5, len(results) - 0.5)
    ax.set_ylim(0, None)
    ax.set_ylabel("PLA2 (% of total protein)")
    ax.set_title("PLA2 from RP-HPLC-UV and from proteomics", loc="left", fontsize=10)
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    return fig, ax


def plot_unmix_ratios(unmix_results, other_toxin):
    """A254/A220 of every pure PLA2, pure other_toxin and mixed component of each species' main fit, one marker
    per class, with each pure class's mean +/- sd as a bar. unmix_results: species -> species_unmixing result.
    Returns (fig, ax)."""
    styles = {"PLA2": ("^", "black", "pure PLA2"), other_toxin: ("s", "none", f"pure {other_toxin}"),
              "mixed": ("X", "black", "mixed PLA2 + other")}  # marker, face, legend label; shape carries the class
    dx = {"PLA2": -0.2, other_toxin: 0.0, "mixed": 0.2}  # horizontal position of each class within a species
    fig, ax = plt.subplots(figsize=(9, 4.5))
    shown = set()
    for i, (species, u) in enumerate(unmix_results.items()):
        main = u["main"]
        groups = {label: main["components"].loc[main["components"]["class"] == label, "ratio"].to_numpy()
                  for label in ("PLA2", other_toxin)}
        groups["mixed"] = main["splits"]["ratio"].to_numpy()
        for label, ratios in groups.items():
            marker, face, text = styles[label]
            ax.plot(np.full(ratios.size, i + dx[label]), ratios, marker, markerfacecolor=face, markeredgecolor="black",
                    color="black", markersize=7, linestyle="none", label=text if label not in shown and ratios.size else None)
            if ratios.size:
                shown.add(label)
            if label != "mixed" and ratios.size > 1:
                m, s = main["classes"].loc[label, ["mean", "sd"]]
                ax.errorbar(i + dx[label] + 0.07, m, yerr=s, fmt="_", color="0.4", capsize=3,
                            label="class mean $\\pm$ sd" if "bar" not in shown else None)
                shown.add("bar")
    ax.set_xticks(range(len(unmix_results)), [s.replace(" ", "\n", 1) for s in unmix_results], fontstyle="italic")
    ax.set_xlim(-0.5, len(unmix_results) - 0.5)
    ax.set_ylabel("A$_{254}$ / A$_{220}$ component area ratio\n(dimensionless)")
    ax.set_title("Aromaticity ratio of fitted components, main fit", loc="left", fontsize=10)
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    return fig, ax


# --- Cross-species comparison of method accuracy (task 014) ------------------------------------------------------
# One comparison = the HPLC mol % of each species (task 012 Monte Carlo, all sources) against one reference
# (Nguyen %mol or Kazandjian %TIC). Nothing here sets the accuracy bar or decides which species are left out;
# those are notebook parameters.

SPECIES_MARKERS = {"Hemachatus haemachatus": "o", "Naja haje": "v", "Naja nigricollis": "s", "Naja naja": "D",
                   "Naja pallida": "^"}  # one marker per species, so no meaning is carried by color


def mixed_pla2_fraction(summary, wavelength):
    """Fraction of the PLA2 area (mixed counted as PLA2) that is in mixed PLA2 + other components, from an
    integrate_species summary; NaN if the species has no PLA2 area."""
    with_mixed = summary.loc[f"PLA2 area ({SHOULDER_WAYS[0]})", wavelength]
    pure = summary.loc[f"PLA2 area ({SHOULDER_WAYS[1]})", wavelength]
    return (with_mixed - pure) / with_mixed if with_mixed > 0 else np.nan


def detection_limit_mol(fit_result, eps_table, wavelength, k_residual):
    """PLA2 mol % of the smallest Gaussian peak that could be told apart from the misfit of the main fit:
    height = k_residual x the fit residual rms at `wavelength` (signal units), sigma = the median sigma (min) of the
    main-fit components whose sigma is not at a bound, counted as PLA2 against the rest of the total area and
    corrected with the weighted class epsilons. Returns a dict of the inputs and the limit."""
    main = fit_result["main"]
    s, assigned = main["summary"], main["assigned"]
    free = ~assigned["at_bound"].astype(str).str.contains("sigma_min")
    sigma = float(assigned.loc[free, "sigma_min"].median())  # min
    height = k_residual * s.loc["fit residual rms", wavelength]  # signal units
    area = height * sigma * np.sqrt(2 * np.pi)  # signal units x min
    total = s.loc["total area", wavelength]
    eps_pla2, eps_non = eps_table.loc[["PLA2", "non-PLA2"], "weighted epsilon_214"]
    return {"peak height": height, "sigma (min)": sigma, "peak area": area, "area % of total": 100 * area / total,
            "LOD mol %": mol_percent(area, total - area, eps_pla2, eps_non)}


def reference_rms_spread(reference_budget, species):
    """Root mean square of Nguyen minus Kazandjian (percentage points) over `species`: how far apart the two
    proteomic references typically are."""
    d = reference_budget.loc[list(species), "Nguyen - Kazandjian (pp)"].to_numpy(float)
    return float(np.sqrt(np.mean(d ** 2)))


def comparison_table(mc_all, reference, u_ref, mixed_fraction, lod_species, lod_mol):
    """One row per species with a reference value: the HPLC Monte Carlo median and interval (mol %), the reference
    and its u_ref, the difference HPLC - reference (pp), the relative error (% of the reference) and the mixed
    PLA2 fraction. mc_all: the "all sources" block of the task 012 Monte Carlo table (median, low, high).
    Species in lod_species are kept as rows with "in bias" False and their limit (< lod_mol[species]) in "LOD mol %"."""
    rows = {}
    for species in mc_all.index:
        ref = reference.get(species, np.nan)
        if not np.isfinite(ref):
            continue
        hplc = mc_all.loc[species, "median"]
        lod = species in lod_species
        rows[species] = {"HPLC median": hplc, "HPLC low": mc_all.loc[species, "low"], "HPLC high": mc_all.loc[species, "high"],
                         "reference": ref, "u_ref": u_ref.get(species, np.nan),
                         "difference (pp)": np.nan if lod else hplc - ref,
                         "relative error (%)": np.nan if lod else 100 * (hplc - ref) / ref,
                         "mixed PLA2 fraction": mixed_fraction[species],
                         "in bias": not lod, "LOD mol %": lod_mol.get(species, np.nan) if lod else np.nan}
    return pd.DataFrame(rows).T.infer_objects()


def agreement_stats(table, ci_level):
    """Agreement of HPLC with one reference over the species with "in bias" True: n, mean bias with a t-based CI
    (df = n - 1), sd of the differences, RMSE (pp), mean and mean absolute relative error (%), and the signs of
    the differences. Returns a Series."""
    used = table[table["in bias"]]
    d = used["difference (pp)"].to_numpy(float)
    rel = used["relative error (%)"].to_numpy(float)
    n = d.size
    mean, sd = d.mean(), d.std(ddof=1)
    half = stats.t.ppf(0.5 + ci_level / 2, n - 1) * sd / np.sqrt(n)
    return pd.Series({"n": n, "df": n - 1, "mean bias (pp)": mean, "CI low (pp)": mean - half, "CI high (pp)": mean + half,
                      "t critical": stats.t.ppf(0.5 + ci_level / 2, n - 1), "sd of differences (pp)": sd,
                      "RMSE (pp)": np.sqrt(np.mean(d ** 2)), "mean relative error (%)": rel.mean(),
                      "mean |relative error| (%)": np.abs(rel).mean(),
                      "signs": "".join("+" if x > 0 else "-" for x in d)})


def accuracy_verdict(agreement, bar):
    """The accuracy-bar tests for one comparison: |mean bias| < bar, and the stricter whole-CI-inside +/- bar."""
    return pd.Series({"bar (pp)": bar, "|mean bias| < bar": bool(abs(agreement["mean bias (pp)"]) < bar),
                      "CI inside +/- bar": bool(-bar < agreement["CI low (pp)"] and agreement["CI high (pp)"] < bar)})


def plot_parity(tables, bar, axis_labels):
    """Parity plot, one panel per comparison: HPLC Monte Carlo median with its interval (vertical bar) against the
    reference with +/- u_ref (horizontal bar), a marker per species, the y = x line and y = x +/- bar. A species
    left out of the bias is drawn at its detection limit with a downward arrow. tables: name -> comparison_table;
    axis_labels: name -> x-axis label. Returns (fig, axes)."""
    fig, axes = plt.subplots(1, len(tables), figsize=(5.2 * len(tables), 5.4), squeeze=False)
    axes = axes[0]
    hi = max(max(t["reference"].max(), t["HPLC high"].max()) for t in tables.values()) * 1.08
    for ax, (name, t) in zip(axes, tables.items()):
        ax.plot([0, hi], [0, hi], "-", color="black", linewidth=1, label="y = x")
        ax.plot([0, hi], [bar, hi + bar], ":", color="0.4", linewidth=1, label=f"y = x $\\pm$ bar ({bar:.1f} pp)")
        ax.plot([0, hi], [-bar, hi - bar], ":", color="0.4", linewidth=1)
        for species, row in t.iterrows():
            m = SPECIES_MARKERS[species]
            xerr = row["u_ref"] if np.isfinite(row["u_ref"]) else None
            if row["in bias"]:
                yerr = [[row["HPLC median"] - row["HPLC low"]], [row["HPLC high"] - row["HPLC median"]]]
                ax.errorbar(row["reference"], row["HPLC median"], yerr=yerr, xerr=xerr, fmt=m, color="black",
                            markerfacecolor="white", markersize=8, capsize=3, linewidth=1, label=species)
            else:
                ax.errorbar(row["reference"], row["LOD mol %"], yerr=2.5, uplims=True, xerr=xerr, fmt=m, color="black",
                            markerfacecolor="0.6", markersize=8, capsize=3, linewidth=1,
                            label=f"{species} (< {row['LOD mol %']:.2f} mol %, LOD)")
        ax.set_xlim(-3, hi)
        ax.set_ylim(-3, hi)
        ax.set_aspect("equal")
        ax.set_xlabel(axis_labels[name])
        ax.set_ylabel("PLA2, RP-HPLC-UV (mol %)\nMonte Carlo median, 95 % interval")
        ax.set_title(f"vs {name}", loc="left", fontsize=10)
        ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    return fig, axes


def plot_bias_vs_mixed(tables, bar, fill, x_shift):
    """Each species' difference HPLC - reference (pp, with the Monte Carlo interval as a bar) against the fraction
    of its PLA2 area in mixed peaks: a marker per species, filled or open per comparison (fill: name ->
    markerfacecolor), shifted by x_shift[name] so the two comparisons do not overlap. Descriptive only.
    Returns (fig, ax)."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.axhline(0, color="black", linewidth=1)
    for sign in (1, -1):
        ax.axhline(sign * bar, color="0.4", linestyle=":", linewidth=1, label=f"$\\pm$ bar ({bar:.1f} pp)" if sign > 0 else None)
    for name, t in tables.items():
        for species, row in t[t["in bias"]].iterrows():
            d = row["difference (pp)"]
            yerr = [[row["HPLC median"] - row["HPLC low"]], [row["HPLC high"] - row["HPLC median"]]]
            ax.errorbar(row["mixed PLA2 fraction"] + x_shift[name], d, yerr=yerr, fmt=SPECIES_MARKERS[species],
                        color="black", markerfacecolor=fill[name], markersize=8, capsize=3, linewidth=1,
                        label=f"{species}, vs {name}")
    ax.set_xlim(-0.08, 1.12)
    ax.set_xlabel("PLA2 area in mixed PLA2 + other peaks\n(fraction of PLA2 area, dimensionless; main fit, 220 nm)")
    ax.set_ylabel("HPLC $-$ reference (percentage points)")
    ax.set_title("Difference from the reference vs mixed-peak PLA2", loc="left", fontsize=10)
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    return fig, ax


def summary_page(question, finding, panels, sources, figsize=(8.5, 11), font_size=8):
    """One-page visual summary: the question (first line, bold), the main finding with its uncertainty (second line),
    figure 1 full width, figures 2 and 3 side by side, each with its one-sentence caption under it, and the data
    sources at the foot. panels: three (draw, caption) pairs, draw(ax) drawing one figure into ax. Positions are in
    inches from the bottom-left corner of a letter page. Returns the figure."""
    import textwrap
    w, h = figsize

    def wrap(text, width_in, size=font_size):
        """Wrap each line of text on its own (a line break in text is kept); a line starting with a bullet wraps
        with a hanging indent."""
        width = int(width_in * 72 / (0.55 * size))  # average character about 0.55 x the font size wide
        return "\n".join(textwrap.fill(line, width, subsequent_indent="   " if line.startswith("•") else "")
                         for line in text.split("\n"))

    def axes_in(left, bottom, width, height):
        return fig.add_axes([left / w, bottom / h, width / w, height / h])

    with plt.rc_context({"font.size": font_size}):
        fig = plt.figure(figsize=figsize)
        margin = 0.5
        text_w = w - 2 * margin
        fig.text(margin / w, (h - 0.45) / h, wrap(question, text_w, font_size + 3), fontsize=font_size + 3,
                 weight="bold", va="top")
        fig.text(margin / w, (h - 0.95) / h, wrap(finding, text_w, font_size + 1), fontsize=font_size + 1, va="top")

        slots = [((0.95, 6.35, 7.05, 1.75), (margin, 5.85, text_w)),  # figure 1: axes (left, bottom, width, height), caption (left, top, width)
                 ((0.95, 2.75, 2.9, 2.5), (margin, 2.15, 3.6)),       # figure 2
                 ((5.55, 2.75, 2.45, 2.5), (4.35, 2.15, 3.65))]       # figure 3 (room on the left for source names)
        for n, ((draw, caption), (ax_rect, (cl, ct, cw))) in enumerate(zip(panels, slots), start=1):
            ax = axes_in(*ax_rect)
            draw(ax)
            fig.text(cl / w, ct / h, wrap(f"Figure {n}. {caption}", cw), fontsize=font_size, va="top")

        fig.text(margin / w, 1.2 / h, "Data sources", fontsize=font_size, weight="bold", va="top")
        fig.text(margin / w, 1.05 / h, "\n".join(wrap(s, text_w, font_size - 1) for s in sources),
                 fontsize=font_size - 1, va="top", linespacing=1.3)
    return fig
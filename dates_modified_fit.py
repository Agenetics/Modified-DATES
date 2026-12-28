"""Modified DATES fitter, with an optional quick screening mode.

    python dates_modified_fit_v4.py --path dates_out
    python dates_modified_fit_v4.py --path dates_out --fast
    python dates_modified_fit_v4.py --dir_list folders.txt --jobs 4

Ordinary runs use 100 seeded starts, 300 dpi PNG plots, and Excel summaries.
--fast uses 12 starts and skips PNG creation. It may select a different fit.
By default each .fit is matched to exactly one data column of its .out using
the fitted bins. The same column and bins are used for chromosome files.
--no-match-jackknife explicitly uses legacy column 2 and skips unreadable
chromosome files. --audit-only checks inputs and prints the matching summary.
Use --batch-root simulations to refit completed folders, or append --audit-only
to inspect dates_out folders without fitting. Each fit saves a JSON audit.
Weights come from the paired .jin, a local marker file, a pipeline sim.snp,
or equal weights with a warning. Requires SciPy >=1.9.
Both modes use the same bounds, distance filters, jackknife, quality criteria,
parallel starts, cached input data and optimized two-point derivatives.
Explicit --starts, --plot or --no-plot override the selected preset.
MDATES_JOBS is optional. Prior shell settings for starts and plots are ignored.
Use --scipy-diff to compare with SciPy's generic two-point differences.
"""

# Build #2026.12.24.01 - Modified-DATES Pipeline (Aligned with Web Modified-DATES Build #2026.12.07.11)
# Features: Multi-Directory Input (--dir_list), Reproducible Seed (--seed, default 77),
# Modified_dates_results Folder Naming, .fit-Only Input Filtering,
# Strict Chromosomal Jackknife Detection (chr 1-22) with Explicit Missing-File Errors,
# Configurable Delta AIC Threshold, DATES Fallback,
# Red "No Valid Fit" Plot Badge, Flat 1-Row Summary Excel Outputs.

import time

_IMPORT_START = time.perf_counter()
import argparse
import json
from collections import Counter
import sys
from pathlib import Path
import re
import os
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import lru_cache

if __name__ == "__main__":
    for key in (
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OMP_NUM_THREADS",
        "BLIS_NUM_THREADS",
    ):
        os.environ[key] = "1"
import numpy as np
import scipy
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd
from scipy.optimize import curve_fit

# ==============================================================================
# DEFAULT PARAMETERS & MODEL SELECTION ASSUMPTIONS
# ==============================================================================
DEFAULT_PATH = str(
    Path(__file__).resolve().parent / "SPGT_SI_Sintashta_DATES_Output_Folder_example"
)
DEFAULT_DIR_LIST = None
DEFAULT_OUTPUT_SUBDIR = "Modified_dates_results"
DEFAULT_MASTER_DIR_LIST_EXCEL = "combined_summary_fits.xlsx"
DEFAULT_SUMMARY_EXCEL_NAME = "summary_fits.xlsx"
FILE_EXTENSIONS = ["*.fit"]
IGNORED_STEMS = {"help", "readme", "license", "notes", "info"}

# Distance Filtering & Fitting Defaults
DEFAULT_MIN_DIST = 0.45  # Minimum genetic distance in cM (recommended: 0.45)
DEFAULT_MAX_DIST = 100.0  # Maximum genetic distance in cM (recommended: 100.0)
MIN_DATA_POINTS = 6  # Minimum bins required to read and fit a sample
DEFAULT_N_RUNS = 100  # Multi-start iterations for double exponential fit
FAST_N_RUNS = 12
DEFAULT_SEED = 77  # Random seed for reproducible multi-start initialization
SINGLE_EXP_BOUNDS = ([0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf])
DOUBLE_EXP_BOUNDS = (
    [0.0, 1e-6, 0.0, 1e-6, -np.inf],
    [np.inf, 10.0, np.inf, 10.0, np.inf],
)
MIN_VALID_JACKKNIFE_CHROMS = 3  # Minimum valid chromosomal fits required for SE

# Model Selection & Quality Thresholds
DELTA_AIC_THRESHOLD = (
    12.0  # Delta AIC (1-Exp - 2-Exp) cutoff (> threshold; recommended range: 6-20)
)
SINGLE_EXP_MIN_Z = (
    2.0  # Hardcoded minimum Z (mean / SE) ratio for 1-Exp (matches DATES)
)
MIN_MEAN_TO_SE_RATIO = (
    2.25  # Minimum mean / SE (Z) ratio required to retain 2-Exp T1/T2
)
MIN_VALID_PARAM_VALUE = 0.01  # Minimum value required for a valid T estimate (>= 0.01)
MIN_VALID_SE_VALUE = 0.01  # Minimum value required for a valid SE estimate (>= 0.01)

# Excel Formatting Defaults
EXCEL_HEADER_HEIGHT = 24
EXCEL_ROW_HEIGHT = 20
EXCEL_DEFAULT_DECIMALS = 2
OUTPUT_COLUMNS = [
    "Folder",
    "FILE",
    "N_PTS",
    "DATES GEN",
    "DATES SE",
    "1-EXP GEN1",
    "1-EXP SE",
    "2-EXP GEN1",
    "2-EXP SE1",
    "2-EXP GEN2",
    "2-EXP SE2",
    "DELTA AIC",
    "CHOSEN T1",
    "CHOSEN T1 SE",
    "CHOSEN T2",
    "CHOSEN T2 SE",
]
# ==============================================================================


def clean_path_str(p_str):
    """Strips whitespace, surrounding single/double quotes, and replaces backslashes with forward slashes."""
    if not p_str:
        return ""
    return str(p_str).strip().strip("'\"").replace("\\", "/")


def single_exp(d, A, lam, c):
    """Single exponential decay model: y(d) = A * exp(-(g-1) * d) + c (lam = g/100, d in cM)"""
    return A * np.exp(-(lam - 0.01) * d) + c


def double_exp(d, A1, lam1, A2, lam2, c):
    """Double exponential decay model: y(d) = A1 * exp(-(g1-1) * d) + A2 * exp(-(g2-1) * d) + c (lam = g/100, d in cM)"""
    return A1 * np.exp(-(lam1 - 0.01) * d) + A2 * np.exp(-(lam2 - 0.01) * d) + c


def parse_jout_file(folder_path, file_stem=None):
    """Extracts DATES mean and std error from matching .jout/.out/.log file for this sample."""
    folder = Path(folder_path)
    if file_stem:
        candidates = [folder / f"{file_stem}{ext}" for ext in (".jout", ".out", ".log")]
        jout_files = [c for c in candidates if c.exists() and c.is_file()]
    else:
        jout_files = (
            sorted(folder.glob("*.jout"))
            + sorted(folder.glob("*.out"))
            + sorted(folder.glob("*.log"))
        )

    if not jout_files:
        return np.nan, np.nan

    for jf in jout_files:
        if not jf.is_file():
            continue
        try:
            content = jf.read_text(encoding="utf-8", errors="replace")
            m_mean = re.search(
                r"(?:mean|estimate|gen(?:erations)?)\s*[:=]\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)",
                content,
                flags=re.IGNORECASE,
            )
            m_se = re.search(
                r"(?:std\s*error|se|error)\s*[:=]\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)",
                content,
                flags=re.IGNORECASE,
            )
            if m_mean and m_se:
                return float(m_mean.group(1)), float(m_se.group(1))
        except Exception:
            continue

    return np.nan, np.nan


def compute_metrics(y_true, y_pred, num_params):
    """Calculates RSS, R-squared, AIC, and BIC."""
    n = len(y_true)
    residuals = y_true - y_pred
    rss = np.sum(residuals**2)

    tss = np.sum((y_true - np.mean(y_true)) ** 2)
    r2 = 1.0 - (rss / tss) if tss > 0 else np.nan

    if rss > 0 and n > num_params:
        aic = n * np.log(rss / n) + 2 * num_params
        bic = n * np.log(rss / n) + num_params * np.log(n)
    else:
        aic, bic = np.nan, np.nan

    return rss, r2, aic, bic


# Identifies this edition to the pipeline when resuming older runs.
JACKKNIFE_VERSION = 4
_SUFFIX = r"[:.\uf03a\uff1a]([0-9]+)$"


def _chromosome_number(path):
    m = re.search(_SUFFIX, Path(path).name)
    if not m:
        raise ValueError(f"Unrecognized chromosome suffix: {path}")
    return int(m.group(1))


@lru_cache(maxsize=32)
def _numeric_table(file_path):
    """Whitespace or CSV. Allow comments and one header, never drop malformed data bins."""
    path = Path(file_path)
    if path.suffix.lower() == ".txt" or path.stem.lower() in IGNORED_STEMS:
        raise ValueError(f"Not a DATES curve: {path.name}")
    try:
        import io

        lines = [
            line.partition("#")[0].strip()
            for line in path.read_text(encoding="utf-8-sig").splitlines()
        ]
        lines = [line for line in lines if line]
        if not lines:
            raise ValueError("Empty data")
        sep = "," if "," in lines[0] else r"\s+"
        df = pd.read_csv(io.StringIO("\n".join(lines)), sep=sep, header=None)
        raw = df.iloc[0, 0]
        df = df.apply(pd.to_numeric, errors="coerce")
        if (
            pd.isna(df.iloc[0, 0])
            and isinstance(raw, str)
            and re.search("[A-Za-z]", raw)
        ):
            df = df.iloc[1:]
        if df.empty:
            raise ValueError("Empty data")
        return df
    except (ValueError, OSError, UnicodeError, pd.errors.ParserError) as e:
        raise ValueError(f"Could not read {path}: {e}") from e


def load_dates_file(file_path, column=2):
    """Read distance and a one-based data column, reporting the offending file."""
    df = _numeric_table(Path(file_path))
    if not isinstance(column, (int, np.integer)) or column < 2:
        raise ValueError("The first column is distance. Choose a data column >= 2.")
    if df.shape[1] < column:
        raise ValueError(
            f"Requested column {column}, but {Path(file_path).name} has only {df.shape[1]} column(s)"
        )
    if len(df) < MIN_DATA_POINTS:
        raise ValueError(f"Insufficient numeric bins in {file_path}: {len(df)}")
    d = df.iloc[:, 0].to_numpy(dtype=float)
    y = df.iloc[:, column - 1].to_numpy(dtype=float)
    if not (np.isfinite(d).all() and np.isfinite(y).all()):
        raise ValueError(
            f"Missing or nonnumeric data in {file_path}, distance or column {column}"
        )
    if not np.all(np.diff(d) > 0):
        raise ValueError(f"Unordered or repeated distance bins in {file_path}")
    return d, y


load_dates_file.cache_clear = _numeric_table.cache_clear


@lru_cache(maxsize=2)
def get_chromosomal_jackknife_files(base_file_path):
    """Anchor to this exact stem. Accept native, dot, and Windows colon forms."""
    base = Path(base_file_path)
    pattern = re.compile(re.escape(base.stem) + r"\.out" + _SUFFIX, re.I)
    by_chrom = {}
    for path in base.parent.iterdir():
        m = pattern.fullmatch(path.name)
        if not m or not path.is_file():
            continue
        k = _chromosome_number(path)
        if not 1 <= k <= 22:
            continue
        if k in by_chrom:
            raise ValueError(
                f"Duplicate chromosome {k}: {path.name} and {by_chrom[k].name}"
            )
        by_chrom[k] = path
    return [by_chrom[k] for k in sorted(by_chrom)]


def _weight_file(path):
    # The matching DATES .jin stores the counts actually used in that run.
    jin = path.with_suffix(".jin")
    if jin.is_file():
        return jin
    candidates = [
        f
        for f in path.parent.iterdir()
        if f.is_file() and f.suffix.lower() in {".snp", ".map", ".bim"}
    ]
    exact = [f for f in candidates if f.stem.casefold() == path.stem.casefold()]
    candidates = exact or candidates
    if len(candidates) > 1:
        raise ValueError(
            f"Ambiguous weight files for {path.name}: {', '.join(sorted(f.name for f in candidates))}"
        )
    if candidates:
        return candidates[0]
    # Pipeline genotypes live one directory above dates_out, until cleanup.
    sim = path.parent.parent / "sim.snp"
    if (
        path.parent.name == "dates_out"
        and sim.is_file()
        and (sim.parent / "truth.json").is_file()
    ):
        return sim
    return None


@lru_cache(maxsize=2)
def load_snp_weights(base_file_path):
    """Prefer DATES counts. EIGENSTRAT uses column 2, PLINK uses column 1."""
    source = _weight_file(Path(base_file_path))
    if source is None:
        return {}
    suffix = source.suffix.lower()
    index = 1 if suffix == ".snp" else 0
    counts = {}
    with source.open(encoding="utf-8-sig") as f:
        for number, line in enumerate(f, 1):
            parts = line.partition("#")[0].split()
            if not parts:
                continue
            try:
                label = re.sub(r"^chr", "", parts[index], flags=re.I)
                if label.upper() in {"X", "Y", "M", "MT", "XY"}:
                    continue
                chrom = int(label)
                if not 1 <= chrom <= 22:
                    continue
                if suffix == ".jin":
                    if chrom in counts:
                        raise ValueError("Duplicate chromosome")
                    weight = float(parts[1])
                    if not np.isfinite(weight) or weight < 0:
                        raise ValueError("Invalid SNP count")
                    counts[chrom] = weight
                else:
                    if len(parts) < 2:
                        raise ValueError("Missing marker fields")
                    counts[chrom] = counts.get(chrom, 0) + 1
            except (ValueError, IndexError) as e:
                raise ValueError(
                    f"Bad chromosome or count in {source}, line {number}: {e}"
                ) from e
    if not any(counts.values()):
        raise ValueError(f"No positive chromosome SNP counts in {source}")
    return counts


def _align(bins, targets, path):
    """Find unique bins within tolerance on either side of the target distance."""
    if not np.isfinite(bins).all() or not np.all(np.diff(bins) > 0):
        raise ValueError(f"Unordered or invalid distance bins in {path}")
    lo = np.searchsorted(bins, targets - 1e-8, side="left")
    hi = np.searchsorted(bins, targets + 1e-8, side="right")
    if np.any((hi - lo) != 1) or np.any(np.diff(lo) <= 0):
        raise ValueError(f"Missing or ambiguous distance bins in {path}")
    return lo


def matched_column(path, d, y):
    """Return the unique one-based .out column matching every selected .fit bin."""
    full = Path(path).with_suffix(".out")
    if not full.is_file():
        raise FileNotFoundError(f"Missing paired .out: {full}")
    d = np.asarray(d, dtype=float)
    y = np.asarray(y, dtype=float)
    if (
        not len(d)
        or d.shape != y.shape
        or not np.all(np.isfinite(d))
        or not np.isfinite(y).all()
    ):
        raise ValueError(f"Invalid fit series in {path}")
    table = _numeric_table(full).to_numpy(dtype=float)
    idx = _align(table[:, 0], d, full)
    matches = [
        i + 1
        for i in range(1, table.shape[1])
        if np.allclose(table[idx, i], y, rtol=1e-10, atol=1e-11)
    ]
    if len(matches) != 1:
        raise ValueError(
            f"Cannot uniquely match {Path(path).name} to {full.name}: {len(matches)} matching columns {matches} in {len(d)} bins"
        )
    return matches[0]


def _jk_data(path, lo, hi, column, strict):
    xfull, _ = load_dates_file(path)
    targets = xfull[(xfull >= lo) & (xfull <= hi)]
    paths = get_chromosomal_jackknife_files(path)
    counts = load_snp_weights(path)
    source = _weight_file(Path(path))
    if strict:
        ids = {_chromosome_number(p) for p in paths}
        if source and source.suffix.lower() == ".jin":
            missing = sorted(k for k, v in counts.items() if v > 0 and k not in ids)
            if missing:
                raise ValueError(
                    f"{path}: missing chromosome files listed by {source.name}: {missing}"
                )
        if len(ids) < MIN_VALID_JACKKNIFE_CHROMS:
            raise ValueError(
                f"Only {len(ids)} chromosome files for {path}; need {MIN_VALID_JACKKNIFE_CHROMS}"
            )
    rows = []
    for f in paths:
        chrom = _chromosome_number(f)
        try:
            x, y = load_dates_file(f, column)
            if strict:
                idx = _align(x, targets, f)
                # Each deletion must contribute exactly the same in-range distances.
                if len(idx) != np.count_nonzero((x >= lo - 1e-8) & (x <= hi + 1e-8)):
                    raise ValueError(f"Extra or mismatched in-range bins in {f}")
            else:
                idx = (x >= lo) & (x <= hi)
            if counts and counts.get(chrom, 0) <= 0:
                raise ValueError(
                    f"No positive weight for chromosome {chrom} in {source}"
                )
            rows.append((chrom, x[idx], y[idx], float(counts.get(chrom, 1))))
        except (ValueError, OSError, IndexError) as e:
            if strict:
                raise
            print(f"  Skipping {f}: {e}", flush=True)
    return rows


def inspect_sample(path, lo, hi, match_jackknife=True):
    """Validate the files for a single sample, without running the optimizer."""
    for reader in (_numeric_table, get_chromosomal_jackknife_files, load_snp_weights):
        reader.cache_clear()
    d, y = load_dates_file(path)
    mask = (d >= lo) & (d <= hi)
    d, y = d[mask], y[mask]
    if len(d) < MIN_DATA_POINTS:
        raise ValueError(f"Insufficient fitted bins for {path}: {len(d)}")
    column = matched_column(path, d, y) if match_jackknife else 2
    rows = _jk_data(path, lo, hi, column, match_jackknife)
    source = _weight_file(Path(path))
    info = dict(
        file=Path(path).name,
        mode="matched" if match_jackknife else "legacy",
        column=int(column),
        bins=len(d),
        chromosomes=len(rows),
        weight_source=source.name if source else "equal (no counts found)",
        weights={str(i): w for i, _, _, w in rows},
    )
    if not source:
        print(
            f"  WARNING: no SNP counts for {path.name}; using equal weights.",
            flush=True,
        )
    return d, y, column, info


def dowtjack_se(g_full, g_jack, w_jack):
    """Weighted jackknife calculation retained from the previous fitter."""
    g_jack = np.array(g_jack, dtype=float)
    w_jack = np.array(w_jack, dtype=float)
    n = len(g_jack)

    if n < 2:
        return np.nan

    W = np.sum(w_jack)
    if W <= 0:
        return np.nan

    hi = W / w_jack
    pseudo = hi * g_full - (hi - 1.0) * g_jack

    ymean = np.mean(pseudo)
    diff = pseudo - ymean
    var = np.sum((diff**2) / (hi - 1.0)) / n

    return np.sqrt(var) if var >= 0 else np.nan


def report_stage(label, started, counts, cpu, attempted):
    elapsed = time.perf_counter() - started
    valid = [x for x in counts if x > 0]
    print(
        f"  {label}: {elapsed:.3f}s wall, {cpu:.3f}s summed fit CPU, "
        f"{len(valid)}/{attempted} converged, nfev median={np.median(valid) if valid else 0:g} "
        f"max={max(valid,default=0)}",
        flush=True,
    )


def _jk_task(task):
    d, y, initial = task
    single = len(initial) == 3
    model = single_exp if single else double_exp
    bounds = SINGLE_EXP_BOUNDS if single else DOUBLE_EXP_BOUNDS
    t = time.process_time()
    try:
        params, _, info, _, _ = curve_fit(
            model, d, y, p0=initial, bounds=bounds, maxfev=2000, full_output=True
        )
        gs = np.sort(params[1::2] * 100.0)
        return gs, info["nfev"], time.process_time() - t
    except (ValueError, RuntimeError, FloatingPointError, np.linalg.LinAlgError):
        return None, 0, time.process_time() - t


def jackknife(path, params, lo, hi, pool, column, strict=True, audit=None):
    start = time.perf_counter()
    paths = get_chromosomal_jackknife_files(path)
    rows = _jk_data(path, lo, hi, column, strict)
    arguments = [(x, y, params) for _, x, y, _ in rows]
    w = [v for _, _, _, v in rows]
    if w and len(set(w)) == 1:
        w = [1.0] * len(w)
    fits = list(pool.map(_jk_task, arguments) if pool else map(_jk_task, arguments))
    full = np.sort(params[1::2] * 100.0)
    report_stage(
        f"{len(full)}-exp jackknife",
        start,
        [r[1] for r in fits],
        sum(r[2] for r in fits),
        len(paths),
    )
    keep = [j for j, r in enumerate(fits) if r[0] is not None]
    if audit is not None:
        audit[f"{len(full)}exp_converged_chromosomes"] = [rows[j][0] for j in keep]
    if len(keep) != len(rows):
        print(
            f"  WARNING: {len(rows)-len(keep)} chromosome fit(s) did not converge for {len(full)}-exp in {path}."
        )
    if len(keep) < MIN_VALID_JACKKNIFE_CHROMS:
        print(f"  Insufficient jackknifes for {path}")
        return [np.nan] * len(full)
    dates = np.array([fits[j][0] for j in keep])
    return [
        dowtjack_se(g, dates[:, k], [w[j] for j in keep]) for k, g in enumerate(full)
    ]


def trysinglefit(
    file_path,
    d,
    y,
    min_dist=DEFAULT_MIN_DIST,
    max_dist=DEFAULT_MAX_DIST,
    pool=None,
    column=None,
    strict=True,
    audit=None,
):
    """Fits single exponential model and calculates Chromosomal Jackknife SE."""
    if column is None:
        column = matched_column(file_path, d, y) if strict else 2
    c_guess = np.min(y)
    A_guess = max(np.max(y) - c_guess, 1e-5)
    lam_guess = 0.05
    p0 = [A_guess, lam_guess, c_guess]
    bounds = SINGLE_EXP_BOUNDS

    try:
        popt, _ = curve_fit(single_exp, d, y, p0=p0, bounds=bounds, maxfev=10000)
        y_pred = single_exp(d, *popt)
        rss, r2, aic, bic = compute_metrics(y, y_pred, num_params=3)
        generations = popt[1] * 100.0
        generations_se = jackknife(
            file_path,
            popt,
            min_dist,
            max_dist,
            pool,
            column,
            strict=strict,
            audit=audit,
        )[0]

        return {
            "success": True,
            "params": popt,
            "A": popt[0],
            "lambda": popt[1],
            "c": popt[2],
            "generations": generations,
            "generations_se": generations_se,
            "rss": rss,
            "r2": r2,
            "aic": aic,
            "bic": bic,
            "y_pred": y_pred,
        }
    except Exception as e:
        if strict:
            raise
        return {"success": False, "error": str(e)}


def _jacobian_for(y):
    """Bound-aware forward differences of residuals in float64.

    Reuse the two unperturbed exponential vectors. Keep both subtractions
    involving y, and the original operation order, to match least_squares.
    """
    eps = np.sqrt(np.finfo(float).eps)

    def jac(d, a, u, b, v, c):
        da = eps * max(1.0, a)
        db = eps * max(1.0, b)
        du = eps * max(1.0, u)
        dv = eps * max(1.0, v)
        dc = eps * max(1.0, abs(c)) * (-1.0 if c < 0 else 1.0)
        if u + du > 10.0:
            du = -du
        if v + dv > 10.0:
            dv = -dv
        eu = np.exp(-(u - 0.01) * d)
        ev = np.exp(-(v - 0.01) * d)
        first = a * eu
        second = b * ev
        base = first + second + c - y
        rows = np.empty((5, d.size), dtype=float)
        rows[0] = ((a + da) * eu + second + c - y - base) / ((a + da) - a)
        rows[1] = (a * np.exp(-((u + du) - 0.01) * d) + second + c - y - base) / (
            (u + du) - u
        )
        rows[2] = (first + (b + db) * ev + c - y - base) / ((b + db) - b)
        rows[3] = (first + b * np.exp(-((v + dv) - 0.01) * d) + c - y - base) / (
            (v + dv) - v
        )
        rows[4] = (first + second + (c + dc) - y - base) / ((c + dc) - c)
        return rows.T

    return jac


def _solve_start(task):
    t = time.process_time()
    d, y, p0, scipy_diff = task
    try:
        jac = None if scipy_diff else _jacobian_for(y)
        popt, _, info, _, _ = curve_fit(
            double_exp,
            d,
            y,
            p0=p0,
            bounds=DOUBLE_EXP_BOUNDS,
            maxfev=5000,
            jac=jac,
            full_output=True,
        )
        rss = np.sum((y - double_exp(d, *popt)) ** 2)
        return rss, popt, info["nfev"], time.process_time() - t
    except (ValueError, RuntimeError, FloatingPointError, np.linalg.LinAlgError):
        return np.inf, None, 0, time.process_time() - t


def try100twofit(
    file_path,
    d,
    y,
    min_dist=DEFAULT_MIN_DIST,
    max_dist=DEFAULT_MAX_DIST,
    seed=DEFAULT_SEED,
    pool=None,
    starts=DEFAULT_N_RUNS,
    scipy_diff=False,
    column=None,
    strict=True,
    audit=None,
):
    """Build the same seeded starts in the parent and compare results in that order."""
    if column is None:
        column = matched_column(file_path, d, y) if strict else 2
    rng = np.random.default_rng(seed)
    best_result = None
    min_rss = np.inf
    c_base = np.min(y)
    A_base = max(np.max(y) - c_base, 1e-5)
    tasks = []
    for i in range(starts):
        if i == 0:
            p0 = [A_base * 0.6, 0.02, A_base * 0.4, 0.1, c_base]
        else:
            p0 = [
                rng.uniform(0.01, max(A_base * 2, 0.1)),
                rng.uniform(0.001, 0.5),
                rng.uniform(0.01, max(A_base * 2, 0.1)),
                rng.uniform(0.001, 0.5),
                rng.uniform(c_base - abs(c_base), c_base + abs(c_base) + 1e-5),
            ]

        tasks.append((d, y, p0, scipy_diff))

    started = time.perf_counter()
    counts = []
    cpu = 0.0
    answers = pool.map(_solve_start, tasks) if pool else map(_solve_start, tasks)
    winner = None
    for rss, params, nfev, used in answers:
        counts.append(nfev)
        cpu += used
        if params is not None and rss < min_rss:
            min_rss = rss
            winner = params
    report_stage("Double-exponential starts", started, counts, cpu, starts)
    if winner is not None:
        popt = winner
        y_pred = double_exp(d, *popt)
        rss, r2, aic, bic = compute_metrics(y, y_pred, num_params=5)
        if popt[1] > popt[3]:
            A1, lam1, A2, lam2 = popt[2], popt[3], popt[0], popt[1]
        else:
            A1, lam1, A2, lam2 = popt[0], popt[1], popt[2], popt[3]

        best_result = {
            "popt": popt,
            "A1": A1,
            "lambda1": lam1,
            "gen1": lam1 * 100.0,
            "A2": A2,
            "lambda2": lam2,
            "gen2": lam2 * 100.0,
            "c": popt[4],
            "rss": rss,
            "r2": r2,
            "aic": aic,
            "bic": bic,
            "y_pred": y_pred,
        }
    if best_result is None:
        return {"success": False, "error": "All optimization runs failed to converge."}

    gen1_se, gen2_se = jackknife(
        file_path,
        best_result["popt"],
        min_dist,
        max_dist,
        pool,
        column,
        strict=strict,
        audit=audit,
    )

    best_result["success"] = True
    best_result["params"] = best_result["popt"]
    best_result["gen1_se"] = gen1_se
    best_result["gen2_se"] = gen2_se

    return best_result


def plot_fit(
    d, y, single_res, double_res, chosen_t1, chosen_t2, use_dates, title, save_path=None
):
    """Generates exponential fit plot with residual sub-panel and top-left model status badge."""
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(8, 7), gridspec_kw={"height_ratios": [3, 1]}, sharex=True
    )

    ax1.scatter(d, y, color="black", alpha=0.6, s=18, label="Observed")
    d_smooth = np.linspace(np.min(d), np.max(d), 300)

    if single_res.get("success"):
        g1_v = single_res["generations"]
        g1_s = single_res.get("generations_se", np.nan)
        if g1_s is not None and not np.isnan(g1_s):
            lbl1 = f"1-Exp: {g1_v:.2f} ± {g1_s:.2f} gen"
        else:
            lbl1 = f"1-Exp: {g1_v:.2f} gen"
        ax1.plot(
            d_smooth,
            single_exp(d_smooth, *single_res["params"]),
            "r--",
            linewidth=2,
            label=lbl1,
        )

    if double_res.get("success"):
        g1_v = double_res["gen1"]
        g1_s = double_res.get("gen1_se", np.nan)
        g2_v = double_res["gen2"]
        g2_s = double_res.get("gen2_se", np.nan)

        str1 = (
            f"{g1_v:.2f} ± {g1_s:.2f}"
            if (g1_s is not None and not np.isnan(g1_s))
            else f"{g1_v:.2f}"
        )
        str2 = (
            f"{g2_v:.2f} ± {g2_s:.2f}"
            if (g2_s is not None and not np.isnan(g2_s))
            else f"{g2_v:.2f}"
        )
        lbl2 = f"2-Exp: {str1} & {str2} gen"
        ax1.plot(
            d_smooth,
            double_exp(d_smooth, *double_res["popt"]),
            "b-",
            linewidth=2,
            label=lbl2,
        )

    ax1.set_ylabel("Ancestry Covariance")
    ax1.set_title(title, fontsize=12, fontweight="bold")
    ax1.legend(loc="upper right", frameon=True, fontsize=9)
    ax1.grid(True, linestyle=":", alpha=0.5)

    is_double_chosen = not np.isnan(chosen_t2)
    if is_double_chosen:
        tick_text = "✓ 2-Exp Chosen"
        badge_color, badge_bg, badge_edge = "#006100", "#C6EFCE", "#006100"
    elif use_dates and not np.isnan(chosen_t1):
        tick_text = "✓ DATES Chosen"
        badge_color, badge_bg, badge_edge = "#006100", "#C6EFCE", "#006100"
    elif use_dates:
        tick_text = "No Valid Fit"
        badge_color, badge_bg, badge_edge = "#9C0006", "#FFC7CE", "#9C0006"
    else:
        tick_text = "✓ 1-Exp Chosen"
        badge_color, badge_bg, badge_edge = "#006100", "#C6EFCE", "#006100"

    ax1.text(
        0.12,
        0.95,
        tick_text,
        transform=ax1.transAxes,
        fontsize=9,
        fontweight="bold",
        color=badge_color,
        ha="left",
        va="top",
        bbox=dict(
            boxstyle="round,pad=0.25",
            facecolor=badge_bg,
            edgecolor=badge_edge,
            alpha=0.9,
        ),
    )

    ax2.axhline(0, color="gray", linestyle="--", alpha=0.7)

    if single_res.get("success"):
        res_single = y - single_res["y_pred"]
        ax2.scatter(
            d,
            res_single,
            color="red",
            marker="o",
            s=14,
            alpha=0.6,
            label="1-Exp Residuals",
        )

    if double_res.get("success"):
        res_double = y - double_res["y_pred"]
        ax2.scatter(
            d,
            res_double,
            color="blue",
            marker="s",
            s=14,
            alpha=0.6,
            label="2-Exp Residuals",
        )

    ax2.set_xlabel("Distance (cM)")
    ax2.set_ylabel("Residuals")
    ax2.legend(loc="best", frameon=True, fontsize=9)
    ax2.grid(True, linestyle=":", alpha=0.5)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)
        plt.close(fig)
    else:
        plt.show()


def is_valid_param(val, se, min_z=MIN_MEAN_TO_SE_RATIO):
    """Checks whether val and se are finite, >= 0.01, and satisfy val / se >= min_z."""
    if val is None or se is None:
        return False
    if not np.isfinite(val) or not np.isfinite(se):
        return False
    if val < MIN_VALID_PARAM_VALUE or se < MIN_VALID_SE_VALUE:
        return False
    if (val / se) < min_z:
        return False
    return True


def determine_chosen_t1_t2_and_se(
    row, delta_aic_threshold=DELTA_AIC_THRESHOLD, min_z=MIN_MEAN_TO_SE_RATIO
):
    """Applies model selection rules for CHOSEN T1, CHOSEN T1 SE, CHOSEN T2, and CHOSEN T2 SE."""
    d_aic = row.get("DELTA AIC", np.nan)
    jout_gen = row.get("DATES GEN", np.nan)
    jout_se = row.get("DATES SE", np.nan)

    g1_single = row.get("1-EXP GEN1", np.nan)
    se1_single = row.get("1-EXP SE", np.nan)
    valid_single = is_valid_param(g1_single, se1_single, min_z=SINGLE_EXP_MIN_Z) and (
        (g1_single / se1_single) > SINGLE_EXP_MIN_Z
    )

    use_double = (
        (d_aic is not None) and np.isfinite(d_aic) and (d_aic > delta_aic_threshold)
    )

    t1, t2 = np.nan, np.nan
    t1_se, t2_se = np.nan, np.nan
    if use_double:
        d_g1 = row.get("2-EXP GEN1", np.nan)
        d_se1 = row.get("2-EXP SE1", np.nan)
        d_g2 = row.get("2-EXP GEN2", np.nan)
        d_se2 = row.get("2-EXP SE2", np.nan)

        valid_d1 = is_valid_param(d_g1, d_se1, min_z=min_z)
        valid_d2 = is_valid_param(d_g2, d_se2, min_z=min_z)

        if valid_d1 and valid_d2:
            t1, t1_se, t2, t2_se = d_g1, d_se1, d_g2, d_se2
        elif valid_single:
            t1, t1_se = g1_single, se1_single
    elif valid_single:
        t1, t1_se = g1_single, se1_single

    use_dates = bool(np.isnan(t1) and np.isnan(t2))

    return t1, t1_se, t2, t2_se, use_dates


def export_excel_with_formatting(
    df, excel_path, delta_aic_threshold=DELTA_AIC_THRESHOLD
):
    """Creates a formatted Excel sheet with a flat 1-row header matching the web table."""
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Fit_Summary"

    header_fill = PatternFill(
        start_color="1F4E79", end_color="1F4E79", fill_type="solid"
    )
    header_font = Font(name="Calibri", size=10, color="FFFFFF", bold=True)

    green_fill = PatternFill(
        start_color="C6EFCE", end_color="C6EFCE", fill_type="solid"
    )
    green_font = Font(name="Calibri", size=10, color="006100", bold=True)

    red_fill = PatternFill(start_color="FFC7CE", end_color="FFC7CE", fill_type="solid")
    red_font = Font(name="Calibri", size=10, color="9C0006", bold=True)

    border_thin = Border(
        left=Side(style="thin", color="D9D9D9"),
        right=Side(style="thin", color="D9D9D9"),
        top=Side(style="thin", color="D9D9D9"),
        bottom=Side(style="thin", color="D9D9D9"),
    )

    header_border = Border(
        left=Side(style="thin", color="595959"),
        right=Side(style="thin", color="595959"),
        top=Side(style="thin", color="595959"),
        bottom=Side(style="thin", color="595959"),
    )

    col_names = list(df.columns) if len(df.columns) else list(OUTPUT_COLUMNS)
    ws.append(col_names)
    ws.row_dimensions[1].height = EXCEL_HEADER_HEIGHT

    for col_idx in range(1, len(col_names) + 1):
        cell = ws.cell(row=1, column=col_idx)
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.border = header_border

    default_fmt = "0." + ("0" * EXCEL_DEFAULT_DECIMALS)
    max_widths = [len(str(name)) for name in col_names]

    for row_idx, row_data in enumerate(df.values, start=2):
        ws.row_dimensions[row_idx].height = EXCEL_ROW_HEIGHT
        for col_idx, val in enumerate(row_data, start=1):
            col_name = col_names[col_idx - 1]
            cell = ws.cell(row=row_idx, column=col_idx)

            if isinstance(val, (float, np.floating)):
                if not np.isfinite(val):
                    cell.value = "-"
                    cell.alignment = Alignment(horizontal="center", vertical="center")
                    disp_len = 1
                else:
                    fval = float(val)
                    cell.value = fval
                    cell.number_format = default_fmt
                    cell.alignment = Alignment(horizontal="right", vertical="center")
                    disp_len = len(f"{fval:.{EXCEL_DEFAULT_DECIMALS}f}")
            elif isinstance(val, (int, np.integer)):
                ival = int(val)
                cell.value = ival
                cell.alignment = Alignment(
                    horizontal="center" if col_name == "N_PTS" else "right",
                    vertical="center",
                )
                disp_len = len(str(ival))
            elif isinstance(val, (bool, np.bool_)):
                sval = str(val)
                cell.value = sval
                cell.alignment = Alignment(horizontal="center", vertical="center")
                disp_len = len(sval)
            else:
                sval = str(val) if val is not None else "-"
                cell.value = sval
                cell.alignment = Alignment(horizontal="left", vertical="center")
                disp_len = len(sval)

            cell.border = border_thin
            if disp_len > max_widths[col_idx - 1]:
                max_widths[col_idx - 1] = disp_len

            if (
                col_name == "DELTA AIC"
                and isinstance(val, (float, np.floating))
                and np.isfinite(val)
            ):
                if float(val) > delta_aic_threshold:
                    cell.fill = green_fill
                    cell.font = green_font
                else:
                    cell.fill = red_fill
                    cell.font = red_font

    for col_idx, max_len in enumerate(max_widths, start=1):
        col_letter = get_column_letter(col_idx)
        col_name = col_names[col_idx - 1]
        if col_name in ("Folder", "FILE"):
            width = max(max_len + 4, 24)
        else:
            width = max(max_len + 3, 13)
        ws.column_dimensions[col_letter].width = width

    wb.save(excel_path)


def runfits(
    directory_path=None,
    dir_list_file=DEFAULT_DIR_LIST,
    min_dist=DEFAULT_MIN_DIST,
    max_dist=DEFAULT_MAX_DIST,
    delta_aic_threshold=DELTA_AIC_THRESHOLD,
    min_z=MIN_MEAN_TO_SE_RATIO,
    seed=DEFAULT_SEED,
    output_dir=None,
    pool=None,
    starts=DEFAULT_N_RUNS,
    no_plot=False,
    scipy_diff=False,
    match_jackknife=True,
    audit_only=False,
    batch_root=None,
):
    """Audit or fit one directory, a path list, or a simulation tree. Matching is the default."""
    dirs_to_process = []

    if batch_root:
        root = Path(batch_root).expanduser().resolve()
        dirs_to_process = [
            str(marker.parent / "dates_out")
            for marker in sorted(root.rglob("mdates.success"))
            if (marker.parent / "dates_out").is_dir()
        ]
        if audit_only:
            dirs_to_process = [
                str(p)
                for p in sorted(root.rglob("dates_out"))
                if p.is_dir() and "attempts" not in p.relative_to(root).parts
            ]
            if root.name == "dates_out":
                dirs_to_process.insert(0, str(root))
        if output_dir:
            raise ValueError(
                "Use the automatic per-replicate output folders in batch mode."
            )
    elif dir_list_file:
        clean_list_file = clean_path_str(dir_list_file)
        list_path = Path(clean_list_file)
        if not list_path.exists():
            raise FileNotFoundError(
                f"Directory list file does not exist: {dir_list_file}"
            )
        with open(list_path, "r") as f:
            for line in f:
                clean_line = clean_path_str(line)
                if clean_line and not clean_line.startswith("#"):
                    dirs_to_process.append(clean_line)
    elif directory_path:
        dirs_to_process.append(clean_path_str(directory_path))

    if not dirs_to_process:
        print("No valid directories specified.")
        return None

    results_list = []
    audit_rows = []
    errors = []

    suffix = "_matched" if match_jackknife else "_v3"
    if starts != DEFAULT_N_RUNS:
        suffix += f"_{starts}starts"
    total_dirs = len(dirs_to_process)
    for dir_idx, d_path in enumerate(dirs_to_process, start=1):
        progress = (
            f"[{dir_idx}/{total_dirs}] ({total_dirs - dir_idx} left) "
            if dir_list_file
            else ""
        )
        target_path = Path(d_path)
        if not target_path.exists():
            errors.append(f"Missing directory: {d_path}")
            continue

        out_path = (
            target_path / (DEFAULT_OUTPUT_SUBDIR + suffix)
            if output_dir is None
            else Path(clean_path_str(output_dir))
        )
        if not audit_only:
            out_path.mkdir(parents=True, exist_ok=True)

        files = []
        for ext in FILE_EXTENSIONS:
            files.extend(list(target_path.glob(ext)))

        valid_files = []
        for f in sorted(list(set(files))):
            fname_lower = f.name.lower()
            if (
                not f.is_file()
                or fname_lower.endswith(".txt")
                or f.stem.lower() in IGNORED_STEMS
                or fname_lower.endswith(".jout")
            ):
                continue
            if re.search(r"(\d+)$", fname_lower):
                continue
            valid_files.append(f)

        if not valid_files:
            errors.append(f"No .fit found in {d_path}")
            continue

        print(
            f"\n{progress}Processing {len(valid_files)} file(s) from folder: '{target_path.name}'"
            f" ({d_path}) [seed={seed}]"
        )

        folder_results = []
        for file_file in valid_files:
            file_name = file_file.name
            folder_name = (
                str(target_path.parent.relative_to(root))
                if batch_root and target_path != root
                else file_file.parent.name
            )
            started = time.perf_counter()
            try:
                d_filt, y_filt, column, audit = inspect_sample(
                    file_file, min_dist, max_dist, match_jackknife
                )
                audit_rows.append(dict(audit, path=str(file_file)))
                print(
                    f"  {file_name}: Jackknife column {column} ({audit['mode']}), {len(d_filt)} bins, "
                    f"{audit['chromosomes']} chromosome files, weights={audit['weight_source']}, "
                    f"read and match {time.perf_counter()-started:.3f}s",
                    flush=True,
                )
                if audit_only:
                    continue
                res1 = trysinglefit(
                    file_file,
                    d_filt,
                    y_filt,
                    min_dist,
                    max_dist,
                    pool,
                    column,
                    strict=match_jackknife,
                    audit=audit,
                )
                res2 = try100twofit(
                    file_file,
                    d_filt,
                    y_filt,
                    min_dist=min_dist,
                    max_dist=max_dist,
                    seed=seed,
                    pool=pool,
                    starts=starts,
                    scipy_diff=scipy_diff,
                    column=column,
                    strict=match_jackknife,
                    audit=audit,
                )

                delta_aic = (
                    (res1.get("aic", np.nan) - res2.get("aic", np.nan))
                    if (res1.get("success") and res2.get("success"))
                    else np.nan
                )

                jout_gen, jout_se = parse_jout_file(target_path, file_file.stem)

                row_combined = {
                    "Folder": folder_name,
                    "FILE": file_name,
                    "N_PTS": int(len(d_filt)),
                    "DATES GEN": jout_gen,
                    "DATES SE": jout_se,
                    "1-EXP GEN1": res1.get("generations", np.nan),
                    "1-EXP SE": res1.get("generations_se", np.nan),
                    "2-EXP GEN1": res2.get("gen1", np.nan),
                    "2-EXP SE1": res2.get("gen1_se", np.nan),
                    "2-EXP GEN2": res2.get("gen2", np.nan),
                    "2-EXP SE2": res2.get("gen2_se", np.nan),
                    "DELTA AIC": delta_aic,
                }

                chosen_t1, chosen_t1_se, chosen_t2, chosen_t2_se, use_dates = (
                    determine_chosen_t1_t2_and_se(
                        row_combined,
                        delta_aic_threshold=delta_aic_threshold,
                        min_z=min_z,
                    )
                )
                row_combined["CHOSEN T1"] = chosen_t1
                row_combined["CHOSEN T1 SE"] = chosen_t1_se
                row_combined["CHOSEN T2"] = chosen_t2
                row_combined["CHOSEN T2 SE"] = chosen_t2_se

                if not no_plot:
                    plot_start = time.perf_counter()
                    plot_file = out_path / f"{file_file.stem}_fit.png"
                    plot_fit(
                        d_filt,
                        y_filt,
                        res1,
                        res2,
                        chosen_t1,
                        chosen_t2,
                        use_dates,
                        title=file_file.stem,
                        save_path=plot_file,
                    )

                    print(f"  Plot {time.perf_counter()-plot_start:.3f}s", flush=True)
                audit.update(
                    jackknife_version=JACKKNIFE_VERSION,
                    python=sys.version.split()[0],
                    numpy=np.__version__,
                    scipy=scipy.__version__,
                    scipy_diff=bool(scipy_diff),
                    starts=starts,
                    seed=int(seed),
                    min_dist=min_dist,
                    max_dist=max_dist,
                    delta_aic_threshold=delta_aic_threshold,
                    min_z=min_z,
                )
                (out_path / (file_file.stem + "_jackknife.json")).write_text(
                    json.dumps(audit, indent=2) + "\n", encoding="utf8"
                )
                folder_results.append(row_combined)
                results_list.append(row_combined)
                print(f"  Finished: {file_name}")

            except Exception as e:
                errors.append(f"{file_file}: {e}")
                print(f"  ERROR: {errors[-1]}", file=sys.stderr, flush=True)

        if folder_results:
            t_excel = time.perf_counter()
            single_folder_excel = out_path / DEFAULT_SUMMARY_EXCEL_NAME
            export_excel_with_formatting(
                pd.DataFrame(folder_results)[OUTPUT_COLUMNS],
                single_folder_excel,
                delta_aic_threshold=delta_aic_threshold,
            )

            print(f"  Excel {time.perf_counter()-t_excel:.3f}s", flush=True)
    if audit_only:
        print(
            "1-based jackknife columns:", dict(Counter(r["column"] for r in audit_rows))
        )
        print(f"Checked {len(audit_rows)} valid sample(s), {len(errors)} error(s).")
    if errors:
        raise ValueError(
            f"{len(errors)} input or fitting error(s): " + " | ".join(errors[:5])
        )
    if audit_only:
        return pd.DataFrame(audit_rows)
    summary_df = pd.DataFrame(results_list, columns=OUTPUT_COLUMNS)
    if (batch_root or dir_list_file) and not summary_df.empty:
        summary_excel = (
            root if batch_root else Path.cwd()
        ) / f"combined_summary_fits{suffix}.xlsx"
        export_excel_with_formatting(
            summary_df, summary_excel, delta_aic_threshold=delta_aic_threshold
        )
        print(f"\n{progress}Processing complete.\nMaster Excel Output: {summary_excel}")
    elif dir_list_file:
        print("\nProcessing complete. No valid .fit datasets produced results.")

    return summary_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run Modified-DATES exponential decay analysis."
    )
    parser.add_argument(
        "--path",
        type=str,
        default=DEFAULT_PATH,
        help="Target directory path (single folder mode)",
    )
    parser.add_argument(
        "--dir_list",
        type=str,
        default=DEFAULT_DIR_LIST,
        help="Path to text file containing directory paths for multi-folder execution",
    )
    parser.add_argument(
        "--min_dist",
        type=float,
        default=DEFAULT_MIN_DIST,
        help="Minimum genetic distance in cM (recommended: 0.45)",
    )
    parser.add_argument(
        "--max_dist",
        type=float,
        default=DEFAULT_MAX_DIST,
        help="Maximum genetic distance in cM (recommended: 100.0)",
    )
    parser.add_argument(
        "--delta_aic",
        type=float,
        default=DELTA_AIC_THRESHOLD,
        help=f"Delta AIC threshold for selecting 2-Exp model (default: {DELTA_AIC_THRESHOLD}; recommended range: 6-20)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_SEED,
        help=f"Random seed for reproducible 2-Exp multi-start initialization (default: {DEFAULT_SEED})",
    )
    parser.add_argument(
        "--min_z",
        type=float,
        default=MIN_MEAN_TO_SE_RATIO,
        help=f"Minimum mean / SE (Z) ratio required for valid 2-Exp T estimates (default: {MIN_MEAN_TO_SE_RATIO}; 1-Exp is hardcoded to > 2.0)",
    )

    parser.add_argument(
        "--jobs",
        type=int,
        default=int(os.environ.get("MDATES_JOBS", min(4, os.cpu_count() or 1))),
        help="Worker processes (default up to 4)",
    )
    parser.add_argument(
        "--fast",
        action="store_true",
        help="Quick screening with 12 starts and Excel only. Normal mode uses 100 starts, PNG and Excel.",
    )
    plots = parser.add_mutually_exclusive_group()
    plots.add_argument(
        "--plot",
        action="store_false",
        dest="no_plot",
        help="Generate PNGs even with --fast.",
    )
    plots.add_argument(
        "--no-plot",
        action="store_true",
        dest="no_plot",
        help="Skip PNGs while keeping the selected number of starts.",
    )
    parser.set_defaults(no_plot=None)
    parser.add_argument(
        "--starts",
        type=int,
        default=None,
        help="Explicitly override the start count for either preset. A different search may change the result.",
    )
    parser.add_argument(
        "--scipy-diff",
        action="store_true",
        default=os.environ.get("MDATES_SCIPY_DIFF") == "1",
        help="Use original SciPy finite differences for the multi-start search.",
    )
    jk_group = parser.add_mutually_exclusive_group()
    jk_group.add_argument(
        "--match-jackknife",
        action="store_true",
        dest="match_jackknife",
        help="Use the unique .out column matching .fit (default).",
    )
    jk_group.add_argument(
        "--no-match-jackknife",
        action="store_false",
        dest="match_jackknife",
        help="Use legacy column 2 without checking .out.",
    )
    parser.set_defaults(match_jackknife=True)
    parser.add_argument(
        "--audit-only",
        action="store_true",
        help="Check inputs without fitting or writing output.",
    )
    parser.add_argument(
        "--batch-root",
        help="Reanalyze completed runs in a simulations directory, with one shared worker pool.",
    )
    args = parser.parse_args()
    if args.batch_root and args.dir_list:
        parser.error("Choose --batch-root or --dir_list")
    print(
        f"Startup imports {time.perf_counter()-_IMPORT_START:.3f}s, Python {sys.version.split()[0]}, numpy {np.__version__}, scipy {scipy.__version__}",
        flush=True,
    )
    if args.starts is None:
        args.starts = FAST_N_RUNS if args.fast else DEFAULT_N_RUNS
    if args.no_plot is None:
        args.no_plot = args.fast
    if args.jobs < 1 or args.starts < 1:
        parser.error("--jobs and --starts must be positive")
    if args.audit_only:
        print("Modified DATES input audit only. No fits or files will be generated.")
    else:
        print(
            f"Modified DATES {'fast' if args.fast else 'normal'}: {min(args.starts,args.jobs)} workers, {args.starts} starts, plots={not args.no_plot}, scipy_diff={args.scipy_diff}"
        )
    if not args.audit_only and args.starts != DEFAULT_N_RUNS:
        print("WARNING: Changing the start count can change the selected fit.")
    path_clean = clean_path_str(args.path) if args.path else None
    dir_list_clean = clean_path_str(args.dir_list) if args.dir_list else None

    workers = 1 if args.audit_only else min(args.starts, args.jobs)
    try:
        with (
            ProcessPoolExecutor(max_workers=workers)
            if workers > 1
            else nullcontext(None)
        ) as pool:
            summary = runfits(
                pool=pool,
                starts=args.starts,
                no_plot=args.no_plot,
                scipy_diff=args.scipy_diff,
                match_jackknife=args.match_jackknife,
                audit_only=args.audit_only,
                batch_root=args.batch_root,
                directory_path=path_clean if not dir_list_clean else None,
                dir_list_file=dir_list_clean,
                min_dist=args.min_dist,
                max_dist=args.max_dist,
                delta_aic_threshold=args.delta_aic,
                seed=args.seed,
                min_z=args.min_z,
            )
    except (OSError, ValueError) as exc:
        raise SystemExit(f"Fit stopped: {exc}") from exc
    print(f"Total {time.perf_counter()-_IMPORT_START:.3f}s", flush=True)
    if summary is None or summary.empty:
        raise SystemExit("No summary was generated. Check the input files.")

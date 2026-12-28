# Build #2026.12.24.01 - Modified-DATES Pipeline (Aligned with Web Modified-DATES Build #2026.12.07.11)
# Features: Multi-Directory Input (--dir_list), Reproducible Seed (--seed, default 77),
# Modified_dates_results Folder Naming, .fit-Only Input Filtering,
# Strict Chromosomal Jackknife Detection (chr 1-22) with Explicit Missing-File Errors,
# Configurable Delta AIC Threshold, DATES Fallback,
# Red "No Valid Fit" Plot Badge, Flat 1-Row Summary Excel Outputs.

import argparse
from pathlib import Path
import re
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd
from scipy.optimize import curve_fit

# ==============================================================================
# DEFAULT PARAMETERS & MODEL SELECTION ASSUMPTIONS
# ==============================================================================
DEFAULT_PATH = str(Path(__file__).resolve().parent / "SPGT_SI_Sintashta_DATES_Output_Folder_example")
DEFAULT_DIR_LIST = None
DEFAULT_OUTPUT_SUBDIR = "Modified_dates_results"
DEFAULT_MASTER_DIR_LIST_EXCEL = "combined_summary_fits.xlsx"
DEFAULT_SUMMARY_EXCEL_NAME = "summary_fits.xlsx"
FILE_EXTENSIONS = ["*.fit"]
IGNORED_STEMS = {"help", "readme", "license", "notes", "info"}
MAP_FILE_PATTERNS = ["*.map", "*.snp", "*.bim"]

# Distance Filtering & Fitting Defaults
DEFAULT_MIN_DIST = 0.45          # Minimum genetic distance in cM (recommended: 0.45)
DEFAULT_MAX_DIST = 100.0         # Maximum genetic distance in cM (recommended: 100.0)
MIN_DATA_POINTS = 6              # Minimum bins required to read and fit a sample
DEFAULT_N_RUNS = 100             # Multi-start iterations for double exponential fit
DEFAULT_SEED = 77                # Random seed for reproducible multi-start initialization
SINGLE_EXP_BOUNDS = ([0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf])
DOUBLE_EXP_BOUNDS = ([0.0, 1e-6, 0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf, 10.0, np.inf])
MIN_VALID_JACKKNIFE_CHROMS = 3   # Minimum valid chromosomal fits required for SE

# Model Selection & Quality Thresholds
DELTA_AIC_THRESHOLD = 12.0       # Delta AIC (1-Exp - 2-Exp) cutoff (> threshold; recommended range: 6-20)
SINGLE_EXP_MIN_Z = 2.0           # Hardcoded minimum Z (mean / SE) ratio for 1-Exp (matches DATES)
MIN_MEAN_TO_SE_RATIO = 2.25      # Minimum mean / SE (Z) ratio required to retain 2-Exp T1/T2
MIN_VALID_PARAM_VALUE = 0.01     # Minimum value required for a valid T estimate (>= 0.01)
MIN_VALID_SE_VALUE = 0.01        # Minimum value required for a valid SE estimate (>= 0.01)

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


def load_dates_file(file_path):
  """Parses DATES output files with header-safe fallback from whitespace to CSV."""
  file_path = Path(file_path)
  if file_path.suffix.lower() == ".txt" or file_path.stem.lower() in IGNORED_STEMS:
    raise ValueError(f"Skipping text/documentation file {file_path.name}")

  try:
    df = pd.read_csv(file_path, sep=r"\s+", comment="#", header=None, on_bad_lines="skip")
    df = df.apply(pd.to_numeric, errors="coerce").dropna()
    if df.shape[1] < 2 or len(df) < MIN_DATA_POINTS:
      df = pd.read_csv(file_path, sep=",", comment="#", header=None, on_bad_lines="skip")
      df = df.apply(pd.to_numeric, errors="coerce").dropna()
    if df.shape[1] < 2 or len(df) < MIN_DATA_POINTS:
      raise ValueError(f"No 2-column numeric data in {file_path.name}")

    return df.iloc[:, 0].values, df.iloc[:, 1].values
  except Exception as e:
    raise IOError(f"Could not read file {file_path.name}: {e}")


def get_chromosomal_jackknife_files(base_file_path):
  """Locates chromosomal jackknife files sharing the sample stem and ending in :1..22 or .1..22."""
  base_path = Path(base_file_path)
  base_stem = base_path.stem.lower()
  parent = base_path.parent

  all_files = sorted(f for f in parent.glob("*") if f.is_file())
  valid_files = []

  for f in all_files:
    fname_lower = f.name.lower()
    if fname_lower == base_path.name.lower() or fname_lower.endswith(".txt"):
      continue
    if not fname_lower.startswith(base_stem):
      continue

    # Require a separator (':' or '.') before trailing chromosome digits 1-22
    m = re.search(r"[:.](\d+)$", fname_lower)
    if m:
      try:
        chr_num = int(m.group(1))
        if 1 <= chr_num <= 22:
          valid_files.append((chr_num, f))
      except ValueError:
        pass

  valid_files.sort(key=lambda x: x[0])
  seen = set()
  unique_files = []
  for c_num, f in valid_files:
    if c_num not in seen:
      seen.add(c_num)
      unique_files.append(f)

  return unique_files


def load_snp_weights(base_file_path):
  """Parses map/bim/snp files in parent directory to retrieve per-chromosome SNP counts."""
  parent = Path(base_file_path).parent
  map_files = []
  for pat in MAP_FILE_PATTERNS:
    map_files.extend(list(parent.glob(pat)))

  counts = {}
  if not map_files:
    return counts

  map_file = sorted(map_files)[0]
  try:
    with open(map_file, "r") as f:
      for line in f:
        if line.startswith("#"):
          continue
        parts = line.strip().split()
        if len(parts) >= 2:
          chr_str = parts[1] if len(parts) >= 4 else parts[0]
          if chr_str.isdigit():
            c_num = int(chr_str)
            counts[c_num] = counts.get(c_num, 0) + 1
  except Exception:
    pass

  return counts


def dowtjack_se(g_full, g_jack, w_jack):
  """Exact Reich Lab / DATES weighted jackknife algorithm (dowtjack)."""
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


def moorjani_jackknife_single(
    base_file_path, popt_full, min_dist=DEFAULT_MIN_DIST, max_dist=DEFAULT_MAX_DIST
):
  """Computes DATES chromosomal SE for Single-Exp model (errors if jackknife files are absent)."""
  bounds = SINGLE_EXP_BOUNDS
  g_full = popt_full[1] * 100.0
  chrom_files = get_chromosomal_jackknife_files(base_file_path)
  snp_counts = load_snp_weights(base_file_path)

  if not chrom_files:
    print(
        f"  [ERROR] No chromosomal jackknife files (.out:1..22 / .out.1..22) found for"
        f" '{Path(base_file_path).name}'! Cannot compute 1-Exp SE."
    )
    return np.nan

  g_jack, w_jack = [], []
  for c_file in chrom_files:
    try:
      m = re.search(r"[:.](\d+)$", c_file.name.lower())
      chr_num = int(m.group(1)) if m else 1
      d_c, y_c = load_dates_file(c_file)
      mask = (d_c >= min_dist) & (d_c <= max_dist)
      d_sub, y_sub = d_c[mask], y_c[mask]

      popt_sub, _ = curve_fit(single_exp, d_sub, y_sub, p0=popt_full, bounds=bounds, maxfev=2000)
      g_jack.append(popt_sub[1] * 100.0)

      w_weight = float(snp_counts.get(chr_num, 1.0))
      w_jack.append(w_weight)
    except Exception:
      continue

  if len(g_jack) < MIN_VALID_JACKKNIFE_CHROMS:
    print(
        f"  [ERROR] Insufficient valid chromosomal fits ({len(g_jack)}/{len(chrom_files)}) for"
        f" '{Path(base_file_path).name}'! Minimum required: {MIN_VALID_JACKKNIFE_CHROMS}."
    )
    return np.nan

  return dowtjack_se(g_full, g_jack, w_jack)


def moorjani_jackknife_double(
    base_file_path, popt_full, min_dist=DEFAULT_MIN_DIST, max_dist=DEFAULT_MAX_DIST
):
  """Computes DATES chromosomal SEs for Double-Exp model (errors if jackknife files are absent)."""
  bounds = DOUBLE_EXP_BOUNDS
  g1_full = min(popt_full[1], popt_full[3]) * 100.0
  g2_full = max(popt_full[1], popt_full[3]) * 100.0

  chrom_files = get_chromosomal_jackknife_files(base_file_path)
  snp_counts = load_snp_weights(base_file_path)

  if not chrom_files:
    print(
        f"  [ERROR] No chromosomal jackknife files (.out:1..22 / .out.1..22) found for"
        f" '{Path(base_file_path).name}'! Cannot compute 2-Exp SE."
    )
    return np.nan, np.nan

  g1_jack, g2_jack, w_jack = [], [], []
  for c_file in chrom_files:
    try:
      m = re.search(r"[:.](\d+)$", c_file.name.lower())
      chr_num = int(m.group(1)) if m else 1
      d_c, y_c = load_dates_file(c_file)
      mask = (d_c >= min_dist) & (d_c <= max_dist)
      d_sub, y_sub = d_c[mask], y_c[mask]

      popt_sub, _ = curve_fit(double_exp, d_sub, y_sub, p0=popt_full, bounds=bounds, maxfev=2000)
      g1_sub, g2_sub = sorted([popt_sub[1] * 100.0, popt_sub[3] * 100.0])
      g1_jack.append(g1_sub)
      g2_jack.append(g2_sub)

      w_weight = float(snp_counts.get(chr_num, 1.0))
      w_jack.append(w_weight)
    except Exception:
      continue

  if len(g1_jack) < MIN_VALID_JACKKNIFE_CHROMS:
    print(
        f"  [ERROR] Insufficient valid chromosomal fits ({len(g1_jack)}/{len(chrom_files)}) for"
        f" '{Path(base_file_path).name}'! Minimum required: {MIN_VALID_JACKKNIFE_CHROMS}."
    )
    return np.nan, np.nan

  se1 = dowtjack_se(g1_full, g1_jack, w_jack)
  se2 = dowtjack_se(g2_full, g2_jack, w_jack)

  return se1, se2


def trysinglefit(file_path, d, y, min_dist=DEFAULT_MIN_DIST, max_dist=DEFAULT_MAX_DIST):
  """Fits single exponential model and calculates Chromosomal Jackknife SE."""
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
    generations_se = moorjani_jackknife_single(
        file_path, popt, min_dist=min_dist, max_dist=max_dist
    )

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
    return {"success": False, "error": str(e)}


def try100twofit(
    file_path, d, y, min_dist=DEFAULT_MIN_DIST, max_dist=DEFAULT_MAX_DIST, seed=DEFAULT_SEED
):
  """Fits double exponential model via multi-start optimization (DEFAULT_N_RUNS iterations)."""
  rng = np.random.default_rng(seed)
  best_result = None
  min_rss = np.inf

  c_base = np.min(y)
  A_base = max(np.max(y) - c_base, 1e-5)
  bounds = DOUBLE_EXP_BOUNDS

  for i in range(DEFAULT_N_RUNS):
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

    try:
      popt, _ = curve_fit(double_exp, d, y, p0=p0, bounds=bounds, maxfev=5000)
      y_pred = double_exp(d, *popt)
      rss, r2, aic, bic = compute_metrics(y, y_pred, num_params=5)

      if rss < min_rss:
        min_rss = rss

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
    except Exception:
      continue

  if best_result is None:
    return {"success": False, "error": "All optimization runs failed to converge."}

  gen1_se, gen2_se = moorjani_jackknife_double(
      file_path, best_result["popt"], min_dist=min_dist, max_dist=max_dist
  )

  best_result["success"] = True
  best_result["params"] = best_result["popt"]
  best_result["gen1_se"] = gen1_se
  best_result["gen2_se"] = gen2_se

  return best_result


def plot_fit(d, y, single_res, double_res, chosen_t1, chosen_t2, use_dates, title, save_path=None):
  """Generates exponential fit plot with residual sub-panel and top-left model status badge."""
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
    ax1.plot(d_smooth, single_exp(d_smooth, *single_res["params"]), "r--", linewidth=2, label=lbl1)

  if double_res.get("success"):
    g1_v = double_res["gen1"]
    g1_s = double_res.get("gen1_se", np.nan)
    g2_v = double_res["gen2"]
    g2_s = double_res.get("gen2_se", np.nan)

    str1 = (
        f"{g1_v:.2f} ± {g1_s:.2f}" if (g1_s is not None and not np.isnan(g1_s)) else f"{g1_v:.2f}"
    )
    str2 = (
        f"{g2_v:.2f} ± {g2_s:.2f}" if (g2_s is not None and not np.isnan(g2_s)) else f"{g2_v:.2f}"
    )
    lbl2 = f"2-Exp: {str1} & {str2} gen"
    ax1.plot(d_smooth, double_exp(d_smooth, *double_res["popt"]), "b-", linewidth=2, label=lbl2)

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
      bbox=dict(boxstyle="round,pad=0.25", facecolor=badge_bg, edgecolor=badge_edge, alpha=0.9),
  )

  ax2.axhline(0, color="gray", linestyle="--", alpha=0.7)

  if single_res.get("success"):
    res_single = y - single_res["y_pred"]
    ax2.scatter(d, res_single, color="red", marker="o", s=14, alpha=0.6, label="1-Exp Residuals")

  if double_res.get("success"):
    res_double = y - double_res["y_pred"]
    ax2.scatter(d, res_double, color="blue", marker="s", s=14, alpha=0.6, label="2-Exp Residuals")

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


def determine_chosen_t1_t2_and_se(row, delta_aic_threshold=DELTA_AIC_THRESHOLD,
    min_z=MIN_MEAN_TO_SE_RATIO):
  """Applies model selection rules for CHOSEN T1, CHOSEN T1 SE, CHOSEN T2, and CHOSEN T2 SE."""
  d_aic = row.get("DELTA AIC", np.nan)
  jout_gen = row.get("DATES GEN", np.nan)
  jout_se = row.get("DATES SE", np.nan)

  g1_single = row.get("1-EXP GEN1", np.nan)
  se1_single = row.get("1-EXP SE", np.nan)
  valid_single = is_valid_param(g1_single, se1_single, min_z=SINGLE_EXP_MIN_Z) and ((g1_single / se1_single) > SINGLE_EXP_MIN_Z)

  use_double = (d_aic is not None) and np.isfinite(d_aic) and (d_aic > delta_aic_threshold)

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


def export_excel_with_formatting(df, excel_path, delta_aic_threshold=DELTA_AIC_THRESHOLD):
  """Creates a formatted Excel sheet with a flat 1-row header matching the web table."""
  wb = openpyxl.Workbook()
  ws = wb.active
  ws.title = "Fit_Summary"

  header_fill = PatternFill(start_color="1F4E79", end_color="1F4E79", fill_type="solid")
  header_font = Font(name="Calibri", size=10, color="FFFFFF", bold=True)

  green_fill = PatternFill(start_color="C6EFCE", end_color="C6EFCE", fill_type="solid")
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
            horizontal="center" if col_name == "N_PTS" else "right", vertical="center"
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
):
  """Scans single directory or list of directories and outputs fit PNGs & summary Excel in Modified_dates_results."""
  dirs_to_process = []

  if dir_list_file:
    clean_list_file = clean_path_str(dir_list_file)
    list_path = Path(clean_list_file)
    if not list_path.exists():
      raise FileNotFoundError(f"Directory list file does not exist: {dir_list_file}")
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

  total_dirs = len(dirs_to_process)
  for dir_idx, d_path in enumerate(dirs_to_process, start=1):
    progress = f"[{dir_idx}/{total_dirs}] ({total_dirs - dir_idx} left) " if dir_list_file else ""
    target_path = Path(d_path)
    if not target_path.exists():
      print(f"{progress}[WARNING] Skipping non-existent directory: '{d_path}'")
      continue

    out_path = (
        target_path / DEFAULT_OUTPUT_SUBDIR
        if output_dir is None
        else Path(clean_path_str(output_dir))
    )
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
      print(f"{progress}No valid .fit dataset files found in '{d_path}'")
      continue

    print(
        f"\n{progress}Processing {len(valid_files)} file(s) from folder: '{target_path.name}'"
        f" ({d_path}) [seed={seed}]"
    )

    folder_results = []
    for file_file in valid_files:
      file_name = file_file.name
      folder_name = file_file.parent.name
      try:
        d, y = load_dates_file(file_file)

        mask = (d >= min_dist) & (d <= max_dist)
        d_filt, y_filt = d[mask], y[mask]

        if len(d_filt) < MIN_DATA_POINTS:
          print(f"  Skipping {file_name}: insufficient data points ({len(d_filt)}).")
          continue

        res1 = trysinglefit(file_file, d_filt, y_filt, min_dist=min_dist, max_dist=max_dist)
        res2 = try100twofit(
            file_file, d_filt, y_filt, min_dist=min_dist, max_dist=max_dist, seed=seed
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
            determine_chosen_t1_t2_and_se(row_combined, delta_aic_threshold=delta_aic_threshold, min_z=min_z)
        )
        row_combined["CHOSEN T1"] = chosen_t1
        row_combined["CHOSEN T1 SE"] = chosen_t1_se
        row_combined["CHOSEN T2"] = chosen_t2
        row_combined["CHOSEN T2 SE"] = chosen_t2_se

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

        folder_results.append(row_combined)
        results_list.append(row_combined)
        print(f"  Finished: {file_name}")

      except Exception as e:
        print(f"  Error processing {file_name}: {e}")

    if folder_results:
      single_folder_excel = out_path / DEFAULT_SUMMARY_EXCEL_NAME
      export_excel_with_formatting(
          pd.DataFrame(folder_results)[OUTPUT_COLUMNS],
          single_folder_excel,
          delta_aic_threshold=delta_aic_threshold,
      )

  summary_df = pd.DataFrame(results_list, columns=OUTPUT_COLUMNS)
  if dir_list_file and not summary_df.empty:
    summary_excel = Path.cwd() / DEFAULT_MASTER_DIR_LIST_EXCEL
    export_excel_with_formatting(
        summary_df, summary_excel, delta_aic_threshold=delta_aic_threshold
    )
    print(f"\n{progress}Processing complete.\nMaster Excel Output: {summary_excel}")
  elif dir_list_file:
    print("\nProcessing complete. No valid .fit datasets produced results.")

  return summary_df


if __name__ == "__main__":
  parser = argparse.ArgumentParser(description="Run Modified-DATES exponential decay analysis.")
  parser.add_argument(
      "--path", type=str, default=DEFAULT_PATH, help="Target directory path (single folder mode)"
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

  args = parser.parse_args()
  path_clean = clean_path_str(args.path) if args.path else None
  dir_list_clean = clean_path_str(args.dir_list) if args.dir_list else None

  runfits(
      directory_path=path_clean if not dir_list_clean else None,
      dir_list_file=dir_list_clean,
      min_dist=args.min_dist,
      max_dist=args.max_dist,
      delta_aic_threshold=args.delta_aic,
      seed=args.seed,
      min_z=args.min_z,
  )
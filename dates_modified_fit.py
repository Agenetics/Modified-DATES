# Build #2026.11.29.16 - DATESFit Pipeline (Path Sanitization & Slash Normalization)
# Features: Path quote stripping (' and ") and slash flipping (\ to /), Multi-Folder List (--dir_list),
# Master Excel Export, Side-by-Side Model Output, Folder Name Column 1, 4-Decimal Shapiro P.

import argparse
import glob
import os
from pathlib import Path
import re
import sys
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import shapiro


def clean_path_str(p_str):
  """Strips whitespace, surrounding single/double quotes, and replaces backslashes with forward slashes."""
  if not p_str:
    return ''
  return str(p_str).strip().strip('\'"').replace('\\', '/')


def single_exp(d, A, lam, c):
  """Single exponential decay model: y(d) = A * exp(-lam * d) + c"""
  return A * np.exp(-lam * d) + c


def double_exp(d, A1, lam1, A2, lam2, c):
  """Double exponential decay model: y(d) = A1 * exp(-lam1 * d) + A2 * exp(-lam2 * d) + c"""
  return A1 * np.exp(-lam1 * d) + A2 * np.exp(-lam2 * d) + c


def compute_metrics(y_true, y_pred, num_params):
  """Calculate RSS, R-squared, AIC, BIC, and Shapiro-Wilk test on residuals."""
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

  if n >= 3:
    try:
      shapiro_stat, shapiro_p = shapiro(residuals)
    except Exception:
      shapiro_stat, shapiro_p = np.nan, np.nan
  else:
    shapiro_stat, shapiro_p = np.nan, np.nan

  return rss, r2, aic, bic, shapiro_stat, shapiro_p


def load_dates_file(file_path):
  """Parses DATES output text files."""
  try:
    df = pd.read_csv(file_path, sep=r'\s+', comment='#', header=None)
    df = df.apply(pd.to_numeric, errors='coerce').dropna()
    if df.shape[1] < 2:
      df = pd.read_csv(file_path, sep=',', comment='#', header=None)
      df = df.apply(pd.to_numeric, errors='coerce').dropna()

    d = df.iloc[:, 0].values
    y = df.iloc[:, 1].values
    return d, y
  except Exception as e:
    raise IOError(f'Could not read file {file_path}: {e}')


def get_chromosomal_jackknife_files(base_file_path):
  """Locates all .out:1..23 or .out.1..23 files matching the base sample stem."""
  base_path = Path(base_file_path)
  stem = base_path.name.split('.')[0]
  parent = base_path.parent

  patterns = [f'{stem}.out:*', f'{stem}.out.*', f'{stem}.ou:*', f'{stem}.ou.*']
  out_files = []
  for pat in patterns:
    out_files.extend(list(parent.glob(pat)))

  valid_files = []
  for f in set(out_files):
    ext = re.split(r'[:.]', f.name)[-1]
    if ext.isdigit():
      valid_files.append((int(ext), f))

  valid_files.sort(key=lambda x: x[0])
  return [f for _, f in valid_files]


def load_snp_weights(base_file_path):
  """Parses map/bim/snp files in parent directory to retrieve per-chromosome SNP counts."""
  parent = Path(base_file_path).parent
  map_files = (
      list(parent.glob('*.map'))
      + list(parent.glob('*.snp'))
      + list(parent.glob('*.bim'))
  )

  counts = {}
  if not map_files:
    return counts

  map_file = map_files[0]
  try:
    with open(map_file, 'r') as f:
      for line in f:
        if line.startswith('#'):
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
    base_file_path, d_full, y_full, popt_full, min_dist=0.5, max_dist=40.0
):
  """Computes DATES chromosomal SE for Single-Exp model (strict, no distance fallback)."""
  bounds = ([0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf])
  g_full = popt_full[1] * 100.0
  chrom_files = get_chromosomal_jackknife_files(base_file_path)
  snp_counts = load_snp_weights(base_file_path)

  if not chrom_files:
    print(
        '  [ERROR] No chromosomal jackknife files (.out:1..23) found for'
        f" '{Path(base_file_path).name}'!"
    )
    return np.nan

  g_jack, w_jack = [], []
  for c_file in chrom_files:
    try:
      chr_num = int(re.split(r'[:.]', c_file.name)[-1])
      d_c, y_c = load_dates_file(c_file)
      mask = (d_c >= min_dist) & (d_c <= max_dist)
      d_sub, y_sub = d_c[mask], y_c[mask]

      popt_sub, _ = curve_fit(
          single_exp, d_sub, y_sub, p0=popt_full, bounds=bounds, maxfev=2000
      )
      g_jack.append(popt_sub[1] * 100.0)

      w_weight = float(snp_counts.get(chr_num, 1.0))
      w_jack.append(w_weight)
    except Exception:
      continue

  if len(g_jack) < 3:
    print(
        '  [ERROR] Insufficient valid chromosomal fits'
        f" ({len(g_jack)}/23) for '{Path(base_file_path).name}'!"
    )
    return np.nan

  return dowtjack_se(g_full, g_jack, w_jack)


def moorjani_jackknife_double(
    base_file_path, d_full, y_full, popt_full, min_dist=0.5, max_dist=40.0
):
  """Computes DATES chromosomal SEs for Double-Exp model (strict, no distance fallback)."""
  bounds = ([0.0, 1e-6, 0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf, 10.0, np.inf])
  g1_full = min(popt_full[1], popt_full[3]) * 100.0
  g2_full = max(popt_full[1], popt_full[3]) * 100.0

  chrom_files = get_chromosomal_jackknife_files(base_file_path)
  snp_counts = load_snp_weights(base_file_path)

  if not chrom_files:
    print(
        '  [ERROR] No chromosomal jackknife files (.out:1..23) found for'
        f" '{Path(base_file_path).name}'!"
    )
    return np.nan, np.nan

  g1_jack, g2_jack, w_jack = [], [], []
  for c_file in chrom_files:
    try:
      chr_num = int(re.split(r'[:.]', c_file.name)[-1])
      d_c, y_c = load_dates_file(c_file)
      mask = (d_c >= min_dist) & (d_c <= max_dist)
      d_sub, y_sub = d_c[mask], y_c[mask]

      popt_sub, _ = curve_fit(
          double_exp, d_sub, y_sub, p0=popt_full, bounds=bounds, maxfev=2000
      )
      g1_sub, g2_sub = sorted([popt_sub[1] * 100.0, popt_sub[3] * 100.0])
      g1_jack.append(g1_sub)
      g2_jack.append(g2_sub)

      w_weight = float(snp_counts.get(chr_num, 1.0))
      w_jack.append(w_weight)
    except Exception:
      continue

  if len(g1_jack) < 3:
    print(
        '  [ERROR] Insufficient valid chromosomal fits'
        f" ({len(g1_jack)}/23) for '{Path(base_file_path).name}'!"
    )
    return np.nan, np.nan

  se1 = dowtjack_se(g1_full, g1_jack, w_jack)
  se2 = dowtjack_se(g2_full, g2_jack, w_jack)

  return se1, se2


def trysinglefit(file_path, d, y, min_dist=0.5, max_dist=40.0):
  """Fits single exponential model and calculates Chromosomal Jackknife SE."""
  c_guess = np.min(y)
  A_guess = max(np.max(y) - c_guess, 1e-5)
  lam_guess = 0.05
  p0 = [A_guess, lam_guess, c_guess]

  bounds = ([0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf])

  try:
    popt, pcov = curve_fit(single_exp, d, y, p0=p0, bounds=bounds, maxfev=10000)
    y_pred = single_exp(d, *popt)
    rss, r2, aic, bic, s_stat, s_p = compute_metrics(y, y_pred, num_params=3)
    generations = popt[1] * 100.0

    generations_se = moorjani_jackknife_single(
        file_path, d, y, popt, min_dist=min_dist, max_dist=max_dist
    )

    return {
        'success': True,
        'params': popt,
        'A': popt[0],
        'lambda': popt[1],
        'c': popt[2],
        'generations': generations,
        'generations_se': generations_se,
        'rss': rss,
        'r2': r2,
        'aic': aic,
        'bic': bic,
        'shapiro_stat': s_stat,
        'shapiro_p': s_p,
        'y_pred': y_pred,
    }
  except Exception as e:
    return {'success': False, 'error': str(e)}


def try100twofit(file_path, d, y, n_runs=100, min_dist=0.5, max_dist=40.0):
  """Fits double exponential model via multi-start and calculates Chromosomal Jackknife SE."""
  best_result = None
  min_rss = np.inf

  c_base = np.min(y)
  A_base = max(np.max(y) - c_base, 1e-5)
  bounds = ([0.0, 1e-6, 0.0, 1e-6, -np.inf], [np.inf, 10.0, np.inf, 10.0, np.inf])

  for i in range(n_runs):
    if i == 0:
      p0 = [A_base * 0.6, 0.02, A_base * 0.4, 0.1, c_base]
    else:
      p0 = [
          np.random.uniform(0.01, max(A_base * 2, 0.1)),
          np.random.uniform(0.001, 0.5),
          np.random.uniform(0.01, max(A_base * 2, 0.1)),
          np.random.uniform(0.001, 0.5),
          np.random.uniform(c_base - abs(c_base), c_base + abs(c_base) + 1e-5),
      ]

    try:
      popt, pcov = curve_fit(double_exp, d, y, p0=p0, bounds=bounds, maxfev=5000)
      y_pred = double_exp(d, *popt)
      rss, r2, aic, bic, s_stat, s_p = compute_metrics(y, y_pred, num_params=5)

      if rss < min_rss:
        min_rss = rss

        if popt[1] > popt[3]:
          A1, lam1, A2, lam2 = popt[2], popt[3], popt[0], popt[1]
        else:
          A1, lam1, A2, lam2 = popt[0], popt[1], popt[2], popt[3]

        best_result = {
            'popt': popt,
            'A1': A1,
            'lambda1': lam1,
            'gen1': lam1 * 100.0,
            'A2': A2,
            'lambda2': lam2,
            'gen2': lam2 * 100.0,
            'c': popt[4],
            'rss': rss,
            'r2': r2,
            'aic': aic,
            'bic': bic,
            'shapiro_stat': s_stat,
            'shapiro_p': s_p,
            'y_pred': y_pred,
        }
    except Exception:
      continue

  if best_result is None:
    return {'success': False, 'error': 'All optimization runs failed to converge.'}

  gen1_se, gen2_se = moorjani_jackknife_double(
      file_path, d, y, best_result['popt'], min_dist=min_dist, max_dist=max_dist
  )

  best_result['success'] = True
  best_result['params'] = best_result['popt']
  best_result['gen1_se'] = gen1_se
  best_result['gen2_se'] = gen2_se

  return best_result


def export_point_debug_excel(file_stem, d, y, res1, res2, excel_path):
  """Exports a point-by-point Excel file for debugging."""
  single_pred = (
      res1['y_pred'] if res1.get('success') else np.full_like(d, np.nan)
  )
  single_res = (y - single_pred) if res1.get('success') else np.full_like(d, np.nan)

  double_pred = (
      res2['y_pred'] if res2.get('success') else np.full_like(d, np.nan)
  )
  double_res = (y - double_pred) if res2.get('success') else np.full_like(d, np.nan)

  df_points = pd.DataFrame({
      'Distance_cM': d,
      'Observed_Covariance': y,
      'Single_Exp_Pred': single_pred,
      'Single_Exp_Residual': single_res,
      'Double_Exp_Pred': double_pred,
      'Double_Exp_Residual': double_res,
  })

  wb = openpyxl.Workbook()
  ws = wb.active
  ws.title = 'Point_by_Point_Debug'

  headers = list(df_points.columns)
  ws.append(headers)

  header_fill = PatternFill(
      start_color='1F4E79', end_color='1F4E79', fill_type='solid'
  )
  header_font = Font(name='Calibri', size=11, color='FFFFFF', bold=True)
  border_thin = Border(
      left=Side(style='thin', color='D9D9D9'),
      right=Side(style='thin', color='D9D9D9'),
      top=Side(style='thin', color='D9D9D9'),
      bottom=Side(style='thin', color='D9D9D9'),
  )

  for col_idx in range(1, len(headers) + 1):
    cell = ws.cell(row=1, column=col_idx)
    cell.fill = header_fill
    cell.font = header_font
    cell.alignment = Alignment(horizontal='center', vertical='center')

  for row_idx, row_data in enumerate(df_points.values, start=2):
    for col_idx, val in enumerate(row_data, start=1):
      cell = ws.cell(row=row_idx, column=col_idx)
      if np.isnan(val):
        cell.value = '-'
        cell.alignment = Alignment(horizontal='center')
      else:
        cell.value = float(val)
        cell.number_format = '0.00' if col_idx == 1 else '0.000000'
        cell.alignment = Alignment(horizontal='right')
      cell.border = border_thin

  for col in ws.columns:
    max_len = max(len(str(cell.value or '')) for cell in col)
    col_letter = get_column_letter(col[0].column)
    ws.column_dimensions[col_letter].width = max(max_len + 3, 16)

  wb.save(excel_path)
  print(f'  [DEBUG] Exported point-by-point file: {excel_path.name}')


def plot_fit(d, y, single_res, double_res, title, save_path=None):
  """Generates exponential fit plot with dual residual sub-panel, formatted to 4 decimals for Shapiro-Wilk p-value."""
  fig, (ax1, ax2) = plt.subplots(
      2, 1, figsize=(8, 7), gridspec_kw={'height_ratios': [3, 1]}, sharex=True
  )

  ax1.scatter(d, y, color='black', alpha=0.6, s=18, label='Observed Covariance')
  d_smooth = np.linspace(np.min(d), np.max(d), 300)

  if single_res.get('success'):
    y_single_smooth = single_exp(d_smooth, *single_res['params'])
    ax1.plot(
        d_smooth,
        y_single_smooth,
        'r--',
        linewidth=2,
        label=(
            f"1-Exp: {single_res['generations']:.2f}±{single_res['generations_se']:.2f}"
            f" gen (AIC: {single_res['aic']:.2f}, W-p:"
            f" {single_res['shapiro_p']:.4f})"
        ),
    )

  if double_res.get('success'):
    y_double_smooth = double_exp(d_smooth, *double_res['params'])
    ax1.plot(
        d_smooth,
        y_double_smooth,
        'b-',
        linewidth=2,
        label=(
            f"2-Exp: {double_res['gen1']:.2f}±{double_res['gen1_se']:.2f} &"
            f" {double_res['gen2']:.2f}±{double_res['gen2_se']:.2f} gen (AIC:"
            f" {double_res['aic']:.2f}, W-p: {double_res['shapiro_p']:.4f})"
        ),
    )

  ax1.set_ylabel('Ancestry Covariance / Correlation')
  ax1.set_title(title, fontsize=12, fontweight='bold')
  ax1.legend(loc='best', frameon=True)
  ax1.grid(True, linestyle=':', alpha=0.5)

  ax2.axhline(0, color='gray', linestyle='--', alpha=0.7)

  if single_res.get('success'):
    res_single = y - single_res['y_pred']
    ax2.scatter(
        d,
        res_single,
        color='red',
        marker='o',
        s=14,
        alpha=0.6,
        label='1-Exp Residuals',
    )

  if double_res.get('success'):
    res_double = y - double_res['y_pred']
    ax2.scatter(
        d,
        res_double,
        color='blue',
        marker='s',
        s=14,
        alpha=0.6,
        label='2-Exp Residuals',
    )

  ax2.set_xlabel('Distance (cM)')
  ax2.set_ylabel('Residuals')
  ax2.legend(loc='best', frameon=True, fontsize=9)
  ax2.grid(True, linestyle=':', alpha=0.5)

  plt.tight_layout()

  if save_path:
    plt.savefig(save_path, dpi=300)
    plt.close()
  else:
    plt.show()


def export_excel_with_formatting(df, excel_path):
  """Creates a formatted Excel sheet with header text wrapping and compact column widths fitting 1 screen."""
  wb = openpyxl.Workbook()
  ws = wb.active
  ws.title = 'Fit_Summary'

  headers = list(df.columns)
  ws.append(headers)

  header_fill = PatternFill(
      start_color='1F4E79', end_color='1F4E79', fill_type='solid'
  )
  header_font = Font(name='Calibri', size=10, color='FFFFFF', bold=True)

  green_fill = PatternFill(
      start_color='C6EFCE', end_color='C6EFCE', fill_type='solid'
  )
  green_font = Font(name='Calibri', size=10, color='006100', bold=True)

  red_fill = PatternFill(
      start_color='FFC7CE', end_color='FFC7CE', fill_type='solid'
  )
  red_font = Font(name='Calibri', size=10, color='9C0006', bold=True)

  yellow_fill = PatternFill(
      start_color='FFEB9C', end_color='FFEB9C', fill_type='solid'
  )
  yellow_font = Font(name='Calibri', size=10, color='9C6500', bold=True)

  border_thin = Border(
      left=Side(style='thin', color='D9D9D9'),
      right=Side(style='thin', color='D9D9D9'),
      top=Side(style='thin', color='D9D9D9'),
      bottom=Side(style='thin', color='D9D9D9'),
  )

  # Set Header Row Height (32pt) & Enable Wrap Text
  ws.row_dimensions[1].height = 32
  for col_idx in range(1, len(headers) + 1):
    cell = ws.cell(row=1, column=col_idx)
    cell.fill = header_fill
    cell.font = header_font
    cell.alignment = Alignment(
        horizontal='center', vertical='center', wrap_text=True
    )

  for row_idx, row_data in enumerate(df.values, start=2):
    ws.row_dimensions[row_idx].height = 20
    for col_idx, val in enumerate(row_data, start=1):
      col_name = headers[col_idx - 1]
      cell = ws.cell(row=row_idx, column=col_idx)

      if isinstance(val, (float, np.floating)):
        if np.isnan(val):
          cell.value = '-'
          cell.alignment = Alignment(horizontal='center')
        elif 'Shapiro_P' in col_name:
          cell.value = round(float(val), 4)
          cell.number_format = '0.0000'
          cell.alignment = Alignment(horizontal='right')
        else:
          cell.value = round(float(val), 2)
          cell.number_format = '0.00'
          cell.alignment = Alignment(horizontal='right')
      elif isinstance(val, (int, np.integer, bool, np.bool_)):
        cell.value = (
            int(val) if isinstance(val, (int, np.integer)) else str(val)
        )
        cell.alignment = Alignment(
            horizontal='right'
            if isinstance(val, (int, np.integer))
            else 'center'
        )
      else:
        cell.value = str(val) if val is not None else '-'
        cell.alignment = Alignment(horizontal='left')

      cell.border = border_thin

      if (
          'Shapiro_P' in col_name
          and isinstance(val, (float, np.floating))
          and not np.isnan(val)
      ):
        if val > 0.001:
          cell.fill = green_fill
          cell.font = green_font
        else:
          cell.fill = red_fill
          cell.font = red_font

      if (
          col_name == 'Delta_AIC_1v2'
          and isinstance(val, (float, np.floating))
          and not np.isnan(val)
      ):
        if val >= 6.0:
          cell.fill = green_fill
          cell.font = green_font
        elif val < 0.0:
          cell.fill = red_fill
          cell.font = red_font
        else:
          cell.fill = yellow_fill
          cell.font = yellow_font

  # Calculate Column Widths based on Data Rows (Allows Header Text to Wrap Cleanly)
  for col in ws.columns:
    col_name = str(col[0].value or '')
    max_data_len = max(
        (len(str(cell.value or '')) for cell in col[1:]), default=6
    )
    col_letter = get_column_letter(col[0].column)

    if col_name == 'Folder':
      width = max(max_data_len + 4, 14)
    else:
      width = max(max_data_len + 3, 9)

    ws.column_dimensions[col_letter].width = width

  wb.save(excel_path)


def runfits(
    directory_path=None,
    dir_list_file=None,
    min_dist=0.5,
    max_dist=40.0,
    n_runs=100,
    output_dir=None,
    debug_excel=False,
):
  """Scans single directory or list of directories and outputs a master summary Excel."""
  dirs_to_process = []

  if dir_list_file:
    clean_list_file = clean_path_str(dir_list_file)
    list_path = Path(clean_list_file)
    if not list_path.exists():
      raise FileNotFoundError(
          f'Directory list file does not exist: {dir_list_file}'
      )
    with open(list_path, 'r') as f:
      for line in f:
        clean_line = clean_path_str(line)
        if clean_line and not clean_line.startswith('#'):
          dirs_to_process.append(clean_line)
  elif directory_path:
    dirs_to_process.append(clean_path_str(directory_path))

  if not dirs_to_process:
    print('No valid directories specified.')
    return None

  results_list = []

  for d_path in dirs_to_process:
    target_path = Path(d_path)
    if not target_path.exists():
      print(f"[WARNING] Skipping non-existent directory: '{d_path}'")
      continue

    out_path = (
        target_path / 'python_fit_results'
        if output_dir is None
        else Path(clean_path_str(output_dir))
    )
    out_path.mkdir(parents=True, exist_ok=True)

    extensions = ['*.fit', '*.txt', '*.dates', '*.dat', '*.csv']
    files = []
    for ext in extensions:
      files.extend(list(target_path.glob(ext)))

    files = sorted(list(set(files)))
    if not files:
      print(f"No compatible data files found in '{d_path}'")
      continue

    print(
        f"\nProcessing {len(files)} file(s) from folder:"
        f" '{target_path.name}' ({d_path})"
    )

    for file_file in files:
      file_name = file_file.name
      folder_name = file_file.parent.name
      try:
        d, y = load_dates_file(file_file)

        mask = (d >= min_dist) & (d <= max_dist)
        d_filt, y_filt = d[mask], y[mask]

        if len(d_filt) < 6:
          print(
              f'  Skipping {file_name}: insufficient data points'
              f' ({len(d_filt)}).'
          )
          continue

        chrom_files = get_chromosomal_jackknife_files(file_file)
        if chrom_files:
          print(
              f'  -> Found {len(chrom_files)} chromosomal Jackknife files for'
              f' {file_name}'
          )

        res1 = trysinglefit(
            file_file, d_filt, y_filt, min_dist=min_dist, max_dist=max_dist
        )
        res2 = try100twofit(
            file_file,
            d_filt,
            y_filt,
            n_runs=n_runs,
            min_dist=min_dist,
            max_dist=max_dist,
        )

        plot_file = out_path / f'{file_file.stem}_fit.png'
        plot_fit(
            d_filt,
            y_filt,
            res1,
            res2,
            title=file_file.stem,
            save_path=plot_file,
        )

        if debug_excel:
          debug_excel_path = out_path / f'{file_file.stem}_point_debug.xlsx'
          export_point_debug_excel(
              file_file.stem, d_filt, y_filt, res1, res2, debug_excel_path
          )

        delta_aic = (
            (res1.get('aic', np.nan) - res2.get('aic', np.nan))
            if (res1.get('success') and res2.get('success'))
            else np.nan
        )

        row_combined = {
            'Folder': folder_name,
            'N_Points': len(d_filt),
            'Single_Success': res1.get('success', False),
            'Single_Gen_1': res1.get('generations', np.nan),
            'Single_Gen_1_SE': res1.get('generations_se', np.nan),
            'Single_Amplitude': res1.get('A', np.nan),
            'Single_Offset_c': res1.get('c', np.nan),
            'Single_R2': res1.get('r2', np.nan),
            'Single_AIC': res1.get('aic', np.nan),
            'Single_Shapiro_Stat': res1.get('shapiro_stat', np.nan),
            'Single_Shapiro_P': res1.get('shapiro_p', np.nan),
            'Double_Success': res2.get('success', False),
            'Double_Gen_1': res2.get('gen1', np.nan),
            'Double_Gen_1_SE': res2.get('gen1_se', np.nan),
            'Double_Gen_2': res2.get('gen2', np.nan),
            'Double_Gen_2_SE': res2.get('gen2_se', np.nan),
            'Double_Amplitude_1': res2.get('A1', np.nan),
            'Double_Amplitude_2': res2.get('A2', np.nan),
            'Double_Offset_c': res2.get('c', np.nan),
            'Double_R2': res2.get('r2', np.nan),
            'Double_AIC': res2.get('aic', np.nan),
            'Double_Shapiro_Stat': res2.get('shapiro_stat', np.nan),
            'Double_Shapiro_P': res2.get('shapiro_p', np.nan),
            'Delta_AIC_1v2': delta_aic,
        }

        results_list.append(row_combined)
        print(f'  Finished: {file_name}')

      except Exception as e:
        print(f'  Error processing {file_name}: {e}')

  summary_df = pd.DataFrame(results_list)

  if output_dir:
    summary_excel = Path(clean_path_str(output_dir)) / 'summary_fits.xlsx'
  elif dir_list_file:
    summary_excel = Path.cwd() / 'combined_summary_fits.xlsx'
  else:
    summary_excel = (
        Path(dirs_to_process[0]) / 'python_fit_results' / 'summary_fits.xlsx'
    )

  summary_excel.parent.mkdir(parents=True, exist_ok=True)
  export_excel_with_formatting(summary_df, summary_excel)

  print(f'\nProcessing complete.\nMaster Excel Output: {summary_excel}')
  return summary_df


if __name__ == '__main__':
  parser = argparse.ArgumentParser(
      description='Run DATES modified fit exponential decay analysis.'
  )
  parser.add_argument(
      '--path',
      type=str,
      default=r'\\wsl.localhost\Ubuntu\home\zulas\SPGT_SI_Sintashta',
      help='Target directory path (single folder mode)',
  )
  parser.add_argument(
      '--dir_list',
      type=str,
      default=None,
      help=(
          'Path to text file containing directory paths (one per line) for'
          ' multi-folder execution'
      ),
  )
  parser.add_argument(
      '--min_dist',
      type=float,
      default=0.45,
      help='Minimum genetic distance (cM)',
  )
  parser.add_argument(
      '--max_dist',
      type=float,
      default=100.0,
      help='Maximum genetic distance (cM)',
  )
  parser.add_argument(
      '--n_runs', type=int, default=100, help='Multi-start iterations'
  )
  parser.add_argument(
      '--debug_excel',
      action='store_true',
      default=False,
      help=(
          'Export point-by-point debug Excel file for each sample (default:'
          ' False)'
      ),
  )

  args = parser.parse_args()

  path_clean = clean_path_str(args.path) if args.path else None
  dir_list_clean = clean_path_str(args.dir_list) if args.dir_list else None

  runfits(
      directory_path=path_clean if not dir_list_clean else None,
      dir_list_file=dir_list_clean,
      min_dist=args.min_dist,
      max_dist=args.max_dist,
      n_runs=args.n_runs,
      debug_excel=args.debug_excel,
  )
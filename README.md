# Modified-DATES Fit Pipeline

An automated analysis pipeline for fitting single- and double-exponential decay models to DATES (*Distribution of Ancestry Tracts of Evolutionary Signals*) ancestry covariance curves. Aligned with the Web Modified-DATES build (`#2026.12.07.11`), it calculates exact weighted chromosomal jackknife standard errors using the Reich Lab `dowtjack` algorithm, applies automated $\Delta\text{AIC}$-based model selection with strict quality filtering and DATES fallback (`CHOSEN T1`, `CHOSEN T1 SE`, `CHOSEN T2`, `CHOSEN T2 SE`), generates flat 1-row formatted Excel summary workbooks, and produces publication-ready visual plots with status badges.

---

## Key Features

- **Centralized Parameter Configuration:** All path defaults, distance cutoffs, optimization bounds, model-selection thresholds, and Excel formatting constants are centralized at the top of `dates_modified_fit.py` for easy auditing and tuning.
- **Reproducible Multi-Start Fitting (`--seed`):** Uses a fixed random seed (default `77`) via `np.random.default_rng(seed)` for 2-exponential multi-start initialization, ensuring identical results across runs.
- **Automated Model Selection & DATES Fallback:** Evaluates $\Delta\text{AIC}$ against a configurable threshold (default `10.0`) to choose between 2-exponential, 1-exponential, and DATES (`.jout`/`.out`/`.log`) fallback estimates.
  - **Strict 2-Exp Validation:** Selects the 2-exponential model only if $\Delta\text{AIC} > \text{threshold}$ **and both** $T_1$ and $T_2$ pass validation ($T \ge 0.01$, $\text{SE} \ge 0.01$, and $Z = \text{mean} / \text{SE} \ge 2.0$). If either component fails, the 2-exponential model is rejected completely.
  - **1-Exp & DATES Fallback:** If 2-Exp is not selected or fails validation, the pipeline falls back to 1-Exp (if valid), and finally to the original DATES estimate parsed from `.jout`, `.out`, or `.log` files strictly matching the sample stem.
- **Exact Reich Lab Chromosomal Jackknife SE (`dowtjack`):** Computes standard errors from chromosomal leave-one-out files sharing the sample stem with a `:` or `.` separator before trailing digits `1–22` (e.g., `.out:1..22` or `.out.1..22`), weighted by per-chromosome SNP counts from `.map`, `.bim`, or `.snp` files (defaulting to weight $1.0$ per chromosome if no map file is present). Prints an explicit `[ERROR]` message and returns `NaN` if jackknife files are absent or fewer than 3 valid chromosomal fits are found.
- **`.fit`-Only Input Filtering:** Automatically scans directories for `*.fit` dataset files while ignoring documentation files (`help`, `readme`, `license`, `notes`, `info`), `.txt`, `.jout`, and trailing-digit chromosomal jackknife files.
- **Multi-Directory Batch Execution (`--dir_list`):** Reads a text file containing directory paths (one per line), processes each folder sequentially, outputs per-folder plots and `summary_fits.xlsx` to `<folder>/Modified_dates_results/`, and aggregates all rows into `combined_summary_fits.xlsx` in the current working directory.
- **Cross-Platform Path Sanitization:** Automatically strips leading/trailing whitespace, removes single or double quotes, and converts Windows backslashes (`\`) to Unix forward slashes (`/`).
- **Flat 1-Row Formatted Excel Outputs:** Exports a clean 1-row header layout matching the web table (`Folder`, `FILE`, `N_PTS`, `DATES GEN`, `DATES SE`, `1-EXP GEN1`, `1-EXP SE`, `2-EXP GEN1`, `2-EXP SE1`, `2-EXP GEN2`, `2-EXP SE2`, `DELTA AIC`, `CHOSEN T1`, `CHOSEN T1 SE`, `CHOSEN T2`, `CHOSEN T2 SE`) with 2-decimal precision and conditional green/red highlighting on `DELTA AIC`.
- **Plot Status Badges:** Displays a top-left status badge on every generated plot indicating `✓ 2-Exp Chosen`, `✓ 1-Exp Chosen`, `✓ DATES Chosen`, or a red `No Valid Fit` badge.

---

## Installation

### Prerequisites

Python 3.8 or higher is required. Clone this repository and install the dependencies:

```bash
git clone https://github.com/Agenetics/Modified-DATES.git
cd Modified-DATES
pip install -r requirements.txt
```

### `requirements.txt`
```text
numpy>=1.20.0
pandas>=1.3.0
scipy>=1.7.0
matplotlib>=3.4.0
openpyxl>=3.0.0
```

---

## Automated Model Selection Logic (`CHOSEN T1` & `CHOSEN T2`)

The pipeline evaluates $\Delta\text{AIC}$ and validates each candidate estimate using the rule:

$$\text{Valid} \iff T \ge 0.01,\quad \text{SE} \ge 0.01,\quad \text{and}\quad Z = \frac{T}{\text{SE}} \ge 2.0$$

| Condition | Candidate Validity | `CHOSEN T1` & `CHOSEN T1 SE` | `CHOSEN T2` & `CHOSEN T2 SE` | Plot Badge |
| :---: | :---: | :---: | :---: | :---: |
| $\Delta\text{AIC} > \text{threshold}$ | Both 2-Exp $T_1$ & $T_2$ Valid | `2-EXP GEN1` ($\pm \text{SE}_1$) | `2-EXP GEN2` ($\pm \text{SE}_2$) | `✓ 2-Exp Chosen` (Green) |
| $\Delta\text{AIC} > \text{threshold}$ | Either 2-Exp Invalid, 1-Exp Valid | `1-EXP GEN1` ($\pm \text{SE}$) | `-` | `✓ 1-Exp Chosen` (Green) |
| $\Delta\text{AIC} \le \text{threshold}$ (or `NaN`) | 1-Exp Valid | `1-EXP GEN1` ($\pm \text{SE}$) | `-` | `✓ 1-Exp Chosen` (Green) |
| Neither 2-Exp nor 1-Exp Valid | DATES `.jout`/`.out`/`.log` Found | `DATES GEN` ($\pm \text{SE}$) | `-` | `✓ DATES Chosen` (Green) |
| Neither 2-Exp nor 1-Exp Valid | No DATES Estimate Found | `-` | `-` | `No Valid Fit` (Red) |

*\*Note: The default `DELTA_AIC_THRESHOLD` is `10.0`, and can be adjusted at runtime via `--delta_aic` or in the configuration block at the top of the script.*

---

## Complete Usage Guide & Practical Tips

### 1. Single Folder Execution
Run with no flags to execute on the bundled example folder (`SPGT_SI_Sintashta_DATES_Output_Folder_example`), or pass `--path` to point to your own folder containing DATES `.fit` output files and chromosomal jackknife files:

```bash
python dates_modified_fit.py
python dates_modified_fit.py --path "/path/to/dates_output_folder"
```

*Note: DATES should be run with `JACKKNIFE: YES` in the parameter file. Chromosomal jackknife files sharing the sample stem and ending in `:1–22` or `.1–22` are required to compute standard errors; the script logs an `[ERROR]` if they are missing.*

### 2. Multi-Folder Batch Execution (`--dir_list`)
Create a plain text file (e.g., `folder_list.txt`) listing directory paths (one per line):

```text
/path/to/data/population_A
/path/to/data/population_B
# Comment lines starting with # and blank lines are ignored
/path/to/data/population_C
```

Execute batch processing:

```bash
python dates_modified_fit.py --dir_list folder_list.txt
```

### 3. Path Sanitization & Windows / WSL Usage
You can copy-paste raw paths directly from Windows File Explorer or WSL, including paths containing quotes or backslashes:

```bash
python dates_modified_fit.py --path "/path/to/SPGT_SI_Sintashta_DATES_Output_Folder_example"
```

### 4. Tuning Distance Range & $\Delta\text{AIC}$ Threshold & Random Seed
- **`--min_dist`:** Excludes short distances (default: `0.45` cM) to eliminate short-range linkage disequilibrium (LD) noise or binning artifacts.
- **`--max_dist`:** Excludes long distances (default: `100.0` cM) where background correlation flattens out.
- **`--delta_aic`:** Sets the $\Delta\text{AIC}$ cutoff required to select the 2-exponential model (default: `10.0`).
- **`--seed`:** Sets the random seed for reproducible 2-exponential multi-start initialization (default: `77`).

```bash
python dates_modified_fit.py --path "/path/to/data" --min_dist 0.45 --max_dist 100.0 --delta_aic 10.0 --seed 77
```

---

## Command Line Arguments Reference

| Argument | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--path` | `str` | `./SPGT_SI_Sintashta_DATES_Output_Folder_example` | Target directory path containing `.fit` files (Single-folder mode). |
| `--dir_list` | `str` | `None` | Path to text file listing directory paths (one per line) for multi-folder execution. |
| `--min_dist` | `float` | `0.45` | Minimum genetic distance in Centimorgans (cM) included in curve fitting. |
| `--max_dist` | `float` | `100.0` | Maximum genetic distance in Centimorgans (cM) included in curve fitting. |
| `--delta_aic` | `float` | `10.0` | $\Delta\text{AIC}$ threshold required for selecting the 2-exponential model. |
| `--seed` | `int` | `77` | Random seed for reproducible 2-exponential multi-start initialization. |

---

## Output File Structure

Within each processed directory, output files are stored inside a `Modified_dates_results/` folder:

1. **`<sample_stem>_fit.png`:** High-resolution dual-panel plot:
   - *Top Panel:* Observed covariance scatter plot alongside 1-exponential (red dashed) and 2-exponential (blue solid) fitted curves, annotated with generation estimates ($\text{gen} \pm \text{SE}$) and a top-left status badge (`✓ 2-Exp Chosen`, `✓ 1-Exp Chosen`, `✓ DATES Chosen`, or red `No Valid Fit`).
   - *Bottom Panel:* Residual distributions ($y_{\text{observed}} - y_{\text{predicted}}$) plotted against distance for both models.
2. **`summary_fits.xlsx`** (per folder in `Modified_dates_results/`) and **`combined_summary_fits.xlsx`** (created in the current working directory when using `--dir_list`): Flat 1-row header Excel report with 16 columns:
   - `Folder`, `FILE`, `N_PTS`
   - `DATES GEN`, `DATES SE` (parsed from matching `.jout`/`.out`/`.log` files)
   - `1-EXP GEN1`, `1-EXP SE`
   - `2-EXP GEN1`, `2-EXP SE1`, `2-EXP GEN2`, `2-EXP SE2`
   - `DELTA AIC` (conditionally highlighted: **green** if $> \text{threshold}$, **red** if $\le \text{threshold}$)
   - `CHOSEN T1`, `CHOSEN T1 SE`, `CHOSEN T2`, `CHOSEN T2 SE` (the primary admixture date outputs in generations)

---

## License

This project is licensed under the **MIT Non-Commercial License** (Copyright (c) 2026 Ashish Kulkarni (Agenetics)). It is free for academic, educational, and personal non-commercial use. **Commercial use is strictly prohibited** without explicit written permission from the copyright holder. See the [LICENSE](LICENSE) file for full terms.
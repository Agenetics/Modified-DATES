# Modified-DATES Fit Pipeline

An automated analysis pipeline for fitting single- and double-exponential decay models to DATES (Distribution of Ancestry Lengths Date Estimation) ancestry covariance curves. It calculates exact weighted chromosomal jackknife standard errors using the Reich Lab `dowtjack` algorithm, tests residual normality via Shapiro-Wilk, produces publication-ready plots, and exports compact Excel summary workbooks.

---

## Key Features

- **Exact Reich Lab Chromosomal Jackknife Standard Error (`dowtjack`):** Computes standard errors from chromosomal leave-one-out files (`.out:1..23` or `.out.1..23`) weighted by per-chromosome SNP counts extracted from `.map`, `.bim`, or `.snp` files. Strict mode logs an `[ERROR]` and returns `NaN` rather than falling back to distance-block jackknife if fewer than 3 valid chromosomal fits are found.
- **Side-by-Side Single & Double Exponential Fitting:** Fits both 1-exponential ($y(d) = A e^{-\lambda d} + c$) and 2-exponential ($y(d) = A_1 e^{-\lambda_1 d} + A_2 e^{-\lambda_2 d} + c$) models and places all parameters side-by-side in a single row per sample.
- **Multi-Folder Batch Execution (`--dir_list`):** Reads a text file containing one directory path per line, processes each folder sequentially, writes per-folder outputs to `<folder>/python_fit_results/`, and aggregates all rows into `combined_summary_fits.xlsx`.
- **Automatic Path Sanitization:** Strips leading/trailing whitespace and surrounding single/double quotes, and converts backslashes (`\`) to forward slashes (`/`)—helpful when pasting Windows or WSL paths.
- **Residual Normality & Model Comparison:** Computes Shapiro-Wilk test statistics and $p$-values (formatted to 4 decimal places in both plots and Excel) along with $\Delta\text{AIC}_{1v2} = \text{AIC}_{1\text{-Exp}} - \text{AIC}_{2\text{-Exp}}$.
- **Single-Screen Compact Excel Formatting:** Formats `summary_fits.xlsx` / `combined_summary_fits.xlsx` with **Folder** as Column 1, wrapped headers (32pt row height), compact data-driven column widths, and color-coded cells for Shapiro-Wilk $p$-values and $\Delta\text{AIC}_{1v2}$.
- **Optional Point-by-Point Debug Export (`--debug_excel`):** Exports `<sample_stem>_point_debug.xlsx` containing distance, observed covariance, predictions, and residuals for both models.

---

## Installation

### Prerequisites

- Python 3.8 or newer
- Required Python packages: `numpy`, `pandas`, `scipy`, `matplotlib`, `openpyxl`

Clone the repository and install dependencies:

```bash
git clone https://github.com/Agenetics/Modified-DATES.git
cd Modified-DATES
pip install -r requirements.txt
```

If you don't have a `requirements.txt` yet, you can install directly:

```bash
pip install numpy pandas scipy matplotlib openpyxl
```

---

## Usage & Practical Tips

### 1. Single Folder Mode
Run on a single directory containing DATES output files (`.fit`, `.txt`, `.dates`, `.dat`, `.csv`):

```bash
python dates_modified_fit.py --path "/path/to/dates_output_folder"
```

### 2. Multi-Folder Batch Mode (`--dir_list`)
Create a text file (for example, `folder_list.txt`) with one folder path per line:

```text
/home/user/data/SPGT_SI_Sintashta
/home/user/data/SPGT_SI_Andronovo
# Comment lines and blank lines are ignored
/home/user/data/SPGT_SI_Yamnaya
```

Run the batch pipeline:

```bash
python dates_modified_fit.py --dir_list folder_list.txt
```

### 3. Working with Windows / WSL Paths & Quotes
You can paste paths with quotes or backslashes directly into `--path` or inside `--dir_list` files:

```bash
python dates_modified_fit.py --path "'\\wsl.localhost\Ubuntu\home\zulas\SPGT_SI_Sintashta'"
```

### 4. Tuning Genetic Distance Cutoffs (`--min_dist` & `--max_dist`)
- **`--min_dist`:** Filters out very short genetic distances (in cM) where short-range LD or binning artifacts may appear.
- **`--max_dist`:** Filters out long genetic distances (in cM) where background correlation noise can flatten the curve and inflate residual variance.

```bash
python dates_modified_fit.py --path "/path/to/data" --min_dist 0.45 --max_dist 100.0
```

### 5. Enabling Point-by-Point Debug Workbooks (`--debug_excel`)
Debug workbooks are disabled by default to keep output folders clean. Turn them on when inspecting curve residuals point by point:

```bash
python dates_modified_fit.py --path "/path/to/data" --debug_excel
```

### 6. Jackknife File Naming Tip
For chromosomal jackknife SEs to calculate properly, keep each sample's chromosomal output files (e.g., `SampleName.out:1` through `SampleName.out:23` or `SampleName.out.1` through `SampleName.out.23`) and a companion `.map`, `.bim`, or `.snp` file in the same folder as the main `.fit`/`.txt` file.

---

## Command Line Arguments

| Argument | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--path` | `str` | `\\wsl.localhost\Ubuntu\home\zulas\SPGT_SI_Sintashta` | Target directory path for single-folder mode. |
| `--dir_list` | `str` | `None` | Path to a text file with directory paths (one per line) for multi-folder runs. |
| `--min_dist` | `float` | `0.45` | Minimum genetic distance (cM) included in curve fitting. |
| `--max_dist` | `float` | `100.0` | Maximum genetic distance (cM) included in curve fitting. |
| `--n_runs` | `int` | `100` | Number of multi-start optimization runs for the double-exponential fit. |
| `--debug_excel` | `flag` | `False` | Export `<sample_stem>_point_debug.xlsx` for each processed sample. |

---

## Output Files

- **Per-Folder Plots (`<folder>/python_fit_results/<sample_stem>_fit.png`):** Two-panel figure showing observed covariance with 1-exponential and 2-exponential curves (including generation estimates $\pm \text{SE}$, $\text{AIC}$, and 4-decimal Shapiro-Wilk $p$-values) on top, and residuals vs. distance (cM) below.
- **Single-Folder Summary (`<folder>/python_fit_results/summary_fits.xlsx`):** Formatted summary workbook with one row per sample and side-by-side 1-Exp and 2-Exp columns.
- **Multi-Folder Master Summary (`./combined_summary_fits.xlsx`):** Aggregated workbook in the current working directory combining results across all folders processed via `--dir_list`.
- **Optional Debug Workbook (`<folder>/python_fit_results/<sample_stem>_point_debug.xlsx`):** Point-by-point table with `Distance_cM`, `Observed_Covariance`, `Single_Exp_Pred`, `Single_Exp_Residual`, `Double_Exp_Pred`, and `Double_Exp_Residual`.

---

## Chromosomal Jackknife Method (`dowtjack`)

For a full-genome generation estimate $g_{\text{full}}$ (where generations $= \lambda \times 100$) and leave-one-chromosome-out estimates $g_i$ with SNP weights $w_i$:

$$h_i = \frac{\sum_j w_j}{w_i}, \quad g^*_i = h_i g_{\text{full}} - (h_i - 1.0) g_i$$

$$\text{Var}(g) = \frac{1}{N} \sum_{i=1}^{N} \frac{(g^*_i - \bar{g}^*)^2}{h_i - 1.0}, \quad \text{SE} = \sqrt{\text{Var}(g)}$$

---

## License

This project is released under a **Non-Commercial MIT License**. It is free for academic, educational, and personal non-commercial research; commercial use is prohibited without prior written permission. See the [LICENSE](LICENSE) file for full terms.

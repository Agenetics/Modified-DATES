# Modified-DATES Fit Pipeline

An automated analysis pipeline for fitting single- and double-exponential decay models to DATES (Distribution of Ancestry Lengths Date Estimation) ancestry covariance curves. It calculates exact weighted chromosomal jackknife standard errors using the Reich Lab `dowtjack` algorithm, applies automated model selection and quality filtering (`Chosen_T1`, `Chosen_T2`, `Chosen_T1_SE`, `Chosen_T2_SE`), tests residual normality via Shapiro-Wilk, generates single-screen formatted Excel workbooks, and produces publication-ready visual plots.

---

## Key Features

- **Centralized Parameter Configuration:** All path defaults, distance cutoffs, optimization bounds, model-selection thresholds, and Excel formatting constants are centralized at the top of the script for easy auditing and tuning.
- **Automated Parameter Selection (`Chosen_T1`, `Chosen_T2`) & SE Tracking:** Automatically evaluates single-decay residual normality ($p$-value cutoff $0.001$) and relative model parsimony ($\Delta\text{AIC}_{1v2}$ cutoff $6.0$), enforces a minimum signal-to-noise ratio ($\text{mean} / \text{SE} \ge 2.0$) and positive parameter bounds ($> 0$), and outputs `Chosen_T1`, `Chosen_T2`, `Chosen_T1_SE`, and `Chosen_T2_SE`.
- **Double-Decay Component Fallback ($T2 \to T1$):** When double-decay fitting is indicated but $T1$ (`Double_Gen_1`) is invalid or zero ($\le 0$ or $Z < 2.0$) while $T2$ (`Double_Gen_2`) is valid ($> 0$ and $Z \ge 2.0$), the pipeline automatically populates `Chosen_T1` with `Double_Gen_2` (`Chosen_T1_SE` = `Double_Gen_2_SE`) and leaves `Chosen_T2` / `Chosen_T2_SE` blank (`-`).
- **Exact Reich Lab Chromosomal Jackknife SE (`dowtjack`):** Computes standard errors directly from chromosomal leave-one-out files (`.out:1..23` or `.out.1..23`) weighted by per-chromosome SNP counts from `.map`, `.bim`, or `.snp` files (defaulting to weight $1.0$ per chromosome if no map file is present). Strict mode logs an `[ERROR]` and returns `NaN` rather than using distance-block fallback if fewer than 3 valid chromosomal fits exist.
- **Side-by-Side Dual-Model Fitting:** Fits both 1-exponential ($y(d) = A e^{-\lambda d} + c$) and 2-exponential ($y(d) = A_1 e^{-\lambda_1 d} + A_2 e^{-\lambda_2 d} + c$) decay models simultaneously and writes all parameters side-by-side into a single output row per sample.
- **Multi-Directory Batch Execution (`--dir_list`):** Reads a text file containing directory paths (one per line), processes each folder sequentially, outputs per-folder plots and optional debug files to `<folder>/python_fit_results/`, and aggregates all rows into `combined_summary_fits.xlsx`.
- **Cross-Platform Path Sanitization:** Automatically strips leading/trailing whitespace, removes single or double quotes, and converts Windows backslashes (`\`) to Unix forward slashes (`/`).
- **Compact Single-Screen Excel Formatting:** Formats summary workbooks with **Folder** as Column 1, text-wrapped headers (32pt height), data-driven column widths (9–14 width), 4-decimal Shapiro-Wilk $p$-values, and conditional color highlighting.
- **Optional Point-by-Point Debugging (`--debug_excel`):** Exports `<sample_stem>_point_debug.xlsx` containing exact per-distance observed covariance, predicted values, and residual vectors for both models.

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

## Automated Model Selection Logic (`Chosen_T1` & `Chosen_T2`)

The pipeline evaluates single-decay residual normality Shapiro-Wilk p-value and Delta AIC to decide which model is chosen.

| Single Shapiro $p$ | $\Delta\text{AIC}_{1v2}$ | Candidate Double Fits ($Z \ge 2.0, > 0$) | `Chosen_T1` & `Chosen_T1_SE` | `Chosen_T2` & `Chosen_T2_SE` |
| :---: | :---: | :---: | :---: | :---: |
| $> 0.001$ | Any | Any | `Single_Gen_1` ($\pm \text{SE}$) | `-` |
| $< 0.001$ | $\le 6.0$ | Any | `Single_Gen_1` ($\pm \text{SE}$) | `-` |
| $< 0.001$ | $> 6.0$ | $T1$ Valid, $T2$ Valid | `Double_Gen_1` ($\pm \text{SE}_1$) | `Double_Gen_2` ($\pm \text{SE}_2$) |
| $< 0.001$ | $> 6.0$ | $T1$ Valid, $T2$ Invalid | `Double_Gen_1` ($\pm \text{SE}_1$) | `-` |
| $< 0.001$ | $> 6.0$ | $T1$ Invalid/Zero, $T2$ Valid | `Double_Gen_2` ($\pm \text{SE}_2$) *(Fallback)* | `-` |
| $< 0.001$ | $> 6.0$ | Both Invalid/Zero | `-` | `-` |

*\*Note: Any parameter estimate with Mean/Std Error (otherwise called Z Score) < 2.0 or value of 0.00 (failed fit) is considered invalid and excluded.*

---

## Complete Usage Guide & Practical Tips

### 1. Single Folder Execution
Run on a single directory containing DATES output files (`.fit`, `.txt`, `.dates`, `.dat`, `.csv`):

```bash
python dates_modified_fit_2.py --path "/path/to/dates_output_folder"
```
DATES should be run with the option JACKKNIFE: YES in the parameter file. Otherwise Modified-DATES WILL FAIL. Jackknife output is required to compute standard errors of the fit.
  
### 2. Multi-Folder Batch Execution (`--dir_list`)
Create a plain text file (e.g., `folder_list.txt`) listing directory paths (one per line):

```text
/home/user/data/SPGT_SI_Sintashta
/home/user/data/SPGT_SI_Andronovo
# Comment lines starting with # and blank lines are ignored
/home/user/data/SPGT_SI_Yamnaya
```

Execute batch processing:

```bash
python dates_modified_fit_2.py --dir_list folder_list.txt
```

### 3. Path Sanitization & Windows / WSL Usage
You can copy-paste raw paths directly from Windows File Explorer or WSL, including paths containing quotes or backslashes:

```bash
python dates_modified_fit_2.py --path "'\\wsl.localhost\Ubuntu\home\zulas\SPGT_SI_Sintashta'"
```

### 4. Genetic Distance Range Tuning (`--min_dist` & `--max_dist`)
- **`--min_dist`:** Excludes short distances (e.g., $<0.45\text{ cM}$) to eliminate short-range linkage disequilibrium (LD) noise or binning artifacts.
- **`--max_dist`:** Excludes long distances (e.g., $>100.0\text{ cM}$) where background correlation flattens out, preventing residual variance from distorting the rate constant $\lambda$.

```bash
python dates_modified_fit_2.py --path "/path/to/data" --min_dist 0.45 --max_dist 100.0
```

### 5. Enabling Point-by-Point Debug Workbooks (`--debug_excel`)
By default, debug point-by-point exports are turned off to keep output folders clean. Pass `--debug_excel` to generate `<sample_stem>_point_debug.xlsx` workbooks detailing raw observed values, predictions, and residuals for every distance bin:

```bash
python dates_modified_fit_2.py --path "/path/to/data" --debug_excel
```

---

## Command Line Arguments Reference

| Argument | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--path` | `str` | `\\wsl.localhost\...` | Target directory path containing DATES files (Single-folder mode). |
| `--dir_list` | `str` | `None` | Path to text file listing directory paths (one per line) for batch execution. |
| `--min_dist` | `float` | `0.45` | Minimum genetic distance in Centimorgans (cM) included in curve fitting. |
| `--max_dist` | `float` | `100.0` | Maximum genetic distance in Centimorgans (cM) included in curve fitting. |
| `--n_runs` | `int` | `100` | Multi-start random initialization iterations for 2-exponential fitting. |
| `--debug_excel` | `flag` | `False` | Exports point-by-point observed vs. predicted Excel debug files per sample. |

---

## Output File Structure

Within each processed directory, output files are stored inside a `python_fit_results/` folder:

1. **`<sample_stem>_fit.png`:** High-resolution dual-panel plot:
   - *Top Panel:* Observed covariance scatter plot alongside 1-exponential (red dashed) and 2-exponential (blue solid) fitted curves, annotated with generation estimates ($\text{gen} \pm \text{SE}$), AIC values, and Shapiro-Wilk $p$-values formatted to 4 decimal places.
   - *Bottom Panel:* Residual distributions ($y_{\text{observed}} - y_{\text{predicted}}$) plotted against distance for both models.
2. **`summary_fits.xlsx`** (or **`combined_summary_fits.xlsx`** for `--dir_list`): Formatted Excel report organizing sample metrics into a single row per sample:
   - **Folder Name** as Column 1.
   - **Side-by-side model metrics** for 1-Exp and 2-Exp models: Generations ($\lambda \times 100$), Jackknife Standard Errors ($\text{SE}$), Amplitudes ($A$), Offsets ($c$), $R^2$, $\text{AIC}$, Shapiro-Wilk Statistics, and Shapiro-Wilk $p$-values (4 decimal places).
   - **Model comparison:** $\Delta\text{AIC}_{1v2} = \text{AIC}_{1\text{-Exp}} - \text{AIC}_{2\text{-Exp}}$.
   - **Chosen Model Parameters:** `Chosen_T1`, `Chosen_T2`, `Chosen_T1_SE`, and `Chosen_T2_SE`. These are the main outputs of the program, giving one or two admixture dates in generations as unit.
   - **Conditional formatting:** Green fill for valid Shapiro $p > 0.001$ and decisive $\Delta\text{AIC} \ge 6.0$; red fill for non-normal residuals or negative $\Delta\text{AIC}$; yellow fill for intermediate $\Delta\text{AIC}$.
3. **`<sample_stem>_point_debug.xlsx`** *(Optional)*: Point-by-point table with columns `Distance_cM`, `Observed_Covariance`, `Single_Exp_Pred`, `Single_Exp_Residual`, `Double_Exp_Pred`, and `Double_Exp_Residual`.

---

## License

This project is released under the **Non-Commercial MIT License**. It is free for academic, educational, and personal non-commercial research; commercial use is prohibited without prior written permission. See the [LICENSE](LICENSE) file for full terms.

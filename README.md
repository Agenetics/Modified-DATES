# Modified-DATES

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25607865.svg)](https://doi.org/10.5281/zenodo.25607865)

A simple tool that estimates **when two ancestral populations mixed** (in generations ago) and checks whether there was **one mixing event or two separate events**.

You can run it directly in your **web browser** (no coding or installation required) or with **Python** if you want to process many folders at once.

---

## Option 1: Use It in Your Web Browser (Easiest)

1. Open the **Web Modified-DATES** page (`index.html`) or (https://agenetics.github.io/Modified-DATES/)
2. Wait for packages to load and then click the upload box and select your folder of input files.
   * *Want to try it first?* Click **"Click to download sample DATES output folder"** on the page, unzip it, and upload that folder.
3. Click **Run Modified-DATES Pipeline**.
4. Wait a moment for the charts and results table to appear. If browser throws a 'taking too long' popup, ignore it or press wait. This takes less than 30 seconds per folder.
5. Click **Download Summary Excel (.xlsx)** to save your results, or click **Save PNG** under any chart.
6. Currently only supports one folder upload at a time. For multiple folders, upload one folder and run, save the outputs. Then upload next folder and so on. For multiple folders, run the python file mentioned in Option 2 below.

*Tip: Your files stay on your computer—nothing is uploaded to any server.*

---

## Option 2: Run It on Your Computer (For Multiple Folders)

### What You Need
* Python 3.8 or newer

### Setup
Open a terminal and run:
```bash
git clone [https://github.com/Agenetics/Modified-DATES.git](https://github.com/Agenetics/Modified-DATES.git)
cd Modified-DATES
pip install -r requirements.txt
```

### How to Run
**For one folder** (runs on the included example folder by default):
```bash
python dates_modified_fit.py
```

**For your own folder:**
```bash
python dates_modified_fit.py --path "/path/to/your/folder"
```
*(You can paste Windows paths with quotes or backslashes—the tool cleans them up automatically.)*

**For many folders at once:**
Create a text file (for example, `folders.txt`) with one folder path per line:
```text
/path/to/folder_1
/path/to/folder_2
/path/to/folder_3
```
Then run:
```bash
python dates_modified_fit.py --dir_list folders.txt
```

**Quick screening run (faster, skips charts):**
```bash
python dates_modified_fit.py --path "/path/to/your/folder" --fast
```
*(Tries 12 starting guesses instead of 100, so results can differ slightly—use the normal command above for final results.)*

**Check your files without running the analysis:**
```bash
python dates_modified_fit.py --path "/path/to/your/folder" --audit-only
```

---

## What Files Should Be in Your Folder?

To get both the **estimated dates** and their **error bars (uncertainty)**, put these files from your original analysis into the same folder:
* Your main `.fit` data file(s) *(needs at least 6 data points in your distance range)*
* The matching `.out` file *(required by default so each `.fit` file is matched to its exact data column)*
* The matching chromosome helper files (at least 3, ending in a separator and chromosome number `1` through `22`, such as `.out:1`–`.out:22` or `.out.1`–`.out.22`)
* *Optional:* A paired `.jin` file (checked first; if present, all chromosomes listed in it must be in the folder), or a `.map`, `.bim`, or `.snp` file if you want the error bars weighted by marker count *(if none are found, all chromosomes are weighted equally with a warning)*
* *Optional:* A `.jout` or `.log` file (alongside your `.out` file) if you also want the original estimate listed in the spreadsheet for comparison

Extra text files (`README`, `HELP`, `NOTES`, etc.) are automatically ignored.

---

## How to Read Your Results

When finished, you will find a `Modified_dates_results_matched` folder *(uses `_v3` instead of `_matched` with `--no-match-jackknife`, and adds `_<N>starts` if you change the starting guesses, such as `_12starts` with `--fast`)* containing:
* **Charts (`<name>_fit.png`):** Shows your data points, the 1-event curve (red dashed line), and the 2-event curve (blue solid line). A badge in the top-left corner tells you which result the tool picked:
  * **`✓ 2-Exp Chosen`** — Found two reliable mixing events.
  * **`✓ 1-Exp Chosen`** — One mixing event fits best.
  * **`No Valid Fit`** — Neither fit passed the quality checks *(the original file's estimate, if found, is still saved in `DATES GEN` / `DATES SE` for comparison; web or older versions may show `✓ DATES Chosen` if fallback is enabled)*.
* **Spreadsheet (`summary_fits.xlsx`):** One row per file. Look at the last four columns for your final answer:
  * **`CHOSEN T1`** & **`CHOSEN T1 SE`** — Your main estimated date (in generations ago, using `exp(-(g - 1) * d)`) and its uncertainty.
  * **`CHOSEN T2`** & **`CHOSEN T2 SE`** — Your second estimated date (only filled in if two separate mixing events were reliably detected).
  * **`DELTA AIC`** is shaded green when it is above the cutoff (default `12.0`) and red otherwise.
* **Check log (`<name>_jackknife.json`):** A small summary file recording the settings, matched column, weights, and chromosome files used.

*(When processing multiple folders with `--dir_list` or `--batch-root`, a master `combined_summary_fits_matched.xlsx` file is also saved—in your current folder for `--dir_list`, or inside the `--batch-root` folder. The ending matches the folder name above.)*

---

## Optional Settings

By default, the Python script matches each `.fit` file to its `.out` file, tries **100** starting guesses for a 2-event fit, uses up to **4** CPU workers, and saves **charts (PNG)**, an **Excel summary**, and a **small check log (`.json`)**.

You can leave these settings at their defaults, or adjust them if needed:

| Setting | Default | What It Does |
| :--- | :---: | :--- |
| `--min_dist` | `0.45` | Ignores very short distances (noisy data near 0, in cM). |
| `--max_dist` | `100.0` | Maximum distance included when fitting the curve (in cM). |
| `--delta_aic` | `12.0` | How much better a 2-event fit must be before the tool picks it over a 1-event fit (must be strictly above this number; higher = stricter; recommended range: `6-20`). |
| `--seed` | `77` | Keeps results identical every time you re-run the same folder. |
| `--min_z` | `2.25` | Minimum size-to-uncertainty (`mean / SE`) ratio required to keep **both** dates of a 2-event fit. *(1-event fits are fixed at strictly greater than `2.0`.)* |
| `--starts` | `100` | Number of starting guesses tried for a 2-event fit (`12` with `--fast`). Changing this can change the chosen fit. |
| `--fast` | Off | Quick screening mode: uses `12` starting guesses and skips saving charts. |
| `--plot` / `--no-plot` | Charts on | Turn charts on (even with `--fast`) or skip saving charts while keeping all starting guesses. |
| `--jobs` | Up to `4` | Parallel workers to speed up runs (can also be set via `MDATES_JOBS`). |
| `--match-jackknife` / `--no-match-jackknife` | Strict on | Matches each `.fit` file to its `.out` column and checks chromosome files strictly. Use `--no-match-jackknife` only for older column-2 behavior. |
| `--audit-only` | Off | Checks your input files and reports matches without running fits or writing files. |
| `--batch-root` | None | Re-runs completed simulation folders inside a parent folder (alternative to `--dir_list`). |

*(Advanced: `--scipy-diff`, or setting `MDATES_SCIPY_DIFF=1`, switches the 2-event search back to the standard SciPy calculation for comparison.)*

Example with custom settings:
```bash
python dates_modified_fit.py --path "/path/to/your/folder" --min_dist 0.45 --max_dist 100.0 --delta_aic 12.0 --seed 77 --min_z 2.25
```

---

## Citation

If you use Modified-DATES in your research, please cite:

> Kulkarni, A. (2026). *Modified-DATES: Automated Single- and Double-Exponential Decay Fitting Pipeline for DATES* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25607865

---

## License

This project is licensed under the **MIT Non-Commercial License** (Copyright © 2026 Ashish Kulkarni / Agenetics). It is free for academic, educational, and personal non-commercial use. **Commercial use is prohibited** without written permission. See [LICENSE](LICENSE) for full details.
# multisensory_contribution_2026

Analysis pipeline for investigating the multisensory contribution to neural coding in a texture discrimination task. The project covers two experimental designs (old and new) and combines calcium imaging preprocessing, information-theoretic analysis, and visualization of neural responses across experimental conditions.

---

## Repository structure

```
multisensory_contribution_2026/
├── 0_data/              # Raw and external input data (not tracked)
│   └── external/
│       ├── citeON_Results/      # Calcium imaging recordings (.npy), organized by batch/subject/session
│       └── Behavior_Data/       # Behavioral data spreadsheets (.xlsx), organized by batch/subject
├── 1_code/              # All analysis scripts (see below)
│   └── tools/           # Shared utility functions (e.g. bh_fdr, shadedErrorBar, MINT toolbox path)
├── 2_results/           # Output .mat files from analysis scripts
│   ├── old_design_results.mat
│   └── new_design_results.mat
├── 3_plots/             # Generated figures (PDF, PNG, SVG)
├── requirements.txt     # Python dependencies
└── env.yml              # Conda environment specification
```

---

## Scripts in `1_code/`

Scripts are named with a letter prefix reflecting the order in the pipeline. The `old_design` and `new_design` suffixes indicate which experimental dataset they operate on.

### `a_preprocess.py` — Neural data preprocessing (Python)

Converts raw calcium imaging recordings from `.npy` format into MATLAB-compatible `.mat` files.

For each subject and session in a selected batch, the script:
- Loads `offline_traces.npy` (or `offline_traces_0.npy`) containing a 2D array of shape `(frames, cells)`
- Determines the trial length either from the corresponding `BetweenSessionData_Subject*.xlsx` file or from the default constant (`DEFAULT_TRIAL_LEN = 200` frames)
- Trims the recording to be divisible by the trial length, reshapes it into `(cells × time × trials)`, and saves it as `offline_traces.mat` in the same session folder

Sessions and subjects listed in `SESSIONS_TO_SKIP` / `SUBJECTS_TO_SKIP` are excluded. The target batch is set via the `BATCHES` constant at the top of the script.

**Run:** `python a_preprocess.py`

---

### `b_analysis_old_design.m` — Information-theoretic analysis, old design (MATLAB)

Main analysis script for the dataset collected under the original experimental design (version 1 of the task).

For each session it:
- Loads preprocessed neural data and behavioral metadata
- Computes ΔF/F₀ signals and per-stimulus PSTHs via `compute_dF_F0_and_PSTHs`
- Computes mutual information measures tools from the [MINT toolbox](https://github.com/panzerilab/MINT): stimulus information I(S;R), choice information I(R;C), and intersection information (II)
- Shuffles trial labels to build null distributions for significance testing
- Saves all results to `2_results/old_design_results.mat`

---

### `c_plot_old_design.m` — Information timecourse plots, old design (MATLAB)

Loads `old_design_results.mat` and produces publication-quality timecourse plots of information measures across experimental conditions (Fig. 4).

For each condition it:
- Pools I(S;R), I(R;C), and intersection information (II) across neurons and sessions
- Subtracts a pre-stimulus baseline and computes the pure stimulus component (I(S;R) − II)
- Builds shuffle-based null distributions
- Applies one-tailed Benjamini–Hochberg FDR correction (q = 0.05, dependency-adjusted) over the post-stimulus window
- Plots all four curves with shaded ±1.96 SEM error bars and significance markers, rectifying mean and errorbars by setting negative value to zero

Experimental conditions plotted: `expertWithWhiskers`, `trim`, `fan`, `trimfan`, `trimmmz`.

Output: `3_plots/info_full_old_design.{svg,png,pdf}`

---

### `c_trace_old_design.m` — Calcium trace plots with shuffle null, old design (MATLAB)

Loads `old_design_results.mat` and plots condition-averaged calcium traces (ΔF/F₀) for the old experimental design (Fig. 3), with a permutation test to compare the mean evoked Go - NoGo responses, and plots the number of licks histograms across Go and No-go trials (Supp. Fig. 5).

For each condition it:
- Pools per-stimulus PSTHs (S0 = no-go, S1 = go) across sessions
- Generates shuffle null distributions by randomly permuting trial labels within sessions (parallelised with `parfor`)
- Applies BH-FDR correction over the post-stimulus window to identify significant timepoints in the Go − No-go difference
- Produces a 2-row tiled layout: top row shows mean ± 1.96 SEM traces per stimulus; bottom row shows the Go − No-go difference (shaded areas showing the 95% CI of the permutation null distribution) with significance markers
- Plot histograms and statistical comparisons of number of licks between go trials (hits) and no-go trials (false alarms) during the stimulus presentation window.

Output: `3_plots/traces_old_design.{svg,png,pdf}`

---

### `d_analysis_new_design.m` — Information-theoretic analysis, new design (MATLAB)

Equivalent to `b_analysis_old_design.m` but for data collected under the updated experimental design. Saves results to `2_results/new_design_results.mat`.

---

### `e_plot_new_design.m`  — Information timecourse plots, new design (MATLAB)

Equivalent to `c_plot_old_design.m` but for data collected under the updated experimental design.

Output: `3_plots/info_full_new_design.{svg,png,pdf}`

---

### `e_trace_new_design.m` — Calcium trace plots, new design (MATLAB)

Equivalent to `c_trace_old_design.m` but for data collected under the updated experimental design.

Output: `3_plots/traces_new_design.{svg,png,pdf}`

---

## Dependencies

### Python (`a_preprocess.py`)
Install via conda:
```bash
conda env create -f env.yml
conda activate <env_name>
```
Or via pip:
```bash
pip install -r requirements.txt
```
Core packages: `numpy`, `scipy`, `pandas`.

### MATLAB (all `.m` scripts)
- MATLAB (tested on R2024+)
- [MINT toolbox](https://github.com/panzerilab/MINT) — must be on the MATLAB path (set in `b_analysis_old_design.m`)
- `1_code/tools/`  — must be on the MATLAB path


---

## Usage

Run scripts in alphabetical order:

```
1. a_preprocess.py                      — convert raw .npy → .mat
2. b_analysis_old_design.m              — compute information measures, old design
3. c_plot_old_design.m                  — plot information timecourses, old design
4. c_trace_old_design.m                 — plot calcium traces, old design
5. d_analysis_new_design.m              — compute information measures, new design
6. e_plot_new_design.m                  — plot information timecourses, new design
7. e_trace_new_design.m                 — plot calcium traces, new design
```


All MATLAB scripts auto-detect their own location and build paths relative to the repo root, so they can be run from any working directory.

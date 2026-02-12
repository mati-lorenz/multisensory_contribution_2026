import os
import numpy as np
import pandas as pd
import scipy.io
import matplotlib.pyplot as plt

# ---- Config you likely already have ----
DEFAULT_TRIAL_LEN = 200
DATA_PATH = r'../0_data/external/citeON_Results'
BEHAVIOR_PATH = r'../0_data/external/Behavior_Data'
BATCH = 'batch109'
SUBJECT = 'subject398'
SESSION = '20240813_trim2'  # the one you asked for

def load_between_session_data(subject, batch):
    f = os.path.join(BEHAVIOR_PATH, batch, subject,
                     f'BetweenSessionData_Subject{subject[-3:]}.xlsx')
    if os.path.exists(f):
        return pd.read_excel(f)
    return None

def find_npy(folder_path):
    """Return first existing traces file path in folder, else None."""
    for name in ['offline_traces.npy', 'offline_traces_0.npy']:
        fp = os.path.join(folder_path, name)
        if os.path.exists(fp):
            return fp
    return None

def first_existing_folder(base, *parts):
    p = os.path.join(base, *parts)
    return p if os.path.isdir(p) else None

# 1) Locate the session folder
subject_path = first_existing_folder(DATA_PATH, BATCH, SUBJECT)
assert subject_path, f"Subject path not found: {DATA_PATH}/{BATCH}/{SUBJECT}"

session_path = first_existing_folder(subject_path, SESSION)
assert session_path, f"Session folder not found: {subject_path}/{SESSION}"

# 2) Determine if there are subfolders; collect candidate folders to search for .npy
subfolders = [os.path.join(session_path, d) for d in os.listdir(session_path)
              if os.path.isdir(os.path.join(session_path, d))]
candidate_folders = subfolders if subfolders else [session_path]

# 3) Get trial_len from behavior sheet if possible
trial_len = DEFAULT_TRIAL_LEN
behav = load_between_session_data(SUBJECT, BATCH)
if behav is not None:
    # Try to match session name in the behavior sheet (case-insensitive, partials OK)
    # Common patterns: exact match in an index/column or inside a 'Session' column
    sess_cols = [c for c in behav.columns if 'sess' in c.lower()]
    trial_col = [c for c in behav.columns if 'frames' in c.lower() and 'trial' in c.lower()]
    if trial_col:
        trial_col = trial_col[0]
        # Heuristics to find the row for 20240813_trim2
        row = None
        if SESSION in behav.index:
            row = behav.loc[SESSION]
        elif sess_cols:
            mask = behav[sess_cols[0]].astype(str).str.contains(SESSION, case=False, na=False)
            if mask.any():
                row = behav[mask].iloc[0]
        if row is not None and pd.notna(row[trial_col]):
            trial_len = int(row[trial_col])

print(f"== Session: {SUBJECT}/{SESSION} ==")
print(f"Behavior-derived trial_len: {trial_len} (default={DEFAULT_TRIAL_LEN})")

# 4) Load and inspect each traces file found in the session (or its subfolders)
loaded_any = False
for folder in candidate_folders:
    npy_path = find_npy(folder)
    if not npy_path:
        print(f"[skip] No traces file in: {folder}")
        continue

    data = np.load(npy_path)
    n_frames, n_cells = data.shape
    cut_points = n_frames % trial_len
    processed = data[cut_points:] if cut_points else data
    n_trials = processed.shape[0] // trial_len

    print(f"\n--- {os.path.relpath(folder, subject_path)} ---")
    print(f"File: {os.path.basename(npy_path)}")
    print(f"Raw shape: frames={n_frames}, cells={n_cells}")
    print(f"Trimmed first {cut_points} frames to align trials (trial_len={trial_len})")
    print(f"Usable frames: {processed.shape[0]}, n_trials={n_trials}")

    # Basic stats to sanity-check signal range
    print("Per-matrix stats: "
          f"min={processed.min():.4f}, max={processed.max():.4f}, "
          f"mean={processed.mean():.4f}, std={processed.std():.4f}")

    # 5) Reshape like your pipeline: (cells, frames_per_trial, trials)
    reshaped = np.transpose(processed.reshape(n_trials, trial_len, n_cells), (2, 1, 0))

    # 6) Quick preview plot (first 5 cells of trial 0)
    # --- Concatenated across trials (ΔF/F with per-trial F0) ---
    try:
        n_cells, frames_per_trial, n_trials = reshaped.shape

        # Per-trial baseline F0 over first 45 frames -> (cells, 1, trials)
        f0 = np.mean(reshaped[:, :45, :], axis=1)[:, np.newaxis, :]
        df_f0 = (reshaped - f0) / f0  # (cells, frames, trials)

        # Concatenate trials along time for each cell -> (cells, frames_per_trial * n_trials)
        df_concat = df_f0.swapaxes(1, 2).reshape(n_cells, frames_per_trial * n_trials)

        # Time axis in seconds at 30 Hz
        total_frames = frames_per_trial * n_trials
        time_axis_concat = np.arange(total_frames) / 30.0

        # Plot first few cells with trial boundary markers
        preview_cells = min(5, n_cells)
        plt.figure()
        for i in range(preview_cells):
            plt.plot(time_axis_concat, df_concat[i], label=f'cell {i}')

        # Vertical lines at trial boundaries
        for t in range(1, n_trials):
            boundary_time = (t * frames_per_trial) / 30.0
            plt.axvline(boundary_time, linestyle='--', linewidth=0.8)

        plt.title(f'{SUBJECT} / {SESSION} – All trials concatenated (first {preview_cells} cells)')
        plt.xlabel('Time (s)')
        plt.ylabel('ΔF/F')
        plt.legend(ncol=1)
        plt.tight_layout()
        plt.show()
    except Exception as e:
        print(f"(Concatenated plot skipped) {e}")

    try:
        preview_cells = min(3, reshaped.shape[0])
        f0 = np.mean(reshaped[:, :45, :],axis=1)
        f0 = f0[:, np.newaxis, :]
        df_f0 = (reshaped - f0)/f0
        plt.figure()
        time_axis = np.arange(trial_len) / 30.0  # convert frames -> seconds
        for i in range(preview_cells):
            plt.plot(time_axis,df_f0[i, :, 0], label=f'cell {i}')
        plt.title(f'{SUBJECT} / {SESSION} – Trial 0 (first {preview_cells} cells)')
        plt.xlabel('Time (s)')
        plt.ylabel('ΔF/F ')
        plt.legend()
        plt.tight_layout()
        plt.show()
    except Exception as e:
        print(f"(Plot skipped) {e}")

    # 7) Save .mat next to the npy (same as your pipeline)
    # mat_path = os.path.join(folder, 'offline_traces.mat')
    # scipy.io.savemat(mat_path, {'data': reshaped})
    # print(f"Saved: {mat_path}")

    loaded_any = True

if not loaded_any:
    raise FileNotFoundError(
        "No 'offline_traces.npy' or 'offline_traces_0.npy' found in the session or its subfolders."
    )

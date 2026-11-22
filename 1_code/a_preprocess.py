# Data preprocessing script for 
# Zanchi et al. (2026) Multisensory contribution to texture discrimination 
# in head-fixed mice 

import numpy as np
import os
import scipy.io
import pandas as pd

# Constants
DEFAULT_TRIAL_LEN = 200  # Default trial length in frames
SESSIONS_TO_SKIP = ["20220303"]
SUBJECTS_TO_SKIP = ["subject182"]
BATCHES = ['batch109']  # Select batches to preprocess

# Paths
DATA_PATH = r'../0_data/external/citeON_Results'
BEHAVIOR_PATH = r'../0_data/external/Behavior_Data'

def load_between_session_data(subject, batch):
    """Load between-session behavior data."""
    try:
        file_path = os.path.join(BEHAVIOR_PATH, batch, subject,
                                 f'BetweenSessionData_Subject{subject[-3:]}.xlsx')
        return pd.read_excel(file_path)
    except Exception as e:
        print(f"Could not load between-session data for {subject}: {e}")
        return None

def process_session(data_path, subject, session, trial_len):
    """
    Load, process, and save neural data for a session.
    Handles both subfolder structure and flat file structure in session folders.
    """
    session_path = os.path.join(data_path, session)
    subfolders = [f for f in os.listdir(session_path) if os.path.isdir(os.path.join(session_path, f))]

    # If subfolders exist, process each subfolder
    if subfolders:
        for subfolder in subfolders:
            subfolder_path = os.path.join(session_path, subfolder)
            process_npy_files(subfolder_path, trial_len)
    else:
        # No subfolders: process files directly in the session folder
        process_npy_files(session_path, trial_len)


def process_npy_files(folder_path, trial_len):
    """
    Load, process, and save neural data from `.npy` files in a specified folder.
    """
    file_paths = [
        os.path.join(folder_path, 'offline_traces.npy'),
        os.path.join(folder_path, 'offline_traces_0.npy')
    ]
    
    # Load neural data
    data = None
    for file_path in file_paths:
        if os.path.exists(file_path):
            data = np.load(file_path)
            break
    
    if data is None:
        print(f"No valid data file found in {folder_path}")
        return

    # Process data
    n_frames, n_cells = data.shape
    cut_points = n_frames % trial_len
    processed_data = data[cut_points:]
    n_trials = processed_data.shape[0] // trial_len

    reshaped_data = np.transpose(
        np.reshape(processed_data, (n_trials, trial_len, n_cells)), (2, 1, 0)
    )

    # Save processed data
    save_path = os.path.join(folder_path, 'offline_traces.mat')
    scipy.io.savemat(save_path, {'data': reshaped_data})
    print(f"Processed {n_trials} trials for {folder_path}")

for batch in BATCHES:
    batch_path = os.path.join(DATA_PATH, batch)
    for subject in os.listdir(batch_path):
        subject_path = os.path.join(batch_path, subject)
        
        # Skip non-directory entries like .DS_Store
        if not os.path.isdir(subject_path) or subject in SUBJECTS_TO_SKIP:
            continue
        
        print(f"Processing subject: {subject}")
        
        # between_sess_behav = load_between_session_data(subject, batch)
        # recorded_sess = (between_sess_behav.FramesTrial.dropna().index
        #                  if between_sess_behav is not None else [])

        # Frames per trial for each session, looked up by DATE (YYYYMMDD) instead of by position
        frames_by_date = {}
        between_sess_behav = load_between_session_data(subject, batch)
        if between_sess_behav is not None and 'FramesTrial' in between_sess_behav.columns:
            ok = between_sess_behav['FramesTrial'].notna()
            dates = pd.to_datetime(between_sess_behav.loc[ok, 'Day'], errors='coerce').dt.strftime('%Y%m%d')
            frames_by_date = dict(zip(dates, between_sess_behav.loc[ok, 'FramesTrial'].astype(int)))

        for session in sorted(os.listdir(subject_path)):
            session_path = os.path.join(subject_path, session)

            # Skip non-directory entries and unwanted sessions
            if not os.path.isdir(session_path) or session in SESSIONS_TO_SKIP:
                continue

            trial_len = frames_by_date.get(session[:8], DEFAULT_TRIAL_LEN)
            print(f"Processing session {session}: {trial_len} frames/trial")
            process_session(subject_path, subject, session, trial_len)


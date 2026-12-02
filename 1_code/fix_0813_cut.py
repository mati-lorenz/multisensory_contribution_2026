# fix_0813_cut.py: rebuild offline_traces.mat for 398/20240813_trim2, cutting the leftover frames from the END
import os, shutil, numpy as np, scipy.io

folder = r'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\0_data\citeON_Results\batch109\subject398\20240813_trim2'
L = 200                                                     # frames per trial

data = np.load(os.path.join(folder, 'offline_traces.npy'))   # frames x cells
n_frames, n_cells = data.shape
cut = n_frames % L
assert cut == 58, f'expected 58 leftover frames, found {cut}'
n_trials = (n_frames - cut) // L                             # 170

new = np.transpose(np.reshape(data[:n_frames - cut], (n_trials, L, n_cells)), (2, 1, 0))   # cells x frames x trials

mat_path = os.path.join(folder, 'offline_traces.mat')
old = scipy.io.loadmat(mat_path)['data']
# the current file must be the start-cut version (sanity check before replacing it)
assert np.allclose(old, np.transpose(np.reshape(data[cut:], (n_trials, L, n_cells)), (2, 1, 0)))
shutil.copy2(mat_path, os.path.join(folder, 'offline_traces_cutFromStart_OLD.mat'))
scipy.io.savemat(mat_path, {'data': new})

# alignment check: the trial-onset transient must now be on the first frames of each trial
pop = new.mean(axis=(0, 2))
print(f'saved {new.shape}; population peak at frame {pop.argmax()} (expected 0-2)')
assert pop.argmax() <= 2, 'trial-onset transient not at the start of the trial: do not use this file'
% Revised old-design results for the revision: submitted run + 2 sessions added.
%
%   102/20211126 (eWTrim + fan ipsi)   863/20221207 (eWTrim + fan ipsi)
%
% Both were in the submitted skip list because their lick files are compromised, so no
% SingleSessionReport could be built. Here stimulus and outcome per trial are read from the session's
% "-performance.csv" (identical to columns 3 and 5 of the SingleSessionReport), through
% load_data_and_session_info_v3_perf.m. They have no reaction times and no lick counts:
% sessInfo.RTs, nLicksStim and nLicksPost are NaN and sessInfo.hasRT = false. In the plotting step they
% are left out of the condition median RT and of the pre/post median-RT window statistics.
%
% Base = the SUBMITTED old_design_results.mat; all other sessions are copied unchanged.
% Data root = Dropbox 0_data (same old-design files as E:\Zanchi_data\Zanchi_data_revised_Nov2026).
% Same loader logic, dF/F0, MI_analysis_v3_simplified and params/opts as the submitted run.
% The script stops with an error if a check fails. Nothing is written before both sessions are done.
% Requirements: tools folder of this repo and the MINT toolbox on the path.

clear; clc;

% ----------------------------- settings -----------------------------
zanchiRoot = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi';
dataRoot   = fullfile(zanchiRoot, '0_data');                                  % citeON_Results + Behavior_Data
resultsIn  = fullfile(zanchiRoot, '2_results', 'old_design_results.mat');     % submitted run
resultsOut = fullfile(zanchiRoot, '2_results', 'old_design_results_revised.mat');

% {batch, subject, date, expected condition, expected baseline trials}  (from BetweenSessionData comments)
toAdd = { ...
    'batch103', 'subject102', '20211126', 'trimfan', 50; ...   % 'imaging 8 - trim + fan ipsi (50 trials baseline, 150 fan on)'
    'batch108', 'subject863', '20221207', 'trimfan', 50};      % 'imaging 16 - trim & fan ipsi 1 (50 trials baseline + 150 trials fan on)'

codeDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(codeDir, 'tools')));
% addpath(genpath('path\to\MINT'));
% --------------------------------------------------------------------

neuralPath   = fullfile(dataRoot, 'citeON_Results');
behaviorPath = fullfile(dataRoot, 'Behavior_Data');
assert(isfolder(neuralPath) && isfolder(behaviorPath), 'dataRoot must contain citeON_Results and Behavior_Data.');
assert(~isfile(resultsOut), '%s already exists: rename or delete it first.', resultsOut);
assert(exist('MI', 'file') == 2 && exist('PID', 'file') == 2, 'MINT toolbox (MI.m, PID.m) is not on the path.');
assert(exist('load_data_and_session_info_v3_perf', 'file') == 2, 'tools\\load_data_and_session_info_v3_perf.m not on the path.');

% ---- base file ----
fprintf('Loading %s ...\n', resultsIn);
R = load(resultsIn);
need = {'params', 'opts', 'sessInfo', 'sess4Condition', 'sessions_to_skip', 'i_sr', 'i_rc', 'ii', 'calcium_traces'};
assert(all(isfield(R, need)), 'Missing in %s: %s', resultsIn, strjoin(need(~isfield(R, need)), ', '));
params = R.params; opts = R.opts;
params.neuralPath = neuralPath; params.behaviorPath = behaviorPath;
params.noReportSessions = toAdd(:, [3 2]);              % {date, subject}: behavior from -performance.csv

% ---- shuffles: same frames as the sessions already in the file ----
nf = null_frame_table(R.i_sr);
nullFirstFrame = mode(nf.firstNullFrame);
fprintf('Base file: shuffles start at frame %d in %d of %d sessions.\n', nullFirstFrame, ...
    nnz(nf.firstNullFrame == nullFirstFrame), height(nf));
f1code = shuffle_first_frame_in_code('MI_analysis_v3_simplified');
assert(f1code == nullFirstFrame, '%s computes shuffles from frame %d, the base file from frame %d.', ...
    which('MI_analysis_v3_simplified'), f1code, nullFirstFrame);

% ---- skip list: the added sessions must not be skipped (862/20221207 stays skipped) ----
skipList = R.sessions_to_skip;
for k = 1:size(toAdd, 1)
    hit = strcmp(skipList(:, 1), toAdd{k, 3}) & strcmp(skipList(:, 2), toAdd{k, 2});
    if any(hit)
        fprintf('Removed from the skip list: %s %s\n', toAdd{k, 2}, toAdd{k, 3});
        skipList(hit, :) = [];
    end
end
R.sessions_to_skip = skipList;

% ---- stage A (fast): load both sessions, dF/F0, checks. Errors surface here, before the long part ----
loaded = struct('subj', {}, 'sess', {}, 'data', {});
sess4Condition = R.sess4Condition;
for k = 1:size(toAdd, 1)
    [bName, subjName, dateLabel, expCond, expBaseline] = toAdd{k, :};
    BSD = readtable(fullfile(params.behaviorPath, bName, subjName, ['BetweenSessionData_Subject', subjName(8:end), '.xlsx']));
    sessDates    = table2array(BSD(:, 1));
    sessComments = table2array(BSD(:, 17));

    sessions = struct();
    sessions.(bName).(subjName) = dir([params.neuralPath, '/', bName, '/', subjName, '/2*']);
    sessIdx = find(startsWith({sessions.(bName).(subjName).name}, dateLabel));
    assert(numel(sessIdx) == 1, '%s %s: expected one neural folder starting with %s, found %d.', ...
        bName, subjName, dateLabel, numel(sessIdx));

    old = find_session(R.i_sr, subjName, ['sess', dateLabel]);      % rerun: drop old entries first
    if ~isempty(old)
        for v = {'i_sr', 'i_rc', 'ii', 'calcium_traces', 'sessInfo'}
            if isfield(R.(v{1}), subjName) && isfield(R.(v{1}).(subjName), old)
                R.(v{1}).(subjName) = rmfield(R.(v{1}).(subjName), old);
            end
        end
    end

    [data, R.sessInfo, sess4Condition, sessName] = load_data_and_session_info_v3_perf(sessIdx, sessions, ...
        R.sessInfo, sessDates, sessComments, sess4Condition, bName, subjName, params, R.sessions_to_skip);
    assert(~isempty(data), '%s %s was rejected by the loader (see messages above).', subjName, dateLabel);
    si = R.sessInfo.(subjName).(sessName);
    assert(strcmp(si.condition, expCond), '%s %s: condition %s, expected %s.', subjName, sessName, si.condition, expCond);
    assert(si.baseline_rem == expBaseline, '%s %s: %d baseline trials, expected %d.', subjName, sessName, si.baseline_rem, expBaseline);
    assert(size(data.raw, 2) == params.tFrames, '%s %s: %d frames per trial, expected %d.', subjName, sessName, size(data.raw, 2), params.tFrames);
    assert(numel(data.behavioral.S) == size(data.raw, 3), '%s %s: %d behavioral vs %d imaging trials.', ...
        subjName, sessName, numel(data.behavioral.S), size(data.raw, 3));

    [data, R.sessInfo, idx] = compute_dF_F0_and_PSTHs(data, R.sessInfo, subjName, sessName, params);
    R.calcium_traces.(subjName).(sessName).dF_F0 = data.dF_F0;
    R.calcium_traces.(subjName).(sessName).idx   = idx;
    loaded(k) = struct('subj', subjName, 'sess', sessName, 'data', data);
    fprintf('LOADED %s %s (%s): %d cells x %d trials, performance (no baseline) %.2f, %s\n', subjName, sessName, ...
        si.condition, size(data.dF_F0, 1), size(data.dF_F0, 3), R.sessInfo.(subjName).(sessName).performanceNoBaseline, ...
        R.sessInfo.(subjName).(sessName).behaviorSource);
end
R.sess4Condition = sess4Condition;
clear data

% ---- stage B (slow): information ----
rng(1);
added = strings(0, 2);
for k = 1:numel(loaded)
    subjName = loaded(k).subj; sessName = loaded(k).sess;
    fprintf('MI %s %s (%d/%d) %s\n', subjName, sessName, k, numel(loaded), string(datetime('now')));
    [R.i_sr, R.i_rc, R.ii] = MI_analysis_v3_simplified(loaded(k).data, R.sessInfo, R.i_sr, R.i_rc, R.ii, ...
        subjName, sessName, params, opts);
    f1 = first_null_frame(R.i_sr.(subjName).(sessName));
    assert(f1 == nullFirstFrame, '%s %s: shuffles start at frame %d, expected %d.', subjName, sessName, f1, nullFirstFrame);
    loaded(k).data = [];
    added(end+1, :) = [string(subjName), string(sessName)]; %#ok<SAGROW>
end

% ---- final checks and summary ----
sessTbl = table();
for s = fieldnames(R.i_sr)'
    for ss = fieldnames(R.i_sr.(s{1}))'
        si = R.sessInfo.(s{1}).(ss{1});
        if ~isfield(si, 'condition'), continue; end
        hasRT = ~isfield(si, 'hasRT') || si.hasRT;
        rts = si.RTs(:); rts = rts(isfinite(rts) & rts > 0);
        sessTbl = [sessTbl; table(string(s{1}), string(ss{1}), string(si.condition), size(R.i_sr.(s{1}).(ss{1}), 1), ...
            size(R.calcium_traces.(s{1}).(ss{1}).dF_F0, 3), hasRT, numel(rts), median(rts), ...
            any(added(:, 1) == s{1} & added(:, 2) == ss{1}), 'VariableNames', ...
            {'subject', 'session', 'condition', 'nCells', 'nTrials', 'hasRT', 'nRT', 'medRT_s', 'added'})]; %#ok<AGROW>
    end
end
assert(nnz(sessTbl.added) == size(toAdd, 1), 'Not all sessions were added.');
fprintf('\nSessions per condition and mouse:\n');
disp(groupsummary(sessTbl, {'condition', 'subject'}));

R.patchInfo = struct('created', string(datetime('now')), 'base', resultsIn, 'dataRoot', dataRoot, ...
    'added', added, 'nullFirstFrame', nullFirstFrame, 'sessions', sessTbl);
save(resultsOut, '-struct', 'R', '-v7.3');
writetable(sessTbl, strrep(resultsOut, '.mat', '_sessions.csv'));
fprintf('Saved %s\n', resultsOut);

%% ============================ helpers ============================
function f = shuffle_first_frame_in_code(fname)
% first frame with shuffles implied by the "(it<46) && (it>N)" condition in the code (comments ignored)
txt = splitlines(string(fileread(which(fname))));
txt = strjoin(txt(~startsWith(strtrim(txt), '%')), newline);
tok = regexp(txt, '\(\s*it\s*<\s*46\s*\)\s*&&\s*\(\s*it\s*>\s*(\d+)\s*\)', 'tokens');
assert(numel(tok) == 1, '%s: expected one "(it<46) && (it>N)" condition, found %d.', which(fname), numel(tok));
f = str2double(tok{1}{1}) + 1;
end

function sn = find_session(S, subj, prefix)
sn = '';
if ~isfield(S, subj), return; end
f = fieldnames(S.(subj)); f = f(startsWith(f, prefix));
assert(numel(f) <= 1, '%s: several sessions start with %s (%s).', subj, prefix, strjoin(f, ', '));
if ~isempty(f), sn = f{1}; end
end

function f1 = first_null_frame(x)
f1 = find(any(any(x(:, :, 2:end) ~= 0, 1), 3), 1);
if isempty(f1), f1 = NaN; end
end

function T = null_frame_table(i_sr)
T = table('Size', [0 3], 'VariableTypes', {'string', 'string', 'double'}, ...
    'VariableNames', {'subject', 'session', 'firstNullFrame'});
for s = fieldnames(i_sr)'
    for ss = fieldnames(i_sr.(s{1}))'
        T = [T; {string(s{1}), string(ss{1}), first_null_frame(i_sr.(s{1}).(ss{1}))}]; %#ok<AGROW>
    end
end
end

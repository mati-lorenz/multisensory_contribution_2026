% Revised new-design results for the revision: submitted run + 6 sessions recomputed.
%
%   395/0701, 0702 (eW, 730 ms delay; in the submitted skip list)
%   395/0709, 0710 (eW + fan ipsi; lost to the frames-per-trial bug of the Linux preprocessing)
%   398/0723       (eW; already in the submitted run, recomputed here so all six use the same code)
%   398/0813       (eWTrim; traces re-cut from the end, see fix_0813_cut.py)
%
% Base = the SUBMITTED file, so the result does not depend on the earlier patched files
% (new_design_results_patched.mat on E: and on Dropbox are no longer needed).
% Data root = Dropbox 0_data: the only copy with the corrected 0813 traces and the RT files
% (behavior_data_subjectXXX folders). E:\Zanchi_data\Zanchi_data_4_Mati and
% E:\Zanchi_data\Zanchi_data_revised_Nov2026 still have the uncorrected 0813 traces and no RT files.
%
% Also done here, for all sessions of the file:
%   - mRT rebuilt from the RT file whose Go/No-go sequence matches the session report. The loader
%     takes the first RT file of the day, which is a different, shorter run for 397/0802 and 398/0808.
%     Sessions without an RT file (395/0701) get mRT = [] explicitly (never a missing field).
%   - delay_ms stored in sessInfo (from BetweenSessionData), for session-specific response windows.
%
% The script stops with an error if a check fails. Nothing is written before all sessions are done.
% Requirements: tools folder of this repo (load_data_and_session_info.m, compute_dF_F0_and_PSTHs.m,
% MI_analysis.m with shuffles in frames 16-45) and the MINT toolbox on the path.

clear; clc;

% ----------------------------- settings -----------------------------
zanchiRoot = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi';
dataRoot   = fullfile(zanchiRoot, '0_data');                                  % citeON_Results + Behavior_Data
resultsIn  = fullfile(zanchiRoot, '2_results', 'new_design_results.mat');     % submitted run (identical to the E: copy)
resultsOut = fullfile(zanchiRoot, '2_results', 'new_design_results_revised.mat');

toRecompute = { ...                      % {batch, subject, citeON folder}
    'batch109', 'subject395', '20240701_expert2'; ...
    'batch109', 'subject395', '20240702_expert3'; ...
    'batch109', 'subject395', '20240709_whiskers&fanipsi2'; ...
    'batch109', 'subject395', '20240710_whiskers&fanipsi3'; ...
    'batch109', 'subject398', '20240723_expert2'; ...
    'batch109', 'subject398', '20240813_trim2'};

nullFirstFrame = 16;      % first frame with shuffled information in the submitted run (null frames 16-45)
rtMinMatch     = 0.9;     % min fraction of trials with the same Go/No-go label for an RT file to match a session
checkAlignment = true;    % stop if the 398/0813 population trace is shifted w.r.t. 398/0808 and 0816

codeDir = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(codeDir, 'tools')));
% addpath(genpath('path\to\MINT'));
% --------------------------------------------------------------------

neuralPath   = fullfile(dataRoot, 'citeON_Results');
behaviorPath = fullfile(dataRoot, 'Behavior_Data');
assert(isfolder(neuralPath) && isfolder(behaviorPath), 'dataRoot must contain citeON_Results and Behavior_Data.');
assert(~isfile(resultsOut), '%s already exists: rename or delete it first.', resultsOut);
assert(exist('MI', 'file') == 2 && exist('PID', 'file') == 2, 'MINT toolbox (MI.m, PID.m) is not on the path.');

% ---- MI_analysis.m must compute the shuffles in the same frames as the submitted run ----
f1code = shuffle_first_frame_in_code('MI_analysis');
assert(f1code == nullFirstFrame, ['%s computes shuffles from frame %d, the submitted run from frame %d. ', ...
    'Set the condition to (it<46) && (it>%d).'], which('MI_analysis'), f1code, nullFirstFrame, nullFirstFrame - 1);

% ---- input folders ----
for k = 1:size(toRecompute, 1)
    f = fullfile(neuralPath, toRecompute{k, 1}, toRecompute{k, 2}, toRecompute{k, 3});
    assert(isfile(fullfile(f, 'offline_traces.mat')), 'Missing %s\\offline_traces.mat', f);
end
f0813 = fullfile(neuralPath, 'batch109', 'subject398', '20240813_trim2');
assert(isfile(fullfile(f0813, 'offline_traces_cutFromStart_OLD.mat')), ...
    'No backup of the old 398/0813 traces in %s: the corrected traces are not in this data root.', f0813);
newT = load(fullfile(f0813, 'offline_traces.mat')); oldT = load(fullfile(f0813, 'offline_traces_cutFromStart_OLD.mat'));
assert(~isequal(newT.data, oldT.data), '%s\\offline_traces.mat is still the cut-from-start version.', f0813);
clear newT oldT

% ---- base file ----
fprintf('Loading %s ...\n', resultsIn);
R = load(resultsIn);
need = {'params', 'opts', 'sessInfo', 'sess4Condition', 'sessions_to_skip', 'i_sr', 'i_rc', 'ii', 'info_win', 'calcium_traces'};
assert(all(isfield(R, need)), 'Missing in %s: %s', resultsIn, strjoin(need(~isfield(R, need)), ', '));
params = R.params; opts = R.opts;
params.neuralPath = neuralPath; params.behaviorPath = behaviorPath;

% first shuffled frame of the sessions already in the file
nf = null_frame_table(R.i_sr);
bad = nf(nf.firstNullFrame ~= nullFirstFrame, :);
if ~isempty(bad)
    warning('Base-file sessions whose shuffles do not start at frame %d:\n%s', nullFirstFrame, ...
        strjoin(compose('  %s %s (frame %d)', bad.subject, bad.session, bad.firstNullFrame), newline));
end

% ---- skip list: the sessions recomputed here must not be skipped ----
skipList = R.sessions_to_skip;
for k = 1:size(toRecompute, 1)
    hit = strcmp(skipList(:, 1), toRecompute{k, 3}(1:8)) & strcmp(skipList(:, 2), toRecompute{k, 2});
    if any(hit)
        fprintf('Removed from the skip list: %s %s\n', toRecompute{k, 2}, toRecompute{k, 3}(1:8));
        skipList(hit, :) = [];
    end
end
R.sessions_to_skip = skipList;

% ---- stage A (fast): load every session, dF/F0, checks. Errors surface here, before the long part ----
loaded = struct('subj', {}, 'sess', {}, 'data', {});
for k = 1:size(toRecompute, 1)
    [bName, subjName, folder] = toRecompute{k, :};
    BSD = readtable(fullfile(params.behaviorPath, bName, subjName, ['BetweenSessionData_Subject', subjName(8:end), '.xlsx']));
    sessDates          = table2array(BSD(:, 1));
    sessComments       = table2array(BSD(:, 17));
    sessDelays         = cell2mat(arrayfun(@extract_and_convert_time, table2array(BSD(:, 18)), 'UniformOutput', false));
    sessFramesperTrial = table2array(BSD(:, 19));

    sessions = struct();
    sessions.(bName).(subjName) = dir(fullfile(params.neuralPath, bName, subjName, '2*'));
    sessIdx = find(strcmp({sessions.(bName).(subjName).name}, folder));
    assert(numel(sessIdx) == 1, 'Session folder not found: %s', folder);

    old = find_session(R.i_sr, subjName, ['sess', folder(1:8)]);   % drop old entries so nothing stale survives
    if ~isempty(old), R = remove_session(R, subjName, old); end

    % sess4Condition is not updated (not used by the plotting scripts)
    [data, R.sessInfo, ~, sessName] = load_data_and_session_info(sessIdx, sessions, R.sessInfo, ...
        sessDates, sessComments, sessDelays, sessFramesperTrial, R.sess4Condition, bName, subjName, params, R.sessions_to_skip);
    assert(~isempty(data), '%s %s was rejected by the loader (see messages above).', subjName, folder);
    [data, R.sessInfo, idx] = compute_dF_F0_and_PSTHs(data, R.sessInfo, subjName, sessName, params);
    R.calcium_traces.(subjName).(sessName).dF_F0 = data.dF_F0;
    R.calcium_traces.(subjName).(sessName).idx   = idx;
    loaded(k) = struct('subj', subjName, 'sess', sessName, 'data', data);
    fprintf('LOADED %s %s (%s): %d cells x %d trials\n', subjName, sessName, ...
        R.sessInfo.(subjName).(sessName).condition, size(data.dF_F0, 1), size(data.dF_F0, 3));
end
clear data

% 398/0813 alignment: population trace must line up with 398/0808 and 0816
s13 = find_session(R.calcium_traces, 'subject398', 'sess20240813');
ref = {};
for c = {'sess20240808', 'sess20240816'}
    sn = find_session(R.calcium_traces, 'subject398', c{1}); if ~isempty(sn), ref{end+1} = sn; end %#ok<SAGROW>
end
assert(~isempty(ref), 'No 398 reference session (0808/0816) for the 0813 alignment check.');
p13  = pop_trace(R.calcium_traces.subject398.(s13).dF_F0);
pRef = mean(cell2mat(cellfun(@(s) pop_trace(R.calcium_traces.subject398.(s).dF_F0), ref', 'UniformOutput', false)), 1);
lag  = best_lag(p13, pRef, 70);
fprintf('398/0813 vs %s: best lag %d frames (0 = aligned; the uncorrected file is off by 58)\n', strjoin(ref, ' + '), lag);
if abs(lag) > 3
    msg = sprintf('398/0813 population trace is shifted by %d frames. Set checkAlignment = false to continue anyway.', lag);
    if checkAlignment, error('%s', msg); else, warning('%s', msg); end
end

% delays and reaction times for every session (base + recomputed)
rtLog = table();
subjects = fieldnames(R.sessInfo);
for i = 1:numel(subjects)
    subj = subjects{i};
    ss = fieldnames(R.sessInfo.(subj));
    ss = ss(cellfun(@(s) isfield(R.sessInfo.(subj).(s), 'condition') && isfield(R.calcium_traces, subj) && ...
        isfield(R.calcium_traces.(subj), s), ss));
    if isempty(ss), continue; end
    bName = sprintf('batch%d', R.sessInfo.(subj).(ss{1}).batch);
    BSD = readtable(fullfile(behaviorPath, bName, subj, ['BetweenSessionData_Subject', subj(8:end), '.xlsx']));
    bsdDates  = table2array(BSD(:, 1));
    bsdDelays = cell2mat(arrayfun(@extract_and_convert_time, table2array(BSD(:, 18)), 'UniformOutput', false));
    for j = 1:numel(ss)
        sn = ss{j}; si = R.sessInfo.(subj).(sn);
        % delay of the session (ms), as used by the loader
        r = find(bsdDates == datetime(str2double(sn(5:8)), str2double(sn(9:10)), str2double(sn(11:12))));
        assert(numel(r) == 1, '%s %s: %d rows for this date in BetweenSessionData.', subj, sn, numel(r));
        R.sessInfo.(subj).(sn).delay_ms = bsdDelays(r);
        % reaction times
        old = []; if isfield(si, 'mRT'), old = si.mRT(:); end
        [rt, src, match] = rt_for_session(behaviorPath, bName, subj, sn(5:12), rtMinMatch);
        if ~isempty(rt)
            R.sessInfo.(subj).(sn).mRT = rt;
            if numel(old) == numel(rt) && all(abs(old - rt) < 1e-9), action = "unchanged"; else, action = "changed"; end
        elseif ~isempty(old)
            action = "kept old (no matching RT file)";
        else
            R.sessInfo.(subj).(sn).mRT = [];             % explicit: no RT for this session
            action = "no RT -> mRT empty";
        end
        rtLog = [rtLog; table(string(subj), string(sn), string(si.condition), bsdDelays(r), numel(old), median(old), ...
            numel(rt), median(rt), string(src), match, action, 'VariableNames', {'subject', 'session', 'condition', ...
            'delay_ms', 'nRT_old', 'medRT_old', 'nRT_new', 'medRT_new', 'rtFile', 'goMatch', 'action'})]; %#ok<AGROW>
    end
end
fprintf('\nReaction times (s from trial start), sessions that changed or have none:\n');
disp(rtLog(rtLog.action ~= "unchanged", :));

% ---- stage B (slow): information ----
rng(1);
recomputed = strings(0, 2);
for k = 1:numel(loaded)
    subjName = loaded(k).subj; sessName = loaded(k).sess;
    fprintf('MI %s %s (%d/%d) %s\n', subjName, sessName, k, numel(loaded), string(datetime('now')));
    [R.i_sr, R.i_rc, R.ii, R.info_win] = MI_analysis(loaded(k).data, R.sessInfo, R.i_sr, R.i_rc, R.ii, R.info_win, ...
        subjName, sessName, params, opts);
    f1 = first_null_frame(R.i_sr.(subjName).(sessName));
    assert(f1 == nullFirstFrame, '%s %s: shuffles start at frame %d, expected %d.', subjName, sessName, f1, nullFirstFrame);
    loaded(k).data = [];
    recomputed(end+1, :) = [string(subjName), string(sessName)]; %#ok<SAGROW>
end

% ---- final checks ----
for k = 1:size(toRecompute, 1)
    subj = toRecompute{k, 2};
    sn = find_session(R.i_sr, subj, ['sess', toRecompute{k, 3}(1:8)]);
    assert(~isempty(sn), '%s %s missing from the output.', subj, toRecompute{k, 3});
    assert(isfield(R.i_rc.(subj), sn) && isfield(R.ii.(subj), sn) && isfield(R.calcium_traces.(subj), sn) && ...
        isfield(R.info_win.stim.i_sr.(subj), sn) && isfield(R.sessInfo.(subj).(sn), 'mRT') && ...
        isfield(R.sessInfo.(subj).(sn), 'delay_ms'), '%s %s is incomplete.', subj, sn);
end
sessTbl = session_table(R, recomputed);
fprintf('\nSessions per condition and mouse:\n');
disp(groupsummary(sessTbl, {'condition', 'subject'}));

R.patchInfo = struct('created', string(datetime('now')), 'base', resultsIn, 'dataRoot', dataRoot, ...
    'recomputed', recomputed, 'nullFirstFrame', nullFirstFrame, 'rtLog', rtLog, 'sessions', sessTbl);
save(resultsOut, '-struct', 'R', '-v7.3');
writetable(sessTbl, strrep(resultsOut, '.mat', '_sessions.csv'));
writetable(rtLog,   strrep(resultsOut, '.mat', '_RTlog.csv'));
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
% session field of S.(subj) starting with prefix (e.g. 'sess20240813'); '' if none, error if several
sn = '';
if ~isfield(S, subj), return; end
f = fieldnames(S.(subj)); f = f(startsWith(f, prefix));
assert(numel(f) <= 1, '%s: several sessions start with %s (%s).', subj, prefix, strjoin(f, ', '));
if ~isempty(f), sn = f{1}; end
end

function R = remove_session(R, subj, sn)
% remove subj/sn from i_sr, i_rc, ii, calcium_traces and the nested info_win.(win).(q)
for v = {'i_sr', 'i_rc', 'ii', 'calcium_traces'}
    if isfield(R, v{1}) && isfield(R.(v{1}), subj) && isfield(R.(v{1}).(subj), sn)
        R.(v{1}).(subj) = rmfield(R.(v{1}).(subj), sn);
    end
end
if isfield(R, 'info_win')
    for w = fieldnames(R.info_win)'
        for q = fieldnames(R.info_win.(w{1}))'
            X = R.info_win.(w{1}).(q{1});
            if isfield(X, subj) && isfield(X.(subj), sn)
                R.info_win.(w{1}).(q{1}).(subj) = rmfield(X.(subj), sn);
            end
        end
    end
end
end

function f1 = first_null_frame(x)
% first frame with non-zero shuffled information (x: cells x frames x (1 + nShuffles))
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

function T = session_table(R, recomputed)
T = table();
for s = fieldnames(R.i_sr)'
    for ss = fieldnames(R.i_sr.(s{1}))'
        si = R.sessInfo.(s{1}).(ss{1});
        if ~isfield(si, 'condition'), continue; end
        nRT = 0; if isfield(si, 'mRT'), nRT = numel(si.mRT); end
        T = [T; table(string(s{1}), string(ss{1}), string(si.condition), size(R.i_sr.(s{1}).(ss{1}), 1), ...
            size(R.calcium_traces.(s{1}).(ss{1}).dF_F0, 3), nRT, ...
            any(recomputed(:, 1) == s{1} & recomputed(:, 2) == ss{1}), ...
            'VariableNames', {'subject', 'session', 'condition', 'nCells', 'nTrials', 'nRT', 'recomputed'})]; %#ok<AGROW>
    end
end
end

function p = pop_trace(dff)
% population mean dF/F0 over cells and trials, z-scored over time (cells x frames x trials)
p = squeeze(mean(mean(dff, 1, 'omitnan'), 3, 'omitnan'));
p = (p(:)' - mean(p)) / std(p);
end

function lag = best_lag(x, y, maxLag)
% lag (frames) maximising the correlation of x(t) with y(t - lag)
lags = -maxLag:maxLag; r = nan(size(lags)); n = numel(x);
for k = 1:numel(lags)
    L = lags(k);
    if L >= 0, a = x(1+L:n); b = y(1:n-L); else, a = x(1:n+L); b = y(1-L:n); end
    c = corrcoef(a, b); r(k) = c(1, 2);
end
[~, i] = max(r); lag = lags(i);
end

function [rt, src, match] = rt_for_session(behaviorPath, bName, subj, ymd, minMatch)
% Reaction times (s from trial start): 'first lick RT' (column 8) of the batch111 RT file, values > 0,
% as in load_data_and_session_info.m. Every RT file of that day is compared with the session report
% (Go/No-go label per trial, offsets of up to 10 trials allowed) and the matching one is used.
% No RT file, or none matching -> rt = [].
rt = []; src = ""; match = NaN;
mon = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
y = ymd(1:4); m = str2double(ymd(5:6)); d = ymd(7:8);
cand = dir(fullfile(behaviorPath, bName, ['behavior_data_' subj], ['SingleSessionReport_*_' subj '_' d '-' mon{m} '-' y '*.csv']));
cand = cand(~startsWith({cand.name}, '._'));
if isempty(cand), src = "no RT file for this date"; return; end
mainDir = fullfile(behaviorPath, bName, subj, 'single sessions', sprintf('%s %s %s', y, ymd(5:6), d));
mf = dir(fullfile(mainDir, ['SingleSessionReport_*' subj '*.csv']));
mf = mf(~startsWith({mf.name}, '._'));
assert(numel(mf) == 1, 'Expected one SingleSessionReport in %s, found %d.', mainDir, numel(mf));
M = readtable(fullfile(mf.folder, mf.name), 'VariableNamingRule', 'preserve');
goM = M{:, 3};
score = zeros(numel(cand), 1);
for k = 1:numel(cand)
    T = readtable(fullfile(cand(k).folder, cand(k).name), 'VariableNamingRule', 'preserve');
    goR = T{:, 3};
    for sh = -10:10
        i = (1:numel(goM))'; ok = i + sh >= 1 & i + sh <= numel(goR);
        if nnz(ok) < 0.8 * numel(goM), continue; end
        score(k) = max(score(k), mean(goR(i(ok) + sh) == goM(ok)));
    end
end
[match, b] = max(score);
assert(nnz(score >= minMatch) <= 1, '%s %s: several RT files match the session (%s).', subj, ymd, strjoin({cand.name}, ', '));
if match < minMatch
    src = "no match: " + strjoin(string({cand.name}), ', ') + sprintf(' (best %.2f)', match);
    return
end
T = readtable(fullfile(cand(b).folder, cand(b).name), 'VariableNamingRule', 'preserve');
a = T{:, 8};
rt = a(a > 0) / 1000;
src = string(cand(b).name);
end

%% Copied verbatim from d_analysis_new_design.m
function timeInSeconds = extract_and_convert_time(timeString)
    pattern = '([\d.]+)\s*(ms|s)';
    tokens = regexp(timeString, pattern, 'tokens');
    if isempty(tokens)
        error('Invalid time format: %s', timeString);
    end
    tokens = tokens{1};
    if size(tokens,1)<1
        timeInSeconds=NaN;
        return
    end
    tokens = tokens{1};
    numericValue = str2double(tokens{1});
    unit = tokens{2};
    switch unit
        case 'ms'
            timeInSeconds = numericValue;
        case 's'
            timeInSeconds = numericValue * 1000;
        otherwise
            error('Unknown unit: %s', unit);
    end
end

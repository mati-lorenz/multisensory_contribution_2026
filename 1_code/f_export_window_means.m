% Export per-cell window means for the LME statistics (g_window_lme.Rmd).
%
% One long table (window_means.csv), one row per cell x window x quantity, for both designs:
%   measure 'info'  : I(S;R) ('S'), I(R;C) ('C'), pure stimulus I(S;R) - II ('SmI'), in bits, bias-corrected
%                     per session: minus the mean shuffled value of the session's cells over the pre-stimulus
%                     null frames and all shuffles (as hb_bias_correct.m / the hb_lme scripts; null frames
%                     30-45 old design, 16-45 new design, as in c_plot / e_plot).
%   measure 'trace' : Go - No-go dF/F0 ('GoNoGo'), in %, mean over Go trials minus mean over No-go trials.
% Each value is the mean over the frames with t0 <= t < t1 (t in s from stimulus onset).
%
% Windows, defined per session:
%   old design  'preRT'  = [0, session median RT)      'postRT' = [session median RT, 1.5) (stimulus end)
%               session median RT = median of sessInfo.RTs (lick trials; s from stimulus onset)
%   new design  'stim'   = [0, 1.5)                    'resp'   = [1.5 + delay, 3 + delay)
%               delay = sessInfo.delay_ms of the session (630 ms; 730 ms for 395/0701-0702); sessions
%               without the field get 630 ms (tools/session_delay_ms.m; error for 395/0701-0702)
%
% Also writes window_means_sessions.csv (one row per session: cells, trials, median RT, delay, windows).
% Stops with an error if a session in the exported conditions has no reaction times (old design) or a
% window with fewer than minFrames frames.

clearvars; clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'tools'));    % session_delay_ms.m

% ----------------------------- settings -----------------------------
resultsDir = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';
files.old  = fullfile(resultsDir, 'old_design_results_revised.mat');   % b_analysis_old_design_patch.m
files.new  = fullfile(resultsDir, 'new_design_results_revised.mat');   % d_analysis_new_design_patch_v2.m
designs    = {'old', 'new'};

% conditions to export (sessInfo labels). Default: the main conditions eW, eWTrim, eW + fan ipsi.
% Others: 'trimfan' (eWTrim + fan ipsi; in the old design it holds 102/20211126 and 863/20221207, which
% have no reaction times), 'trimmmz' (eWTrim + mmz).
conditions = {'expertWithWhiskers', 'trim', 'fan'};

% sessions to leave out, {subject, session prefix} (e.g. to compare with the earlier hb_lme results:
% {'subject398', 'sess20240723'; 'subject398', 'sess20240813'})
excludeSessions = cell(0, 2);

nullFrames.old = 30:45;      % as in c_plot_old_design.m
nullFrames.new = 16:45;      % as in e_plot_new_design.m
minFrames      = 3;          % minimum frames per window

outCsv  = fullfile(resultsDir, 'window_means.csv');
outSess = fullfile(resultsDir, 'window_means_sessions.csv');
% --------------------------------------------------------------------

condLabels = containers.Map( ...
    {'expertWithWhiskers', 'trim', 'fan', 'trimfan', 'trimmmz'}, ...
    {'eW', 'eWTrim', 'eW + fan ipsi', 'eWTrim + fan ipsi', 'eWTrim + mmz'});
assert(all(isKey(condLabels, conditions)), 'Unknown condition in "conditions".');

rows = {}; sessRows = {};
for dI = 1:numel(designs)
    design = designs{dI};
    fprintf('Loading %s ...\n', files.(design));
    R = load(files.(design), 'i_sr', 'i_rc', 'ii', 'calcium_traces', 'sessInfo', 'params');
    t = R.params.times(:)' - 1.5;                              % s from stimulus onset, frame k at k/30 - 1.5
    nf = nullFrames.(design);
    reduced = strings(0, 1); defaulted = strings(0, 1);

    subjects = fieldnames(R.i_sr);
    for i = 1:numel(subjects)
        subj = subjects{i};
        sessions = fieldnames(R.i_sr.(subj));
        for j = 1:numel(sessions)
            sn = sessions{j};
            si = R.sessInfo.(subj).(sn);
            if ~isfield(si, 'condition'), continue; end
            cond = si.condition;
            if strcmp(cond, 'expertWithWhiskersfan'), cond = 'fan'; end
            if ~any(strcmp(conditions, cond)), continue; end
            if any(strcmp(excludeSessions(:, 1), subj) & cellfun(@(p) startsWith(sn, p), excludeSessions(:, 2)))
                fprintf('  excluded: %s %s\n', subj, sn); continue
            end
            sid = string(subj) + "/" + string(sn);

            % ---- windows of this session ----
            medRT = NaN; delay = NaN;
            switch design
                case 'old'
                    rt = si.RTs(:); rt = rt(isfinite(rt) & rt > 0);
                    assert(~isempty(rt), ['%s %s (%s) has no reaction times: remove its condition from ', ...
                        '"conditions" or the session via "excludeSessions".'], subj, sn, cond);
                    medRT = median(rt);
                    assert(medRT < 1.5, '%s %s: median RT %.2f s is not within the stimulus (0-1.5 s).', subj, sn, medRT);
                    win = {'preRT', 0, medRT; 'postRT', medRT, 1.5};
                case 'new'
                    [delay, isDef] = session_delay_ms(si, subj, sn);     % delay_ms, or 630 ms when absent
                    delay = delay / 1000;
                    if isDef, defaulted(end+1) = sid; end %#ok<SAGROW>
                    if isfield(si, 'mRT') && ~isempty(si.mRT), medRT = median(si.mRT) - 1.5; end   % mRT: s from trial start
                    win = {'stim', 0, 1.5; 'resp', 1.5 + delay, 3 + delay};
            end

            % ---- per-cell values over time ----
            Xsr = R.i_sr.(subj).(sn); Xrc = R.i_rc.(subj).(sn); Xii = R.ii.(subj).(sn);
            assert(size(Xsr, 2) == numel(t), '%s %s: %d frames, params.times has %d.', subj, sn, size(Xsr, 2), numel(t));
            okF = reshape(any(any(Xsr(:, nf, 2:end) ~= 0, 1), 3), 1, []);    % null frames holding shuffles
            assert(any(okF), '%s %s: no shuffled information in the null frames.', subj, sn);
            if ~all(okF), reduced(end+1) = sid; end %#ok<SAGROW>
            Q.S   = Xsr;
            Q.C   = Xrc;
            Q.SmI = Xsr - Xii;
            Y = struct();
            for q = {'S', 'C', 'SmI'}
                X = Q.(q{1});
                b = mean(X(:, nf(okF), 2:end), 'all');                 % bias of the session
                Y.(q{1}) = X(:, :, 1) - b;
            end
            ct  = R.calcium_traces.(subj).(sn);
            dff = ct.dF_F0;
            assert(size(dff, 2) == numel(t), '%s %s: %d frames in dF/F0, params.times has %d.', subj, sn, size(dff, 2), numel(t));
            assert(size(dff, 1) == size(Xsr, 1), '%s %s: %d cells in dF/F0, %d in i_sr.', subj, sn, size(dff, 1), size(Xsr, 1));
            Y.GoNoGo = (mean(dff(:, :, ct.idx.S1), 3) - mean(dff(:, :, ct.idx.S0), 3)) * 100;

            % ---- window means ----
            nC = size(Xsr, 1);
            for w = 1:size(win, 1)
                inW = t >= win{w, 2} & t < win{w, 3};
                assert(nnz(inW) >= minFrames, '%s %s: window %s (%.2f-%.2f s) has %d frames.', ...
                    subj, sn, win{w, 1}, win{w, 2}, win{w, 3}, nnz(inW));
                for q = {'S', 'C', 'SmI', 'GoNoGo'}
                    if strcmp(q{1}, 'GoNoGo'), meas = "trace"; else, meas = "info"; end
                    v = mean(Y.(q{1})(:, inW), 2);
                    rows{end+1} = table(repmat(string(design), nC, 1), repmat(meas, nC, 1), repmat(string(q{1}), nC, 1), ...
                        repmat(string(condLabels(cond)), nC, 1), repmat(string(subj), nC, 1), repmat(sid, nC, 1), ...
                        (1:nC)', repmat(string(win{w, 1}), nC, 1), repmat(win{w, 2}, nC, 1), repmat(win{w, 3}, nC, 1), ...
                        repmat(nnz(inW), nC, 1), repmat(medRT, nC, 1), repmat(delay * 1000, nC, 1), v, ...
                        'VariableNames', {'design', 'measure', 'quantity', 'condition', 'mouse', 'session', 'cell', ...
                                          'window', 't0', 't1', 'nFrames', 'medRT_s', 'delay_ms', 'value'}); %#ok<SAGROW>
                end
            end
            sessRows{end+1} = table(string(design), string(condLabels(cond)), string(subj), sid, nC, size(dff, 3), ...
                numel(ct.idx.S1), numel(ct.idx.S0), medRT, delay * 1000, any(defaulted == sid), win{1, 3}, win{2, 2}, win{2, 3}, ...
                'VariableNames', {'design', 'condition', 'mouse', 'session', 'nCells', 'nTrials', 'nGo', 'nNoGo', ...
                                  'medRT_s', 'delay_ms', 'delay_default', 'win1_end', 'win2_start', 'win2_end'}); %#ok<SAGROW>
        end
    end
    if ~isempty(defaulted)
        warning('%s design: no delay_ms in sessInfo for %d session(s), 630 ms used:\n  %s', ...
            design, numel(defaulted), strjoin(defaulted, '\n  '));
    end
    if ~isempty(reduced)
        warning('%s design: shuffles missing in part of the null frames for (bias from the frames that have them):\n  %s', ...
            design, strjoin(reduced, '\n  '));
    end
    clear R
end

T = vertcat(rows{:});
S = vertcat(sessRows{:});
writetable(T, outCsv);
writetable(S, outSess);
fprintf('\nSaved %s (%d rows) and %s\n', outCsv, height(T), outSess);
disp(groupsummary(S, {'design', 'condition'}, 'sum', 'nCells'));
disp(groupsummary(S, {'design', 'condition', 'mouse'}));

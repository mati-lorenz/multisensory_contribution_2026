% Script to plot Fig. 7 (information profiles, new experimental design) of
% Zanchi et al. (2026) Multisensory contribution to texture discrimination
% in head-fixed mice
%
% HIERARCHICAL VERSION (reviewer comment 8: mice as the unit of biological replication).
% Same pooling and figures as e_plot_new_design.m. With stats_to_use = 'hierarchical' (default)
% or 'hier_threshold' the statistics change as follows:
%   1. Bias correction per session: mean shuffled information over that session's cells, the
%      pre-stimulus null frames (16-45) and all shuffles (submitted: one value per condition).
%   2. Population mean = mean over mice of the mouse means (hb.weighting = 'mouse');
%      hb.weighting = 'cell' weighs cells equally, as in the submitted figure.
%   3. Error bands = 95% hierarchical-bootstrap CI, resampling mice -> sessions -> cells
%      (hb.levels = 2: mice -> cells).
%   4. Significance per frame (one-tailed), then BH-FDR 'dep' over t >= 0 as in the submitted figure:
%        'hierarchical'   p = P*(M* - N* <= 0). M* = population mean of a bootstrap resample of the
%                         real data, N* = population mean of shuffled values of the same resampled
%                         cells (one random shuffle x null frame per drawn cell). Significant only if the
%                         information stays above the shuffle null when other mice are drawn, so an
%                         effect carried by a subset of mice does not reach significance.
%        'hier_threshold' p = P*(N* >= M): observed mean against the hierarchical null (red line).
%   5. Null-hypothesis figure: one row per quantity (nullQuantities), single-mouse lines (not
%      rectified), hierarchical null (grey band: 5th-95th percentile; red line: 95th percentile).
% stats_to_use = 'permutation' or 'ttest' reproduces the submitted statistics.
% The command window summary reports both hierarchical tests, whatever stats_to_use is.
% Requires hier_boot.m and hb_bias_correct.m (tools folder) on the path.
%
% 395/sess20240701_expert2 and sess20240702_expert3 (730 ms delay) are pooled as if the delay were
% 630 ms: event lines and the response window are drawn at the 630 ms positions for all sessions.
% ------------------------------------------------------------
% Assumes variables like i_sr, i_rc, ii, sessInfo,
% params.* are present in the loaded results file.
% ------------------------------------------------------------

clearvars; close all; clc;

%% -------------------- Config --------------------
rng(0)
% [locscript, ~, ~]   = fileparts(mfilename('fullpath'));
locscript = 'C:\Users\User\Documents\GitHub\multisensory_contribution_2026\1_code'
tmp_params.mainPath     = fullfile(locscript, '..');
tmp_params.dataPath     = fullfile(tmp_params.mainPath,"0_data","external");
tmp_params.neuralPath   = fullfile(tmp_params.dataPath,'citeON_Results');
tmp_params.behaviorPath = fullfile(tmp_params.dataPath,'Behavior_Data');
% params.resultsPath  = fullfile(params.mainPath,'2_results');
tmp_params.resultsPath  = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';

% Patched results (395/0709, 0710 recomputed; 395/0701, 0702 added) from d_analysis_new_design_patch.m.
% Use 'new_design_results.mat' for the submitted session set.
RESULTS_FILE = fullfile(tmp_params.resultsPath, 'new_design_results_patched.mat');
load(RESULTS_FILE);
tmp_params.plotsPath = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\plots\';

fnames = fieldnames(tmp_params);
for idx = find(contains(fnames,'Path'))'
    params.(fnames{idx}) = tmp_params.(fnames{idx});
end

if isfolder(fullfile(locscript, 'tools')), addpath(genpath(fullfile(locscript, 'tools'))); end
assert(exist('hier_boot', 'file') == 2 && exist('hb_bias_correct', 'file') == 2 && ...
       exist('lme_intercept', 'file') == 2 && exist('plot_window_bars', 'file') == 2, ...
    'hier_boot.m, hb_bias_correct.m, lme_intercept.m and plot_window_bars.m must be on the MATLAB path (tools folder).');

%% ---------------- statistics settings (hierarchical version) ----------------
stset.stats_to_use   = 'hierarchical';    % 'hierarchical' (default) | 'hier_threshold' | submitted: 'permutation' | 'ttest'
stset.hb.B           = 20000;             % bootstrap resamples (smallest p = 1/(B+1): must be below the BY-FDR threshold of a single frame, ~6e-5)
stset.hb.weighting   = 'mouse';           % 'mouse': mice weigh equally (default) | 'cell': cells weigh equally (as submitted)
stset.hb.levels      = 2;                 % 3: mice -> sessions -> cells (default) | 2: mice -> cells
stset.hb.seed        = 0;                 % random seed (condition k uses seed + k)
stset.nullQuantities = {'S', 'C', 'SmI'}; % rows of the null-hypothesis figure: I(S;R), I(R;C), I(S;R)-II ({'S'} = submitted)
stset.barWin           = [0 1.5];               % bar plot window: [t0 t1] s from stimulus onset (stimulus window), or 'medianRT':
                                                % from stimulus onset to the median RT of each mouse in that condition
stset.barRTfallback    = 'error';               % 'medianRT', mouse without RTs: 'error' (stop) | 'condition' (condition median, with a warning)
stset.lme.formula      = 'y ~ 1 + (1|mouse)';   % LME, cells = samples, random intercept per mouse ('+ (1|mouse:session)' adds sessions)
stset.lme.dfMethod     = 'satterthwaite';       % intercept test df: 'satterthwaite' (~ nMice - 1) | 'residual' (nCells - 1: cells as independent replicates)
stset.lme.tail         = 'right';              % H1: information > 0 (both: two-sided)
% ------------------------------------------------------------------------------

% Groups & labels shown in plots
experimental_groups = { ...
    'expertWithWhiskers', ...
    'trim', ...
    {'fan','expertWithWhiskersfan'}, ...
    'trimfan', ...
    'trimmmz' ...
    };
plot_labels = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

% Stats/plot settings
time_axe             = params.times;

% Time windows / markers
stim_on   = 1.5;
stim_off  = 3.0;
resp_on   = 3.63;
resp_off  = 3.63 + 1.5;

xLimits   = [1, 6];
yLimits   = [-0.01, 0.13];

%% -------------------- Pool across sessions --------------------
% Initialize pooled containers
[pooled_i_sr, pooled_i_rc, pooled_ii, ...
    BP_condition, pooledRTs_condition, pooled_aid, pooled_sid] = ...
    initPools(experimental_groups, info_win);

for expIdx = 1:numel(experimental_groups)          % RT pools for the 'medianRT' bar window
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end
    pooled_rtVal.(gl) = []; pooled_rtMouse.(gl) = strings(0,1);
end
subjects = fieldnames(i_sr);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj = fieldnames(i_sr.(subjLab));

    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        if startsWith(sessLab,'sess20240723'); continue; end
        if strcmp(sessLab,'sess20240813_trim2'); continue; end
        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            % Map alias
            if strcmp(expCondition,'expertWithWhiskersfan'), expCondition = 'fan'; end

            % Only pool if in experimental_groups
            if any(strcmp([experimental_groups{:}], expCondition))
                % --- Append metrics
                [pooled_i_sr, pooled_i_rc, pooled_ii, pooled_aid, pooled_sid] = ...
                    addSessionToPools( ...
                    subjLab, sessLab, expCondition, ...
                    i_sr, i_rc, ii, info_win, ...
                    pooled_i_sr, pooled_i_rc, pooled_ii, pooled_aid, pooled_sid);

                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition);  sessInfo.(subjLab).(sessLab).mRT(:)];
                % RTs for the 'medianRT' bar window: mRT is in s from trial start (stimulus onset at 1.5 s)
                rts = sessInfo.(subjLab).(sessLab).mRT(:) - 1.5;
                pooled_rtVal.(expCondition)   = [pooled_rtVal.(expCondition); rts];
                pooled_rtMouse.(expCondition) = [pooled_rtMouse.(expCondition); repmat(string(subjLab), numel(rts), 1)];

                % Behavior performance per condition
                if isfield(params,'remBaselineTrials') && params.remBaselineTrials
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaseline];
                else
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performance];
                end
            end
        end
    end
end

%% -------------------- Plots --------------------
% Information over time: I(S;R) & I(R;C)

stset.rtVal = pooled_rtVal; stset.rtMouse = pooled_rtMouse;   % for the 'medianRT' bar window
[curves, time_rel, nullFrames] = plotAllInfoPanelsFull( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, pooled_aid, pooled_sid, ...
    plot_labels, time_axe, ...
    stim_on-1.5, stim_off-1.5, resp_on-1.5, resp_off-1.5, pooledRTs_condition, params, stset);

%% -------------------- Summary (stimulus and response windows) --------------------
useHB = any(strcmp(stset.stats_to_use, {'hierarchical', 'hier_threshold'}));
qKeys  = {'S', 'C', 'SmI'};
qNames = {'I(S;R)', 'I(R;C)', 'Pure Stimulus [I(S;R)−II]'};
wins   = {'stimulus', [stim_on stim_off] - 1.5; 'response', [resp_on resp_off] - 1.5};
for w = 1:size(wins, 1)
    inW = time_rel >= wins{w,2}(1) & time_rel < wins{w,2}(2);
    fprintf('\nNew design, %s window %.2f-%.2f s. Significant frames (of %d) after BH-FDR, %s weighting, %d levels\n', ...
        wins{w,1}, wins{w,2}(1), wins{w,2}(2), nnz(inW), stset.hb.weighting, stset.hb.levels);
    fprintf('%-18s %-26s %5s %5s %6s %10s %12s %12s\n', 'condition', 'quantity', 'mice', 'sess', 'cells', ...
        'mean[bits]', 'hierarchical', 'threshold');
    for expIdx = 1:numel(experimental_groups)
        c = curves(expIdx);
        for q = 1:3
            k = qKeys{q};
            if useHB
                s3 = sprintf('%d', nnz(c.(['h3_' k])(inW))); st = sprintf('%d', nnz(c.(['hthr_' k])(inW)));
            else
                s3 = '-'; st = '-';
            end
            fprintf('%-18s %-26s %5d %5d %6d %10.4f %12s %12s\n', plot_labels{expIdx}, qNames{q}, c.nMice, c.nSess, ...
                c.nCells, mean(c.(['y_' k])(inW)), s3, st);
        end
    end
end
if ~useHB, fprintf('(hierarchical columns: run with stats_to_use = ''hierarchical'' or ''hier_threshold'')\n'); end

% Statistics for the response letter (no bootstrap samples)
if useHB
    outSuffix = sprintf('_%s_%sW_%dlev', stset.stats_to_use, stset.hb.weighting, stset.hb.levels);
else
    outSuffix = ['_' stset.stats_to_use];
end
statsFile = fullfile(params.resultsPath, ['hier_stats_info_new_design', outSuffix, '.mat']);
hbSettings = stset; hbSettings.nullFrames = nullFrames; hbSettings.resultsFile = RESULTS_FILE;
save(statsFile, 'curves', 'hbSettings', 'plot_labels', 'time_rel');
fprintf('Saved %s\n', statsFile);

%% =================== Helpers ===================
function [pooled_i_sr, pooled_i_rc, pooled_ii, ...
    BP_condition, pooledRTs_condition, pooled_aid, pooled_sid] = ...
    initPools(experimental_groups, info_win)

pooled_i_sr = struct(); pooled_i_rc = struct(); pooled_ii = struct();
BP_condition = struct(); pooledRTs_condition = struct();
pooled_aid = struct(); pooled_sid = struct();

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx};
    if iscell(gl); gl = gl{1}; end

    pooled_i_sr.(gl) = [];
    pooled_i_rc.(gl) = [];
    pooled_ii.(gl)   = [];
    pooled_aid.(gl)  = strings(0,1);   % mouse of each pooled cell
    pooled_sid.(gl)  = strings(0,1);   % session of each pooled cell

    % replicate nested structure of info_win

    BP_condition.(gl) = [];
    pooledRTs_condition.(gl) = [];
end
end

function [pooled_i_sr, pooled_i_rc, pooled_ii, pooled_aid, pooled_sid] = ...
    addSessionToPools(subjLab, sessLab, expCondition, ...
    i_sr, i_rc, ii, info_win, ...
    pooled_i_sr, pooled_i_rc, pooled_ii, pooled_aid, pooled_sid)

pooled_i_sr.(expCondition) = cat(1, pooled_i_sr.(expCondition), i_sr.(subjLab).(sessLab));
pooled_i_rc.(expCondition) = cat(1, pooled_i_rc.(expCondition), i_rc.(subjLab).(sessLab));
pooled_ii.(expCondition)   = cat(1, pooled_ii.(expCondition),   ii.(subjLab).(sessLab));

nCellsSess = size(i_sr.(subjLab).(sessLab), 1);
pooled_aid.(expCondition) = [pooled_aid.(expCondition); repmat(string(subjLab), nCellsSess, 1)];
pooled_sid.(expCondition) = [pooled_sid.(expCondition); repmat(string(subjLab) + "/" + string(sessLab), nCellsSess, 1)];
end

function [curves, time_axe, nullFrames] = plotAllInfoPanelsFull( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, pooled_aid, pooled_sid, ...
    plot_labels, time_axe, ...
    stim_on, stim_off, resp_on, resp_off, pooled_rt, params, stset)

stats_to_use = stset.stats_to_use;
hb           = stset.hb;
barWin       = stset.barWin;
lmeOpts      = stset.lme;
barRTfallback = stset.barRTfallback;
if isnumeric(barWin), barWinLabel = sprintf('%.2g-%.2g s', barWin); else, barWinLabel = '0 s to median RT (per mouse)'; end
useHB = any(strcmp(stats_to_use, {'hierarchical', 'hier_threshold'}));
assert(useHB || any(strcmp(stats_to_use, {'permutation', 'ttest'})), 'Unknown stats_to_use: %s', stats_to_use);
if useHB
    outSuffix = sprintf('_%s_%sW_%dlev', stats_to_use, hb.weighting, hb.levels);
else
    outSuffix = ['_' stats_to_use];
end

% Colors: [I(S;R); I(R;C); Pure Stimulus (S-I); Pure Choice (C-I)]
colors = [0.20, 0.45, 0.80;   % I(S;R)   - dark blue
          0.80, 0.20, 0.20;   % I(R;C)   - dark red
          0.35, 0.70, 0.90;   % S-I      - light blue
          0.90, 0.60, 0.00];  % C-I      - orange

qKeys  = {'S', 'C', 'SmI'};                              % I(S;R), I(R;C), I(S;R) - II
qNames = {'I(S;R)', 'I(R;C)', 'Pure Stimulus [I(S;R)−II]'};

time_axe = time_axe(:)' - 1.5;
all_profiles = figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

idxAtOrAfter     = @(t) max(1, min(numel(time_axe), find(time_axe >= t, 1, 'first')));
stim_start_frame = idxAtOrAfter(stim_on);
start_bl = 16;
nullFrames = start_bl:stim_start_frame;   % pre-stimulus null frames (as submitted)
reducedNull = strings(0,1);

% -------- Pre-pass --------
curves     = struct();
global_min = +inf;
global_max = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
    medianRT_condition.(gl) = median(pooled_rt.(gl));
    assert(~isempty(pooled_i_sr.(gl)), 'No cells pooled for condition %s.', gl);
    assert(size(pooled_i_sr.(gl), 2) == numel(time_axe), 'Condition %s: %d frames, params.times has %d.', ...
        gl, size(pooled_i_sr.(gl), 2), numel(time_axe));

    aid = pooled_aid.(gl); sid = pooled_sid.(gl);
    X.S   = pooled_i_sr.(gl);
    X.C   = pooled_i_rc.(gl);
    X.SmI = pooled_i_sr.(gl) - pooled_ii.(gl);

    curves(expIdx).gl     = gl;
    curves(expIdx).nMice  = numel(unique(aid));
    curves(expIdx).nSess  = numel(unique(sid));
    curves(expIdx).nCells = numel(aid);
    curves(expIdx).aid    = aid;
    curves(expIdx).sid    = sid;

    if useHB
        % per-session bias correction + hierarchical bootstrap (same resamples for the 3 quantities)
        Ys = cell(1, 3); Zs = cell(1, 3);
        for q = 1:3
            [Ys{q}, Zs{q}, red] = hb_bias_correct(X.(qKeys{q}), sid, nullFrames, X.S);
            reducedNull = [reducedNull; red]; %#ok<AGROW>
        end
        opts = hb; opts.tail = 'right'; opts.seed = hb.seed + expIdx;
        hbo = hier_boot(Ys, Zs, aid, sid, opts);
        curves(expIdx).mice = hbo(1).mice;
        for q = 1:3
            k = qKeys{q};
            curves(expIdx).(['y_' k])        = hbo(q).M;
            curves(expIdx).(['lo_' k])       = hbo(q).ci(1,:);       % 95% bootstrap CI
            curves(expIdx).(['hi_' k])       = hbo(q).ci(2,:);
            curves(expIdx).(['rlo_' k])      = hbo(q).ci(1,:);       % range used for the y-limits
            curves(expIdx).(['rhi_' k])      = hbo(q).ci(2,:);
            curves(expIdx).(['mouse_' k])    = hbo(q).mouseMean;
            curves(expIdx).(['nullBand_' k]) = hbo(q).nullBand;     % [5th; 95th] percentile of N*
            curves(expIdx).(['p3_' k])       = hbo(q).p;
            curves(expIdx).(['pthr_' k])     = hbo(q).p_thr;
            [curves(expIdx).(['win_' k]), curves(expIdx).barWinTbl] = cell_window_mean(Ys{q}, aid, time_axe, barWin, ...
                stset.rtVal.(gl), stset.rtMouse.(gl), barRTfallback, plot_labels{expIdx});   % per-cell window average
        end
    else
        % submitted computation: one bias per condition, mean and SEM over cells
        [mice, ~, ai] = unique(aid, 'stable');
        curves(expIdx).mice = mice;
        for q = 1:3
            k = qKeys{q};
            null_k  = mean(X.(k)(:, nullFrames, 2:end), 1);       % population means: frames x shuffles
            cells_k = squeeze(X.(k)(:,:,1)) - mean(null_k(:));
            y   = mean(cells_k, 1);
            sem = std(cells_k, [], 1) / sqrt(max(1, size(cells_k, 1)));
            mm  = zeros(numel(mice), numel(y));
            for a = 1:numel(mice), mm(a,:) = mean(cells_k(ai == a, :), 1); end
            curves(expIdx).(['y_' k])        = y;
            curves(expIdx).(['lo_' k])       = y - 1.96*sem;
            curves(expIdx).(['hi_' k])       = y + 1.96*sem;
            curves(expIdx).(['rlo_' k])      = y - sem;
            curves(expIdx).(['rhi_' k])      = y + sem;
            curves(expIdx).(['mouse_' k])    = mm;
            curves(expIdx).(['null_' k])     = null_k(:);
            curves(expIdx).(['nullBand_' k]) = prctile(null_k(:), [5; 95]) - mean(null_k(:));
            curves(expIdx).(['cells_' k])    = cells_k;
            [curves(expIdx).(['win_' k]), curves(expIdx).barWinTbl] = cell_window_mean(cells_k, aid, time_axe, barWin, ...
                stset.rtVal.(gl), stset.rtMouse.(gl), barRTfallback, plot_labels{expIdx});   % per-cell window average
        end
    end

    % Global y range across all curves + SEM/CI bands
    all_lo = [curves(expIdx).rlo_S(:); curves(expIdx).rlo_C(:); curves(expIdx).rlo_SmI(:)];
    all_hi = [curves(expIdx).rhi_S(:); curves(expIdx).rhi_C(:); curves(expIdx).rhi_SmI(:)];
    global_min = min(global_min, min(all_lo, [],"all"));
    global_max = max(global_max, max(all_hi, [],"all"));
end

pad        = 0.06 * (global_max - global_min + eps);
common_ylim = [global_min - pad, global_max + pad];

% -------- Plot --------
mask  = time_axe >= 0;     % BH-FDR over post-stimulus window
q_fdr = 0.05;              % false discovery rate

for expIdx = 1:numel(experimental_groups)
    c  = curves(expIdx);
    gl = c.gl;

    % Rectify for display (mean and CI bounds clipped at 0, as submitted)
    yc = struct(); eb = struct(); p = struct(); h = struct();
    for q = 1:3
        k = qKeys{q};
        [yc.(k), eb.(k)] = clipBand(c.(['y_' k]), c.(['lo_' k]), c.(['hi_' k]));

        % --- One-tailed p-values
        switch stats_to_use
            case 'hierarchical'
                p.(k) = c.(['p3_' k]);
            case 'hier_threshold'
                p.(k) = c.(['pthr_' k]);
            case 'ttest'
                [~, p.(k)] = ttest(c.(['cells_' k]), 0, "Tail", "right");
            case 'permutation'
                % Readding the mean shuff null to the baseline to compute pvalues,
                % since it was subtracted to compute the mean profiles
                meanSh = c.(['null_' k]);
                p.(k) = (sum(yc.(k) + mean(meanSh) < meanSh(:)) + 1) / (numel(meanSh) + 1);
        end
        h.(k) = fdrMask(p.(k), mask, q_fdr);
        if useHB   % both hierarchical tests, for the summary
            curves(expIdx).(['h3_' k])   = fdrMask(c.(['p3_' k]),   mask, q_fdr);
            curves(expIdx).(['hthr_' k]) = fdrMask(c.(['pthr_' k]), mask, q_fdr);
        end
    end
    curves(expIdx).h = h;
    curves(expIdx).p = p;

    % Plot all info profiles
    % --- Significance markers (staggered vertically near top)
    figure(all_profiles)
    nexttile; hold on;
    hSmI = shadedErrorBar(time_axe, yc.SmI, eb.SmI, 'LineProps', {'Color',colors(3,:),'LineWidth',1.5}, 'PatchSaturation',0.3);
    hS   = shadedErrorBar(time_axe, yc.S,   eb.S,   'LineProps', {'Color',colors(1,:),'LineWidth',1.5}, 'PatchSaturation',0.3);
    hC   = shadedErrorBar(time_axe, yc.C,   eb.C,   'LineProps', {'Color',colors(2,:),'LineWidth',1.5}, 'PatchSaturation',0.3);

    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    plot(time_axe(h.S),   (yTop - offsets(1)*ySpan) * ones(nnz(h.S),  1), 'o', 'Color', colors(1,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time_axe(h.C),   (yTop - offsets(2)*ySpan) * ones(nnz(h.C),  1), 'o', 'Color', colors(2,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time_axe(h.SmI), (yTop - offsets(3)*ySpan) * ones(nnz(h.SmI),1), 'o', 'Color', colors(3,:), 'MarkerSize',4, 'LineWidth',1.0);

    % --- Event lines
    xStimOn  = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
                xline(stim_off,'--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    xRespOn  = xline(resp_on,  ':',  'Color',[.3 .3 .3], 'LineWidth',1.5);
                xline(resp_off,':',  'Color',[.3 .3 .3], 'LineWidth',1.5);
    xMRT     = xline(medianRT_condition.(gl) - 1.5, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);

    xlim([stim_on - 0.1, resp_off + 0.1]);
    grid on; box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title({plot_labels{expIdx}, sprintf('%d mice, %d sess., %d cells', c.nMice, c.nSess, c.nCells)});

    % --- Legend on last panel only
    if expIdx == numel(experimental_groups)
        legend([hS.mainLine, hC.mainLine, hSmI.mainLine, xStimOn, xRespOn, xMRT], ...
            {'I(S;R)', 'I(R;C)', 'Pure Stimulus [I(S;R)−II]',  ...
             'Stim on/off', 'Resp on/off', 'Median RT'}, ...
            'Location',[0.83,0.41,0.26,0.25]);
    end
    if expIdx~=1
        yticklabels([]); ylabel([]);
    end
end

% -------- Null-hypothesis figure: one row per quantity, single-mouse lines --------
nG  = numel(experimental_groups);
nQn = numel(stset.nullQuantities);
null_hyp = figure('Position',[100,100,300*nG,260*nQn],'Color','w');
tlN = tiledlayout(nQn, nG, 'Padding','compact','TileSpacing','compact');
allMice   = unique(vertcat(curves.mice), 'stable');
mouseCols = 0.75*lines(numel(allMice)) + 0.25;
inWin     = time_axe >= stim_on - 0.1 & time_axe <= resp_off + 0.1;

for r = 1:nQn
    k = stset.nullQuantities{r}; q = find(strcmp(qKeys, k));
    assert(~isempty(q), 'nullQuantities entries must be ''S'', ''C'' or ''SmI''.');
    % common y-limits along the row (not rectified)
    v = [];
    for expIdx = 1:nG
        c = curves(expIdx);
        v = [v; reshape(c.(['mouse_' k])(:, inWin), [], 1); c.(['y_' k])(inWin)'; c.(['nullBand_' k])(:)]; %#ok<AGROW>
    end
    span = max(v) - min(v) + eps;
    ylr  = [min(v) - 0.05*span, max(v) + 0.20*span];

    for expIdx = 1:nG
        c = curves(expIdx); gl = c.gl;
        nexttile(tlN, (r-1)*nG + expIdx); hold on;
        nb = c.(['nullBand_' k]);
        hBand = patch([time_axe(1) time_axe(end) time_axe(end) time_axe(1)], [nb(1) nb(1) nb(2) nb(2)], [.6 .6 .6], ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
        mm = c.(['mouse_' k]);
        for a = 1:size(mm, 1)
            plot(time_axe, mm(a,:), 'Color', mouseCols(strcmp(allMice, c.mice(a)), :), 'LineWidth', 0.8);
        end
        hM = plot(time_axe, c.(['y_' k]), 'Color', colors(q,:), 'LineWidth', 2);
        prcLine = yline(nb(2), 'r', 'LineWidth', 1.5);
        yline(0, 'k', 'LineWidth', 1);
        hk = c.h.(k);
        plot(time_axe(hk), (ylr(2) - 0.06*diff(ylr))*ones(nnz(hk), 1), 'o', 'Color', colors(q,:), 'MarkerSize', 4, 'LineWidth', 1.0);

        % --- Event lines
        xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
        xline(stim_off, '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
        xline(resp_on,  ':',  'Color',[.3 .3 .3], 'LineWidth',1.5);
        xline(resp_off, ':',  'Color',[.3 .3 .3], 'LineWidth',1.5);
        xline(medianRT_condition.(gl) - 1.5, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);

        xlim([stim_on - 0.1, resp_off + 0.1]); ylim(ylr);
        grid on; box off;
        if r == nQn, xlabel('Time [s]'); end
        if expIdx == 1
            ylabel({qNames{q}, 'Information [bits]'});
        else
            yticklabels([]);
        end
        if r == 1
            title({plot_labels{expIdx}, sprintf('%d mice, %d sess., %d cells', c.nMice, c.nSess, c.nCells)});
        end
        if r == 1 && expIdx == nG
            hMouse = gobjects(1, numel(allMice));
            for a = 1:numel(allMice)
                hMouse(a) = plot(NaN, NaN, 'Color', mouseCols(a,:), 'LineWidth', 1.5);
            end
            lgd = legend([hM, hBand, prcLine, hMouse], ...
                [{'Mean', 'Null 5th-95th pct.', '95th null percentile'}, cellstr(strrep(allMice, 'subject', 'mouse '))']);
            try, lgd.Layout.Tile = 'east'; catch, lgd.Location = 'eastoutside'; end
        end
    end
end

figure(all_profiles)
% -------- Export --------
set(gcf,'Renderer','painters');
set(findall(gcf,'-property','FontName'),  'FontName',  'Arial');
set(findall(gcf,'-property','FontSize'),  'FontSize',  10);
set(findall(gcf,'-property','FontUnits'), 'FontUnits', 'points');
set(findall(gcf,'-property','Interpreter'),'Interpreter','none');

w = 20; h = 10;
set(gcf,'Units','centimeters','Position',[2 2 w h], ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPosition',[0 0 w h],'PaperPositionMode','manual');

plot_filename = [params.plotsPath, 'info_full_new_design', outSuffix];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

figure(null_hyp)
% -------- Export --------
set(gcf,'Renderer','painters');
set(findall(gcf,'-property','FontName'),  'FontName',  'Arial');
set(findall(gcf,'-property','FontSize'),  'FontSize',  10);
set(findall(gcf,'-property','FontUnits'), 'FontUnits', 'points');
set(findall(gcf,'-property','Interpreter'),'Interpreter','none');

w = 24; h = 7*nQn + 2;
set(gcf,'Units','centimeters','Position',[2 2 w h], ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPosition',[0 0 w h],'PaperPositionMode','manual');

plot_filename = [params.plotsPath, 'info_full_nullhyp_new_design', outSuffix];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

%% -------- Bar plot: window-averaged information, one dot per mouse, LME with cells as samples --------
% bars = mean of mouse means +- SEM across mice (plot_window_bars opts.errorbar); dots = mouse means; label = LME intercept test
lmeTbl = table();
vals   = [];
for expIdx = 1:nG
    c = curves(expIdx);
    o = lmeOpts; o.labels = qNames; o.group = plot_labels{expIdx};
    [st, tb] = lme_intercept([c.win_S, c.win_C, c.win_SmI], c.aid, c.sid, o);
    curves(expIdx).lme = st;
    lmeTbl = [lmeTbl; tb]; %#ok<AGROW>
    vals = [vals; vertcat(st.mouseMean); reshape([st.ci], [], 1); [st.est]']; %#ok<AGROW>
end
vals = [vals(~isnan(vals)); 0];
spanB = max(vals) - min(vals) + eps;
ylB   = [min(vals) - 0.08*spanB, max(vals) + 0.30*spanB];
bar_fig = figure('Position',[100,100,260*nG,380],'Color','w');
tlB = tiledlayout(1, nG, 'Padding','compact','TileSpacing','compact');
for expIdx = 1:nG
    c  = curves(expIdx);
    ax = nexttile(tlB);
    bo = struct('colors', colors(1:3,:), 'labels', {{'I(S;R)', 'I(R;C)', 'I(S;R)−II'}}, 'allMice', allMice, ...
        'mouseCols', mouseCols, 'ylim', ylB, 'title', sprintf('%s (%d mice)', plot_labels{expIdx}, c.nMice), ...
        'mouseLegend', expIdx == nG);
    if expIdx == 1, bo.ylabel = sprintf('Information, %s [bits]', barWinLabel); end
    plot_window_bars(ax, c.lme, bo);
    if expIdx ~= 1, yticklabels(ax, []); end
end
title(tlB, sprintf('Bars: mean ± SEM across mice. Dots: mice. p: LME intercept, %s, %s df, %s-tailed', ...
    lmeOpts.formula, lmeOpts.dfMethod, lmeOpts.tail), 'FontSize', 9, 'Interpreter', 'none');

set(bar_fig,'Renderer','painters');
set(findall(bar_fig,'-property','FontName'), 'FontName', 'Arial');
plot_filename = [params.plotsPath, 'info_window_bars_new_design', outSuffix];
print(bar_fig,'-dsvg',plot_filename);
exportgraphics(bar_fig,[plot_filename, '.png'],'Resolution',300);
exportgraphics(bar_fig,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

fprintf('\nLME on information averaged over %s, cells as samples: %s, %s df, %s-tailed\n', ...
    barWinLabel, lmeOpts.formula, lmeOpts.dfMethod, lmeOpts.tail);
disp(lmeTbl);
fprintf('Bar-plot window per mouse:\n');
disp(vertcat(curves.barWinTbl));
lmeCsv = fullfile(params.resultsPath, ['lme_window_info_new_design', outSuffix, '.csv']);
writetable(lmeTbl, lmeCsv);
fprintf('Saved %s\n', lmeCsv);

reducedNull = unique(reducedNull);
for k = 1:numel(reducedNull)
    warning(['%s: shuffled information missing in null frames %d-%d (computed with the 31-45 version of ', ...
             'MI_analysis.m?); its bias was estimated from the frames that have shuffles. Rerun ', ...
             'd_analysis_new_design_patch.m with the fixed MI_analysis.m for consistency with the other sessions.'], ...
             reducedNull(k), nullFrames(1), nullFrames(end));
end

end

function [yc, eb] = clipBand(y, lo, hi)
% Mean and CI bounds clipped at 0 (as submitted), error bars relative to the clipped mean
yc = max(y, 0);
eb = [max(hi, 0) - yc; yc - max(lo, 0)];
end

function h = fdrMask(p, mask, q)
% BH-FDR ('dep') over the frames in mask
h = false(size(p));
[hm, ~] = bh_fdr(p(mask), q, 'dep');
h(mask) = hm;
end
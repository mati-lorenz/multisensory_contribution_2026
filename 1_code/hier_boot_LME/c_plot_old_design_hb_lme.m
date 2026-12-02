% Script to plot Fig. 4 (information profiles, old experimental design) for
% Zanchi et al. (2026) Multisensory contribution to texture discrimination
% in head-fixed mice
%
% HIERARCHICAL VERSION (reviewer comment 8: mice as the unit of biological replication).
% Same pooling and figures as c_plot_old_design.m. With stats_to_use = 'hierarchical' (default)
% or 'hier_threshold' the statistics change as follows:
%   1. Bias correction per session: mean shuffled information over that session's cells, the
%      pre-stimulus null frames (30-45) and all shuffles (submitted: one value per condition).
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

clear all; close all; clc;

rng(0)
% [locscript, ~, ~]   = fileparts(mfilename('fullpath'));
locscript = 'C:\Users\User\Documents\GitHub\multisensory_contribution_2026\1_code';
tmp_params.mainPath     = fullfile(locscript, '..');
tmp_params.dataPath     = fullfile(tmp_params.mainPath,"0_data","external");
tmp_params.neuralPath   = fullfile(tmp_params.dataPath,'citeON_Results');
tmp_params.behaviorPath = fullfile(tmp_params.dataPath,'Behavior_Data');
% params.resultsPath  = fullfile(params.mainPath,'2_results');
tmp_params.resultsPath  = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';
tmp_params.plotsPath    = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\plots\';

RESULTS_FILE = fullfile(tmp_params.resultsPath, 'old_design_results.mat');
load(RESULTS_FILE);

% load() overwrites params with the one saved in the results file: restore the paths defined above
fnames = fieldnames(tmp_params);
for idx = find(contains(fnames,'Path'))'
    params.(fnames{idx}) = tmp_params.(fnames{idx});
end

if isfolder(fullfile(locscript, 'tools')), addpath(genpath(fullfile(locscript, 'tools'))); end
assert(exist('hier_boot', 'file') == 2 && exist('hb_bias_correct', 'file') == 2 && ...
       exist('lme_intercept', 'file') == 2 && exist('plot_window_bars', 'file') == 2, ...
    'hier_boot.m, hb_bias_correct.m, lme_intercept.m and plot_window_bars.m must be on the MATLAB path (tools folder).');

%% ---------------- statistics settings (hierarchical version) ----------------
stats_to_use   = 'hierarchical';    % 'hierarchical' (default) | 'hier_threshold' | submitted: 'permutation' | 'ttest'
hb.B           = 20000;             % bootstrap resamples (smallest p = 1/(B+1): must be below the BY-FDR threshold of a single frame, ~6e-5)
hb.weighting   = 'mouse';           % 'mouse': mice weigh equally (default) | 'cell': cells weigh equally (as submitted)
hb.levels      = 2;                 % 3: mice -> sessions -> cells (default) | 2: mice -> cells
hb.seed        = 0;                 % random seed (condition k uses hb.seed + k)
nullQuantities = {'S', 'C', 'SmI'}; % rows of the null-hypothesis figure: I(S;R), I(R;C), I(S;R)-II ({'S'} = submitted)
barWin           = 'medianRT';               % bar plot window: [t0 t1] s from stimulus onset (stimulus window), or 'medianRT':
                                          % from stimulus onset to the median RT of each mouse in that condition
barRTfallback    = 'error';               % 'medianRT', mouse without RTs: 'error' (stop) | 'condition' (condition median, with a warning)
lmeOpts.formula  = 'y ~ 1 + (1|mouse)';   % LME, cells = samples, random intercept per mouse ('+ (1|mouse:session)' adds sessions)
lmeOpts.dfMethod = 'satterthwaite';       % intercept test df: 'satterthwaite' (~ nMice - 1) | 'residual' (nCells - 1: cells as independent replicates)
lmeOpts.tail     = 'right';              % H1: information > 0 (both: two-sided)
if isnumeric(barWin), barWinLabel = sprintf('%.2g-%.2g s', barWin); else, barWinLabel = '0 s to median RT (per mouse)'; end
% ------------------------------------------------------------------------------
useHB = any(strcmp(stats_to_use, {'hierarchical', 'hier_threshold'}));
assert(useHB || any(strcmp(stats_to_use, {'permutation', 'ttest'})), 'Unknown stats_to_use: %s', stats_to_use);
if useHB
    outSuffix = sprintf('_%s_%sW_%dlev', stats_to_use, hb.weighting, hb.levels);
else
    outSuffix = ['_' stats_to_use];
end

%% PLOT NEURAL RESULTS

%% Pooling neural resutls across sessions
clear pooled_i_sr pooled_i_rc pooled_i_rl experimental_groups

pooled_i_sr = [];
pooled_i_rc = [];
pooled_i_rl = [];
pooled_i_rlsmall = [];
pooled_ii = [];

pooled_calcium_traces = [];
pooledRTs = [];
experimental_groups = {'expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
plot_labels = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    pooled_i_sr.(groupLabel) = [];
    pooled_i_rc.(groupLabel) = [];
    pooled_ii.(groupLabel) = [];
    pooled_aid.(groupLabel) = strings(0,1);   % mouse of each pooled cell
    pooled_sid.(groupLabel) = strings(0,1);   % session of each pooled cell

    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
    pooled_rtVal.(groupLabel) = [];            % RTs of the condition (s from stimulus onset)
    pooled_rtMouse.(groupLabel) = strings(0,1); % mouse of each RT
end

% pool information resulta within condition (pool neurons)
subjects = fieldnames(i_sr);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj =  fieldnames(i_sr.(subjLab));
    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            if sum(strcmp([experimental_groups{:}],expCondition)) > 0
                if strcmp(expCondition,'expertWithWhiskersfan')
                    expCondition = 'fan';
                end
                disp(expCondition)
                disp(datetime('now','TimeZone','local','Format','HH:mm:ss.SSS'))

                pooled_i_sr.(expCondition) = cat(1,pooled_i_sr.(expCondition),i_sr.(subjLab).(sessLab));
                pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
                pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));

                nCellsSess = size(i_sr.(subjLab).(sessLab), 1);
                pooled_aid.(expCondition) = [pooled_aid.(expCondition); repmat(string(subjLab), nCellsSess, 1)];
                pooled_sid.(expCondition) = [pooled_sid.(expCondition); repmat(string(subjLab) + "/" + string(sessLab), nCellsSess, 1)];

                pooledRTs = [pooledRTs, sessInfo.(subjLab).(sessLab).RTs'];
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition), sessInfo.(subjLab).(sessLab).RTs'];
                rts = sessInfo.(subjLab).(sessLab).RTs(:);
                pooled_rtVal.(expCondition)   = [pooled_rtVal.(expCondition); rts];
                pooled_rtMouse.(expCondition) = [pooled_rtMouse.(expCondition); repmat(string(subjLab), numel(rts), 1)];
            end
        end
    end
end


%%
%% Plot: I(S;R), I(R;C), Pure Stimulus [S-I] with one-tailed FDR

colors_full = [0.20, 0.45, 0.80;   % I(S;R)   - dark blue
               0.80, 0.20, 0.20;   % I(R;C)   - dark red
               0.35, 0.70, 0.90;   % S-I      - light blue
               0.90, 0.60, 0.00];  % C-I      - orange

time = params.times(:)';
stim_on  = 1.5;
stim_off = 3.0;
time     = time - stim_on;
stim_on  = 0;
stim_off = stim_off - 1.5;

pre_idx  = find(time < stim_on); if isempty(pre_idx), pre_idx = 1; end
pre_last = pre_idx(end);

idxAtOrAfter     = @(t) max(1, min(numel(time), find(time >= t, 1, 'first')));
stim_start_frame = idxAtOrAfter(stim_on);
nullFrames       = 30:stim_start_frame;     % pre-stimulus null frames (as submitted)

% Median RT per condition
medianRT_condition = struct();
for k = 1:numel(experimental_groups)
    gl = experimental_groups{k}; if iscell(gl), gl = gl{1}; end
    if exist('pooledRTs_condition','var') && isfield(pooledRTs_condition,gl) && ~isempty(pooledRTs_condition.(gl))
        medianRT_condition.(gl) = prctile(pooledRTs_condition.(gl), 50);
    else
        medianRT_condition.(gl) = NaN;
    end
end

qKeys  = {'S', 'C', 'SmI'};                              % I(S;R), I(R;C), I(S;R) - II
qNames = {'I(S;R)', 'I(R;C)', 'Pure Stimulus [S−I]'};
reducedNull = strings(0,1);

% -------- Pre-pass: compute all curves, statistics and global y-limits --------
curves_full = struct();
global_min  = +inf;
global_max  = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end
    assert(~isempty(pooled_i_sr.(gl)), 'No cells pooled for condition %s.', gl);
    assert(size(pooled_i_sr.(gl), 2) == numel(time), 'Condition %s: %d frames, params.times has %d.', ...
        gl, size(pooled_i_sr.(gl), 2), numel(time));

    aid = pooled_aid.(gl); sid = pooled_sid.(gl);
    X.S   = pooled_i_sr.(gl);
    X.C   = pooled_i_rc.(gl);
    X.SmI = pooled_i_sr.(gl) - pooled_ii.(gl);

    curves_full(expIdx).gl     = gl;
    curves_full(expIdx).nMice  = numel(unique(aid));
    curves_full(expIdx).nSess  = numel(unique(sid));
    curves_full(expIdx).nCells = numel(aid);
    curves_full(expIdx).aid    = aid;
    curves_full(expIdx).sid    = sid;

    if useHB
        % per-session bias correction + hierarchical bootstrap (same resamples for the 3 quantities)
        Ys = cell(1, 3); Zs = cell(1, 3);
        for q = 1:3
            [Ys{q}, Zs{q}, red] = hb_bias_correct(X.(qKeys{q}), sid, nullFrames, X.S);
            reducedNull = [reducedNull; red]; %#ok<AGROW>
        end
        opts = hb; opts.tail = 'right'; opts.seed = hb.seed + expIdx;
        hbo = hier_boot(Ys, Zs, aid, sid, opts);
        curves_full(expIdx).mice = hbo(1).mice;
        for q = 1:3
            k = qKeys{q};
            curves_full(expIdx).(['y_' k])        = hbo(q).M;
            curves_full(expIdx).(['lo_' k])       = hbo(q).ci(1,:);       % 95% bootstrap CI
            curves_full(expIdx).(['hi_' k])       = hbo(q).ci(2,:);
            curves_full(expIdx).(['rlo_' k])      = hbo(q).ci(1,:);       % range used for the y-limits
            curves_full(expIdx).(['rhi_' k])      = hbo(q).ci(2,:);
            curves_full(expIdx).(['mouse_' k])    = hbo(q).mouseMean;
            curves_full(expIdx).(['nullBand_' k]) = hbo(q).nullBand;     % [5th; 95th] percentile of N*
            curves_full(expIdx).(['p3_' k])       = hbo(q).p;
            curves_full(expIdx).(['pthr_' k])     = hbo(q).p_thr;
            [curves_full(expIdx).(['win_' k]), curves_full(expIdx).barWinTbl] = cell_window_mean(Ys{q}, aid, time, barWin, ...
                pooled_rtVal.(gl), pooled_rtMouse.(gl), barRTfallback, plot_labels{expIdx});   % per-cell window average
        end
    else
        % submitted computation: one bias per condition, mean and SEM over cells
        [mice, ~, ai] = unique(aid, 'stable');
        curves_full(expIdx).mice = mice;
        for q = 1:3
            k = qKeys{q};
            null_k  = mean(X.(k)(:, nullFrames, 2:end), 1);       % population means: frames x shuffles
            cells_k = squeeze(X.(k)(:,:,1)) - mean(null_k(:));
            y   = mean(cells_k, 1);
            sem = std(cells_k, [], 1) / sqrt(max(1, size(cells_k, 1)));
            mm  = zeros(numel(mice), numel(y));
            for a = 1:numel(mice), mm(a,:) = mean(cells_k(ai == a, :), 1); end
            curves_full(expIdx).(['y_' k])        = y;
            curves_full(expIdx).(['lo_' k])       = y - 1.96*sem;
            curves_full(expIdx).(['hi_' k])       = y + 1.96*sem;
            curves_full(expIdx).(['rlo_' k])      = y - sem;
            curves_full(expIdx).(['rhi_' k])      = y + sem;
            curves_full(expIdx).(['mouse_' k])    = mm;
            curves_full(expIdx).(['null_' k])     = null_k(:);
            curves_full(expIdx).(['nullBand_' k]) = prctile(null_k(:), [5; 95]) - mean(null_k(:));
            curves_full(expIdx).(['cells_' k])    = cells_k;
            [curves_full(expIdx).(['win_' k]), curves_full(expIdx).barWinTbl] = cell_window_mean(cells_k, aid, time, barWin, ...
                pooled_rtVal.(gl), pooled_rtMouse.(gl), barRTfallback, plot_labels{expIdx});   % per-cell window average
        end
    end

    % Global y range
    all_lo = min([curves_full(expIdx).rlo_S(:); curves_full(expIdx).rlo_C(:); curves_full(expIdx).rlo_SmI(:)]);
    all_hi = max([curves_full(expIdx).rhi_S(:); curves_full(expIdx).rhi_C(:); curves_full(expIdx).rhi_SmI(:)]);
    global_min = min(global_min, all_lo);
    global_max = max(global_max, all_hi);
end

% Guard against degenerate limits
if ~isfinite(global_min) || ~isfinite(global_max) || global_min >= global_max
    global_min = 0; global_max = 1;
end
pad_full    = 0.06 * (global_max - global_min + eps);
common_ylim = [global_min - pad_full, global_max + pad_full];

% -------- Plot --------
all_profiles = figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

mask  = time >= 0;     % BH-FDR over post-stimulus window
q_fdr = 0.05;

for expIdx = 1:numel(experimental_groups)
    c  = curves_full(expIdx);
    gl = c.gl;

    % Rectify for display (mean and CI bounds clipped at 0, as submitted)
    yc = struct(); eb = struct(); p = struct(); h = struct();
    for q = 1:3
        k = qKeys{q};
        [yc.(k), eb.(k)] = clipBand(c.(['y_' k]), c.(['lo_' k]), c.(['hi_' k]));

        % One-tailed p-values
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
            curves_full(expIdx).(['h3_' k])   = fdrMask(c.(['p3_' k]),   mask, q_fdr);
            curves_full(expIdx).(['hthr_' k]) = fdrMask(c.(['pthr_' k]), mask, q_fdr);
        end
    end
    curves_full(expIdx).h = h;
    curves_full(expIdx).p = p;

    % Plot all info theory lines
    figure(all_profiles)
    nexttile; hold on;
    % Significance markers (staggered below yTop)
    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    hSmI = shadedErrorBar(time, yc.SmI, eb.SmI, 'LineProps', {'Color',colors_full(3,:),'LineWidth',2},   'PatchSaturation',0.3);
    hS   = shadedErrorBar(time, yc.S,   eb.S,   'LineProps', {'Color',colors_full(1,:),'LineWidth',1.5}, 'PatchSaturation',0.3);
    hC   = shadedErrorBar(time, yc.C,   eb.C,   'LineProps', {'Color',colors_full(2,:),'LineWidth',1.5}, 'PatchSaturation',0.3);

    plot(time(h.S),   (yTop - offsets(1)*ySpan)*ones(nnz(h.S),  1), 'o', 'Color',colors_full(1,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time(h.C),   (yTop - offsets(2)*ySpan)*ones(nnz(h.C),  1), 'o', 'Color',colors_full(2,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time(h.SmI), (yTop - offsets(3)*ySpan)*ones(nnz(h.SmI),1), 'o', 'Color',colors_full(3,:), 'MarkerSize',4, 'LineWidth',1.0);

    % Event lines
    xStimOn  = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
                xline(stim_off,'--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    medRT = medianRT_condition.(gl);
    if ~isnan(medRT)
        xMRT = xline(medRT, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);
    else
        xMRT = gobjects(1);
    end

    xlim([1.4-1.5, 3.1-1.5]);
    grid on; box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title({plot_labels{expIdx}, sprintf('%d mice, %d sess., %d cells', c.nMice, c.nSess, c.nCells)});

    if expIdx == numel(experimental_groups)
        legend([hS.mainLine, hC.mainLine, hSmI.mainLine,  xStimOn, xMRT], ...
            {'I(S;R)', 'I(R;C)', 'Pure Stimulus [S−I]',  ...
             'Stim on/off', 'Median RT'}, 'Location',[0.83,0.41,0.26,0.25]);
    end
    if expIdx~=1
        yticklabels([]); ylabel([]);
    end
end

% -------- Null-hypothesis figure: one row per quantity, single-mouse lines --------
nG  = numel(experimental_groups);
nQn = numel(nullQuantities);
null_hyp = figure('Position',[100,100,300*nG,260*nQn],'Color','w');
tlN = tiledlayout(nQn, nG, 'Padding','compact','TileSpacing','compact');
allMice   = unique(vertcat(curves_full.mice), 'stable');
mouseCols = 0.75*lines(numel(allMice)) + 0.25;
inWin     = time >= 1.4-1.5 & time <= 3.1-1.5;

for r = 1:nQn
    k = nullQuantities{r}; q = find(strcmp(qKeys, k));
    assert(~isempty(q), 'nullQuantities entries must be ''S'', ''C'' or ''SmI''.');
    % common y-limits along the row (not rectified)
    v = [];
    for expIdx = 1:nG
        c = curves_full(expIdx);
        v = [v; reshape(c.(['mouse_' k])(:, inWin), [], 1); c.(['y_' k])(inWin)'; c.(['nullBand_' k])(:)]; %#ok<AGROW>
    end
    span = max(v) - min(v) + eps;
    ylr  = [min(v) - 0.05*span, max(v) + 0.20*span];

    for expIdx = 1:nG
        c = curves_full(expIdx); gl = c.gl;
        nexttile(tlN, (r-1)*nG + expIdx); hold on;
        nb = c.(['nullBand_' k]);
        hBand = patch([time(1) time(end) time(end) time(1)], [nb(1) nb(1) nb(2) nb(2)], [.6 .6 .6], ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
        mm = c.(['mouse_' k]);
        for a = 1:size(mm, 1)
            plot(time, mm(a,:), 'Color', mouseCols(strcmp(allMice, c.mice(a)), :), 'LineWidth', 0.8);
        end
        hM = plot(time, c.(['y_' k]), 'Color', colors_full(q,:), 'LineWidth', 2);
        prcLine = yline(nb(2), 'r', 'LineWidth', 1.5);
        yline(0, 'k', 'LineWidth', 1);
        hk = c.h.(k);
        plot(time(hk), (ylr(2) - 0.06*diff(ylr))*ones(nnz(hk), 1), 'o', 'Color', colors_full(q,:), 'MarkerSize', 4, 'LineWidth', 1.0);

        % Event lines
        xStimOn = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
                  xline(stim_off, '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
        medRT = medianRT_condition.(gl);
        if ~isnan(medRT)
            xMRT = xline(medRT, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);
        end

        xlim([1.4-1.5, 3.1-1.5]); ylim(ylr);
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
% Export
set(gcf,'Renderer','painters');
set(findall(gcf,'-property','FontName'),  'FontName',  'Arial');
set(findall(gcf,'-property','FontSize'),  'FontSize',  10);
set(findall(gcf,'-property','FontUnits'), 'FontUnits', 'points');
set(findall(gcf,'-property','Interpreter'),'Interpreter','none');

w = 20; h = 10;
set(gcf,'Units','centimeters','Position',[2 2 w h], ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPosition',[0 0 w h],'PaperPositionMode','manual');

plot_filename = [params.plotsPath, 'info_full_old_design', outSuffix];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

figure(null_hyp)
% Export
set(gcf,'Renderer','painters');
set(findall(gcf,'-property','FontName'),  'FontName',  'Arial');
set(findall(gcf,'-property','FontSize'),  'FontSize',  10);
set(findall(gcf,'-property','FontUnits'), 'FontUnits', 'points');
set(findall(gcf,'-property','Interpreter'),'Interpreter','none');

w = 24; h = 7*nQn + 2;
set(gcf,'Units','centimeters','Position',[2 2 w h], ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPosition',[0 0 w h],'PaperPositionMode','manual');

plot_filename = [params.plotsPath, 'info_full_nullhyp_old_design', outSuffix];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

%% -------- Bar plot: window-averaged information, one dot per mouse, LME with cells as samples --------
% bars = mean of mouse means +- SEM across mice (plot_window_bars opts.errorbar); dots = mouse means; label = LME intercept test
lmeTbl = table();
vals   = [];
for expIdx = 1:nG
    c = curves_full(expIdx);
    o = lmeOpts; o.labels = qNames; o.group = plot_labels{expIdx};
    [st, tb] = lme_intercept([c.win_S, c.win_C, c.win_SmI], c.aid, c.sid, o);
    curves_full(expIdx).lme = st;
    lmeTbl = [lmeTbl; tb]; %#ok<AGROW>
    vals = [vals; vertcat(st.mouseMean); reshape([st.ci], [], 1); [st.est]']; %#ok<AGROW>
end
vals = [vals(~isnan(vals)); 0];
spanB = max(vals) - min(vals) + eps;
ylB   = [min(vals) - 0.08*spanB, max(vals) + 0.30*spanB];
bar_fig = figure('Position',[100,100,260*nG,380],'Color','w');
tlB = tiledlayout(1, nG, 'Padding','compact','TileSpacing','compact');
for expIdx = 1:nG
    c  = curves_full(expIdx);
    ax = nexttile(tlB);
    bo = struct('colors', colors_full(1:3,:), 'labels', {{'I(S;R)', 'I(R;C)', 'I(S;R)−II'}}, 'allMice', allMice, ...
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
plot_filename = [params.plotsPath, 'info_window_bars_old_design', outSuffix];
print(bar_fig,'-dsvg',plot_filename);
exportgraphics(bar_fig,[plot_filename, '.png'],'Resolution',300);
exportgraphics(bar_fig,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

fprintf('\nLME on information averaged over %s, cells as samples: %s, %s df, %s-tailed\n', ...
    barWinLabel, lmeOpts.formula, lmeOpts.dfMethod, lmeOpts.tail);
disp(lmeTbl);
fprintf('Bar-plot window per mouse:\n');
disp(vertcat(curves_full.barWinTbl));
lmeCsv = fullfile(params.resultsPath, ['lme_window_info_old_design', outSuffix, '.csv']);
writetable(lmeTbl, lmeCsv);
fprintf('Saved %s\n', lmeCsv);

%% -------- Summary (stimulus window 0-1.5 s) --------
stimWin = time >= 0 & time < 1.5;
fprintf('\nOld design, stimulus window 0-1.5 s. Significant frames (of %d) after BH-FDR, %s weighting, %d levels\n', ...
    nnz(stimWin), hb.weighting, hb.levels);
fprintf('%-18s %-22s %5s %5s %6s %10s %12s %12s\n', 'condition', 'quantity', 'mice', 'sess', 'cells', ...
    'mean[bits]', 'hierarchical', 'threshold');
for expIdx = 1:numel(experimental_groups)
    c = curves_full(expIdx);
    for q = 1:3
        k = qKeys{q};
        if useHB
            s3 = sprintf('%d', nnz(c.(['h3_' k])(stimWin))); st = sprintf('%d', nnz(c.(['hthr_' k])(stimWin)));
        else
            s3 = '-'; st = '-';
        end
        fprintf('%-18s %-22s %5d %5d %6d %10.4f %12s %12s\n', plot_labels{expIdx}, qNames{q}, c.nMice, c.nSess, ...
            c.nCells, mean(c.(['y_' k])(stimWin)), s3, st);
    end
end
if ~useHB, fprintf('(hierarchical columns: run with stats_to_use = ''hierarchical'' or ''hier_threshold'')\n'); end

% Statistics for the response letter (no bootstrap samples)
statsFile = fullfile(params.resultsPath, ['hier_stats_info_old_design', outSuffix, '.mat']);
hbSettings = hb; hbSettings.stats_to_use = stats_to_use; hbSettings.nullFrames = nullFrames;
save(statsFile, 'curves_full', 'hbSettings', 'plot_labels', 'time');
fprintf('Saved %s\n', statsFile);

reducedNull = unique(reducedNull);
for k = 1:numel(reducedNull)
    warning(['%s: shuffled information missing in part of the null frames %d-%d; its bias was estimated ', ...
             'from the frames that have shuffles.'], reducedNull(k), nullFrames(1), nullFrames(end));
end

%% =================== Helpers ===================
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
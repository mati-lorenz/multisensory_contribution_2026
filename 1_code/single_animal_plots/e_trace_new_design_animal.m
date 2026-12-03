% Script to plot Fig. 6 (calcium traces, new experimental design) of 
% Zanchi et al. (2026) Multisensory contribution to texture discrimination 
% in head-fixed mice
%
% [ANIMAL] version: same analysis for each individual mouse (one figure per
% mouse) and with stats across animals instead of across cells. Edits tagged [ANIMAL].

clear all; close all; clc;

rng(0)
set(groot, 'defaultTextFontName', 'Arial');
set(groot, 'defaultAxesFontName', 'Arial');
set(groot, 'defaultLegendFontName', 'Arial');

[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = fullfile(locscript, '..'); 
params.dataPath     = fullfile(params.mainPath,"0_data","external");
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
% params.resultsPath  = fullfile(params.mainPath,'2_results');
params.resultsPath = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';

RESULTS_FILE = fullfile(params.resultsPath, 'new_design_results_revised.mat');   % d_analysis_new_design_patch_v2.m
load(RESULTS_FILE);
params.plotsPath = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\plots\';

%% Pooling info results across sessions
rng(0)
clear pooled_i_sr pooled_i_rc experimental_groups

pooled_i_sr = [];
pooled_i_rc = [];
pooled_ii = [];

pooled_calcium_traces = [];
pooledRTs = [];

time_axe = params.times; 
% experimental_groups = {'pre','expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
experimental_groups = {'expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot

% plot_labels = {'Pre-expert','Expert','Trim','Fan','Trim + fan','Trim + mmz'};
plot_labels =  {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};


for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    
    pooled_calcium_traces.(groupLabel).PSTH.S0 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S0Sh = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1Sh = [];
    animal_id.(groupLabel) = strings(0,1); % [ANIMAL] animal ID of each pooled cell
    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = []; rt_id.(groupLabel) = strings(0,1);   % RTs and mouse of each RT
    delays.(groupLabel) = []; delay_id.(groupLabel) = strings(0,1);           % delay (s) and mouse of each pooled session
end

n_shuffles = 35;
% pool information resulta within condition (pool neurons)
subjects = fieldnames(calcium_traces);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj =  fieldnames(calcium_traces.(subjLab));
    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        % if startsWith(sessLab, 'sess20240723')
        %     disp('hola')
        %     continue
        % end
        % if strcmp(sessLab, 'sess20240813_trim2')
        %         continue
        % end
        disp(datetime('now','TimeZone','local','Format','HH:mm:ss.SSS'))
        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            
            if sum(strcmp([experimental_groups{:}],expCondition)) > 0
                if strcmp(expCondition,'expertWithWhiskersfan')
                    expCondition = 'fan';
                end
                disp(expCondition)


                s0idx = calcium_traces.(subjLab).(sessLab).idx.S0;
                s1idx = calcium_traces.(subjLab).(sessLab).idx.S1;

                tmpPSTH_S0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S0 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0,tmpPSTH_S0);
                animal_id.(expCondition) = [animal_id.(expCondition); repmat(string(subjLab), size(tmpPSTH_S0,1), 1)]; % [ANIMAL]
                tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);

                
                tmpPSTH_S0Sh = zeros(size(tmpPSTH_S0,1), size(tmpPSTH_S0,2), n_shuffles);
                tmpPSTH_S1Sh = zeros(size(tmpPSTH_S1,1), size(tmpPSTH_S1,2), n_shuffles);
                all_indices = [squeeze(s0idx); squeeze(s1idx)];
                all_shuffled_indices = arrayfun(@(x) randperm(length(all_indices)), 1:n_shuffles, 'UniformOutput', false);
                dff0 = calcium_traces.(subjLab).(sessLab).dF_F0;
                
                for is =1:n_shuffles
                    all_shuffled = all_shuffled_indices{is}; %randperm(length(all_indices));
                    s0idxsh = all_shuffled(1:length(s0idx));
                    s1idxsh = all_shuffled(length(s0idx)+1:end);
                    tmpPSTH_S0Sh(:,:,is) = mean(dff0(:,:,s0idxsh),3);
                    tmpPSTH_S1Sh(:,:,is) = mean(dff0(:,:,s1idxsh),3);
                end

                pooled_calcium_traces.(expCondition).PSTH.S0Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0Sh,tmpPSTH_S0Sh);
                pooled_calcium_traces.(expCondition).PSTH.S1Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1Sh,tmpPSTH_S1Sh);

                % reaction times (s from trial start); sessions without RTs have mRT = [] and add nothing
                rt_s = sessInfo.(subjLab).(sessLab).mRT(:);
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition); rt_s];
                rt_id.(expCondition) = [rt_id.(expCondition); repmat(string(subjLab), numel(rt_s), 1)];
                % delay_ms, or 630 ms when absent (tools/session_delay_ms.m)
                delays.(expCondition)(end+1)   = session_delay_ms(sessInfo.(subjLab).(sessLab), subjLab, sessLab) / 1000;
                delay_id.(expCondition)(end+1) = string(subjLab);

                if params.remBaselineTrials
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaseline];
                else
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performance];
                end
                
            end
        end
    end
end

%% Plot Neural Results - Conditional PSTHs (Tight Layout + Shared Y-Axis + Clean Y-Labels)

% Parameters
maxDelay = max(cellfun(@(f) max([0, delays.(f)]), fieldnames(delays)));
xLimits  = [-.2, 1.5 + maxDelay + 1.5 + .1]; % seconds, up to the latest response-window offset
% stim_start_frame = floor(params.tFrames * 1.5 / params.trial_duration);
time_axe = params.times-1.5;
stats_to_use = 'permutation'; % either 'ttest' or 'permutation'

% Colors
color_S0   = [0.8 0.1 0.1];   % red
color_S1   = [0.1 0.2 0.9];   % blue
color_stim = [0.3 0.3 0.3];   % stimulus on/off, dashed        (same markers as the information plots)
color_resp = [0.3 0.3 0.3];   % response window on/off, dotted
color_rt   = [0.2 0.7 0.2];   % median RT, dashed green
lineWidth  = 2;

%% [ANIMAL] Units: one figure per mouse (individual animals) + one figure
% with stats across animals (rows = per-animal means over cells; t-test across animals)
units = [string(subjects(:))', "animals"];
stats_to_use_cells = stats_to_use;

for u = 1:numel(units) % ===== [ANIMAL] BEGIN unit loop =====
unit = units(u);
if unit == "animals"
    stats_to_use = 'ttest';   % random effects: n = animals
else
    stats_to_use = stats_to_use_cells;
    hasData = false;          % skip mice with no cells in the plotted conditions
    for expIdx = 1:numel(experimental_groups)
        gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
        hasData = hasData || any(animal_id.(gl) == unit);
    end
    if ~hasData, continue; end
end

% Figure and layout
figPSTH_andDiff = figure('Color', 'w', 'Position', [16,71,1227,600]);
t = tiledlayout(2, numel(experimental_groups), 'TileSpacing', 'compact', 'Padding', 'compact');

% Compute y-axis limits
ymin = inf; ymax = -inf;
yminDiff = inf; ymaxDiff = -inf;

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end

    S0 = pooled_calcium_traces.(groupLabel).PSTH.S0*100;
    S1 = pooled_calcium_traces.(groupLabel).PSTH.S1*100;
    diffTr = S1 - S0;

    tmpmeanAll = [mean(S0,1); mean(S1,1)];
    tmpDiffmean = mean(diffTr,1);

    ymin = min([ymin, min(tmpmeanAll(:))]);
    ymax = max([ymax, max(tmpmeanAll(:))]);

    yminDiff = min([yminDiff, min(tmpDiffmean(:))]);
    ymaxDiff = max([ymaxDiff, max(tmpDiffmean(:))]);
end

yRange     = [-4, 4];
yRangeDiff = [-4, 1 ];  % Fixed top

% Store axes for linking
axPSTH = gobjects(1, numel(experimental_groups));
axDiff = gobjects(1, numel(experimental_groups));

% Plotting
legH = [];   % legend handles, from the first panel with data
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end

    rt_u = pooledRTs_condition.(groupLabel);                          % [ANIMAL] this mouse's RTs, or all
    if unit ~= "animals", rt_u = rt_u(rt_id.(groupLabel) == unit); end
    medianRT = median(rt_u) - 1.5;                                    % s from stimulus onset; NaN if none

    % --- PSTH Panel ---
    axPSTH(expIdx) = nexttile(expIdx); hold on;
    S0 = pooled_calcium_traces.(groupLabel).PSTH.S0*100;
    S1 = pooled_calcium_traces.(groupLabel).PSTH.S1*100;
    S0Sh = pooled_calcium_traces.(groupLabel).PSTH.S0Sh*100;
    S1Sh = pooled_calcium_traces.(groupLabel).PSTH.S1Sh*100;
    % [ANIMAL] restrict to one mouse, or collapse to one row per animal
    aid  = animal_id.(groupLabel);
    S0   = applyUnit(S0,   aid, unit);  S1   = applyUnit(S1,   aid, unit);
    S0Sh = applyUnit(S0Sh, aid, unit);  S1Sh = applyUnit(S1Sh, aid, unit);
    if size(S0,1) < 2, axis off; continue; end
    if unit == "animals", zc = tinv(0.975, size(S0,1)-1); nLab = ' animals'; else, zc = 1.96; nLab = ' cells'; end
    mS0 = mean(S0,1); semS0 = std(S0)/sqrt(size(S0,1));
    mS1 = mean(S1,1); semS1 = std(S1)/sqrt(size(S1,1));
    % --- Difference Panel ---

% % %     MATIAS:
    diffTr = S1 - S0;
    diffSh = S1Sh  - S0Sh;
    mDiff = mean(diffTr,1); semDiff = std(diffTr)/sqrt(size(diffTr,1));

    meanDiffSh = squeeze(mean(diffSh,1)); % [ANIMAL] also needed for the null band when stats_to_use = 'ttest'
    switch stats_to_use
        case 'ttest'
            nTime = size(S0,2);
            p_diff = nan(1, nTime);
            
            for it = 1:nTime % [ANIMAL] was t: overwrote the tiledlayout handle used in title(t,...)
                [~, p] = ttest(S1(:,it), S0(:,it)); % two-tailed paired ttest
                p_diff(it) = p;
            end
        case 'signrank'
            nTime = size(S0,2);
            p_diff = nan(1, nTime);
            
            for t = 1:nTime
                [p] = signrank(S1(:,t), S0(:,t)); % two-tailed paired ttest
                p_diff(t) = p;
            end
        case 'permutation'
            meanDiffSh = squeeze(mean(diffSh,1));
            N_null   = numel(meanDiffSh(:));
            p_diff = 2*min([(sum(mDiff<meanDiffSh(:))+1)/(N_null + 1); (sum(mDiff>=meanDiffSh(:))+1)/(N_null + 1)]);
    end
% % % 

    % BH-FDR over response window only
    % mask = (time_axe >= 2.13) & (time_axe <= 3.63); MC commented out
    mask = (time_axe >= 0); 
    q_fdr = 0.05;
    h_diff = false(size(p_diff));
    [h_sig, ~] = bh_fdr(p_diff(mask), q_fdr, 'dep');
    h_diff(mask) = h_sig;
    sigPts = h_diff;

    h1 = shadedErrorBar(time_axe, mS0, zc*semS0, 'LineProps', {'Color', color_S0, 'LineWidth', lineWidth},'PatchSaturation',0.3);
    h2 = shadedErrorBar(time_axe, mS1, zc*semS1, 'LineProps', {'Color', color_S1, 'LineWidth', lineWidth},'PatchSaturation',0.3);
    plot(time_axe(sigPts), 3*ones(1,nnz(sigPts)), 'ko', 'MarkerSize',4, 'MarkerFaceColor','k');

    % stimulus on/off and median RT here; response window after linkaxes (resp_window_marks)
    x1 = xline(0,   '--', 'Color', color_stim, 'LineWidth', 1.5);
         xline(1.5, '--', 'Color', color_stim, 'LineWidth', 1.5);
    if isfinite(medianRT)
        xRT = xline(medianRT, '--', 'Color', color_rt, 'LineWidth', 1.5);
    else
        xRT = plot(NaN, NaN, '--', 'Color', color_rt, 'LineWidth', 1.5);   % no RT in this panel: legend entry only
    end
    yline(0, 'k--');

    xlabel('Time [s]');
    if expIdx == 1
        ylabel('\DeltaF/F_0  [%]');
    else
        set(gca, 'YTickLabel', []);
    end
    title([plot_labels{expIdx}, ', ', num2str(size(S0,1)), nLab]);
    xlim(xLimits); %ylim(yRange);
    set(gca, 'FontSize', 11); box off;

    if isempty(legH), legH = [h1.mainLine, h2.mainLine, x1, xRT]; legAx = axPSTH(expIdx); end

    % --- Difference Panel ---
    axDiff(expIdx) = nexttile(expIdx + numel(experimental_groups)); hold on;

    plot(time_axe, mDiff, 'Color', 'k', 'LineWidth', lineWidth)
    % shadedErrorBar(time_axe, mDiff, 1.96*semDiff, 'LineProps', {'Color', 'k', 'LineWidth', lineWidth}, 'PatchSaturation', 0.5);

    f = [1 2 3 4];
    prc2_5 = prctile(meanDiffSh(:),2.5);
    prc97_5 = prctile(meanDiffSh(:),97.5);
    v = [time_axe(1) prc2_5; time_axe(end) prc2_5; time_axe(end) prc97_5; time_axe(1) prc97_5];
    patch('Faces',f,'Vertices',v,'FaceColor',[25, 204, 22]/255,'FaceAlpha',0.2)


    plot(time_axe(sigPts), ones(1, sum(sigPts)), 'ko', ...
        'MarkerSize', 4, 'MarkerFaceColor', 'k');

    xline(0,   '--', 'Color', color_stim, 'LineWidth', 1.5);
    xline(1.5, '--', 'Color', color_stim, 'LineWidth', 1.5);
    if isfinite(medianRT), xline(medianRT, '--', 'Color', color_rt, 'LineWidth', 1.5); end
    yline(0, 'k--');

    xlabel('Time [s]');
    if expIdx == 1
        ylabel('Go - No-go [%]');
    else
        set(gca, 'YTickLabel', []);
    end
    title(['\DeltaF/F_0 diff, ', num2str(size(S1,1)), nLab]);
    xlim(xLimits); %ylim(yRangeDiff);
    set(gca, 'FontSize', 11); box off;
end

% Link axes across each row
linkaxes(axPSTH(isgraphics(axPSTH)), 'y');
linkaxes(axDiff(isgraphics(axDiff)), 'y');

% Response-window onset/offset, once the y-limits are final: lines if the sessions in the panel share a delay,
% shaded bands over the range of delays otherwise. Same marks as the information plots.
legResp = [];
for expIdx = 1:numel(experimental_groups)
    if ~isgraphics(axDiff(expIdx)), continue; end                     % panel skipped (fewer than 2 rows)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end
    d_u = delays.(groupLabel);
    if unit ~= "animals", d_u = d_u(delay_id.(groupLabel) == unit); end
    hResp = resp_window_marks(axPSTH(expIdx), 1.5, d_u, color_resp, ':');
            resp_window_marks(axDiff(expIdx), 1.5, d_u, color_resp, ':');
    if isempty(legResp), legResp = hResp; end
end
if ~isempty(legH)
    legend(legAx, [legH(1:3), legResp, legH(4)], 'No-go', 'Go', 'Stim. on/off', ...
        'Resp. window on/off (band: range of delays)', 'Median RT', 'Location', 'best', 'FontSize', 9);
end

% Overall title
title(t, ['Conditional PSTHs and Differences, ', char(unit)], 'FontSize', 16, 'FontWeight', 'bold', 'Interpreter', 'none'); % [ANIMAL]
set(gcf, 'Renderer', 'painters');
plot_filename = [params.plotsPath, 'traces_new_design_', char(unit)];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

% Plot activity differences raster
if unit ~= "animals" && any(animal_id.expertWithWhiskers == unit) % [ANIMAL] raster per mouse only
plot_filename = [params.plotsPath, 'go_nogo_activity_raster_new_design_', char(unit)];
mRT = median(pooledRTs_condition.expertWithWhiskers(rt_id.expertWithWhiskers == unit)) - 1.5;   % this mouse; NaN if no RTs

figure('Position',[2654,15,306,420]); 
single_cell_diff = (pooled_calcium_traces.expertWithWhiskers.PSTH.S1-pooled_calcium_traces.expertWithWhiskers.PSTH.S0)*100;
single_cell_diff = applyUnit(single_cell_diff, animal_id.expertWithWhiskers, unit); % [ANIMAL]
[val,idxs] = max(abs(single_cell_diff),[],2);
rows = (1:size(single_cell_diff,1))';
linIdx = sub2ind(size(single_cell_diff), rows, idxs);

vals_nonabs = single_cell_diff(linIdx);
[~,sort_idxs] = sort(vals_nonabs);

imagesc(time_axe,1:size(single_cell_diff,1),single_cell_diff(sort_idxs,:))
cmap = minmax_colormap_br();
colormap(cmap)
c=colorbar();
c.Label.String = 'Go - nogo activity';
clim([-50,50])
xline(0, '--k', 'LineWidth', 1); xline(1.5, '--k', 'LineWidth', 1);         % stimulus on/off
resp_window_marks(gca, 1.5, delays.expertWithWhiskers(delay_id.expertWithWhiskers == unit), 'k', ':');                       % response window on/off
uistack(findobj(gca, 'Type', 'patch'), 'top');                             % bands (if any) above the image
if isfinite(mRT), xline(mRT, '--', 'Color', color_rt, 'LineWidth', 1.5); end  % median RT
xlabel('time [s]')
ylabel('cells')
xlim(xLimits);

title(['Expert with whiskers go - no-go raster, ', char(unit)], 'Interpreter', 'none')
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');
end % [ANIMAL] raster

end % ===== [ANIMAL] END unit loop =====

%% =================== [ANIMAL] Helpers ===================
function X = applyUnit(X, aid, unit)
% X   : [rows x ...] array pooled across sessions (cells x time [x shuffles])
% aid : [rows x 1] string, animal ID of each row of X
% unit: "animals" -> one row per animal (mean over that animal's cells)
%       <subjLab> -> only that animal's cells
if isempty(X), return; end
sz = size(X);
if unit == "animals"
    G = findgroups(aid);
    sz(1) = max(G);
    Y = zeros(sz, 'like', X);
    for k = 1:max(G)
        Y(k,:) = mean(X(G==k,:), 1);   % trailing dims linearized (N-D safe)
    end
    X = Y;
else
    sel = (aid == unit);
    X = reshape(X(sel,:), [nnz(sel), sz(2:end)]);
end
end

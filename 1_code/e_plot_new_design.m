% Script to plot Fig. 7 (information profiles, new experimental design) of 
% Zanchi et al. (2026) Multisensory contribution to texture discrimination 
% in head-fixed mice
%
% ------------------------------------------------------------
% Assumes variables like i_sr, i_rc, ii, sessInfo, 
% params.* are present in the loaded results file.
% ------------------------------------------------------------

clearvars; close all; clc;

%% -------------------- Config --------------------
rng(0)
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
    BP_condition, pooledRTs_condition] = ...
    initPools(experimental_groups, info_win);
delay_condition = struct();   % delays (s) of the pooled sessions, for the response-window marks
for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
    delay_condition.(gl) = [];
end

subjects = fieldnames(i_sr);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj = fieldnames(i_sr.(subjLab));

    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        % if startsWith(sessLab,'sess20240723'); continue; end
        % if strcmp(sessLab,'sess20240813_trim2'); continue; end
        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            % Map alias
            if strcmp(expCondition,'expertWithWhiskersfan'), expCondition = 'fan'; end

            % Only pool if in experimental_groups
            if any(strcmp([experimental_groups{:}], expCondition))
                % --- Append metrics
                [pooled_i_sr, pooled_i_rc, pooled_ii] = ...
                    addSessionToPools( ...
                    subjLab, sessLab, expCondition, ...
                    i_sr, i_rc, ii, info_win, ...
                    pooled_i_sr, pooled_i_rc, pooled_ii);
                        
                % sessions without reaction times have mRT = [] and add nothing to the median RT
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition);  sessInfo.(subjLab).(sessLab).mRT(:)];
                % delay_ms, or 630 ms when absent (tools/session_delay_ms.m)
                delay_condition.(expCondition)(end+1) = session_delay_ms(sessInfo.(subjLab).(sessLab), subjLab, sessLab) / 1000;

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

plotAllInfoPanelsFull( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, ...
    stim_on-1.5, stim_off-1.5, resp_on-1.5, resp_off-1.5, pooledRTs_condition, params, delay_condition)

%% =================== Helpers ===================
function [pooled_i_sr, pooled_i_rc, pooled_ii, ...
    BP_condition, pooledRTs_condition] = ...
    initPools(experimental_groups, info_win)

pooled_i_sr = struct(); pooled_i_rc = struct(); pooled_ii = struct();
BP_condition = struct(); pooledRTs_condition = struct();

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx};
    if iscell(gl); gl = gl{1}; end

    pooled_i_sr.(gl) = [];
    pooled_i_rc.(gl) = [];
    pooled_ii.(gl)   = [];

    % replicate nested structure of info_win

    BP_condition.(gl) = [];
    pooledRTs_condition.(gl) = [];
end
end

function [pooled_i_sr, pooled_i_rc, pooled_ii] = ...
    addSessionToPools(subjLab, sessLab, expCondition, ...
    i_sr, i_rc, ii, info_win, ...
    pooled_i_sr, pooled_i_rc, pooled_ii)

pooled_i_sr.(expCondition) = cat(1, pooled_i_sr.(expCondition), i_sr.(subjLab).(sessLab));
pooled_i_rc.(expCondition) = cat(1, pooled_i_rc.(expCondition), i_rc.(subjLab).(sessLab));
pooled_ii.(expCondition)   = cat(1, pooled_ii.(expCondition),   ii.(subjLab).(sessLab));
end

function plotAllInfoPanelsFull( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, ...
    stim_on, stim_off, resp_on, resp_off, pooled_rt, params, delays)
% resp_on/resp_off are not used for the marks: response window = stim_off + delay of each session (+1.5 s)
maxDelay = max(cellfun(@(f) max([0, delays.(f)]), fieldnames(delays)));

stats_to_use = 'permutation'; % either 'ttest' or 'permutation'

% Colors: [I(S;R); I(R;C); Pure Stimulus (S-I); Pure Choice (C-I)]
colors = [0.20, 0.45, 0.80;   % I(S;R)   - dark blue
          0.80, 0.20, 0.20;   % I(R;C)   - dark red
          0.35, 0.70, 0.90;   % S-I      - light blue
          0.90, 0.60, 0.00];  % C-I      - orange

time_axe = time_axe - 1.5;
all_profiles = figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

null_hyp = figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

idxAtOrAfter     = @(t) max(1, min(numel(time_axe), find(time_axe >= t, 1, 'first')));
stim_start_frame = idxAtOrAfter(stim_on);
start_bl = 16;

% -------- Pre-pass --------
curves     = struct();
global_min = +inf;
global_max = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
    medianRT_condition.(gl) = median(pooled_rt.(gl));

    % Means over cells (dim 1), real data (dim 3, index 1)
    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1),1));
    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1),1));
    inter_mean  = squeeze(mean(pooled_ii.(gl)(:,:,1),1));

    % SEMs over cells
    nS = max(1, size(pooled_i_sr.(gl),1));
    nC = max(1, size(pooled_i_rc.(gl),1));
    nI = max(1, size(pooled_ii.(gl), 1));
    stim_sem   = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS); % already multuplying SEM by 1.96
    
    % Pure (difference) curves
    y_SmI   = stim_mean   - inter_mean;

    % Shuffle null distributions (pre-stim window, all shuffles)
    % --- for raw I(S;R) and I(R;C)
    y_Ssh = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end), 1);
    y_Csh = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,2:end), 1);
    y_SmIsh = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end) - ...
        pooled_ii.(gl) (:,start_bl:stim_start_frame,2:end), 1);

    stim_mean   = stim_mean   - mean(y_Ssh(:));
    choice_mean = choice_mean - mean(y_Csh(:));
    y_SmI = y_SmI - mean(y_SmIsh(:));

    % Full info across cells
    stim_cells = squeeze(pooled_i_sr.(gl)(:,:,1)) - mean(y_Ssh(:));
    choice_cells = squeeze(pooled_i_rc.(gl)(:,:,1)) - mean(y_Csh(:));
    SmI_cells = squeeze((pooled_i_sr.(gl)(:,:,1)-pooled_ii.(gl)(:,:,1))) - mean(y_SmIsh(:));

    % SEM
    stim_sem = squeeze(std(stim_cells) / sqrt(nS));
    choice_sem = squeeze(std(choice_cells) / sqrt(nC));
    sem_SmI = squeeze(std(SmI_cells,[],1) / sqrt(nI));

    % Store
    curves(expIdx).gl        = gl;
    curves(expIdx).y_S       = stim_mean;
    curves(expIdx).y_C       = choice_mean;
    curves(expIdx).sem_S     = stim_sem;
    curves(expIdx).sem_C     = choice_sem;
    curves(expIdx).cells_S     = stim_cells;
    curves(expIdx).cells_C     = choice_cells;
    curves(expIdx).y_SmI     = y_SmI;
    curves(expIdx).sem_SmI   = sem_SmI;
    curves(expIdx).cells_SmI   = SmI_cells;
    curves(expIdx).null_S    = y_Ssh(:);
    curves(expIdx).null_C    = y_Csh(:);
    curves(expIdx).null_SmI  = y_SmIsh(:);

    % Global y range across all four curves + SEM bands
    all_lo = [stim_mean - stim_sem; choice_mean - choice_sem; ...
              y_SmI - sem_SmI];
    all_hi = [stim_mean + stim_sem; choice_mean + choice_sem; ...
              y_SmI + sem_SmI];
    global_min = min(global_min, min(all_lo, [],"all"));
    global_max = max(global_max, max(all_hi, [],"all"));
end

pad        = 0.06 * (global_max - global_min + eps);
common_ylim = [global_min - pad, global_max + pad];

% -------- Plot --------
for expIdx = 1:numel(experimental_groups)
    gl = curves(expIdx).gl;

    % mkEB = @(y, sem) [sem(:)'; min(sem(:)', y(:)')];  % upper=sem, lower=clamped to not go below 0

    % Compute upper / lower CI bounds 
    curves(expIdx).ciUp_SmI = curves(expIdx).y_SmI + 1.96*curves(expIdx).sem_SmI;
    curves(expIdx).ciUp_S = curves(expIdx).y_S + 1.96*curves(expIdx).sem_S;
    curves(expIdx).ciUp_C = curves(expIdx).y_C + 1.96*curves(expIdx).sem_C;

    curves(expIdx).ciLow_SmI = curves(expIdx).y_SmI - 1.96*curves(expIdx).sem_SmI;
    curves(expIdx).ciLow_S = curves(expIdx).y_S - 1.96*curves(expIdx).sem_S;
    curves(expIdx).ciLow_C = curves(expIdx).y_C - 1.96*curves(expIdx).sem_C;

    % Setting zero boundaries before plotting
    curves(expIdx).y_SmI(curves(expIdx).y_SmI < 0) = 0;
    curves(expIdx).y_S(curves(expIdx).y_S < 0) = 0;
    curves(expIdx).y_C(curves(expIdx).y_C < 0) = 0;

    curves(expIdx).ciUp_SmI(curves(expIdx).ciUp_SmI < 0) = 0;
    curves(expIdx).ciUp_S(curves(expIdx).ciUp_S < 0) = 0;
    curves(expIdx).ciUp_C(curves(expIdx).ciUp_C < 0) = 0;

    curves(expIdx).ciLow_SmI(curves(expIdx).ciLow_SmI < 0) = 0;
    curves(expIdx).ciLow_S(curves(expIdx).ciLow_S < 0) = 0;
    curves(expIdx).ciLow_C(curves(expIdx).ciLow_C < 0) = 0;

    % Make CI relative to mean again
    curves(expIdx).ciUp_SmI = curves(expIdx).ciUp_SmI - curves(expIdx).y_SmI;
    curves(expIdx).ciUp_S = curves(expIdx).ciUp_S - curves(expIdx).y_S;
    curves(expIdx).ciUp_C = curves(expIdx).ciUp_C - curves(expIdx).y_C;

    curves(expIdx).ciLow_SmI = -(curves(expIdx).ciLow_SmI - curves(expIdx).y_SmI);
    curves(expIdx).ciLow_S = -(curves(expIdx).ciLow_S - curves(expIdx).y_S);
    curves(expIdx).ciLow_C = -(curves(expIdx).ciLow_C - curves(expIdx).y_C);

    % --- One-tailed p-values

    switch stats_to_use
        case 'ttest'
            [~,p_S]=ttest(curves(expIdx).cells_S,0,"Tail","right");
            [~,p_C]=ttest(curves(expIdx).cells_C,0,"Tail","right");
            [~,p_SmI]=ttest(curves(expIdx).cells_SmI,0,"Tail","right");
        case 'permutation'
            % Readding the mean shuff null to the baseline to compute pvalues, 
            % since it was subtracted to compute the mean profiles
            meanSh_S = curves(expIdx).null_S;
            N_null   = numel(meanSh_S(:));
            p_S = (sum(curves(expIdx).y_S+mean(meanSh_S)<meanSh_S(:))+1)/(N_null + 1);
            
            meanSh_C = curves(expIdx).null_C;
            N_null   = numel(meanSh_C(:));
            p_C = (sum(curves(expIdx).y_C+mean(meanSh_C)<meanSh_C(:))+1)/(N_null + 1);

            meanSh_SmI = curves(expIdx).null_SmI;
            N_null   = numel(meanSh_SmI(:));
            p_SmI = (sum(curves(expIdx).y_SmI+mean(meanSh_SmI)<meanSh_SmI(:))+1)/(N_null + 1);
    end
    % --- BH-FDR (post-stimulus window only)
    mask = time_axe >= 0;
    q    = 0.05; % false discovery rate

    h_S   = false(size(p_S));
    h_C   = false(size(p_C));
    h_SmI = false(size(p_SmI));
    
    [hs, ~] = bh_fdr(p_S(mask),   q, 'dep');
    [hc,  ~] = bh_fdr(p_C(mask),   q, 'dep');
    [hsi, ~] = bh_fdr(p_SmI(mask), q, 'dep');

    h_S(mask)   = hs;
    h_C(mask)   = hc;
    h_SmI(mask) = hsi;
    % h_SmI(h_S==0)=0;

    % Plot all info profiles
    % --- Significance markers (staggered vertically near top)
    figure(all_profiles)
    nexttile; hold on;
    hSmI = shadedErrorBar(time_axe, curves(expIdx).y_SmI,[curves(expIdx).ciUp_SmI;curves(expIdx).ciLow_SmI], 'LineProps', {'Color',colors(3,:),'LineWidth',1.5},   'PatchSaturation',0.3);
    hS   = shadedErrorBar(time_axe, curves(expIdx).y_S,[curves(expIdx).ciUp_S;curves(expIdx).ciLow_S], 'LineProps',   {'Color',colors(1,:),'LineWidth',1.5},   'PatchSaturation',0.3);
    hC   = shadedErrorBar(time_axe, curves(expIdx).y_C,[curves(expIdx).ciUp_C;curves(expIdx).ciLow_C], 'LineProps',   {'Color',colors(2,:),'LineWidth',1.5},   'PatchSaturation',0.3);

    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    plot(time_axe(h_S),   (yTop - offsets(1)*ySpan) * ones(nnz(h_S),  1), 'o', 'Color', colors(1,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time_axe(h_C),   (yTop - offsets(2)*ySpan) * ones(nnz(h_C),  1), 'o', 'Color', colors(2,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time_axe(h_SmI), (yTop - offsets(3)*ySpan) * ones(nnz(h_SmI),1), 'o', 'Color', colors(3,:), 'MarkerSize',4, 'LineWidth',1.0);
    % plot(time_axe(h_CmI), (yTop - offsets(4)*ySpan) * ones(nnz(h_CmI),1), 'o', 'Color', colors(4,:), 'MarkerSize',4, 'LineWidth',1.0);

    % --- Event lines
    xStimOn  = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
                xline(stim_off,'--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    % response window on/off: lines, or bands over the range of delays (tools/resp_window_marks.m)
    xRespOn  = resp_window_marks(gca, stim_off, delays.(gl), [.3 .3 .3], ':');
    if isfinite(medianRT_condition.(gl))
        xMRT = xline(medianRT_condition.(gl) - 1.5, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);
    else
        xMRT = plot(NaN, NaN, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);   % no RT: legend entry only
    end

    xlim([stim_on - 0.1, stim_off + maxDelay + 1.5 + 0.1]);
    box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title(plot_labels{expIdx});

    % --- Legend on first panel only
    if expIdx == numel(experimental_groups)
        legend([hS.mainLine, hC.mainLine, hSmI.mainLine, xStimOn, xRespOn, xMRT], ...
            {'I(S;R)', 'I(R;C)', 'Pure Stimulus [I(S;R)−II]',  ...
             'Stim on/off', 'Resp on/off (band: range of delays)', 'Median RT'}, ...
            'Location',[0.83,0.41,0.26,0.25]);
    else
    end
    if expIdx==1
    else
        yticklabels([]); ylabel([]);
    end

    % Plot null hypothesis
    % --- Significance markers (staggered vertically near top)
    figure(null_hyp)
    nexttile; hold on;
    hS   = plot(time_axe, curves(expIdx).y_S, 'color',colors(1,:), 'LineWidth',2);

    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    plot(time_axe(h_S),   (yTop - offsets(1)*ySpan) * ones(nnz(h_S),  1), 'o', 'Color', colors(1,:), 'MarkerSize',4, 'LineWidth',1.0);
    % plot(time_axe(h_CmI), (yTop - offsets(4)*ySpan) * ones(nnz(h_CmI),1), 'o', 'Color', colors(4,:), 'MarkerSize',4, 'LineWidth',1.0);

    prcLine = yline(prctile(meanSh_S(:),95)-mean(meanSh_S(:)),'r','LineWidth',2);
    yline(0,'k','LineWidth',1)

    % --- Event lines
    xStimOn  = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
                xline(stim_off,'--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    % response window on/off: lines, or bands over the range of delays (tools/resp_window_marks.m)
    xRespOn  = resp_window_marks(gca, stim_off, delays.(gl), [.3 .3 .3], ':');
    if isfinite(medianRT_condition.(gl))
        xMRT = xline(medianRT_condition.(gl) - 1.5, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);
    else
        xMRT = plot(NaN, NaN, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);   % no RT: legend entry only
    end

    xlim([stim_on - 0.1, stim_off + maxDelay + 1.5 + 0.1]);
    box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title(plot_labels{expIdx});

    % --- Legend on first panel only
    if expIdx == numel(experimental_groups)
        legend([hS, prcLine, xStimOn, xRespOn, xMRT], ...
            {'I(S;R)', '95th null percentile', 'Stim on/off', 'Resp on/off (band: range of delays)', 'Median RT'}, ...
            'Location',[0.83,0.41,0.26,0.25]);
    else
    end
    if expIdx==1
    else
        yticklabels([]); ylabel([]);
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

plot_filename = [params.plotsPath, 'info_full_new_design'];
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

w = 20; h = 10;
set(gcf,'Units','centimeters','Position',[2 2 w h], ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPosition',[0 0 w h],'PaperPositionMode','manual');

plot_filename = [params.plotsPath, 'info_full_nullhyp_new_design'];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

end



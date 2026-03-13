% Zanchi analysis – cleaned plotting script
% ------------------------------------------------------------
% Assumes variables like i_sr, i_rc, ii, info_win, sessInfo, calcium_traces,
% params.* are present in the loaded results file.
% ------------------------------------------------------------

% clearvars; close all; clc;

%% -------------------- Config --------------------
[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = 'C:\Users\User\Documents\GitHub\multisensory_contribution_2026\'; 
tmp_mainPath = params.mainPath;
params.dataPath     = fullfile(params.mainPath,"0_data","external");
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
params.resultsPath  = fullfile('C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results');

RESULTS_FILE = fullfile(params.resultsPath, 'new_design_results.mat');
load(RESULTS_FILE);
params.mainPath     = tmp_mainPath; 
params.plotsPath  = fullfile(params.mainPath,'3_plots\');

if ~exist(params.plotsPath,'dir')
    mkdir(params.plotsPath)
end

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
threshold_percentile = 99.9;
n_shuffles           = 50;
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
[pooled_i_sr, pooled_i_rc, pooled_ii, pooled_info_win, ...
    i_sr_session, i_rc_session, ii_session, info_win_session, ...
    pooled_calcium_traces, BP_condition, pooledRTs_condition] = ...
    initPools(experimental_groups, info_win);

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
                [pooled_i_sr, pooled_i_rc, pooled_ii, pooled_info_win, ...
                    i_sr_session, i_rc_session, ii_session, info_win_session] = ...
                    addSessionToPools( ...
                    subjLab, sessLab, expCondition, ...
                    i_sr, i_rc, ii, info_win, ...
                    pooled_i_sr, pooled_i_rc, pooled_ii, pooled_info_win, ...
                    i_sr_session, i_rc_session, ii_session, info_win_session );

                % --- PSTHs (with optional artifact rejection on special session)
                s0idx = calcium_traces.(subjLab).(sessLab).idx.S0;
                s1idx = calcium_traces.(subjLab).(sessLab).idx.S1;

                % if strcmp(sessLab,'sess20240813_trim2')
                %     % flatten trials, keep best trace(s), then average PSTHs
                %     traces = reshape( ...
                %         calcium_traces.(subjLab).(sessLab).dF_F0, ...
                %         size(calcium_traces.(subjLab).(sessLab).dF_F0,1), [] );
                %     [keepBest, ~, ~] = keep_best_traces(traces, 0); % keep top 1
                %     tmpS0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(keepBest,:,s0idx),3);
                %     tmpS1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(keepBest,:,s1idx),3);
                % else
                %     tmpS0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                %     tmpS1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                % end
                tmpS0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                tmpS1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);

                pooled_calcium_traces.(expCondition).PSTH.S0 = ...
                    cat(1, pooled_calcium_traces.(expCondition).PSTH.S0, tmpS0);
                pooled_calcium_traces.(expCondition).PSTH.S1 = ...
                    cat(1, pooled_calcium_traces.(expCondition).PSTH.S1, tmpS1);

                % Placeholders for shuffled PSTHs (you had code scaffolded)
                n_cells_here = size(tmpS0,1);
                n_time_here  = size(tmpS0,2);
                pooled_calcium_traces.(expCondition).PSTH.S0Sh = ...
                    cat(1, pooled_calcium_traces.(expCondition).PSTH.S0Sh, zeros(n_cells_here, n_time_here, n_shuffles));
                pooled_calcium_traces.(expCondition).PSTH.S1Sh = ...
                    cat(1, pooled_calcium_traces.(expCondition).PSTH.S1Sh, zeros(n_cells_here, n_time_here, n_shuffles));

                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition);  sessInfo.(subjLab).(sessLab).mRT(:)];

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
% plotInfoPanels( ...
%     experimental_groups, plot_labels, ...
%     pooled_i_sr, pooled_i_rc, BP_condition, ...
%     time_axe, threshold_percentile, xLimits, yLimits, ...
%     stim_on, stim_off, resp_on, resp_off);
%
% % Intersection information over time: II(S;R;C)
% plotIntersectionPanels( ...
%     experimental_groups, plot_labels, ...
%     pooled_ii, BP_condition, params.times, threshold_percentile, ...
%     [0,6]);

% Combined panel: I(S;R), I(R;C), II
% plotAllInfoPanels( ...
%     experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
%     plot_labels, time_axe, threshold_percentile, ...
%     stim_on, stim_off, resp_on, resp_off);

% plotAllInfoPanelspure( ...
%     experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
%     plot_labels, time_axe, threshold_percentile, ...
%     stim_on-1.5, stim_off-1.5, resp_on-1.5, resp_off-1.5, pooledRTs_condition);

plotAllInfoPanelsFull( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, threshold_percentile, ...
    stim_on-1.5, stim_off-1.5, resp_on-1.5, resp_off-1.5, pooledRTs_condition, params)

%% =================== Helpers ===================
%% =================== Helpers ===================
function [pooled_i_sr, pooled_i_rc, pooled_ii, pooled_info_win, ...
    i_sr_session, i_rc_session, ii_session, info_win_session, ...
    pooled_calcium_traces, BP_condition, pooledRTs_condition] = ...
    initPools(experimental_groups, info_win)

pooled_i_sr = struct(); pooled_i_rc = struct(); pooled_ii = struct();
pooled_info_win = struct(); i_sr_session = struct(); i_rc_session = struct();
ii_session = struct(); info_win_session = struct();
pooled_calcium_traces = struct(); BP_condition = struct(); pooledRTs_condition = struct();

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx};
    if iscell(gl); gl = gl{1}; end

    pooled_i_sr.(gl) = [];
    pooled_i_rc.(gl) = [];
    pooled_ii.(gl)   = [];

    % replicate nested structure of info_win
    fn1s = fieldnames(info_win);
    for k1 = 1:numel(fn1s)
        f1 = fn1s{k1};
        fn2s = fieldnames(info_win.(f1));
        for k2 = 1:numel(fn2s)
            f2 = fn2s{k2};
            pooled_info_win.(f1).(f2).(gl) = [];
            info_win_session.(f1).(f2).(gl) = [];
        end
    end

    i_sr_session.(gl) = [];
    i_rc_session.(gl) = [];
    ii_session.(gl)   = [];

    pooled_calcium_traces.(gl).PSTH.S0   = [];
    pooled_calcium_traces.(gl).PSTH.S1   = [];
    pooled_calcium_traces.(gl).PSTH.S0Sh = [];
    pooled_calcium_traces.(gl).PSTH.S1Sh = [];

    BP_condition.(gl) = [];
    pooledRTs_condition.(gl) = [];
end
end

function [pooled_i_sr, pooled_i_rc, pooled_ii, pooled_info_win, ...
    i_sr_session, i_rc_session, ii_session, info_win_session] = ...
    addSessionToPools(subjLab, sessLab, expCondition, ...
    i_sr, i_rc, ii, info_win, ...
    pooled_i_sr, pooled_i_rc, pooled_ii, pooled_info_win, ...
    i_sr_session, i_rc_session, ii_session, info_win_session)

pooled_i_sr.(expCondition) = cat(1, pooled_i_sr.(expCondition), i_sr.(subjLab).(sessLab));
pooled_i_rc.(expCondition) = cat(1, pooled_i_rc.(expCondition), i_rc.(subjLab).(sessLab));
pooled_ii.(expCondition)   = cat(1, pooled_ii.(expCondition),   ii.(subjLab).(sessLab));

fn1s = fieldnames(info_win);
for k1 = 1:numel(fn1s)
    f1 = fn1s{k1};
    fn2s = fieldnames(info_win.(f1));
    for k2 = 1:numel(fn2s)
        f2 = fn2s{k2};
        pooled_info_win.(f1).(f2).(expCondition) = cat(1, ...
            pooled_info_win.(f1).(f2).(expCondition), ...
            info_win.(f1).(f2).(subjLab).(sessLab));
    end
end

i_sr_session.(expCondition) = cat(1, i_sr_session.(expCondition), mean(i_sr.(subjLab).(sessLab), 1));
i_rc_session.(expCondition) = cat(1, i_rc_session.(expCondition), mean(i_rc.(subjLab).(sessLab), 1));
ii_session.(expCondition)   = cat(1, ii_session.(expCondition),   mean(ii.(subjLab).(sessLab), 1));

fn1s = fieldnames(info_win);
for k1 = 1:numel(fn1s)
    f1 = fn1s{k1};
    fn2s = fieldnames(info_win.(f1));
    for k2 = 1:numel(fn2s)
        f2 = fn2s{k2};
        info_win_session.(f1).(f2).(expCondition) = cat(1, ...
            info_win_session.(f1).(f2).(expCondition), ...
            mean(info_win.(f1).(f2).(subjLab).(sessLab)));
    end
end
end

function plotAllInfoPanels(experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, threshold_percentile, ...
    stim_on, stim_off, resp_on, resp_off, params)

colors = [0.35,0.70,0.90; 0.90,0.60,0.0; 0.56,0.0,1.0]; % stim/choice/intersection

figure('Position',[100,100,300*numel(experimental_groups),400],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

% Shift time axis ONCE, outside the loop
time_axe = time_axe - 1.5;

idxAtOrAfter     = @(t) max(1, min(numel(time_axe), find(time_axe >= t, 1, 'first')));
stim_start_frame = idxAtOrAfter(stim_on);
start_bl = 16;

% -------- Pre-pass: compute curves & global y-limits --------
curves     = struct();
global_min = +inf;
global_max = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end

    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1),1));
    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1),1));
    inter_mean  = squeeze(mean(pooled_ii.(gl)(:,:,1),1));

    stim_bl   = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,1),'all');
    choice_bl = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,1),'all');
    inter_bl  = mean(pooled_ii.(gl)(:,start_bl:stim_start_frame,1),'all');

    stim_mean   = stim_mean   - stim_bl;
    choice_mean = choice_mean - choice_bl;
    inter_mean  = inter_mean  - inter_bl;

    nS = max(1, size(pooled_i_sr.(gl),1));
    nC = max(1, size(pooled_i_rc.(gl),1));
    nI = max(1, size(pooled_ii.(gl),1));
    stim_sem   = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS);
    choice_sem = squeeze(std(pooled_i_rc.(gl)(:,:,1),[],1)) / sqrt(nC);
    inter_sem  = squeeze(std(pooled_ii.(gl)(:,:,1),[],1))   / sqrt(nI);

    null_stim = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end),1) - stim_bl;

    curves(expIdx).gl          = gl;
    curves(expIdx).stim_mean   = stim_mean;
    curves(expIdx).choice_mean = choice_mean;
    curves(expIdx).inter_mean  = inter_mean;
    curves(expIdx).stim_sem    = stim_sem;
    curves(expIdx).choice_sem  = choice_sem;
    curves(expIdx).inter_sem   = inter_sem;
    curves(expIdx).null_stim   = null_stim(:);

    global_min = min(global_min, min([stim_mean-stim_sem, choice_mean-choice_sem, inter_mean-inter_sem]));
    global_max = max(global_max, max([stim_mean+stim_sem, choice_mean+choice_sem, inter_mean+inter_sem]));
end

if ~isfinite(global_min) || ~isfinite(global_max) || global_min >= global_max
    global_min = 0; global_max = 1;
end
pad = 0.06 * (global_max - global_min + eps);
common_ylim = [global_min - pad, global_max + pad];

% -------- Plot --------
for expIdx = 1:numel(experimental_groups)
    gl = curves(expIdx).gl;
    nexttile; hold on;

    hStim   = shadedErrorBar(time_axe, curves(expIdx).stim_mean,   curves(expIdx).stim_sem,   {'Color',colors(1,:),'LineWidth',2}, true);
    hChoice = shadedErrorBar(time_axe, curves(expIdx).choice_mean, curves(expIdx).choice_sem, {'Color',colors(2,:),'LineWidth',2}, true);
    hInter  = shadedErrorBar(time_axe, curves(expIdx).inter_mean,  curves(expIdx).inter_sem,  {'Color',colors(3,:),'LineWidth',2}, true);

    thr = prctile(curves(expIdx).null_stim, threshold_percentile);
    sig_stim   = curves(expIdx).stim_mean   > thr;
    sig_choice = curves(expIdx).choice_mean > thr;
    sig_inter  = curves(expIdx).stim_mean > thr & curves(expIdx).choice_mean > thr & curves(expIdx).inter_mean > thr;

    ylim(common_ylim);
    yl = ylim; yTop = yl(2); ySpan = yl(2)-yl(1);
    plot(time_axe(sig_stim),   (yTop - 0.05*ySpan)*ones(nnz(sig_stim),  1), 'o', 'Color',colors(1,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time_axe(sig_choice), (yTop - 0.09*ySpan)*ones(nnz(sig_choice),1), 'o', 'Color',colors(2,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time_axe(sig_inter),  (yTop - 0.13*ySpan)*ones(nnz(sig_inter), 1), 'o', 'Color',colors(3,:), 'MarkerSize',5, 'LineWidth',1.2);

    xStim = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5); xline(stim_off,'--','Color',[.3 .3 .3],'LineWidth',1.5);
    xResp = xline(resp_on,  '--', 'Color',[.2 .7 .2], 'LineWidth',1.5); xline(resp_off,'--','Color',[.2 .7 .2],'LineWidth',1.5);

    xlim([-0.1, resp_off+0.1]);
    grid on; box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title(plot_labels{expIdx});

    if expIdx == 1
        legend([hStim.mainLine, hChoice.mainLine, hInter.mainLine, xStim, xResp], ...
            {'Stimulus I(S;R)','Choice I(R;C)','Intersection II','Stimulus on/off','Response on/off'}, ...
            'Location','northwest');
    else
        yticklabels([]); ylabel([]);
    end
end

% set(gcf,'Renderer','painters');
% print(gcf,'-dsvg','all_info_new_design');
% exportgraphics(gcf,'all_info_new_design.png','Resolution',300);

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

% Save to explicit path
savePath = params.plotsPath;

print(gcf, '-dpng', '-r300', [savePath '.png']);
print(gcf, '-dsvg',          [savePath '.svg']);
print(gcf, '-dpdf',          [savePath '.pdf']);

disp(['Saved to: ' savePath]);
end

function plotAllInfoPanelspure( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, threshold_percentile, ...
    stim_on, stim_off, resp_on, resp_off, pooled_rt)

% Colors: [Stimulus−Intersection; Choice−Intersection]
colors = [0.35, 0.70, 0.90;   % S−I
    0.90, 0.60, 0.00];  % C−I

time_axe = time_axe - 1.5;
figure('Position',[100,100,300*numel(experimental_groups),400],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

% Helper to find first frame at/after a given time
idxAtOrAfter = @(t) max(1, min(numel(time_axe), find(time_axe >= t, 1, 'first')));
stim_start_frame = idxAtOrAfter(stim_on);
start_bl = 16;

% -------- Pre-pass: compute curves & SEMs, and global y-limits --------
curves = struct();
global_min = +inf;
global_max = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
    medianRT_condition.(gl) = median(pooled_rt.(gl));
    % Means over cells (real = 3rd-dim index 1)
    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1),1));   % I(S;R)
    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1),1));   % I(R;C)
    inter_mean  = squeeze(mean(pooled_ii.(gl)(:,:,1),1));     % II
    stim_bl     = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,1),'all');
    choice_bl   = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,1),'all');
    inter_bl    = mean(  pooled_ii.(gl)(:,start_bl:stim_start_frame,1),'all');
    stim_sh     = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end),'all');
    choice_sh   = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,2:end),'all');
    inter_sh    = mean(pooled_ii.(gl)(:,start_bl:stim_start_frame,2:end),'all');
    stim_mean   = stim_mean    - stim_bl;   % - stim_sh;   %
    choice_mean = choice_mean  - choice_bl; % - choice_sh; %
    inter_mean  = inter_mean   - inter_bl;  % - inter_sh;  %
 
    % SEMs over cells
    nS = max(1, size(pooled_i_sr.(gl),1));
    nC = max(1, size(pooled_i_rc.(gl),1));
    nI = max(1, size(  pooled_ii.(gl),1));
    stim_sem   = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS);
    choice_sem = squeeze(std(pooled_i_rc.(gl)(:,:,1),[],1)) / sqrt(nC);
    inter_sem  = squeeze(std(  pooled_ii.(gl)(:,:,1),[],1)) / sqrt(nI);

    % Differences and SEM via root-sum-of-squares
    y_SmI   = stim_mean   - inter_mean;
    y_CmI   = choice_mean - inter_mean;
    sem_SmI = sqrt(stim_sem.^2   + inter_sem.^2);
    sem_CmI = sqrt(choice_sem.^2 + inter_sem.^2);

    y_SmIsh = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end) - ...
        pooled_ii.(gl)(:,start_bl:stim_start_frame,2:end),1);
    y_SmIsh = y_SmIsh  - stim_bl + inter_bl; %- stim_sh + inter_sh;% - 

    y_CmIsh = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,2:end) - ...
        pooled_ii.(gl)(:,start_bl:stim_start_frame,2:end),1);
    y_CmIsh = y_CmIsh  - choice_bl + inter_bl; %- choice_sh + inter_sh;%

    y_SmIsh = y_SmIsh(:);
    y_CmIsh = y_CmIsh(:);

    % Save for plotting
    curves(expIdx).gl      = gl;
    curves(expIdx).y_SmI   = y_SmI;
    curves(expIdx).y_CmI   = y_CmI;
    curves(expIdx).sem_SmI = sem_SmI;
    curves(expIdx).sem_CmI = sem_CmI;
    curves(expIdx).y_SmIsh = y_SmIsh;
    curves(expIdx).y_CmIsh = y_CmIsh;


    % Track global min/max including SEM bands
    global_min = min(global_min, min([y_SmI - sem_SmI, y_CmI - sem_CmI]));
    global_max = max(global_max, max([y_SmI + sem_SmI, y_CmI + sem_CmI]));
end

% Nice padding; to force manual limits, replace the next line with e.g. [-0.01, 0.13]
% Guard against degenerate limits
if ~isfinite(global_min) || ~isfinite(global_max) || global_min >= global_max
    global_min = 0;
    global_max = 1;
end
pad = 0.06 * (global_max - global_min + eps);
common_ylim = [global_min - pad, global_max + pad];

% -------- Plot with shared y-axis --------
for expIdx = 1:numel(experimental_groups)
    gl = curves(expIdx).gl;
    nexttile; hold on;

    % Curves
    hSmI = shadedErrorBar(time_axe, curves(expIdx).y_SmI, curves(expIdx).sem_SmI, ...
        {'Color',colors(1,:), 'LineWidth',2}, true);
    hCmI = shadedErrorBar(time_axe, curves(expIdx).y_CmI, curves(expIdx).sem_CmI, ...
        {'Color',colors(2,:), 'LineWidth',2}, true);

    % Significance markers vs. pre-stim baseline of each difference
    % base_SmI = curves(expIdx).y_SmI(1:max(1,stim_start_frame));
    %base_CmI = curves(expIdx).y_CmI(1:max(1,stim_start_frame));
    % thr_SmI  = prctile(base_SmI, threshold_percentile);
    % thr_CmI  = prctile(base_CmI, threshold_percentile);
    % thr_SmI  = prctile(curves(expIdx).y_SmIsh, threshold_percentile,'all');
    % thr_CmI  = prctile(curves(expIdx).y_CmIsh, threshold_percentile,'all');
    % sig_SmI  = abs(curves(expIdx).y_SmI) > thr_SmI;
    % sig_CmI  = abs(curves(expIdx).y_CmI) > thr_CmI;
    %
    % % Axes
    ylim(common_ylim);
    
    grid on; box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title(plot_labels{expIdx});
    %
    % % Marker heights near the top (after applying common ylim)
    % yl = ylim; yTop = yl(2);
    % plot(time_axe(sig_SmI), (yTop - 0.05*(yl(2)-yl(1))) * ones(nnz(sig_SmI),1), 'o', ...
    %     'Color', colors(1,:), 'MarkerSize',5, 'LineWidth',1.2);
    % plot(time_axe(sig_CmI), (yTop - 0.09*(yl(2)-yl(1))) * ones(nnz(sig_CmI),1), 'o', ...
    %     'Color', colors(2,:), 'MarkerSize',5, 'LineWidth',1.2);

    % Use absolute values for a two-sided test
    null_S = curves(expIdx).y_SmIsh(:);  % vector of baseline/shuffle diffs (S−I)
    null_C = curves(expIdx).y_CmIsh(:);  % vector of baseline/shuffle diffs (C−I)

    obs_S  = curves(expIdx).y_SmI(:)';   % 1×T
    obs_C  = curves(expIdx).y_CmI(:)';   % 1×T

    NnullS = numel(null_S);
    NnullC = numel(null_C);

    % Empirical two-sided p = P( |null| >= |obs| )
    p_S = arrayfun(@(v) (sum(null_S >= v) + 1) / (NnullS + 1), obs_S);
    p_C = arrayfun(@(v) (sum(null_C >= v) + 1) / (NnullC + 1), obs_C);

    % --- FDR (BH)  ---
    mask = (time_axe >= 0);% & (time_axe <= 1.6);   % choose your window (stim-aligned time)
    q = 0.05;                             % FDR target (typical)
    
    h_S = false(size(p_S));
    h_C = false(size(p_C));
    
    [hs, qS] = bh_fdr(p_S(mask), q, 'dep');
    [hc, qC] = bh_fdr(p_C(mask), q, 'dep');
    
    h_S(mask) = hs;
    h_C(mask) = hc;

    % --- plot markers using booleans ---
    yl = ylim; yTop = yl(2); ySpan = yl(2)-yl(1);
    plot(time_axe(h_S), (yTop - 0.05*ySpan) * ones(nnz(h_S),1), 'o', 'Color', colors(1,:), 'MarkerSize',5, 'LineWidth',1.1);
    plot(time_axe(h_C), (yTop - 0.09*ySpan) * ones(nnz(h_C),1), 'o', 'Color', colors(2,:), 'MarkerSize',5, 'LineWidth',1.1);


    % Window lines
    xStimOn  = xline(stim_on,  '--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    xline(stim_off,'--', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    xRespOn  = xline(resp_on, ':', 'Color',[.3 .3 .3], 'LineWidth',1.5);
    xline(resp_off,':','Color',[.3 .3 .3], 'LineWidth',1.5);
    xMRT = xline(medianRT_condition.(gl)-1.5,'--', 'Color',[.2 .7 .2], 'LineWidth',1.5);
    disp(medianRT_condition.(gl)-1.5)
    xlim([stim_on-0.1, resp_off+.1]);
    % yline(prctile(null_S,threshold_percentile))
    % yline(prctile(null_C,threshold_percentile))

    % Legend on first panel only
    if expIdx == numel(experimental_groups)
        % legend([hSmI.mainLine, hCmI.mainLine, xStimOn, xRespOn, xMRT], ...
        %     {'Pure Stimulus Information', 'Pure Choice Information', ...
        %     'Stimulus on/off', 'Response on/off', 'Median Reaction Time'}, ...
        %     'Location','northwest');
    else
        yticklabels([])
        ylabel([])
    end
end

% --- Lock figure size (in cm or inches) ---
w = 20;  % cm
h = 9;   % cm

set(gcf, 'Units','centimeters');
set(gcf, 'Position',[2 2 w h]);           % on-screen size
set(gcf, 'PaperUnits','centimeters');
set(gcf, 'PaperSize',[w h]);             % PDF page size = figure size
set(gcf, 'PaperPosition',[0 0 w h]);      % no margins
set(gcf, 'PaperPositionMode','manual');

% --- Fonts everywhere ---
set(findall(gcf,'-property','FontName'),'FontName','Arial');

% --- Vector renderer ---
set(gcf,'Renderer','painters');

print(gcf,'-dpdf','-painters','info_traces_with_delay.pdf');

% Make sure fonts set *before* export
set(findall(gcf,'-property','FontName'),'FontName','Arial'); % or Arial if available
set(findall(gcf,'-property','FontUnits'),'FontUnits','points');        % avoid unit weirdness
set(findall(gcf,'-property','FontSize'),'FontSize',10);                % pick a fixed size

% Avoid TeX turning characters into paths in odd ways
set(findall(gcf,'-property','Interpreter'),'Interpreter','none');

exportgraphics(gcf, 'info_traces_with_delay2.pdf', ...
    'ContentType','vector', ...
    'BackgroundColor','white');   % or 'none'

set(gcf,'Renderer','painters');
print(gcf,'-dsvg','info_traces_with_delay');
exportgraphics(gcf,'info_traces_with_delay.png','Resolution',300);
end

function plotAllInfoPanelsFull( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, threshold_percentile, ...
    stim_on, stim_off, resp_on, resp_off, pooled_rt, params)

% Colors: [I(S;R); I(R;C); Pure Stimulus (S-I); Pure Choice (C-I)]
colors = [0.20, 0.45, 0.80;   % I(S;R)   - dark blue
          0.80, 0.20, 0.20;   % I(R;C)   - dark red
          0.35, 0.70, 0.90;   % S-I      - light blue
          0.90, 0.60, 0.00];  % C-I      - orange

time_axe = time_axe - 1.5;
figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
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

    % Baselines (pre-stim window)
    stim_bl   = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,1),'all');
    choice_bl = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,1),'all');
    inter_bl  = mean(pooled_ii.(gl) (:,start_bl:stim_start_frame,1),'all');

    stim_mean   = stim_mean   - stim_bl;
    choice_mean = choice_mean - choice_bl;
    inter_mean  = inter_mean  - inter_bl;

    % SEMs over cells
    nS = max(1, size(pooled_i_sr.(gl),1));
    nC = max(1, size(pooled_i_rc.(gl),1));
    nI = max(1, size(pooled_ii.(gl), 1));
    stim_sem   = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS); % already multuplying SEM by 1.96
    choice_sem = squeeze(std(pooled_i_rc.(gl)(:,:,1),[],1)) / sqrt(nC);
    inter_sem  = squeeze(std(pooled_ii.(gl) (:,:,1),[],1)) / sqrt(nI);
    sem_SmI = squeeze(std(pooled_i_sr.(gl)(:,:,1)-pooled_ii.(gl) (:,:,1),[],1)) / sqrt(nI);
    sem_CmI = squeeze(std(pooled_i_rc.(gl)(:,:,1)-pooled_ii.(gl) (:,:,1),[],1)) / sqrt(nI);

    % Pure (difference) curves
    y_SmI   = stim_mean   - inter_mean;

    % sem_SmI = sqrt(stim_sem.^2   + inter_sem.^2);
    % sem_CmI = sqrt(choice_sem.^2 + inter_sem.^2);

    % Shuffle null distributions (pre-stim window, all shuffles)
    % --- for raw I(S;R) and I(R;C)
    y_Ssh = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end), 1);
    y_Ssh = y_Ssh - stim_bl;
    y_Csh = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,2:end), 1);
    y_Csh = y_Csh - choice_bl;

    % --- for pure differences
    y_SmIsh = mean(pooled_i_sr.(gl)(:,start_bl:stim_start_frame,2:end) - ...
                   pooled_ii.(gl) (:,start_bl:stim_start_frame,2:end), 1);
    y_SmIsh = y_SmIsh - stim_bl + inter_bl;
    y_CmIsh = mean(pooled_i_rc.(gl)(:,start_bl:stim_start_frame,2:end) - ...
                   pooled_ii.(gl) (:,start_bl:stim_start_frame,2:end), 1);
    y_CmIsh = y_CmIsh - choice_bl + inter_bl;

    % Store
    curves(expIdx).gl        = gl;
    curves(expIdx).y_S       = stim_mean;
    curves(expIdx).y_C       = choice_mean;
    curves(expIdx).sem_S     = stim_sem;
    curves(expIdx).sem_C     = choice_sem;
    curves(expIdx).y_SmI     = y_SmI;
    curves(expIdx).sem_SmI   = sem_SmI;
    curves(expIdx).sem_CmI   = sem_CmI;
    curves(expIdx).null_S    = y_Ssh(:);
    curves(expIdx).null_C    = y_Csh(:);
    curves(expIdx).null_SmI  = y_SmIsh(:);
    curves(expIdx).null_CmI  = y_CmIsh(:);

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
    nexttile; hold on;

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

    hSmI = shadedErrorBar(time_axe, curves(expIdx).y_SmI,[curves(expIdx).ciUp_SmI;curves(expIdx).ciLow_SmI], {'Color',colors(3,:),'LineWidth',2},   true);
    hS   = shadedErrorBar(time_axe, curves(expIdx).y_S,[curves(expIdx).ciUp_S;curves(expIdx).ciLow_S],   {'Color',colors(1,:),'LineWidth',1.5}, true);
    hC   = shadedErrorBar(time_axe, curves(expIdx).y_C,[curves(expIdx).ciUp_C;curves(expIdx).ciLow_C],   {'Color',colors(2,:),'LineWidth',1.5}, true);
    % --- Raw curves
    % hS   = shadedErrorBar(time_axe, curves(expIdx).y_S, 1.96*curves(expIdx).sem_S,   {'Color',colors(1,:),'LineWidth',1.5}, true);
    % hC   = shadedErrorBar(time_axe, curves(expIdx).y_C, 1.96*curves(expIdx).sem_C,   {'Color',colors(2,:),'LineWidth',1.5}, true);
    % --- Pure curves
    % hSmI = shadedErrorBar(time_axe, curves(expIdx).y_SmI, curves(expIdx).sem_SmI, {'Color',colors(3,:),'LineWidth',2},   true);
    % hCmI = shadedErrorBar(time_axe, curves(expIdx).y_CmI, curves(expIdx).sem_CmI, {'Color',colors(4,:),'LineWidth',2},   true);

    % --- One-tailed empirical p-values: P(null >= obs)
    obs_S   = curves(expIdx).y_S(:)';
    obs_C   = curves(expIdx).y_C(:)';
    obs_SmI = curves(expIdx).y_SmI(:)';

    null_S   = curves(expIdx).null_S;
    null_C   = curves(expIdx).null_C;
    null_SmI = curves(expIdx).null_SmI;

    Nn_S   = numel(null_S);
    Nn_C   = numel(null_C);
    Nn_SmI = numel(null_SmI);

    % One-tailed (upper): P(null >= obs)
    p_S   = arrayfun(@(v) (sum(null_S   >= v) + 1) / (Nn_S   + 1), obs_S);
    p_C   = arrayfun(@(v) (sum(null_C   >= v) + 1) / (Nn_C   + 1), obs_C);
    p_SmI = arrayfun(@(v) (sum(null_SmI >= v) + 1) / (Nn_SmI + 1), obs_SmI);

    % --- BH-FDR (post-stimulus window only)
    mask = time_axe >= 0;
    q    = 0.05;

    h_S   = false(size(p_S));
    h_C   = false(size(p_C));
    h_SmI = false(size(p_SmI));
    
    [hs,  ~] = bh_fdr(p_S(mask),   q, 'dep');
    [hc,  ~] = bh_fdr(p_C(mask),   q, 'dep');
    [hsi, ~] = bh_fdr(p_SmI(mask), q, 'dep');

    h_S(mask)   = hs;
    h_C(mask)   = hc;
    h_SmI(mask) = hsi;

    % --- Significance markers (staggered vertically near top)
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
    xRespOn  = xline(resp_on,  ':',  'Color',[.3 .3 .3], 'LineWidth',1.5);
                xline(resp_off,':',  'Color',[.3 .3 .3], 'LineWidth',1.5);
    xMRT     = xline(medianRT_condition.(gl) - 1.5, '--', 'Color',[.2 .7 .2], 'LineWidth',1.5);

    xlim([stim_on - 0.1, resp_off + 0.1]);
    grid on; box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title(plot_labels{expIdx});

    % --- Legend on first panel only
    if expIdx == numel(experimental_groups)
        legend([hS.mainLine, hC.mainLine, hSmI.mainLine, xStimOn, xRespOn, xMRT], ...
            {'I(S;R)', 'I(R;C)', 'Pure Stimulus [I(S;R)−II]',  ...
             'Stim on/off', 'Resp on/off', 'Median RT'}, ...
            'Location',[0.83,0.41,0.26,0.25]);
    else
    end
    if expIdx==1
    else
        yticklabels([]); ylabel([]);
    end
end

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

end

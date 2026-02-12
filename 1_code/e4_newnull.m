% Zanchi analysis – cleaned plotting script
% ------------------------------------------------------------
% Assumes variables like i_sr, i_rc, ii, info_win, sessInfo, calcium_traces,
% params.* are present in the loaded results file.
% ------------------------------------------------------------

% clearvars; close all; clc;

%% -------------------- Config --------------------
PATHS.main      = '/Users/mlorenz/Documents/Projects/texture_discrimination';
PATHS.data      = fullfile(PATHS.main, 'empirical/0_data/external');
PATHS.neural    = fullfile(PATHS.data, 'citeON_Results');
PATHS.behavior  = fullfile(PATHS.data, 'Behavior_Data');
PATHS.results   = fullfile(PATHS.main, '2_results');

% RESULTS_FILE = fullfile(PATHS.results, 'results_improvednull_14-Aug-2025.mat');
% RESULTS_FILE = fullfile(PATHS.results, 'results_improvednull_repltrim_19-Aug-2025.mat');
RESULTS_FILE = fullfile(PATHS.results, 'results_improvednull_repltrim_22-Sep-2025.mat');
% RESULTS_FILE = fullfile(PATHS.results, 'results_improvednull_repltrim_newbaseline_24-Oct-2025.mat');
load(RESULTS_FILE);
rt_data = load([params.resultsPath,'/results_improvednull_repltrim_halfsecondrt_29-Oct-2025.mat']);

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
        if startsWith(sessLab,'sess20240723');disp('hola'); continue; end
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

                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition);  rt_data.sessInfo.(subjLab).(sessLab).mRT(:)];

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

plotAllInfoPanelspure( ...
    experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, threshold_percentile, ...
    stim_on-1.5, stim_off-1.5, resp_on-1.5, resp_off-1.5, pooledRTs_condition);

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

function plotInfoPanels(experimental_groups, plot_labels, ...
    pooled_i_sr, pooled_i_rc, BP_condition, ...
    time_axe, threshold_percentile, xLimits, yLimits, ...
    stim_on, stim_off, resp_on, resp_off)
figure('Position',[187,62,900,680],'Color','w');
for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx};
    if iscell(gl); gl = gl{1}; end

    % --- I(S;R)
    subplot(2, numel(experimental_groups), expIdx); hold on;
    tmpMEAN = mean(pooled_i_sr.(gl)(:,:,1),1);
    tmpSh   = mean(mean(pooled_i_sr.(gl)(:,:,2:end),3),1);
    tmpSEM  = std(pooled_i_sr.(gl)(:,:,1),[],1) / sqrt(size(pooled_i_sr.(gl),1));
    y       = squeeze(tmpMEAN - mean(tmpSh(4:4:end)));

    stim_start = stim_on * 30; % floor(size(time_axe,2) * stim_on / 6); % fallback if params not here
    null_pool  = mean(pooled_i_sr.(gl)(:,1:stim_start,1),1);
    sigPts     = squeeze(tmpMEAN) > prctile(null_pool, threshold_percentile);

    shadedErrorBar(time_axe, y, ones(size(time_axe))*mean(tmpSEM(4:4:end)));
    plot(time_axe, y, 'b'); plot(time_axe(sigPts), 0.12*ones(nnz(sigPts),1), 'bo');

    yline(0,'--'); xline(stim_on,'r--'); xline(stim_off,'b--'); xline(resp_on,'k--'); xline(resp_off,'k--');
    xlabel('Time [s]'); ylabel('[bits]'); ylim(yLimits); xlim(xLimits);
    title(sprintf('%s I(S;R) - %d cells; avg BP=%.2f', ...
        plot_labels{expIdx}, size(pooled_i_sr.(gl),1), mean(BP_condition.(gl),2)));

    % --- I(R;C)
    subplot(2, numel(experimental_groups), numel(experimental_groups)+expIdx); hold on;
    tmpMEAN = mean(pooled_i_rc.(gl)(:,:,1),1);
    tmpSh   = mean(mean(pooled_i_rc.(gl)(:,:,2:end),3),1);
    tmpSEM  = std(pooled_i_rc.(gl)(:,:,1),[],1) / sqrt(size(pooled_i_rc.(gl),1));
    y       = squeeze(tmpMEAN - mean(tmpSh(4:4:end)));

    null_pool = mean(pooled_i_rc.(gl)(:,1:stim_start,1),1);
    sigPts    = squeeze(tmpMEAN) > prctile(null_pool, threshold_percentile);

    shadedErrorBar(time_axe, y, ones(size(time_axe))*mean(tmpSEM(4:4:end)));
    plot(time_axe, y, 'r'); plot(time_axe(sigPts), 0.12*ones(nnz(sigPts),1), 'ro');

    yline(0,'--'); xline(stim_on,'r--'); xline(stim_off,'b--'); xline(resp_on,'k--'); xline(resp_off,'k--');
    xlabel('Time [s]'); ylabel('[bits]'); ylim(yLimits); xlim(xLimits);
    title(sprintf('%s I(R;C) - %d cells; avg BP=%.2f', ...
        plot_labels{expIdx}, size(pooled_i_rc.(gl),1), mean(BP_condition.(gl),2)));
end
sgtitle('Information over time per experimental condition');
end

function plotIntersectionPanels(experimental_groups, plot_labels, ...
    pooled_ii, BP_condition, time_vec, threshold_percentile, xLimits)
figure('Color','w'); tiledlayout('flow');
for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
    nexttile; hold on;

    tmpMEAN = mean(pooled_ii.(gl)(:,:,1),1);
    tmpSh   = mean(mean(pooled_ii.(gl)(:,:,2:end),3),1); tmpSh = tmpSh(4:4:end);
    tmpSEM  = std(pooled_ii.(gl)(:,:,1),[],1) / sqrt(size(pooled_ii.(gl),1));

    y = squeeze(tmpMEAN) - mean(tmpSh);
    plot(time_vec, y, 'k'); shadedErrorBar(time_vec, y, squeeze(tmpSEM));

    stim_start = 1.5 * 30; % floor(numel(time_vec) * 1.5 / 6);
    null_pool  = mean(pooled_ii.(gl)(:,1:stim_start,1),1);
    sigPts     = squeeze(tmpMEAN) > prctile(null_pool, threshold_percentile);
    plot(time_vec(sigPts), 0.12*ones(nnz(sigPts),1), 'ko');

    yline(0,'--'); xline(1.5,'r--'); xline(3,'b--'); xline(3.63,'k--'); xline(5.13,'k--');
    xlabel('Time [s]'); ylabel('[bits]'); xlim(xLimits);
    title(sprintf('%s II(S;R;C) - %d cells; avg BP=%.2f', ...
        plot_labels{expIdx}, size(pooled_ii.(gl),1), mean(BP_condition.(gl),2)));
end
sgtitle('Intersection information over time per experimental condition');
saveas(gcf,'intersection_new_design','eps');
end

function plotAllInfoPanels(experimental_groups, pooled_i_sr, pooled_i_rc, pooled_ii, ...
    plot_labels, time_axe, threshold_percentile, ...
    stim_on, stim_off, resp_on, resp_off)
colors = [0.35,0.70,0.90; 0.90,0.60,0.0; 0.56,0.0,1.0]; % stim/choice/intersection

figure('Position',[100,100,300*numel(experimental_groups),400],'Color','w');
tl = tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
    nexttile; hold on;

    stim_start_frame = stim_on * 30; % floor(numel(time_axe) * stim_on / 6);
    nCellsS = size(pooled_i_sr.(gl),1);
    nCellsC = size(pooled_i_rc.(gl),1);
    nCellsI = size(pooled_ii.(gl),1);

    stim_mean = mean(pooled_i_sr.(gl)(:,:,1),1);
    stim_sem  = std(pooled_i_sr.(gl)(:,:,1),[],1)/sqrt(max(nCellsS,1));
    stim_sh   = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end),'all');

    choice_mean = mean(pooled_i_rc.(gl)(:,:,1),1);
    choice_sem  = std(pooled_i_rc.(gl)(:,:,1),[],1)/sqrt(max(nCellsC,1));
    choice_sh   = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,2:end),'all');


    inter_mean = mean(pooled_ii.(gl)(:,:,1),1);
    inter_sem  = std(pooled_ii.(gl)(:,:,1),[],1)/sqrt(max(nCellsI,1));
    inter_sh   = mean(pooled_ii.(gl)(:,30:stim_start_frame,2:end),'all');

    y_stim   = squeeze(stim_mean);   y_stim   = y_stim   - mean(y_stim(30:stim_start_frame));   %squeeze(stim_sh)   ; %
    y_choice = squeeze(choice_mean); y_choice = y_choice - mean(y_choice(30:stim_start_frame)); %squeeze(choice_sh) ; %
    y_inter  = squeeze(inter_mean);  y_inter  = y_inter  - mean(y_inter(30:stim_start_frame));  %squeeze(inter_sh)  ; %

    null_stim = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end),1)-mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end),'all');

    % curves
    time_axe = time_axe-1.5;
    hStim   = shadedErrorBar(time_axe, y_stim,   squeeze(stim_sem),   {'Color',colors(1,:), 'LineWidth',2}, true);
    hChoice = shadedErrorBar(time_axe, y_choice, squeeze(choice_sem), {'Color',colors(2,:), 'LineWidth',2}, true);
    hInter  = shadedErrorBar(time_axe, y_inter,  squeeze(inter_sem),  {'Color',colors(3,:), 'LineWidth',2}, true);

    % significance markers (no legend entry needed)
    sig_stim   = y_stim  > prctile(null_stim(:),  threshold_percentile);
    sig_choice = y_choice> prctile(null_stim(:),  threshold_percentile);
    sig_inter  = y_inter > prctile(null_stim(:),  threshold_percentile);
    sig_inter  = sig_stim & sig_choice & sig_inter;
    plot(time_axe(sig_stim),   0.108*ones(nnz(sig_stim),1),   'o', 'Color', colors(1,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time_axe(sig_choice), 0.104*ones(nnz(sig_choice),1), 'o', 'Color', colors(2,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time_axe(sig_inter),  0.100*ones(nnz(sig_inter),1),  'o', 'Color', colors(3,:), 'MarkerSize',5, 'LineWidth',1.2);

    % window lines (use the "on" line as the legend representative)
    xStim = xline(stim_on,'--','Color',[.3 .3 .3], 'LineWidth',1.5); xline(stim_off,'--','Color',[.3 .3 .3], 'LineWidth',1.5);
    xResp = xline(resp_on,'--','Color',[.2 .7 .2], 'LineWidth',1.5); xline(resp_off,'--','Color',[.2 .7 .2], 'LineWidth',1.5);

    % axes, etc.
    xlabel('Time [s]'); ylabel('Information [bits]');
    xlim([1,6]-1.5); ylim([-0.001,0.11]); grid on; box off;

    % legend: **bind to actual handles**
    if expIdx==1
        legend([hStim.mainLine, hChoice.mainLine, hInter.mainLine, xStim, xResp], ...
            {'Stimulus I(S;R)','Choice I(R;C)','Intersection II', ...
            'Stimulus on/off','Response on/off'}, ...
            'Location','northwest');
    end

    title(plot_labels{expIdx});
end
set(gcf,'Renderer','painters');
print(gcf,'-dsvg','all_info_new_design');
exportgraphics(tl,'all_info_new_design.png','Resolution',300);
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
    stim_bl     = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,1),'all');
    choice_bl   = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,1),'all');
    inter_bl    = mean(pooled_ii.(gl)(:,30:stim_start_frame,1),'all');
    stim_sh     = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end),'all');
    choice_sh   = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,2:end),'all');
    inter_sh    = mean(pooled_ii.(gl)(:,30:stim_start_frame,2:end),'all');
    stim_mean   = stim_mean   - stim_bl; % - stim_sh;   %
    choice_mean = choice_mean - choice_bl; % - choice_sh; %
    inter_mean  = inter_mean  - inter_bl; % - inter_sh;  %
 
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

    y_SmIsh = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end) - ...
        pooled_ii.(gl)(:,30:stim_start_frame,2:end),1);
    y_SmIsh = y_SmIsh -   stim_bl + inter_bl; % - stim_sh + inter_sh;%

    y_CmIsh = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,2:end) - ...
        pooled_ii.(gl)(:,30:stim_start_frame,2:end),1);
    y_CmIsh = y_CmIsh - choice_bl + inter_bl; % - choice_sh + inter_sh;%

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
    null_S = abs(curves(expIdx).y_SmIsh(:));  % vector of baseline/shuffle diffs (S−I)
    null_C = abs(curves(expIdx).y_CmIsh(:));  % vector of baseline/shuffle diffs (C−I)

    obs_S  = abs(curves(expIdx).y_SmI(:))';   % 1×T
    obs_C  = abs(curves(expIdx).y_CmI(:))';   % 1×T

    NnullS = numel(null_S);
    NnullC = numel(null_C);

    % Empirical two-sided p = P( |null| >= |obs| )
    p_S = arrayfun(@(v) (sum(null_S >= v) + 1) / (NnullS + 1), obs_S);
    p_C = arrayfun(@(v) (sum(null_C >= v) + 1) / (NnullC + 1), obs_C);

    % --- FDR (BH) only inside the test window ---close a
    alpha_q = 1 - threshold_percentile/100;
    h_S = false(size(time_axe));
    qS = p_S; %mafdr(p_S(win),'BHFDR',true);
    h_S = qS < alpha_q;
    h_C = false(size(time_axe));
    qC = p_C; %mafdr(p_C(win),'BHFDR',true);
    h_C = qC < alpha_q;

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
    if expIdx == 1
        legend([hSmI.mainLine, hCmI.mainLine, xStimOn, xRespOn, xMRT], ...
            {'Pure Stimulus Information', 'Pure Choice Information', ...
            'Stimulus on/off', 'Response on/off', 'Median Reaction Time'}, ...
            'Location','northwest');
    end
end

set(gcf,'Renderer','painters');
print(gcf,'-dsvg','all_info_minus_intersection');
exportgraphics(gcf,'all_info_minus_intersection.png','Resolution',300);

end

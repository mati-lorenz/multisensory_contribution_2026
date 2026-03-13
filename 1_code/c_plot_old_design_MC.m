%% Pool behavioral results across sessions
% script used to analyze behaviroal performances, errors distributions and reaction times
% for the old experimental design

clear all; clc;

[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = 'C:\Users\User\Documents\GitHub\multisensory_contribution_2026\'; 
tmp_mainPath = params.mainPath;
params.dataPath     = fullfile(params.mainPath,"0_data","external");
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
params.resultsPath  = fullfile('C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results');


load([params.resultsPath,'/old_design_results.mat'])

params.mainPath     = tmp_mainPath; 
params.plotsPath  = fullfile(params.mainPath,'3_plots\');

if ~exist(params.plotsPath,'dir')
    mkdir(params.plotsPath)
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
    % pooled_i_sr_fixedLick.(groupLabel) = [];
    % pooled_i_sr_L_licks.(groupLabel) = [];
    % pooled_i_sr_H_licks.(groupLabel) = [];
    pooled_i_rc.(groupLabel) = [];
    pooled_i_rl.(groupLabel) = [];
    pooled_i_rlsmall.(groupLabel) = [];
    pooled_ii.(groupLabel) = [];
    i_sr_session.(groupLabel) = [];
    % i_sr_fixedLick_session.(groupLabel) = [];
    % i_sr_L_licks_session.(groupLabel) = [];
    % i_sr_H_licks_session.(groupLabel) = [];

    i_rc_session.(groupLabel) = [];
    i_rl_session.(groupLabel) = [];
    i_rlsmall_session.(groupLabel) = [];
    ii_session.(groupLabel) = [];

    pooled_calcium_traces.(groupLabel).PSTH.S0 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S0Sh = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1Sh = [];
    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
end

n_shuffles = 200;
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
                % pooled_i_sr_fixedLick.(expCondition) = cat(1,pooled_i_sr_fixedLick.(expCondition),i_sr_fixedLick.(subjLab).(sessLab));
                % pooled_i_sr_L_licks.(expCondition) = cat(1,pooled_i_sr_L_licks.(expCondition),i_sr_L_licks.(subjLab).(sessLab));
                % pooled_i_sr_H_licks.(expCondition) = cat(1,pooled_i_sr_H_licks.(expCondition),i_sr_H_licks.(subjLab).(sessLab));
                pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
                % pooled_i_rl.(expCondition) = cat(1,pooled_i_rl.(expCondition),i_rl.(subjLab).(sessLab));
                % pooled_i_rlsmall.(expCondition) = cat(1,pooled_i_rlsmall.(expCondition),i_rlsmall.(subjLab).(sessLab));

                pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));
                i_sr_session.(expCondition) = cat(1,i_sr_session.(expCondition),mean(i_sr.(subjLab).(sessLab),1));
                % i_sr_fixedLick_session.(expCondition) = cat(1,i_sr_fixedLick_session.(expCondition),mean(i_sr_fixedLick.(subjLab).(sessLab),1));
                % i_sr_L_licks_session.(expCondition) = cat(1,i_sr_L_licks_session.(expCondition),mean(i_sr_L_licks.(subjLab).(sessLab),1));
                % i_sr_H_licks_session.(expCondition) = cat(1,i_sr_H_licks_session.(expCondition),mean(i_sr_H_licks.(subjLab).(sessLab),1));

                i_rc_session.(expCondition) = cat(1,i_rc_session.(expCondition),mean(i_rc.(subjLab).(sessLab),1));
                % i_rl_session.(expCondition) = cat(1,i_rl_session.(expCondition),mean(i_rl.(subjLab).(sessLab),1));
                % i_rlsmall_session.(expCondition) = cat(1,i_rlsmall_session.(expCondition),mean(i_rlsmall.(subjLab).(sessLab),1));
                ii_session.(expCondition) = cat(1,ii_session.(expCondition),mean(ii.(subjLab).(sessLab),1));

                s0idx = calcium_traces.(subjLab).(sessLab).idx.S0;
                s1idx = calcium_traces.(subjLab).(sessLab).idx.S1;

                tmpPSTH_S0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S0 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0,tmpPSTH_S0);
                tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);


                tmpPSTH_S0Sh = zeros(size(tmpPSTH_S0,1), size(tmpPSTH_S0,2), n_shuffles);
                tmpPSTH_S1Sh = zeros(size(tmpPSTH_S1,1), size(tmpPSTH_S1,2), n_shuffles);
                all_indices = [squeeze(s0idx); squeeze(s1idx)];
                all_shuffled_indices = arrayfun(@(x) randperm(length(all_indices)), 1:n_shuffles, 'UniformOutput', false);
                dff0 = calcium_traces.(subjLab).(sessLab).dF_F0;


                pooled_calcium_traces.(expCondition).PSTH.S0Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0Sh,tmpPSTH_S0Sh);
                pooled_calcium_traces.(expCondition).PSTH.S1Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1Sh,tmpPSTH_S1Sh);



                if params.remBaselineTrials
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaseline];
                else
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performance];
                end

                pooledRTs = [pooledRTs, sessInfo.(subjLab).(sessLab).RTs'];
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition), sessInfo.(subjLab).(sessLab).RTs'];
            end
        end
    end
end


%%
%% Plot: I(S;R), I(R;C), Pure Stimulus [S-I], Pure Choice [C-I] with one-tailed FDR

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

% Median RT per condition
medianRT_condition = struct();
for ii = 1:numel(experimental_groups)
    gl = experimental_groups{ii}; if iscell(gl), gl = gl{1}; end
    if exist('pooledRTs_condition','var') && isfield(pooledRTs_condition,gl) && ~isempty(pooledRTs_condition.(gl))
        medianRT_condition.(gl) = prctile(pooledRTs_condition.(gl), 50);
    else
        medianRT_condition.(gl) = NaN;
    end
end

% -------- Pre-pass: compute all curves and global y-limits --------
curves_full = struct();
global_min  = +inf;
global_max  = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end

    % Means over cells
    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1), 1));
    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1), 1));
    inter_mean  = squeeze(mean(pooled_ii.(gl) (:,:,1), 1));

    % Baselines (pre-stim real data)
    stim_bl   = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,1), 'all');
    choice_bl = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,1), 'all');
    inter_bl  = mean(pooled_ii.(gl) (:,30:stim_start_frame,1), 'all');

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
    sem_SmI = squeeze(std(pooled_i_sr.(gl)(:,:,1)-pooled_ii.(gl)(:,:,1),[],1)) / sqrt(nI);
    sem_CmI = squeeze(std(pooled_i_rc.(gl)(:,:,1)-pooled_ii.(gl)(:,:,1),[],1)) / sqrt(nI);

    % Pure (difference) curves
    y_SmI   = stim_mean   - inter_mean;
    
    % Shuffle null distributions (pre-stim window)
    null_S = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end), 1) - stim_bl;
    null_C = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,2:end), 1) - choice_bl;

    null_SmI = mean(pooled_i_sr.(gl)(:,30:stim_start_frame,2:end) - ...
                    pooled_ii.(gl) (:,30:stim_start_frame,2:end), 1);
    null_SmI = null_SmI - stim_bl + inter_bl;

    null_CmI = mean(pooled_i_rc.(gl)(:,30:stim_start_frame,2:end) - ...
                    pooled_ii.(gl) (:,30:stim_start_frame,2:end), 1);
    null_CmI = null_CmI - choice_bl + inter_bl;

    % Store
    curves_full(expIdx).gl       = gl;
    curves_full(expIdx).y_S      = stim_mean;
    curves_full(expIdx).y_C      = choice_mean;
    curves_full(expIdx).sem_S    = stim_sem;
    curves_full(expIdx).sem_C    = choice_sem;
    curves_full(expIdx).y_SmI    = y_SmI;
    curves_full(expIdx).sem_SmI  = sem_SmI;
    curves_full(expIdx).sem_CmI  = sem_CmI;
    curves_full(expIdx).null_S   = null_S(:);
    curves_full(expIdx).null_C   = null_C(:);
    curves_full(expIdx).null_SmI = null_SmI(:);
    curves_full(expIdx).null_CmI = null_CmI(:);

    % Global y range
    all_lo = min([stim_mean(:)-stim_sem(:); choice_mean(:)-choice_sem(:); ...
                  y_SmI(:)-sem_SmI(:);      ]);
    all_hi = max([stim_mean(:)+stim_sem(:); choice_mean(:)+choice_sem(:); ...
                  y_SmI(:)+sem_SmI(:);      ]);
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
figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

for expIdx = 1:numel(experimental_groups)
    gl = curves_full(expIdx).gl;
    nexttile; hold on;

    % Shaded curves
    % mkEB = @(y, sem) [sem(:)'; min(sem(:)', y(:)')];  % upper=sem, lower=clamped to not go below 0

    % Compute upper / lower CI bounds 
    curves_full(expIdx).ciUp_SmI = curves_full(expIdx).y_SmI + 1.96*curves_full(expIdx).sem_SmI;
    curves_full(expIdx).ciUp_S = curves_full(expIdx).y_S + 1.96*curves_full(expIdx).sem_S;
    curves_full(expIdx).ciUp_C = curves_full(expIdx).y_C + 1.96*curves_full(expIdx).sem_C;

    curves_full(expIdx).ciLow_SmI = curves_full(expIdx).y_SmI - 1.96*curves_full(expIdx).sem_SmI;
    curves_full(expIdx).ciLow_S = curves_full(expIdx).y_S - 1.96*curves_full(expIdx).sem_S;
    curves_full(expIdx).ciLow_C = curves_full(expIdx).y_C - 1.96*curves_full(expIdx).sem_C;

    % Setting zero boundaries before plotting
    curves_full(expIdx).y_SmI(curves_full(expIdx).y_SmI < 0) = 0;
    curves_full(expIdx).y_S(curves_full(expIdx).y_S < 0) = 0;
    curves_full(expIdx).y_C(curves_full(expIdx).y_C < 0) = 0;

    curves_full(expIdx).ciUp_SmI(curves_full(expIdx).ciUp_SmI < 0) = 0;
    curves_full(expIdx).ciUp_S(curves_full(expIdx).ciUp_S < 0) = 0;
    curves_full(expIdx).ciUp_C(curves_full(expIdx).ciUp_C < 0) = 0;

    curves_full(expIdx).ciLow_SmI(curves_full(expIdx).ciLow_SmI < 0) = 0;
    curves_full(expIdx).ciLow_S(curves_full(expIdx).ciLow_S < 0) = 0;
    curves_full(expIdx).ciLow_C(curves_full(expIdx).ciLow_C < 0) = 0;

    % Make CI relative to mean again
    curves_full(expIdx).ciUp_SmI = curves_full(expIdx).ciUp_SmI - curves_full(expIdx).y_SmI;
    curves_full(expIdx).ciUp_S = curves_full(expIdx).ciUp_S - curves_full(expIdx).y_S;
    curves_full(expIdx).ciUp_C = curves_full(expIdx).ciUp_C - curves_full(expIdx).y_C;

    curves_full(expIdx).ciLow_SmI = -(curves_full(expIdx).ciLow_SmI - curves_full(expIdx).y_SmI);
    curves_full(expIdx).ciLow_S = -(curves_full(expIdx).ciLow_S - curves_full(expIdx).y_S);
    curves_full(expIdx).ciLow_C = -(curves_full(expIdx).ciLow_C - curves_full(expIdx).y_C);

    hSmI = shadedErrorBar(time, curves_full(expIdx).y_SmI,[curves_full(expIdx).ciUp_SmI;curves_full(expIdx).ciLow_SmI], {'Color',colors_full(3,:),'LineWidth',2},   true);
    hS   = shadedErrorBar(time, curves_full(expIdx).y_S,[curves_full(expIdx).ciUp_S;curves_full(expIdx).ciLow_S],   {'Color',colors_full(1,:),'LineWidth',1.5}, true);
    hC   = shadedErrorBar(time, curves_full(expIdx).y_C,[curves_full(expIdx).ciUp_C;curves_full(expIdx).ciLow_C],   {'Color',colors_full(2,:),'LineWidth',1.5}, true);

    % One-tailed (upper) empirical p-values: P(null >= obs)
    obs_S   = curves_full(expIdx).y_S(:)';
    obs_C   = curves_full(expIdx).y_C(:)';
    obs_SmI = curves_full(expIdx).y_SmI(:)';
    % obs_CmI = curves_full(expIdx).y_CmI(:)';

    null_S   = curves_full(expIdx).null_S;
    null_C   = curves_full(expIdx).null_C;
    null_SmI = curves_full(expIdx).null_SmI;
    null_SmI(null_SmI<0) = 0;
    % null_CmI = curves_full(expIdx).null_CmI;

    Nn_S   = numel(null_S);
    Nn_C   = numel(null_C);
    Nn_SmI = numel(null_SmI);
    % Nn_CmI = numel(null_CmI);

    % One-tailed upper: P(null >= obs)
    p_S   = arrayfun(@(v) (sum(null_S   >= v) + 1) / (Nn_S   + 1), obs_S);
    p_C   = arrayfun(@(v) (sum(null_C   >= v) + 1) / (Nn_C   + 1), obs_C);
    p_SmI = arrayfun(@(v) (sum(null_SmI >= v) + 1) / (Nn_SmI + 1), obs_SmI);
    % p_CmI = arrayfun(@(v) (sum(null_CmI >= v) + 1) / (Nn_CmI + 1), obs_CmI);

    % BH-FDR over post-stimulus window
    mask = time >= 0;
    q    = 0.05;

    h_S   = false(size(p_S));
    h_C   = false(size(p_C));
    h_SmI = false(size(p_SmI));
    % h_CmI = false(size(p_CmI));

    
    [hs,  ~] =  bh_fdr(p_S(mask),   q, 'dep');
    [hc,  ~] = bh_fdr(p_C(mask),   q, 'dep');
    [hsi, ~] = bh_fdr(p_SmI(mask), q, 'dep');

    h_S(mask)   = hs;
    h_C(mask)   = hc;
    h_SmI(mask) = hsi;

    % Significance markers (staggered below yTop)
    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    plot(time(h_S),   (yTop - offsets(1)*ySpan)*ones(nnz(h_S),  1), 'o', 'Color',colors_full(1,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time(h_C),   (yTop - offsets(2)*ySpan)*ones(nnz(h_C),  1), 'o', 'Color',colors_full(2,:), 'MarkerSize',4, 'LineWidth',1.0);
    plot(time(h_SmI), (yTop - offsets(3)*ySpan)*ones(nnz(h_SmI),1), 'o', 'Color',colors_full(3,:), 'MarkerSize',4, 'LineWidth',1.0);
    % plot(time(h_CmI), (yTop - offsets(4)*ySpan)*ones(nnz(h_CmI),1), 'o', 'Color',colors_full(4,:), 'MarkerSize',4, 'LineWidth',1.0);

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
    title(plot_labels{expIdx});

    if expIdx == numel(experimental_groups)
        legend([hS.mainLine, hC.mainLine, hSmI.mainLine,  xStimOn, xMRT], ...
            {'I(S;R)', 'I(R;C)', 'Pure Stimulus [S−I]',  ...
             'Stim on/off', 'Median RT'}, 'Location',[0.83,0.41,0.26,0.25]);
    else
    end
    if expIdx==1
    else
        yticklabels([]); ylabel([]);
    end
end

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

plot_filename = [params.plotsPath, 'info_full_old_design'];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');


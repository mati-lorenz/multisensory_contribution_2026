% Script to plot Fig. 4 (information profiles, old experimental design) for 
% Zanchi et al. (2026) Multisensory contribution to texture discrimination 
% in head-fixed mice 
%
% [ANIMAL] version: same analysis for each individual mouse (one figure per
% mouse) and with stats across animals instead of across cells. Edits tagged [ANIMAL].

clear all; close all; clc;

rng(0)
[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = fullfile(locscript, '..'); 
params.dataPath     = fullfile(params.mainPath,"0_data","external");
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
% params.resultsPath  = fullfile(params.mainPath,'2_results');
params.resultsPath = 'C:\Users\cel89\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';

RESULTS_FILE = fullfile(params.resultsPath, 'old_design_results.mat');
load(RESULTS_FILE);
params.plotsPath = 'C:\Users\cel89\MIT Dropbox\Marco Celotto\Various\Zanchi\plots';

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

    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
    animal_id.(groupLabel) = strings(0,1); % [ANIMAL] animal ID of each pooled cell
    rt_id.(groupLabel)     = strings(1,0); % [ANIMAL] animal ID of each pooled RT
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
        
                animal_id.(expCondition) = [animal_id.(expCondition); repmat(string(subjLab), size(i_sr.(subjLab).(sessLab),1), 1)]; % [ANIMAL]
                pooledRTs = [pooledRTs, sessInfo.(subjLab).(sessLab).RTs'];
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition), sessInfo.(subjLab).(sessLab).RTs'];
                rt_id.(expCondition) = [rt_id.(expCondition), repmat(string(subjLab), 1, numel(sessInfo.(subjLab).(sessLab).RTs))]; % [ANIMAL]
            end
        end
    end
end


%%
%% Plot: I(S;R), I(R;C), Pure Stimulus [S-I], Pure Choice [C-I] with one-tailed FDR

stats_to_use = 'permutation'; % either 'ttest' or 'permutation'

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

% Median RT per condition
medianRT_condition = struct();
for ii = 1:numel(experimental_groups)
    gl = experimental_groups{ii}; if iscell(gl), gl = gl{1}; end
    if exist('pooledRTs_condition','var') && isfield(pooledRTs_condition,gl) && ~isempty(pooledRTs_condition.(gl))
        rt_u = pooledRTs_condition.(gl);                                       % [ANIMAL]
        if unit ~= "animals", rt_u = rt_u(rt_id.(gl) == unit); end
        medianRT_condition.(gl) = prctile(rt_u, 50);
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
    % [ANIMAL] restrict to one mouse, or collapse to one row per animal
    aid = animal_id.(gl);
    Xsr = applyUnit(pooled_i_sr.(gl), aid, unit);
    Xrc = applyUnit(pooled_i_rc.(gl), aid, unit);
    Xii = applyUnit(pooled_ii.(gl),   aid, unit);
    curves_full(expIdx).gl = gl;
    if size(Xsr,1) < 2, continue; end

    % Means over cells
    stim_mean   = squeeze(mean(Xsr(:,:,1), 1));
    choice_mean = squeeze(mean(Xrc(:,:,1), 1));
    inter_mean  = squeeze(mean(Xii(:,:,1), 1));

    % SEMs over cells
    nS = max(1, size(Xsr,1));
    nC = max(1, size(Xrc,1));
    nI = max(1, size(Xii, 1));
    
    % Pure (difference) curves
    y_SmI   = stim_mean   - inter_mean;
    
    % Shuffle null distributions (pre-stim window)
    null_S = mean(Xsr(:,30:stim_start_frame,2:end), 1);
    null_C = mean(Xrc(:,30:stim_start_frame,2:end), 1);

    null_SmI = mean(Xsr(:,30:stim_start_frame,2:end) - ...
                    Xii(:,30:stim_start_frame,2:end), 1);

    % Nul subtract
    stim_mean   = stim_mean   - mean(null_S(:));
    choice_mean = choice_mean - mean(null_C(:));
    y_SmI = y_SmI - mean(null_SmI(:));

    % Full info across cells
    % [ANIMAL] across animals: subtract each animal's own shuffle-null mean (row-wise).
    % Otherwise the original global null mean. The mean profiles are identical either way.
    if unit == "animals"
        b_S   = mean(Xsr(:,30:stim_start_frame,2:end), [2 3]);
        b_C   = mean(Xrc(:,30:stim_start_frame,2:end), [2 3]);
        b_SmI = mean(Xsr(:,30:stim_start_frame,2:end) - Xii(:,30:stim_start_frame,2:end), [2 3]);
    else
        b_S = mean(null_S(:)); b_C = mean(null_C(:)); b_SmI = mean(null_SmI(:));
    end
    stim_cells = squeeze(Xsr(:,:,1)) - b_S;
    choice_cells = squeeze(Xrc(:,:,1)) - b_C;
    SmI_cells = squeeze((Xsr(:,:,1)-Xii(:,:,1))) - b_SmI;

    % SEM
    stim_sem = squeeze(std(stim_cells) / sqrt(nS));
    choice_sem = squeeze(std(choice_cells) / sqrt(nC));
    sem_SmI = squeeze(std(SmI_cells,[],1) / sqrt(nI));

    % Store
    curves_full(expIdx).gl       = gl;
    curves_full(expIdx).y_S      = stim_mean;
    curves_full(expIdx).y_C      = choice_mean;
    curves_full(expIdx).sem_S    = stim_sem;
    curves_full(expIdx).sem_C    = choice_sem;
    curves_full(expIdx).cells_S  = stim_cells;   % [ANIMAL] was curves(...): needed by the 'ttest' branch
    curves_full(expIdx).cells_C  = choice_cells; % [ANIMAL]
    curves_full(expIdx).y_SmI    = y_SmI;
    curves_full(expIdx).sem_SmI  = sem_SmI;
    curves_full(expIdx).cells_SmI = SmI_cells;   % [ANIMAL]
    curves_full(expIdx).null_S   = null_S(:);
    curves_full(expIdx).null_C   = null_C(:);
    curves_full(expIdx).null_SmI = null_SmI(:);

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
all_profiles = figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tl = tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact'); title(tl, char(unit), 'Interpreter', 'none'); % [ANIMAL]

null_hyp = figure('Position',[100,100,300*numel(experimental_groups),500],'Color','w');
tl = tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact'); title(tl, char(unit), 'Interpreter', 'none'); % [ANIMAL]

for expIdx = 1:numel(experimental_groups)
    gl = curves_full(expIdx).gl;
    if ~isfield(curves_full,'y_S') || isempty(curves_full(expIdx).y_S), continue; end % [ANIMAL] condition absent for this unit
    if unit == "animals", zc = tinv(0.975, size(curves_full(expIdx).cells_S,1)-1); else, zc = 1.96; end % [ANIMAL]

    % Shaded curves
    % mkEB = @(y, sem) [sem(:)'; min(sem(:)', y(:)')];  % upper=sem, lower=clamped to not go below 0

    % Compute upper / lower CI bounds 
    curves_full(expIdx).ciUp_SmI = curves_full(expIdx).y_SmI + zc*curves_full(expIdx).sem_SmI;
    curves_full(expIdx).ciUp_S = curves_full(expIdx).y_S + zc*curves_full(expIdx).sem_S;
    curves_full(expIdx).ciUp_C = curves_full(expIdx).y_C + zc*curves_full(expIdx).sem_C;

    curves_full(expIdx).ciLow_SmI = curves_full(expIdx).y_SmI - zc*curves_full(expIdx).sem_SmI;
    curves_full(expIdx).ciLow_S = curves_full(expIdx).y_S - zc*curves_full(expIdx).sem_S;
    curves_full(expIdx).ciLow_C = curves_full(expIdx).y_C - zc*curves_full(expIdx).sem_C;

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
    meanSh_S = curves_full(expIdx).null_S; % [ANIMAL] also needed for the null figure when stats_to_use = 'ttest'
    switch stats_to_use
        case 'ttest'
            [~,p_S]=ttest(curves_full(expIdx).cells_S,0,"Tail","right");
            [~,p_C]=ttest(curves_full(expIdx).cells_C,0,"Tail","right");
            [~,p_SmI]=ttest(curves_full(expIdx).cells_SmI,0,"Tail","right");
        case 'permutation'

            % Readding the mean shuff null to the baseline to compute pvalues, 
            % since it was subtracted to compute the mean profiles
            meanSh_S = curves_full(expIdx).null_S;
            N_null   = numel(meanSh_S(:));
            p_S = (sum(curves_full(expIdx).y_S+mean(meanSh_S)<meanSh_S(:))+1)/(N_null + 1);
            
            meanSh_C = curves_full(expIdx).null_C;
            N_null   = numel(meanSh_C(:));
            p_C = (sum(curves_full(expIdx).y_C+mean(meanSh_C)<meanSh_C(:))+1)/(N_null + 1);

            meanSh_SmI = curves_full(expIdx).null_SmI;
            N_null   = numel(meanSh_SmI(:));
            p_SmI = (sum(curves_full(expIdx).y_SmI+mean(meanSh_SmI)<meanSh_SmI(:))+1)/(N_null + 1);
    end

    % BH-FDR over post-stimulus window
    mask = time >= 0;
    q    = 0.05;

    h_S   = false(size(p_S));
    h_C   = false(size(p_C));
    h_SmI = false(size(p_SmI));

    
    [hs,  ~] =  bh_fdr(p_S(mask),   q, 'dep');
    [hc,  ~] = bh_fdr(p_C(mask),   q, 'dep');
    [hsi, ~] = bh_fdr(p_SmI(mask), q, 'dep');

    h_S(mask)   = hs;
    h_C(mask)   = hc;
    h_SmI(mask) = hsi;
    % h_SmI(h_S==0)=0;

    % Plot all info theory lines
    figure(all_profiles)
    nexttile(expIdx); hold on; % [ANIMAL] explicit tile
    % Significance markers (staggered below yTop)
    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    hSmI = shadedErrorBar(time, curves_full(expIdx).y_SmI,[curves_full(expIdx).ciUp_SmI;curves_full(expIdx).ciLow_SmI], 'LineProps', {'Color',colors_full(3,:),'LineWidth',2},   'PatchSaturation',0.3);
    hS   = shadedErrorBar(time, curves_full(expIdx).y_S,[curves_full(expIdx).ciUp_S;curves_full(expIdx).ciLow_S], 'LineProps',   {'Color',colors_full(1,:),'LineWidth',1.5},   'PatchSaturation',0.3);
    hC   = shadedErrorBar(time, curves_full(expIdx).y_C,[curves_full(expIdx).ciUp_C;curves_full(expIdx).ciLow_C], 'LineProps',   {'Color',colors_full(2,:),'LineWidth',1.5},   'PatchSaturation',0.3);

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

    % Plot shuff null hypothesis
    figure(null_hyp)
    nexttile(expIdx); hold on; % [ANIMAL] explicit tile

    % Significance markers (staggered below yTop)
    ylim(common_ylim);
    yl = ylim; yl = yl*1.2; yTop = yl(2); ySpan = yl(2) - yl(1);
    offsets = [0.05, 0.09, 0.13, 0.17];  % fraction below yTop
    ylim(yl);

    hS   = plot(time, curves_full(expIdx).y_S, 'color',colors_full(1,:), 'LineWidth',2);
    plot(time(h_S),   (yTop - offsets(1)*ySpan)*ones(nnz(h_S),  1), 'o', 'Color',colors_full(1,:), 'MarkerSize',4, 'LineWidth',1.0);
    % plot(time(h_CmI), (yTop - offsets(4)*ySpan)*ones(nnz(h_CmI),1), 'o', 'Color',colors_full(4,:), 'MarkerSize',4, 'LineWidth',1.0);

    prcLine = yline(prctile(meanSh_S(:),95)-mean(meanSh_S(:)),'r','LineWidth',2);
    yline(0,'k','LineWidth',1)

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
        legend([hS, prcLine,  xStimOn, xMRT], ...
            {'I(S;R)', '95th null percentile', 'Stim on/off', 'Median RT'}, 'Location',[0.83,0.41,0.26,0.25]);
    else
    end
    if expIdx==1
    else
        yticklabels([]); ylabel([]);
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

plot_filename = [params.plotsPath, 'info_full_old_design_', char(unit)];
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

w = 20; h = 10;
set(gcf,'Units','centimeters','Position',[2 2 w h], ...
        'PaperUnits','centimeters','PaperSize',[w h], ...
        'PaperPosition',[0 0 w h],'PaperPositionMode','manual');

plot_filename = [params.plotsPath, 'info_full_nullhyp_old_design_', char(unit)];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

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

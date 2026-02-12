%% Pool behavioral results across sessions
% script used to analyze behaviroal performances, errors distributions and reaction times
% for the old experimental design

clear all; clc;

params.mainPath = '/Users/mlorenz/Documents/Projects/Ilaria';
params.dataPath = '/Users/mlorenz/Documents/Projects/Ilaria/empirical/0_data/external';
params.neuralPath = [params.dataPath,'/citeON_Results'];
params.behaviorPath = [params.dataPath,'/Behavior_Data'];
params.resultsPath = [params.mainPath,'/empirical/2_results'];

% load([params.resultsPath,'/info_analysis_remBaseline_26-Nov-2024.mat'])
% load([params.resultsPath,'/info_analysis_remBaseline_II_bignull11-Mar-2025.mat'])
load([params.resultsPath,'/info_analysis_remBaseline_II_bignull11-Mar-2025.mat'])



%% PLOT NEURAL RESULTS

%% Pooling neural resutls across sessions
clear pooled_i_sr pooled_i_rc experimental_groups

pooled_i_sr = [];
pooled_i_rc = [];
pooled_ii = [];

pooled_calcium_traces = [];
pooledRTs = [];
experimental_groups = {'pre','expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
plot_labels = {'Pre-expert','Expert','Trim','Fan','Trim + fan','Trim + mmz'};

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    pooled_i_sr.(groupLabel) = [];
    pooled_i_sr_fixedLick.(groupLabel) = [];
    pooled_i_sr_L_licks.(groupLabel) = [];
    pooled_i_sr_H_licks.(groupLabel) = [];
    pooled_i_rc.(groupLabel) = [];
    pooled_ii.(groupLabel) = [];
    i_sr_session.(groupLabel) = [];
    i_sr_fixedLick_session.(groupLabel) = [];
    i_sr_L_licks_session.(groupLabel) = [];
    i_sr_H_licks_session.(groupLabel) = [];

    i_rc_session.(groupLabel) = [];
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
                pooled_i_sr_fixedLick.(expCondition) = cat(1,pooled_i_sr_fixedLick.(expCondition),i_sr_fixedLick.(subjLab).(sessLab));
                pooled_i_sr_L_licks.(expCondition) = cat(1,pooled_i_sr_L_licks.(expCondition),i_sr_L_licks.(subjLab).(sessLab));
                pooled_i_sr_H_licks.(expCondition) = cat(1,pooled_i_sr_H_licks.(expCondition),i_sr_H_licks.(subjLab).(sessLab));
                pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
                pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));
                i_sr_session.(expCondition) = cat(1,i_sr_session.(expCondition),mean(i_sr.(subjLab).(sessLab),1));
                i_sr_fixedLick_session.(expCondition) = cat(1,i_sr_fixedLick_session.(expCondition),mean(i_sr_fixedLick.(subjLab).(sessLab),1));
                i_sr_L_licks_session.(expCondition) = cat(1,i_sr_L_licks_session.(expCondition),mean(i_sr_L_licks.(subjLab).(sessLab),1));
                i_sr_H_licks_session.(expCondition) = cat(1,i_sr_H_licks_session.(expCondition),mean(i_sr_H_licks.(subjLab).(sessLab),1));

                i_rc_session.(expCondition) = cat(1,i_rc_session.(expCondition),mean(i_rc.(subjLab).(sessLab),1));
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
                
                parfor is =1:n_shuffles
                    all_shuffled = all_shuffled_indices{is}; %randperm(length(all_indices));
                    s0idxsh = all_shuffled(1:length(s0idx));
                    s1idxsh = all_shuffled(length(s0idx)+1:end);
                    tmpPSTH_S0Sh(:,:,is) = mean(dff0(:,:,s0idxsh),3);
                    tmpPSTH_S1Sh(:,:,is) = mean(dff0(:,:,s1idxsh),3);
                end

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

%% Plot stimulus and choice information plots (across cells)
medianRT = median(pooledRTs,'omitnan');
xLimits = [0,4]; %s
yLimits = [-0.01, 0.13];
yLimits_fixedLick = [-0.01, 0.1];
tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames

threshold_percentile = 99.9;
% Find maximum vals
maxInfo = 0;
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    maxInfo = max([maxInfo, max(mean(pooled_i_sr.(groupLabel)(:,:,1),1))]);
    maxInfo = max([maxInfo, max(mean(pooled_i_rc.(groupLabel)(:,:,1),1))]);
end
time_axe = params.times;

figure()
tiledlayout('flow')
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    nexttile
    hold on
    tmpMEAN = mean(pooled_ii.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_ii.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=2*std(pooled_ii.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_ii.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    null_pool = mean(pooled_ii.(groupLabel)(:,:,2:end),1); % - mean(pooled_i_sr.(groupLabel)(:,:,2:end),'all');
    significant_points = squeeze(tmpMEAN-tmpSh) > prctile(null_pool-mean(null_pool,"all"),threshold_percentile,[2, 3]);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y); hold on
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
    if expIdx == 1
        legend([h1 h2],'Stimulus onset', 'Median RT')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' II(S;R;C) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
end
sgtitle('II(S;R;C) over time per experimental condition')
saveas(gcf,'intersection_old_design', 'eps')



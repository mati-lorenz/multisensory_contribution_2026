%% Pool behavioral results across sessions
% script used to analyze behaviroal performances, errors distributions and reaction times
% for the old experimental design

clear all; clc;

params.mainPath = '/Users/mlorenz/Documents/Projects/texture_discrimination';
params.dataPath = '/Users/mlorenz/Documents/Projects/texture_discrimination/empirical/0_data/external';
params.neuralPath = [params.dataPath,'/citeON_Results'];
params.behaviorPath = [params.dataPath,'/Behavior_Data'];
params.resultsPath = [params.mainPath,'/2_results'];

% load([params.resultsPath,'/info_analysis_remBaseline_26-Nov-2024.mat'])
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

%% Plot conditional PSTHs (activity for go and no go tones separately)
xLimits = [1.3,3]; %s
TW_start = 1.5;

figPSTH_andDiff = figure();
figPSTH = figure(); figCascadePSTHdiff = figure();
% Initialize an array to store axes handles
axPSTH_andDiffleft  = gobjects(1, numel(experimental_groups));
axPSTH_andDiffright = gobjects(1, numel(experimental_groups));
clear h
time_axe = params.times;
threshold_percentile=95;
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    TW_end = TW_start + medianRT_condition.(groupLabel);
    
    figure(figPSTH_andDiff);
    axPSTH_andDiffleft(expIdx)  = subplot(numel(experimental_groups),2,(2*expIdx)-1);
    hold on
    tmpMEAN_S0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0,1);
    tmpMEAN_S1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1,1);
    h{1}=plot(params.times,tmpMEAN_S0,'r');
    h{2}=plot(params.times,tmpMEAN_S1,'b');
    tmpSEM_S0=std(pooled_calcium_traces.(groupLabel).PSTH.S0,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S0,1));
    tmpSEM_S1=std(pooled_calcium_traces.(groupLabel).PSTH.S1,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1));
    shadedErrorBar(params.times,tmpMEAN_S0,tmpSEM_S0,'r')
    shadedErrorBar(params.times,tmpMEAN_S1,tmpSEM_S1,'b')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlabel('Time [s]')
    ylabel('\Delta F / F0')
    xlim([xLimits(1),xLimits(2)])
    % ylim([-0.1,0.1])
    title([plot_labels{expIdx}, ', ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
    if expIdx == 1
        legend([h{1} h{2}], 'No go', 'Go')
    end
    
    axPSTH_andDiffright(expIdx)  = subplot(numel(experimental_groups),2,(2*expIdx));
    hold on
    PSTHdiff   = pooled_calcium_traces.(groupLabel).PSTH.S1   - pooled_calcium_traces.(groupLabel).PSTH.S0;
    PSTHdiffSh = pooled_calcium_traces.(groupLabel).PSTH.S1Sh - pooled_calcium_traces.(groupLabel).PSTH.S0Sh;
    tmpMEAN_diff   = mean(PSTHdiff,1);
    tmpMEAN_diffSh = mean(PSTHdiffSh,1);
    plot(params.times,tmpMEAN_diff,'k')
    tmpSEM_diff=std(PSTHdiff,[],1)/sqrt(size(PSTHdiff,1));
    shadedErrorBar(params.times,tmpMEAN_diff,tmpSEM_diff,'k')

    threshold_value = prctile(tmpMEAN_diffSh, threshold_percentile,3);
    significant_points = abs(tmpMEAN_diff) > abs(threshold_value);
    plot(time_axe(significant_points),tmpMEAN_diff(significant_points),'o')

    xline(1.5,'k--')
    xline(1.5+medianRT_condition.(groupLabel),'r--')
    yline(0,'k--')
    xlabel('Time [s]')
    ylabel('\Delta F / F0')
    xlim([xLimits(1),xLimits(2)])
    % ylim([-0.1,0.1])
    title(['S_1-S_0 ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
    
    
    figure(figPSTH)
    subplot(3,2,expIdx)
    hold on
    tmpMEAN_S0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0,1);
    tmpMEAN_S1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1,1);
    h{1}=plot(params.times,tmpMEAN_S0,'r');
    h{2}=plot(params.times,tmpMEAN_S1,'b');
    tmpSEM_S0=std(pooled_calcium_traces.(groupLabel).PSTH.S0,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S0,1));
    tmpSEM_S1=std(pooled_calcium_traces.(groupLabel).PSTH.S1,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1));
    shadedErrorBar(params.times,tmpMEAN_S0,tmpSEM_S0,'r')
    shadedErrorBar(params.times,tmpMEAN_S1,tmpSEM_S1,'b')
    xline(1.5,'k--')
    xline(1.5+medianRT_condition.(groupLabel),'r--')
    xlabel('Time [s]')
    ylabel('\Delta F / F0')
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ', ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
    if expIdx == 1
        legend([h{1} h{2}], 'No go', 'Go')
    end
    
    figure(figCascadePSTHdiff)
    subplot(3,2,expIdx)
    hold on
    pltY = pooled_calcium_traces.(groupLabel).PSTH.S1-pooled_calcium_traces.(groupLabel).PSTH.S0;
    imagesc(params.times,1:size(pltY,1),pltY,[-0.3,0.3])
    xline(TW_start,'k--','linewidth',2)
    xline(TW_end,'r--','linewidth',2)
    c=colorbar();
    %caxis([0,maxInfoCascade])
    ylabel(c,'Go - no-go activity','FontSize',8,'Rotation',270);
    ylim([1,size(pltY,1)])
    xlim([xLimits(1),xLimits(2)])
    xlabel('Time from tone onset [s]')
    ylabel('Neurons')
    title([groupLabel])

end
figure(figPSTH)
sgtitle(['Mean \DeltaF/F0 traces at fixed stimulus, all cells'])
linkaxes(axPSTH_andDiffleft, 'xy')
linkaxes(axPSTH_andDiffright, 'xy')

figure(figCascadePSTHdiff)
sgtitle(['Difference in \DeltaF/F0 traces at fixed stimulus (Go - no-go), all cells'])

% Main information theoretic analysis of Ilaria's data
% Analysis of data collected with old experimental design up to Dec. 2022
% This includes computing information at fixed lick, to rule out the motor
% confounder from stim info

%clear all; close all; clc;
rng(1);

tic;
% Load data
params.mainPath = '/home/matias/Documents/Projects/texture_discrimination';
params.dataPath = '/home/matias/Documents/Projects/texture_discrimination/0_data/external';
params.neuralPath = [params.dataPath,'/citeON_Results'];
params.behaviorPath = [params.dataPath,'/Behavior_Data'];
params.resultsPath = [params.mainPath,'/2_results'];


addpath(genpath('/home/matias/Documents/Projects/MINT'))
addpath(genpath(params.mainPath))
addpath(genpath(params.dataPath))
% rmpath(genpath('/Users/panz/Documents/Projects/Ilaria/text_discrimination/MINT_old'))


% sessions to skip due to missing data or various issues
sessions_to_skip = {'20220303','subject180';'20211126','subject102';'20221207','subject862';'20221207','subject863'};
subjects_to_skip = ["subject182","subject98","subject102","subject103","subject180","subject195","subject862"]; %,"subject863"

% Global parameters
params.acquisition_rate = 30; % Hz
params.tFrames = 125; % time frames in each trial
params.trial_duration = params.tFrames/params.acquisition_rate; % seconds
params.frames = 1:params.tFrames;
params.times = params.frames/params.acquisition_rate;
params.baselineTime = 1.5;
params.baselineTime = floor(params.acquisition_rate*params.baselineTime); % convert to frames
params.doPlot = 0;
params.doII = 1;
params.doMI = 0;
params.remBaselineTrials = 1; % cut baseline trials (e.g. for fan sessions)

% Information-theoretic parameters
opts.verbose = false;
opts.bias = 'plugin';
opts.xtrp = 1;
opts.btsp = 0; % set to 0 because I implement shuffling by hand in a time-consistent way
params.nShuff = 35; %10; %
opts.bin_method = {'eqpop', 'none'};
opts.n_bins = {4}; % number of bins used to discretize neural response, the larger the number of trials the larger we can set this values (but it should be consistent across sessions)
opts.nh_perm = opts.btsp;
opts.computeNulldist = false;
opts.pid_constrained= false;
opts.n_samples = 0;
opts.shuffling = {'A'};
opts.dim_shuffle = {'Trials'};
opts.suppressWarnings=true;

% Info parameters for binning selection
opts_binRange.verbose = false;
opts_binRange.method = "dr";
opts_binRange.bias = 'pt';
opts_binRange.btsp = 0; % No null hypothesis calculation to determine # bins
opts_binRange.bin_methodY = 'eqpop';
opts_binRange.bins_range = 2:12; % #bins for optimal binning selection
opts.nullhyp = 1;

params.nullPrctile = 95; % Percentile of the null distribution that we plot

% Structures initialization
%batches = dir([params.mainPath,'/data/batch*']);
batches = dir(fullfile(params.neuralPath,'batch*'));
params.conditionsLabels = {'pre';'expert with whiskers';'trim';'fan';'mmz';'contr'}; % keywords used for condition name seach in the xlsx file
sess4Condition = struct; % number of sessions in each experimental condition
sessInfo = struct; % Properties of each session
i_sr = []; i_sr_fixedLick = []; i_rc=[]; ii = []; % empty structures for stimulus and choice info
% i_rl = [];
% i_rlsmall = [];
% i_sr_L_licks = []; i_sr_H_licks = [];
% i_sr_binRange = []; i_rc_binRange = []; % empty structures for stimulus and choice info varying bin size
subjects = {};
for bIdx = 1:numel(batches)-1 % Loop over experimental batches
%for bIdx = numel(batches)
    bName = batches(bIdx).name;
    subjects.(bName) = dir([params.neuralPath,'/',bName,'/']);
    %subjects.(bName) = subjects.(bName)(~ismember({subjects.(bName).name}, {'.', '..', '.DS_Store'}));
    subjects.(bName) = subjects.(bName)(~startsWith({subjects.(bName).name}, '.') );
    for subjIdx = 1:numel(subjects.(bName)) % Loop over subjects
        subjName = subjects.(bName)(subjIdx).name;
           
        if sum(strcmp(subjName,subjects_to_skip)) > 0
            subjName
            continue;
        end
        sprintf('the subject that remained is %s',subjName)

        BetweenSessionData = readtable(fullfile(params.behaviorPath,bName,subjName,['BetweenSessionData_Subject',subjName(8:end),'.xlsx']));
        sessDates = table2array(BetweenSessionData(:,1));
        sessComments = table2array(BetweenSessionData(:,17));
        
        sessions.(bName).(subjName) = dir([params.neuralPath,'/',bName,'/',subjName,'/2*']);

        for sessIdx = 1:numel(sessions.(bName).(subjName)) % Loop over sessions
            
            disp(['Computing ',bName,' ',subjName,' session ',num2str(sessIdx),'/',num2str(numel(sessions.(bName).(subjName)))]);
            disp(datetime('now','TimeZone','local','Format','HH:mm:ss'))

            
            % Load data and get information about current session (session
            % type, number of cells, number of trials, etc..)
            [data,sessInfo,sess4Condition,sessName] = ...
                load_data_and_session_info_v3(sessIdx,sessions,sessInfo,sessDates,sessComments,sess4Condition,bName,subjName,params,sessions_to_skip);
            
            if ~isempty(data)
                % Compute dF/F0 signals and plot PSTHs
                [data,sessInfo,idx] = compute_dF_F0_and_PSTHs(data,sessInfo,subjName,sessName,params);

                calcium_traces.(subjName).(sessName).dF_F0 = data.dF_F0;
                calcium_traces.(subjName).(sessName).idx = idx;
                
                % Compute stimulus and choice information
                if params.doMI
                    disp('Computing mutual information')
                    % [i_sr,i_rc,ii,i_sr_fixedLick,i_sr_L_licks,i_sr_H_licks] = MI_analysis_v3(data,sessInfo,i_sr,i_rc,ii,i_sr_fixedLick,i_sr_L_licks,i_sr_H_licks,subjName,sessName,params,opts);
                    [i_sr,i_rc,ii] = MI_analysis_v3_simplified(data,sessInfo,i_sr,i_rc,ii,subjName,sessName,params,opts);
                end
%                 % Control optimal number of bins for responses discretization
%                 [i_sr_binRange,i_rc_binRange] = ...
%                     optimal_MI_bins(data,i_sr,i_rc,i_sr_binRange,i_rc_binRange,sessInfo,opts_binRange,subjName,sessName,params);
            end
        end
    end
end

save([params.resultsPath,'/subject863',date]);
totTime = toc;

% %% PLOT NEURAL RESULTS
% load([params.resultsPath,'/oldresults_lick_info_halfsecond',date])
% %% Pooling neural resutls across sessions
% clear pooled_i_sr pooled_i_rc experimental_groups
% 
% pooled_i_sr = [];
% pooled_i_rc = [];
% pooled_ii = [];
% 
% pooled_calcium_traces = [];
% pooledRTs = [];
% experimental_groups = {'pre','expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
% plot_labels = {'Pre-expert','Expert','Trim','Fan','Trim + fan','Trim + mmz'};
% 
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     pooled_i_sr.(groupLabel) = [];
%     pooled_i_sr_fixedLick.(groupLabel) = [];
%     pooled_i_sr_L_licks.(groupLabel) = [];
%     pooled_i_sr_H_licks.(groupLabel) = [];
%     pooled_i_rc.(groupLabel) = [];
%     pooled_ii.(groupLabel) = [];
%     i_sr_session.(groupLabel) = [];
%     i_sr_fixedLick_session.(groupLabel) = [];
%     i_sr_L_licks_session.(groupLabel) = [];
%     i_sr_H_licks_session.(groupLabel) = [];
% 
%     i_rc_session.(groupLabel) = [];
%     ii_session.(groupLabel) = [];
% 
%     pooled_calcium_traces.(groupLabel).PSTH.S0 = [];
%     pooled_calcium_traces.(groupLabel).PSTH.S1 = [];
%     BP_condition.(groupLabel) = [];
%     pooledRTs_condition.(groupLabel) = [];
% end
% 
% % pool information resulta within condition (pool neurons)
% subjects = fieldnames(i_sr);
% for subj = 1:numel(subjects)
%     subjLab = subjects{subj};
%     sessions_subj =  fieldnames(i_sr.(subjLab));
%     for sess = 1:numel(sessions_subj)
%         sessLab = sessions_subj{sess};
%         if isfield(sessInfo.(subjLab).(sessLab),'condition')
%             expCondition = sessInfo.(subjLab).(sessLab).condition;
%             if sum(strcmp([experimental_groups{:}],expCondition)) > 0
%                 if strcmp(expCondition,'expertWithWhiskersfan')
%                     expCondition = 'fan';
%                 end
%                 pooled_i_sr.(expCondition) = cat(1,pooled_i_sr.(expCondition),i_sr.(subjLab).(sessLab));
%                 pooled_i_sr_fixedLick.(expCondition) = cat(1,pooled_i_sr_fixedLick.(expCondition),i_sr_fixedLick.(subjLab).(sessLab));
%                 pooled_i_sr_L_licks.(expCondition) = cat(1,pooled_i_sr_L_licks.(expCondition),i_sr_L_licks.(subjLab).(sessLab));
%                 pooled_i_sr_H_licks.(expCondition) = cat(1,pooled_i_sr_H_licks.(expCondition),i_sr_H_licks.(subjLab).(sessLab));
%                 pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
%                 pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));
%                 i_sr_session.(expCondition) = cat(1,i_sr_session.(expCondition),mean(i_sr.(subjLab).(sessLab),1));
%                 i_sr_fixedLick_session.(expCondition) = cat(1,i_sr_fixedLick_session.(expCondition),mean(i_sr_fixedLick.(subjLab).(sessLab),1));
%                 i_sr_L_licks_session.(expCondition) = cat(1,i_sr_L_licks_session.(expCondition),mean(i_sr_L_licks.(subjLab).(sessLab),1));
%                 i_sr_H_licks_session.(expCondition) = cat(1,i_sr_H_licks_session.(expCondition),mean(i_sr_H_licks.(subjLab).(sessLab),1));
% 
%                 i_rc_session.(expCondition) = cat(1,i_rc_session.(expCondition),mean(i_rc.(subjLab).(sessLab),1));
%                 ii_session.(expCondition) = cat(1,ii_session.(expCondition),mean(ii.(subjLab).(sessLab),1));
% 
%                 tmpPSTH_S0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,calcium_traces.(subjLab).(sessLab).idx.S0),3);
%                 pooled_calcium_traces.(expCondition).PSTH.S0 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0,tmpPSTH_S0);
%                 tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,calcium_traces.(subjLab).(sessLab).idx.S1),3);
%                 pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);
% 
%                 if params.remBaselineTrials
%                     BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaseline];
%                 else
%                     BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performance];
%                 end
% 
%                 pooledRTs = [pooledRTs, sessInfo.(subjLab).(sessLab).RTs'];
%                 pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition), sessInfo.(subjLab).(sessLab).RTs'];
%             end
%         end
%     end
% end
% 
% %% Plot stimulus and choice information plots (across cells)
% plot_sess = true;
% medianRT = median(pooledRTs,'omitnan');
% xLimits = [0,4]; %s
% yLimits = [-0.01, 0.13];
% yLimits_fixedLick = [-0.01, 0.1];
% tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
% tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames
% 
% % Find maximum vals
% maxInfo = 0;
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     maxInfo = max([maxInfo, max(mean(pooled_i_sr.(groupLabel)(:,:,1),1))]);
%     maxInfo = max([maxInfo, max(mean(pooled_i_rc.(groupLabel)(:,:,1),1))]);
% end
% 
% figure()
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
%     medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
%     subplot(numel(experimental_groups),2,2*expIdx-1)
%     hold on
%     tmpMEAN = mean(pooled_i_sr.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_i_sr.(groupLabel)(:,:,2:end),3),'all');
%     plot(params.times,tmpMEAN-tmpSh)
%     tmpSEM=std(pooled_i_sr.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
%     %plot(params.times,prctile(squeeze(mean(pooled_i_sr.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
%     yline(0,'--')
%     h1=xline(1.5,'r--');
%     h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
%     if expIdx == 1
%         legend([h1 h2],'Stimulus onset', 'Median RT')
%     end
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits(1),yLimits(2)])
%     xlim([xLimits(1),xLimits(2)])
%     title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
%     subplot(numel(experimental_groups),2,(expIdx*2))
%     hold on
% 
% %     tmpMEAN = mean(pooled_i_rc.(groupLabel)(:,:,1),1);
% %     tmpSh = mean(mean(pooled_i_rc.(groupLabel)(:,:,2:end),3),1);
%     tmpMEAN = mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),3),'all');
% 
%     plot(params.times,tmpMEAN-tmpSh)
%     %tmpSEM=std(pooled_i_rc.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_rc.(groupLabel),1));
%     tmpSEM=std(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_fixedLick.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
%     %plot(params.times,prctile(squeeze(mean(pooled_i_rc.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
%     yline(0,'--')
%     xline(1.5,'r--')
%     xline(1.5+medianRT_condition.(groupLabel),'b--')
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits(1),yLimits(2)])
%     xlim([xLimits(1),xLimits(2)])
%     title([plot_labels{expIdx}, ' fixed lick I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
% end
% %sgtitle(['I(S;R) and I(R;C) over time per experimental condition'])
% sgtitle(['Stimulus information over time per experimental condition'])
% 
% % Plot fixed Lick stimulus
% figure()
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
%     subplot(numel(experimental_groups),1,expIdx)
%     hold on
%     tmpMEAN = mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),3),'all');
%     plot(params.times,tmpMEAN-tmpSh)
%     tmpSEM=std(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_fixedLick.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
%     %plot(params.times,prctile(squeeze(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
%     yline(0,'--')
%     xline(1.5,'r--')
%     xline(1.5+medianRT_condition.(groupLabel),'b--')
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits_fixedLick(1),yLimits_fixedLick(2)])
%     xlim([xLimits(1),xLimits(2)])
%     title([plot_labels{expIdx}, ' Fixed Lick I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% end
% sgtitle(['I(S;R) for fixed licking per experimental condition'])
% 
% % Plot low vs high licking stimulus info
% figure()
% clear h
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
%     subplot(numel(experimental_groups),1,expIdx)
%     hold on
%     tmpMEAN = mean(pooled_i_sr_L_licks.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_i_sr_L_licks.(groupLabel)(:,:,2:end),3),'all');
%     h{1}=plot(params.times,tmpMEAN-tmpSh,'b');
%     tmpSEM=std(pooled_i_sr_L_licks.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_L_licks.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM,'b')
% 
%     tmpMEAN = mean(pooled_i_sr_H_licks.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_i_sr_H_licks.(groupLabel)(:,:,2:end),3),'all');
%     h{2}=plot(params.times,tmpMEAN-tmpSh,'r');
%     tmpSEM=std(pooled_i_sr_H_licks.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_H_licks.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM,'r')
%     %plot(params.times,prctile(squeeze(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
%     yline(0,'--')
%     xline(1.5,'r--')
%     xline(1.5+medianRT_condition.(groupLabel),'b--')
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits_fixedLick(1),yLimits_fixedLick(2)])
%     xlim([xLimits(1),xLimits(2)])
%     title([plot_labels{expIdx}, ' Fixed Lick I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
%     if expIdx == 1
%         legend([h{1},h{2}],'Low lick','High lick')
%     end
% end
% sgtitle(['I(S;R) for high and low licking rate'])
% %% Plot conditional PSTHs (activity for go and no go tones separately)
% xLimits = [1.3,3]; %s
% TW_start = 1.5;
% 
% figPSTH_andDiff = figure();
% figPSTH = figure(); figCascadePSTHdiff = figure();
% 
% clear h
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
%     TW_end = TW_start + medianRT_condition.(groupLabel);
% 
%     figure(figPSTH_andDiff);
%     subplot(numel(experimental_groups),2,(2*expIdx)-1)
%     hold on
%     tmpMEAN_S0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0,1);
%     tmpMEAN_S1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1,1);
%     h{1}=plot(params.times,tmpMEAN_S0,'r');
%     h{2}=plot(params.times,tmpMEAN_S1,'b');
%     tmpSEM_S0=std(pooled_calcium_traces.(groupLabel).PSTH.S0,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S0,1));
%     tmpSEM_S1=std(pooled_calcium_traces.(groupLabel).PSTH.S1,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1));
%     shadedErrorBar(params.times,tmpMEAN_S0,tmpSEM_S0,'r')
%     shadedErrorBar(params.times,tmpMEAN_S1,tmpSEM_S1,'b')
%     xline(1.5,'r--')
%     xline(1.5+medianRT_condition.(groupLabel),'b--')
%     xlabel('Time [s]')
%     ylabel('/DeltaF / F0')
%     xlim([xLimits(1),xLimits(2)])
%     ylim([-0.1,0.1])
%     title([plot_labels{expIdx}, ', ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
%     if expIdx == 1
%         legend([h{1} h{2}], 'No go', 'Go')
%     end
% 
%     subplot(numel(experimental_groups),2,(2*expIdx))
%     hold on
%     PSTHdiff = pooled_calcium_traces.(groupLabel).PSTH.S1-pooled_calcium_traces.(groupLabel).PSTH.S0;
%     tmpMEAN_diff = mean(PSTHdiff,1);
%     plot(params.times,tmpMEAN_diff,'k')
%     tmpSEM_diff=std(PSTHdiff,[],1)/sqrt(size(PSTHdiff,1));
%     shadedErrorBar(params.times,tmpMEAN_diff,tmpSEM_diff,'k')
%     xline(1.5,'k--')
%     xline(1.5+medianRT_condition.(groupLabel),'r--')
%     yline(0,'k--')
%     xlabel('Time [s]')
%     ylabel('/DeltaF / F0')
%     xlim([xLimits(1),xLimits(2)])
%     ylim([-0.1,0.1])
%     title(['S_1-S_0 ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
% 
% 
%     figure(figPSTH)
%     subplot(3,2,expIdx)
%     hold on
%     tmpMEAN_S0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0,1);
%     tmpMEAN_S1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1,1);
%     h{1}=plot(params.times,tmpMEAN_S0,'r');
%     h{2}=plot(params.times,tmpMEAN_S1,'b');
%     tmpSEM_S0=std(pooled_calcium_traces.(groupLabel).PSTH.S0,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S0,1));
%     tmpSEM_S1=std(pooled_calcium_traces.(groupLabel).PSTH.S1,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1));
%     shadedErrorBar(params.times,tmpMEAN_S0,tmpSEM_S0,'r')
%     shadedErrorBar(params.times,tmpMEAN_S1,tmpSEM_S1,'b')
%     xline(1.5,'k--')
%     xline(1.5+medianRT_condition.(groupLabel),'r--')
%     xlabel('Time [s]')
%     ylabel('/DeltaF / F0')
%     xlim([xLimits(1),xLimits(2)])
%     title([plot_labels{expIdx}, ', ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
%     if expIdx == 1
%         legend([h{1} h{2}], 'No go', 'Go')
%     end
% 
%     figure(figCascadePSTHdiff)
%     subplot(3,2,expIdx)
%     hold on
%     pltY = pooled_calcium_traces.(groupLabel).PSTH.S1-pooled_calcium_traces.(groupLabel).PSTH.S0;
%     imagesc(params.times,1:size(pltY,1),pltY,[-0.3,0.3])
%     xline(TW_start,'k--','linewidth',2)
%     xline(TW_end,'r--','linewidth',2)
%     c=colorbar();
%     %caxis([0,maxInfoCascade])
%     ylabel(c,'Go - no-go activity','FontSize',8,'Rotation',270);
%     ylim([1,size(pltY,1)])
%     xlim([xLimits(1),xLimits(2)])
%     xlabel('Time from tone onset [s]')
%     ylabel('Neurons')
%     title([groupLabel])
% 
% end
% figure(figPSTH)
% sgtitle(['Mean \DeltaF/F0 traces at fixed stimulus, all cells'])
% 
% figure(figCascadePSTHdiff)
% sgtitle(['Difference in \DeltaF/F0 traces at fixed stimulus (Go - no-go), all cells'])
% %% Plot stimulus and choice information time profiles (across sessions)
% medianRT = median(pooledRTs,'omitnan');
% xLimits = [1.3,3]; %s
% yLimits = [-0.01, 0.06];
% yLimits_fixedLick = [-0.01, 0.02];
% tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
% tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames
% 
% % Find maximum vals
% maxInfo = 0;
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
%     %medianRT_condition.(groupLabel) = median(pooledRTs,'omitnan');
% %     maxInfo = max([maxInfo, max(mean(i_sr_session.(groupLabel)(:,tMin:tMax,1),1))]);
% %     maxInfo = max([maxInfo, max(mean(i_rc_session.(groupLabel)(:,tMin:tMax,1),1))]);
% %     maxInfo = max([maxInfo, max(mean(i_sr_fixedLick_session.(groupLabel)(:,tMin:tMax,1),1))]);
% end
% maxInfo = 0.2;
% 
% figure()
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
% 
%     subplot(numel(experimental_groups),2,(expIdx*2)-1)
%     hold on
%     tmpMEAN = mean(i_sr_session.(groupLabel)(:,:,1),1);
%     tmpShMEAN = mean(mean(i_sr_session.(groupLabel)(:,:,2:end),3),'all');
%     plot(params.times,tmpMEAN-tmpShMEAN)
%     tmpSEM=std(i_sr_session.(groupLabel)(:,:,1),[],1)/sqrt(size(i_sr_session.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpShMEAN,tmpSEM)
%     %plot(params.times,mean(squeeze(mean(i_sr_session.(groupLabel)(:,:,2:end),1)),2),'k--')
%     yline(0,'k--')
%     h1=xline(1.5,'r--');
%     h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
%     xlim([xLimits(1),xLimits(2)])
%     if expIdx == 1
%         legend([h1 h2],'Stimulus onset', 'Median RT')
%     end
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits(1),yLimits(2)])
%     title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(i_sr_session.(groupLabel),1)),' sessions; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
%     subplot(numel(experimental_groups),2,(expIdx*2))
%     hold on
%     tmpMEAN = mean(i_rc_session.(groupLabel)(:,:,1),1);
%     tmpShMEAN = mean(mean(i_rc_session.(groupLabel)(:,:,2:end),3),'all');
%     plot(params.times,tmpMEAN-tmpShMEAN)
%     tmpSEM=std(i_rc_session.(groupLabel)(:,:,1),[],1)/sqrt(size(i_rc_session.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpShMEAN,tmpSEM)
%     %plot(params.times,mean(squeeze(mean(i_rc_session.(groupLabel)(:,:,2:end),1)),2),'k--')
%     yline(0,'k--')
%     xline(1.5,'r--')
%     xline(1.5+medianRT_condition.(groupLabel),'b--')
%     xlim([xLimits(1),xLimits(2)])
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits(1),yLimits(2)])
%     title([plot_labels{expIdx}, ' I(R;C) - ',num2str(size(i_rc_session.(groupLabel),1)),' sessions; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
% 
% end
% sgtitle(['I(S;R), I(R;C) over time per experimental condition'])
% 
% % fixed licking stim. info
% figure()
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
% 
%     subplot(numel(experimental_groups),1,(expIdx))
%     hold on
%     tmpMEAN = mean(i_sr_fixedLick_session.(groupLabel)(:,:,1),1);
%     tmpShMEAN = mean(mean(i_sr_fixedLick_session.(groupLabel)(:,:,2:end),3),'all');
%     plot(params.times,tmpMEAN-tmpShMEAN)
%     tmpSEM=std(i_sr_fixedLick_session.(groupLabel)(:,:,1),[],1)/sqrt(size(i_sr_fixedLick_session.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpShMEAN,tmpSEM)
%     yline(0,'k--')
%     %plot(params.times,mean(squeeze(mean(i_sr_fixedLick_session.(groupLabel)(:,:,2:end),1)),2),'k--')
%     xline(1.5,'r--')
%     xline(1.5+medianRT_condition.(groupLabel),'b--')
%     xlim([xLimits(1),xLimits(2)])
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits_fixedLick(1),yLimits_fixedLick(2)])
%     title([plot_labels{expIdx}, ' I(S;R) fixed Lick - ',num2str(size(i_sr_fixedLick_session.(groupLabel),1)),' sessions; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
% end
% sgtitle(['I(S;R) fixed licking per experimental condition'])
% 
% %% Test significance in a specific time window
% TW_start = 1.5; %s
% TW_end = TW_start + medianRT; %s
% %TW.end = ceil(params.tFrames*TW.end/params.trial_duration); % convert to frames
% params.nullPerctile = 50;
% yLimits = [-0.01,0.04];
% 
% figure()
% posIdx = 1;
% maxY = 0.025;
% xShift = 0.3;
% groups_plot_labels = {'Pre-expert','Expert','Trim','Fan','Trim + fan','Trim + mmz'};
% 
% % pvals of pairs comparisons
% p_vals.isr = nan(numel(experimental_groups),numel(experimental_groups));
% p_vals.irc = nan(numel(experimental_groups),numel(experimental_groups));
% p_vals.isrFixed = nan(numel(experimental_groups),numel(experimental_groups));
% 
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
% 
%     TW.end = TW_start + medianRT_condition.(groupLabel); %s
% 
%     TW.start = ceil(params.tFrames*TW_start/params.trial_duration); % convert to frames
%     TW.end = ceil(params.tFrames*TW.end/params.trial_duration); % convert to frames
% 
%     % Stimulus information
%     subplot(3,1,1)
%     hold on
%     if plot_sess
%         measure1_isr{expIdx} = mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,1),2);
%         %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
%         measure2_isr{expIdx} = mean(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
%         boxplot([measure1_isr{expIdx}-measure2_isr{expIdx}], 'positions', [posIdx], 'colors','b');
%     else
%         measure1_isr{expIdx} = mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,1),2);
%         %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
%         measure2_isr{expIdx} = mean(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
%         h1=bar(posIdx,mean(measure1_isr{expIdx}-measure2_isr{expIdx}),'FaceColor','b');
%         errorbar(posIdx,mean(measure1_isr{expIdx}-measure2_isr{expIdx}),std(measure1_isr{expIdx})/sqrt(size(measure1_isr{expIdx},1)),'k');
%     end
% 
%     tmpmaxY = max([mean(measure1_isr{expIdx}-measure2_isr{expIdx})]);
%     maxY = max([maxY,tmpmaxY]);
%     p = signrank(measure1_isr{expIdx}-measure2_isr{expIdx});
%     %[~,p] = ttest(measure1_isr{expIdx}-measure2_isr{expIdx});
%     ylim([yLimits(1),yLimits(2)])
%     yline(0,'k--')
%     xlim([0,posIdx+.5])
%     %pvalues_plot(p,posIdx+.5,(5/4)*tmpmaxY,tmpmaxY/5,tmpmaxY/5,14,0.5,'k',0)
%     text(posIdx-xShift,(5/4)*maxY,num2str(p,2))
%     %set(gca, 'XTick', [1 2], 'XTickLabel', {'fwd','fbk'}, 'fontsize', 12)
%     set(gca, 'XTick',[1:1:posIdx+0.5], 'XTickLabel', groups_plot_labels(1:expIdx),'FontSize',11)
%     title(['Stimulus Info'], 'FontSize', 12)
% 
% %     if expIdx == 1
% %         %legend([h1,h2],'Measured information','Mean null hypothesis','Autoupdate','off')
% %         legend([h1], {'Measured Information'},'Autoupdate','off')
% %     end
% 
%     % Choice information
%     subplot(3,1,2)
%     hold on
%     if plot_sess
%         measure1_irc{expIdx} = mean(i_rc_session.(groupLabel)(:,TW.start:TW.end,1),2);
%         %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
%         measure2_irc{expIdx} = mean(mean(i_rc_session.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
%         boxplot([measure1_irc{expIdx}-measure2_irc{expIdx}]', 'positions', [posIdx], 'colors','b')
%     else
%         measure1_irc{expIdx} = mean(pooled_i_rc.(groupLabel)(:,TW.start:TW.end,1),2);
%         %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
%         measure2_irc{expIdx} = mean(mean(pooled_i_rc.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
%         bar(posIdx,mean(measure1_irc{expIdx}-measure2_irc{expIdx}),'FaceColor','b');
%         errorbar(posIdx,mean(measure1_irc{expIdx}-measure2_irc{expIdx}),std(measure1_isr{expIdx})/sqrt(size(measure1_irc{expIdx},1)),'k');
% 
%     end
% 
%     tmpmaxY = max(mean(measure1_irc{expIdx}-measure2_irc{expIdx}));
%     maxY = max([maxY,tmpmaxY]);
%     p = signrank(measure1_irc{expIdx}-measure2_irc{expIdx});
%     %[~,p] = ttest(measure1_irc{expIdx}-measure2_irc{expIdx});
%     ylim([yLimits(1),yLimits(2)])
%     yline(0,'k--')
%     xlim([0,posIdx+.5])
%     %pvalues_plot(p,posIdx+.5,(5/4)*tmpmaxY,tmpmaxY/5,tmpmaxY/5,14,0.5,'k',0)
%     text(posIdx-xShift,(5/4)*maxY,num2str(p,2))
%     %set(gca, 'XTick', [1 2], 'XTickLabel', {'fwd','fbk'}, 'fontsize', 12)
%     set(gca, 'XTick',[1:1:posIdx+0.5], 'XTickLabel', groups_plot_labels(1:expIdx),'FontSize',11)
%     title(['Choice Info'], 'FontSize', 12)
% 
%     % Intersection information
%     subplot(3,1,3)
%     hold on
%     if plot_sess
%         measure1_isrFixed{expIdx} = mean(i_sr_fixedLick_session.(groupLabel)(:,TW.start:TW.end,1),2);
%         %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
%         measure2_isrFixed{expIdx} = mean(mean(i_sr_fixedLick_session.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
%         boxplot([measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}]', 'positions', [posIdx], 'colors','b')
%     else
%         measure1_isrFixed{expIdx} = mean(pooled_i_sr_fixedLick.(groupLabel)(:,TW.start:TW.end,1),2);
%         %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
%         measure2_isrFixed{expIdx} = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
%         bar(posIdx,mean(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}),'FaceColor','b');
%         errorbar(posIdx,mean(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}),std(measure1_isr{expIdx})/sqrt(size(measure1_isr{expIdx},1)),'k');
%     end
% 
%     tmpmaxY = max(mean(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}));
%     maxY = max([maxY,tmpmaxY]);
%     p = signrank(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx});
%     %[~,p] = ttest(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx});
%     ylim([yLimits(1),yLimits(2)])
%     yline(0,'k--')
%     xlim([0,posIdx+.5])
%     %pvalues_plot(p,posIdx+.5,(5/4)*tmpmaxY,tmpmaxY/5,tmpmaxY/5,14,0.5,'k',0)
%     text(posIdx-xShift,(5/4)*maxY,num2str(p,2))
%     %set(gca, 'XTick', [1 2], 'XTickLabel', {'fwd','fbk'}, 'fontsize', 12)
%     set(gca, 'XTick',[1:1:posIdx+0.5], 'XTickLabel', groups_plot_labels(1:expIdx),'FontSize',11)
%     title(['Fixed-lick stimulus info'], 'FontSize', 12)
% 
%     posIdx = posIdx + 1;
% end
% sgtitle('Mean information from stimulus onset to median reaction time')
% 
% for expIdx1 = 1:numel(experimental_groups)
%     for expIdx2 = 1:numel(experimental_groups)
%         if plot_sess
%             p_vals.isr(expIdx1,expIdx2) = ranksum(measure1_isr{expIdx1}-measure2_isr{expIdx1},measure1_isr{expIdx2}-measure2_isr{expIdx2});
%             p_vals.irc(expIdx1,expIdx2) = ranksum(measure1_irc{expIdx1}-measure2_irc{expIdx1},measure1_irc{expIdx2}-measure2_irc{expIdx2});
%             p_vals.isrFixed(expIdx1,expIdx2) = ranksum(measure1_isrFixed{expIdx1}-measure2_isrFixed{expIdx1},measure1_isrFixed{expIdx2}-measure2_isrFixed{expIdx2});
%         else
%             [~,p_vals.isr(expIdx1,expIdx2)] = ttest2(measure1_isr{expIdx1}-measure2_isr{expIdx1},measure1_isr{expIdx2}-measure2_isr{expIdx2});
%             [~,p_vals.irc(expIdx1,expIdx2)] = ttest2(measure1_irc{expIdx1}-measure2_irc{expIdx1},measure1_irc{expIdx2}-measure2_irc{expIdx2});
%             [~,p_vals.isrFixed(expIdx1,expIdx2)] = ttest2(measure1_isrFixed{expIdx1}-measure2_isrFixed{expIdx1},measure1_isrFixed{expIdx2}-measure2_isrFixed{expIdx2});
%         end
%     end
% end
% 
% %%
% xShift = 0.3;
% 
% figure()
% subplot(1,3,1)
% imagesc(zeros(size(p_vals.isr)))
% for expIdx1 = 1:numel(experimental_groups)
%     for expIdx2 = 1:numel(experimental_groups)
%         text(expIdx1-xShift,expIdx2,num2str(p_vals.isr(expIdx1,expIdx2),1),'color','k','FontSize',6)
%     end
% end
% 
% cmap = jet(256);
% % Make lowest one black
% cmap(129,:) = 1;
% 
% colormap(cmap);
% xline([1.5,2.5,3.5,4.5,5.5])
% yline([1.5,2.5,3.5,4.5,5.5])
% set(gca, 'XTick',1:numel(experimental_groups), 'XTickLabel', groups_plot_labels,'FontSize',12)
% set(gca, 'YTick',1:numel(experimental_groups), 'YTickLabel', groups_plot_labels,'FontSize',12)
% title('I(S;R)','FontSize',16)
% 
% subplot(1,3,2)
% imagesc(zeros(size(p_vals.isr)))
% for expIdx1 = 1:numel(experimental_groups)
%     for expIdx2 = 1:numel(experimental_groups)
%         text(expIdx1-xShift,expIdx2,num2str(p_vals.irc(expIdx1,expIdx2),1),'color','k','FontSize',6)
%     end
% end
% 
% colormap(cmap);
% xline([1.5,2.5,3.5,4.5,5.5])
% yline([1.5,2.5,3.5,4.5,5.5])
% set(gca, 'XTick',1:numel(experimental_groups), 'XTickLabel', groups_plot_labels,'FontSize',12)
% set(gca, 'YTick',1:numel(experimental_groups), 'YTickLabel', groups_plot_labels,'FontSize',12)
% title('I(R;C)','FontSize',16)
% 
% subplot(1,3,3)
% imagesc(zeros(size(p_vals.isr)))
% for expIdx1 = 1:numel(experimental_groups)
%     for expIdx2 = 1:numel(experimental_groups)
%         text(expIdx1-xShift,expIdx2,num2str(p_vals.isrFixed(expIdx1,expIdx2),1),'color','k','FontSize',6)
%     end
% end
% 
% colormap(cmap);
% xline([1.5,2.5,3.5,4.5,5.5])
% yline([1.5,2.5,3.5,4.5,5.5])
% set(gca, 'XTick',1:numel(experimental_groups), 'XTickLabel', groups_plot_labels,'FontSize',12)
% set(gca, 'YTick',1:numel(experimental_groups), 'YTickLabel', groups_plot_labels,'FontSize',12)
% title('Fixed licking I(S;R)','FontSize',16)
% 
% sgtitle('Comparisons between experimental condition pairs, across cells')
% 
% %% Top neurons information vs activity
% %expCondition = 'expertWithWhiskers';
% K = 10; % number of top neurons
% xLimits = [1,3.5]; %s
% TW_start = 1.5;
% maxY = 0.7;
% h={};
% figure()
% for expIdx = 1:numel(experimental_groups)
% %for expIdx = 2
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
% 
%     TW_end = TW_start + medianRT_condition.(groupLabel);
%     timeInterval = [TW_start:TW_start + medianRT_condition.(groupLabel)]; % from 1.5 to RT
%     TW.start = ceil(params.tFrames*TW_start/params.trial_duration); % convert to frames
%     TW.end = ceil(params.tFrames*TW_end/params.trial_duration); % convert to frames
% 
%     % Pick neurons carrying top stimulus information in the selected time window
%     [val,idx_max]=maxk(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,1),2),K);
% 
%     subplot(6,2,2*(expIdx-1)+1)
%     %subplot(2,1,1)
%     meanInfo = mean(pooled_i_sr.(groupLabel)(idx_max,:,1));
%     semInfo = std(pooled_i_sr.(groupLabel)(idx_max,:,1),[],1)/sqrt(K);
%     plot(mean(pooled_i_sr.(groupLabel)(idx_max,:,1)),'k')
%     shadedErrorBar(params.times,meanInfo,semInfo,'k')
%     xlim([xLimits(1),xLimits(2)])
%     xline(TW_start,'k--')
%     xline(TW_end,'r--')
%     ylim([0,maxY])
%     xlabel('Time [s]')
%     title([groupLabel, ' stimulus information'])
%     %title(['stimulus information'])
%     ylabel('[bits]')
% 
%     subplot(6,2,2*(expIdx-1)+2)
%     %subplot(2,1,2)
%     hold on
%     meanS0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0(idx_max,:),1);
%     semS0 = std(pooled_calcium_traces.(groupLabel).PSTH.S0(idx_max,:),[],1)/sqrt(K);
%     h{1}=plot(params.times,meanS0,'r');
%     shadedErrorBar(params.times,meanS0,semS0,'r')
%     meanS1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1(idx_max,:),1);
%     semS1 = std(pooled_calcium_traces.(groupLabel).PSTH.S1(idx_max,:),[],1)/sqrt(K);
%     h{2}=plot(params.times,meanS1,'b');
%     shadedErrorBar(params.times,meanS1,semS1,'b')
%     xlim([xLimits(1),xLimits(2)])
%     xline(TW_start,'k--')
%     xline(TW_end,'r--')
%     xlabel('Time [s]')
%     %ylim([0,maxY])
%     title([groupLabel, ' \DeltaF/F'])
%     %title(['fixed stimulus \DeltaF/F'])
%     if expIdx == 2
%         legend([h{1},h{2}],'No-go','Go')
%     end
%     ylabel('/DeltaF/F')
% end
% sgtitle(['Stimulus info and \DeltaF/F at fixed stimulus, top ',num2str(K),' informative neurons'])
% %sgtitle(['Expert, top ',num2str(K),' informative neurons'])
% 
% %% Pick neurons carrying significant info in the window up to RT
% % Cascade plot for those neurons
% TW_start = 1.5; %s
% xLimits = [1.3,3.5]; %s
% sigThresh = 0.05;
% 
% figInfoSig = figure();
% figPSTHSig = figure();
% figCascadeInfo = figure();
% figCascadePSTHdiff = figure();
% 
% maxInfo = 0.2;
% maxInfoCascade = 0.4;
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
% 
%     TW_end = TW_start + medianRT_condition.(groupLabel); %s
% 
%     TW.start = ceil(params.tFrames*TW_start/params.trial_duration); % convert to frames
%     TW.end = ceil(params.tFrames*TW_end/params.trial_duration); % convert to frames
% 
%     pvals_isr.(groupLabel) = mean(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,1),2) > squeeze(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,2:end),2)),2);
%     sigNeurons.(groupLabel) = (pvals_isr.(groupLabel)>=(1-sigThresh));
%     sigRatio.(groupLabel) = sum(sigNeurons.(groupLabel))/numel(sigNeurons.(groupLabel));
% 
%     figure(figInfoSig)
%     subplot(3,2,expIdx)
%     meanInfo = mean(pooled_i_sr.(groupLabel)(sigNeurons.(groupLabel),:,1));
%     semInfo = std(pooled_i_sr.(groupLabel)(sigNeurons.(groupLabel),:,1),[],1)/sqrt(sum(sigNeurons.(groupLabel)));
%     plot(params.times,meanInfo)
%     shadedErrorBar(params.times,meanInfo,semInfo)
%     ylabel('[bits]')
%     xline(TW_start,'k--')
%     xline(TW_end,'r--')
%     ylim([0,maxInfo])
%     xlim([xLimits(1),xLimits(2)])
%     title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])
% 
%     figure(figPSTHSig)
%     clear h
%     subplot(3,2,expIdx)
%     hold on
%     meanS0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0(sigNeurons.(groupLabel),:),1);
%     semS0 = std(pooled_calcium_traces.(groupLabel).PSTH.S0(sigNeurons.(groupLabel),:,1),[],1)/sqrt(sum(sigNeurons.(groupLabel)));
%     h(1)=plot(params.times,meanS0,'r');
%     shadedErrorBar(params.times,meanS0,semS0,'r')
% 
%     meanS1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1(sigNeurons.(groupLabel),:),1);
%     semS1 = std(pooled_calcium_traces.(groupLabel).PSTH.S1(sigNeurons.(groupLabel),:,1),[],1)/sqrt(sum(sigNeurons.(groupLabel)));
%     h(2)=plot(params.times,meanS1,'b');
%     shadedErrorBar(params.times,meanS1,semS1,'b')
% 
%     xline(TW_start,'k--')
%     xline(TW_end,'r--')
%     xlim([xLimits(1),xLimits(2)])
%     title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])
%     if expIdx == 1
%         legend([h(1),h(2)],'No-go','Go')
%     end
%     figure(figCascadeInfo)
%     subplot(3,2,expIdx)
%     hold on
%     pltY = pooled_i_sr.(groupLabel)(sigNeurons.(groupLabel),:,1);
%     %[vals,maxIdx.neurons.stim]=max(pltY,[],2); % ordering based on timing
%     [vals,maxIdx.neurons.stim]=max(pltY,[],2); % ordering based on timing
%     [~,sorted_idxs.neurons.stim] = sort(maxIdx.neurons.stim,'ascend');
%     pltY = pltY(sorted_idxs.neurons.stim,:);
%     imagesc(params.times,1:size(sorted_idxs.neurons.stim,1),pltY)
%     xline(TW_start,'k--','linewidth',2)
%     xline(TW_end,'r--','linewidth',2)
%     colorbar()
%     caxis([0,maxInfoCascade])
%     xlim([xLimits(1),xLimits(2)])
%     ylim([1,size(pltY,1)])
%     xlabel('Time from tone onset [s]')
%     ylabel('Neurons')
%     title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])
% 
%     figure(figCascadePSTHdiff)
%     subplot(3,2,expIdx)
%     hold on
%     pltY = pooled_calcium_traces.(groupLabel).PSTH.S1(sigNeurons.(groupLabel),:)-pooled_calcium_traces.(groupLabel).PSTH.S0(sigNeurons.(groupLabel),:);
%     pltY = pltY(sorted_idxs.neurons.stim,:);
%     imagesc(params.times,1:size(sorted_idxs.neurons.stim,1),pltY,[-0.3,0.3])
%     xline(TW_start,'k--','linewidth',2)
%     xline(TW_end,'r--','linewidth',2)
%     c=colorbar();
%     %caxis([0,maxInfoCascade])
%     ylabel(c,'Go - no-go activity','FontSize',8,'Rotation',270);
%     ylim([1,size(pltY,1)])
%     xlim([xLimits(1),xLimits(2)])
%     xlabel('Time from tone onset [s]')
%     ylabel('Neurons')
%     title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])
% 
% end
% 
% figure(figInfoSig)
% sgtitle(['Mean stimulus information for sig neurons'])
% 
% figure(figPSTHSig)
% sgtitle(['Mean \DeltaF/F traces at fixed stimulus, stim. informative neurons'])
% 
% figure(figCascadeInfo)
% sgtitle(['Mean stimulus information for sig neurons'])
% 
% figure(figCascadePSTHdiff)
% sgtitle(['Difference \DeltaF/F traces at fixed stimulus, stim. informative neurons'])
% 
% 
% %% Plot intersection information plots (across cells)
% medianRT = median(pooledRTs,'omitnan');
% xLimits = [0,4]; %s
% yLimits = [-0.01, 0.13];
% yLimits_fixedLick = [-0.01, 0.1];
% tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
% tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames
% 
% % Find maximum vals
% maxInfo = 0;
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     maxInfo = max([maxInfo, max(mean(pooled_ii.(groupLabel)(:,:,1),1))]);
%     maxInfo = max([maxInfo, max(mean(pooled_ii.(groupLabel)(:,:,1),1))]);
% end
% 
% figure()
% tiledlayout('flow')
% for expIdx = 1:numel(experimental_groups)
%     groupLabel = experimental_groups{expIdx};
%     if iscell(groupLabel)
%         groupLabel = groupLabel{1};
%     end
%     medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
%     nexttile
%     hold on
%     tmpMEAN = mean(pooled_ii.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_ii.(groupLabel)(:,:,2:end),3),'all');
%     plot(params.times,tmpMEAN-tmpSh)
%     tmpSEM=std(pooled_ii.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_ii.(groupLabel),1));
%     shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
%     yline(0,'--')
%     h1=xline(1.5,'r--');
%     h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
%     if expIdx == 1
%         legend([h1 h2],'Stimulus onset', 'Median RT')
%     end
%     xlabel('Time [s]')
%     ylabel('[bits]')
%     ylim([yLimits(1),yLimits(2)])
%     xlim([xLimits(1),xLimits(2)])
%     title([plot_labels{expIdx}, ' II(S;R;C) - ',num2str(size(pooled_ii.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
% 
% 
% end
% sgtitle(['Intersection information over time per experimental condition'])
% 

% Main information theoretic analysis of Ilaria's data
% Analysis of data collected with old experimental design up to Dec. 2022
% This includes computing information at fixed lick, to rule out the motor
% confounder from stim info

%clear all; close all; clc;
rng(1);

tic;
% Load data
params.mainPath = '/home/matias/Documents/Projects/multisensory_contribution_2026';
params.dataPath = '/home/matias/Documents/Projects/multisensory_contribution_2026/0_data/external';
params.neuralPath = [params.dataPath,'/citeON_Results'];
params.behaviorPath = [params.dataPath,'/Behavior_Data'];
params.resultsPath = [params.mainPath,'/2_results'];


addpath(genpath('/home/matias/Documents/Projects/MINT'))
addpath(genpath(params.mainPath))
addpath(genpath(params.dataPath))
% rmpath(genpath('/Users/panz/Documents/Projects/Ilaria/text_discrimination/MINT_old'))


% sessions to skip due to missing data or various issues
sessions_to_skip = {'20220303','subject180';'20211126','subject102';'20221207','subject862';'20221207','subject863'};
subjects_to_skip = ["subject182"];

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
params.doMI = 1;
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

save([params.resultsPath,'/old_results',date]);
totTime = toc;


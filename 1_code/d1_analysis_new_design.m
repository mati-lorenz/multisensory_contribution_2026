% Main information theoretic analysis of Ilaria's data
% Analysis of 5 subjects (Dec. 2022)
% v3 + updated behData and hits/FA analysis

clear all; close all; clc;
rng(1);

tic;
runName = 'subject397'; % name of the run, appearing in the results file name

% Load data
[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = fullfile(locscript, '..'); %'/Users/mlorenz/Documents/Projects/Ilaria';
params.dataPath     = fullfile(params.mainPath,"0_data","external"); %'/Users/mlorenz/Documents/Projects/Ilaria/external';
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
params.resultsPath  = fullfile(params.mainPath,'2_results');

if ~exist(params.resultsPath,'dir')
    mkdir(params.resultsPath)
end

% sessions to skip due to missing data or various issues
% these include the 3 MMZ sessions of subject357, for which I miss
% behavioral data
sessions_to_skip = {'20220303','subject180';
    '20211126','subject102';
    '20221207','subject862';
    '20221207','subject863';
    '20240522','subject357';
    '20240523','subject357';
    '20240524','subject357';
    '20240626','subject395';
    '20240627','subject395';
    '20240701','subject395';
    '20240702','subject395'};%
subjects_to_skip = {'subject182', 'subject357','subject395','subject398'};%,'subject397'

% Global parameters
params.acquisitionRate = 30; %Hz
params.tFrames = 200; % time frames in each trial
params.trial_duration = params.tFrames/params.acquisitionRate; % seconds


% Select time windows

params.frames = 1:params.tFrames;
params.times = params.frames*(params.trial_duration/params.tFrames);
params.baselineTime = 1.5;
params.stim_twin = [1.5,3]; % stimulus presentation
params.choice_twin = [3,3.63]; % interesting window for the choice signals
params.resp_twin = [3.63,3.63+1.5]; % windows of motor response

params.baselineTime = floor(params.tFrames*params.baselineTime/params.trial_duration); % convert to frames

% Select analyses to run
params.doMI = 0; % run mutual information analysis
params.doII = 1; % run intersection information
params.doInfoTime = 1; % set to 1 to compute time-resolved info
params.remBaselineTrials = 1; % cut baseline trials (e.g. for fan sessions)
params.doPlot = 0; % set to 1 to plot single sess results

% Find frames corresponding to stim and choice window
[~,stFrame] = min(abs(params.times-params.stim_twin(1)));
[~,endFrame] = min(abs(params.times-params.stim_twin(2)));
params.stim_tframes = [stFrame,endFrame];
[~,stFrame] = min(abs(params.times-params.choice_twin(1)));
[~,endFrame] = min(abs(params.times-params.choice_twin(2)));
params.choice_tframes = [stFrame,endFrame];
[~,stFrame] = min(abs(params.times-params.resp_twin(1)));
[~,endFrame] = min(abs(params.times-params.resp_twin(2)));
params.resp_tframes = [stFrame,endFrame];

% Information-theoretic parameters
opts.verbose = false;
opts.method = "dr"; % method used to obtained the probability distribution
opts.bias = 'plugin';
opts.xtrp = 1;
opts.btsp = 0; % set to 0 because I implement shuffling by hand in a time-consistent way
params.nShuff = 35; %10; %
opts.bin_method = {'eqpop', 'none'};
opts.n_bins = {4}; % number of bins used to discretize neural response, the larger the number of trials the larger we can set this values (but it should be consistent across sessions)
opts.computeNulldist = false;
opts.n_samples = 1;
opts.shuffling = {'A'};
opts.dim_shuffle = {'Trials'};
opts.suppressWarnings=true;

% Structures initialization
batches = dir(fullfile(params.neuralPath,'batch*'));
params.conditionsLabels = {'pre';'expert with whiskers';'trim';'fan';'mmz';'contr'}; % keywords used for condition name seach in the xlsx file
sess4Condition = struct; % number of sessions in each experimental condition
sessInfo = struct; % Properties of each session
i_sr = []; i_rc=[]; ii = []; % empty structures for stimulus and choice info time-resolved
% i_sr_binRange = []; i_rc_binRange = []; % empty structures for stimulus and choice info varying bin size
info_win = []; % info quantities computed in preselected time windows

% for bIdx = 1:numel(batches)-1 % Loop over experimental batches
for bIdx = numel(batches)
    bName = batches(bIdx).name;
    subjects.(bName) = dir(fullfile(params.neuralPath,bName));
    % Filter out '.' , '..' and '.DS_Store' entries
    subjects.(bName) = subjects.(bName)( ...
        ~startsWith({subjects.(bName).name}, '.') );

    for subjIdx = 1:numel(subjects.(bName)) % Loop over subjects
        subjName = subjects.(bName)(subjIdx).name;
        
        % Check if subject belongs to "subjects_to_skip"
        if sum(strcmp(subjName,subjects_to_skip)) > 0
            continue;
        end
        
        
        BetweenSessionData = readtable(fullfile(params.behaviorPath,bName,subjName,['BetweenSessionData_Subject',subjName(8:end),'.xlsx']));
        sessDates           = table2array(BetweenSessionData(:,1));
        sessComments        = table2array(BetweenSessionData(:,17));
        if ~strcmp(subjName, 'subject357')
            sessDelays          = table2array(BetweenSessionData(:,18));
            sessDelays          = cell2mat(arrayfun(@extract_and_convert_time, sessDelays, 'UniformOutput', false));
            sessFramesperTrial  = table2array(BetweenSessionData(:,19));
        else
            sessDelays          = 730*ones(size(sessComments));
            sessFramesperTrial  = 200*ones(size(sessComments));
        end
        
        sessions.(bName).(subjName) = dir(fullfile(params.neuralPath,bName,subjName,'/2*'));

        % if ~strcmp(subjName, 'subject398')
        %     continue
        % end
        for sessIdx = 1:numel(sessions.(bName).(subjName)) % Loop over sessions
            
            disp(['Computing ',bName,' ',subjName,' session ',num2str(sessIdx),'/',num2str(numel(sessions.(bName).(subjName)))]);
            disp(datetime('now','TimeZone','local','Format','HH:mm:ss.SSS'))
            % Load data and get information about current session (session
            % type, number of cells, number of trials, etc..)

            [data,sessInfo,sess4Condition,sessName] = ...
                load_data_and_session_info(sessIdx,sessions,sessInfo,sessDates,sessComments, sessDelays, sessFramesperTrial,sess4Condition,bName,subjName,params,sessions_to_skip);
            if ~isempty(data)
                % Compute dF/F0 signals and plot PSTHs
                [data,sessInfo,idx] = compute_dF_F0_and_PSTHs(data,sessInfo,subjName,sessName,params);

                calcium_traces.(subjName).(sessName).dF_F0 = data.dF_F0;
                calcium_traces.(subjName).(sessName).idx = idx;
                
                % Compute stimulus and choice information
                if params.doMI
                    disp('Computing mutual information')
                    [i_sr,i_rc,ii,info_win] = MI_analysis(data,sessInfo,i_sr,i_rc,ii,info_win,subjName,sessName,params,opts);
                end
            else
                disp('The data object is empty')
            end
        end
    end
end

save([params.resultsPath,'/',runName,'_',date]);
totTime = toc;

%%

function timeInSeconds = extract_and_convert_time(timeString)
    % Extract the numeric value and unit from the input string
    pattern = '([\d.]+)\s*(ms|s)'; % Matches numbers with units 'ms' or 's'
    tokens = regexp(timeString, pattern, 'tokens');
    
    % Ensure a valid match
    if isempty(tokens)
        error('Invalid time format: %s', timeString);
    end
    tokens = tokens{1};
    if size(tokens,1)<1
        timeInSeconds=NaN;
        return
    end
    tokens = tokens{1};
    % Extract the numeric value and the unit
    numericValue = str2double(tokens{1});
    unit = tokens{2};
    
    % Convert to seconds if necessary
    switch unit
        case 'ms'
            timeInSeconds = numericValue; % Already in milliseconds
        case 's'
            timeInSeconds = numericValue * 1000; % Convert seconds to milliseconds
        otherwise
            error('Unknown unit: %s', unit);
    end
end

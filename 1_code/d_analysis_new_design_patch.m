% Recompute ONLY the new-design sessions that were lost because a_preprocess.py
% assigned them the wrong frames-per-trial, and add them to the submitted results.
% All other sessions are copied unchanged from the submitted results file
% (no recomputation, no new shuffles for them).
%
% Uses exactly the same loader, dF/F0 and MI functions and the same params/opts
% that were saved in the submitted run.

clear; clc;

% ----------------------------- settings -----------------------------
dataRoot   = 'E:\Zanchi_data\Zanchi_data_4_Mati';                       % contains citeON_Results and Behavior_Data
resultsIn  = 'E:\Zanchi_data\results_submitted\new_design_results.mat';
resultsOut = 'E:\Zanchi_data\results_submitted\new_design_results_patched.mat';

toRecompute = { ...
    'batch109', 'subject395', '20240709_whiskers&fanipsi2'; ...
    'batch109', 'subject395', '20240710_whiskers&fanipsi3'; ...
    % 'batch109', 'subject395', '20240701_expert2'; ...
    % 'batch109', 'subject395', '20240702_expert3'; ...
    'batch109', 'subject398', '20240813_trim2'}; 

% Optional, has no effect on the results: 398/0820 is also correctly preprocessed now,
% but the loader drops it anyway (only 3 lick trials). Uncomment to refresh its sessInfo entry:
% toRecompute(end+1,:) = {'batch109', 'subject398', '20240820_trim&fanipsi1'};

[locscript, ~, ~] = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(locscript, 'tools')));
% addpath(genpath('path\to\MINT'));    % MINT toolbox must be on the path (MI, PID)
% --------------------------------------------------------------------

R = load(resultsIn);                     % all variables of the submitted run
params = R.params;                       % same analysis settings as the submitted run
opts   = R.opts;
params.neuralPath   = fullfile(dataRoot, 'citeON_Results');
params.behaviorPath = fullfile(dataRoot, 'Behavior_Data');
rng(1);

for k = 1:size(toRecompute, 1)
    [bName, subjName, folder] = toRecompute{k, :};

    % Same xlsx reading as d_analysis_new_design.m
    BetweenSessionData = readtable(fullfile(params.behaviorPath, bName, subjName, ...
        ['BetweenSessionData_Subject', subjName(8:end), '.xlsx']));
    sessDates          = table2array(BetweenSessionData(:,1));
    sessComments       = table2array(BetweenSessionData(:,17));
    sessDelays         = table2array(BetweenSessionData(:,18));
    sessDelays         = cell2mat(arrayfun(@extract_and_convert_time, sessDelays, 'UniformOutput', false));
    sessFramesperTrial = table2array(BetweenSessionData(:,19));

    sessions = struct();
    sessions.(bName).(subjName) = dir(fullfile(params.neuralPath, bName, subjName, '2*'));
    sessIdx = find(strcmp({sessions.(bName).(subjName).name}, folder));
    assert(numel(sessIdx) == 1, 'Session folder not found: %s', folder);

    % sess4Condition is not updated (the session was already counted in the submitted run)
    [data, R.sessInfo, ~, sessName] = load_data_and_session_info(sessIdx, sessions, R.sessInfo, ...
        sessDates, sessComments, sessDelays, sessFramesperTrial, R.sess4Condition, ...
        bName, subjName, params, R.sessions_to_skip);
    if isempty(data)
        warning('%s %s was rejected by the loader (see messages above).', subjName, folder);
        continue
    end

    [data, R.sessInfo, idx] = compute_dF_F0_and_PSTHs(data, R.sessInfo, subjName, sessName, params);
    R.calcium_traces.(subjName).(sessName).dF_F0 = data.dF_F0;
    R.calcium_traces.(subjName).(sessName).idx   = idx;

    [R.i_sr, R.i_rc, R.ii, R.info_win] = MI_analysis(data, R.sessInfo, R.i_sr, R.i_rc, R.ii, ...
        R.info_win, subjName, sessName, params, opts);

    fprintf('ADDED %s %s (%s): %d cells x %d trials\n', subjName, sessName, ...
        R.sessInfo.(subjName).(sessName).condition, size(data.dF_F0,1), size(data.dF_F0,3));
end

% -v7.3 avoids the 2 GB per-variable limit of -v7 (calcium_traces is large); load() works the same
save(resultsOut, '-struct', 'R', '-v7.3');
fprintf('Saved %s\n', resultsOut);

%% Copied verbatim from d_analysis_new_design.m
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
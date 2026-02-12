function [data, sessInfo, sess4Condition, sessName] = ...
    load_data_and_session_info(sessIdx, sessions, sessInfo, sessDates, sessComments, sessDelays, sessFramesperTrial, sess4Condition, bName, subjName, params, sessions_to_skip)
% Function to load behavioral and neural results and match the number of trials across them.

% Generate valid session name
sessName = matlab.lang.makeValidName(['sess', sessions.(bName).(subjName)(sessIdx).name]);
sessUneditedName = sessions.(bName).(subjName)(sessIdx).name;
% Check if session should be skipped
if shouldSkipSession(sessName, subjName, sessions_to_skip)
    data = [];
    return;
end

% Initialize session info
sessInfo.(subjName).(sessName) = struct('batch', str2double(bName(6:end)));

% Parse session date
[tmpDate, isValidDate] = parseSessionDate(sessName);
if ~isValidDate
    disp(['Invalid session date format for: ', sessName]);
    data = [];
    return;
end

% Get session number in the BetweenSessionData file
sessNum = find(sessDates == tmpDate);

% Identify session condition
[tmpSessCondition, isValidCondition] = findSessionCondition(sessComments, sessNum, params.conditionsLabels);
if ~isValidCondition
    disp(['Skipping session due to invalid condition: ', sessComments{sessNum}]);
    data = [];
    return;
end
sessInfo.(subjName).(sessName).condition = tmpSessCondition;

% Update params
params.delay = sessDelays(sessNum);
params.tFrames = 200; % time frames in each trial
params.trial_duration = params.tFrames/params.acquisitionRate; % seconds
% params.trial_duration = 4; % seconds
% params.tFrames = 125; % time frames in each trial

% Select time windows
params.frames = 1:params.tFrames;
params.times = params.frames*(params.trial_duration/params.tFrames);
params.baselineTime = 1.5;
params.stim_twin = [1.5,3]; % stimulus presentation
params.choice_twin = [3, 3 + params.delay/1000]; % interesting window for the choice signals
params.resp_twin = [3 + params.delay/1000, 3 + params.delay/1000 + 1.5]; % windows of motor response

params.baselineTime = floor(params.tFrames*params.baselineTime/params.trial_duration); % convert to frames


% Update session info for condition
sess4Condition = updateSessionCondition(sess4Condition, tmpSessCondition, subjName, sessName, sessComments{sessNum});

% Detect baseline trials
nRemTrials = detectBaselineTrials(sessComments, sessNum);
sessInfo.(subjName).(sessName).baseline_rem = nRemTrials;

% Load neural data
[neuralData, nRemTrials] = loadNeuralData(params.neuralPath, bName, subjName, sessUneditedName, tmpDate, nRemTrials);
if isempty(neuralData)
    disp(['Skipping session: Neural data not found for ', sessName]);
    data = [];
    return;
end

% Validate trial frame counts
if size(neuralData.data, 2) ~= numel(params.frames)
    disp(['Frame count mismatch: Neural (', num2str(size(neuralData.data, 2)), ...
          ') vs Expected (', num2str(numel(params.frames)), ')']);
    if size(neuralData.data, 2) ==180 && ~strcmp(tmpSessCondition,'pre')
        params.tFrames = size(neuralData.data, 2); % time frames in each trial
        params.trial_duration = params.tFrames/params.acquisitionRate; % seconds
        
        % Select time windows
        params.frames = 1:params.tFrames;
        params.times = params.frames*(params.trial_duration/params.tFrames);
        params.baselineTime = 1.5;
        params.stim_twin = [1.5,3]; % stimulus presentation
        params.choice_twin = [3, 3 + params.delay/1000]; % interesting window for the choice signals
        params.resp_twin = [3 + params.delay/1000, 3 + params.delay/1000 + 1.5]; % windows of motor response
        
        params.baselineTime = floor(params.tFrames*params.baselineTime/params.trial_duration); % convert to frames

    else
        data = [];
        return;
    end
end
year = str2double(sessName(5:8));
month = str2double(sessName(9:10));
day = str2double(sessName(11:12));
% Load behavioral data
behavData = loadBehavioralData(params.behaviorPath, bName, subjName, tmpDate, year, month, day);
if isempty(behavData)
    disp(['Skipping session: Behavioral data not found for ', sessName]);
    data = [];
    return;
end

behavDataRT = loadBehavioralDataRT(params.behaviorPath, bName, subjName, tmpDate, year, month, day);

if isempty(behavDataRT)
    disp(['Skipping RT: Behavioral data not found for ', sessName]);
else
    disp('Median Reaction time')
    a = behavDataRT{:,8};
    mrt = a(a>0)/1000;
    sessInfo.(subjName).(sessName).mRT = mrt;
end


% Match neural and behavioral trials
[data, isValidTrialCount] = matchTrials(neuralData, behavData, params, nRemTrials, sessInfo, subjName, sessName, bName);
if ~isValidTrialCount
    disp(["Skipping session: Trial counts don't match for ", sessName]);
    data = [];
    return;
end

% Update session info with performance metrics
[data, sessInfo] = updatePerformanceMetrics(data, sessInfo, subjName, sessName, params);

if isscalar(unique(data.behavioral.C)) || (min(histcounts(data.behavioral.C)) < 4)
    disp(['Choice is always the same at', sessName]);
    data = [];
    return;
end
% Count number of cells and trials
sessInfo.(subjName).(sessName).nCells = size(data.raw, 1);
sessInfo.(subjName).(sessName).nTrials = size(data.raw, 3);
sprintf('%d cells', size(data.raw,1))
end

%% Helper Functions

function skip = shouldSkipSession(sessName, subjName, sessions_to_skip)
% Check if the session should be skipped
skip = any(cellfun(@(x) contains(sessName, x{1}) && contains(subjName, x{2}), num2cell(sessions_to_skip, 2), 'UniformOutput', true));
end

function [tmpDate, isValid] = parseSessionDate(sessName)
% Extract and validate session date
try
    year = str2double(sessName(5:8));
    month = str2double(sessName(9:10));
    day = str2double(sessName(11:12));
    tmpDate = datetime(year, month, day);
    isValid = true;
catch
    tmpDate = [];
    isValid = false;
end
end

function [condition, isValid] = findSessionCondition(sessComments, sessNum, conditionLabels)
% Identify the condition of the session
condition = [];
isValid = false;
for typeIdx = 1:numel(conditionLabels)
    if contains(sessComments{sessNum}, conditionLabels{typeIdx})
        condition = [condition conditionLabels{typeIdx}];
        isValid = true;
    end
end
condition = matlab.lang.makeValidName(condition);
disp(sessComments{sessNum})
disp(condition)
end

function sess4Condition = updateSessionCondition(sess4Condition, condition, subjName, sessName, comment)
% Update session info for a specific condition
% if isfield(sess4Condition.num, condition)
%     sess4Condition.num.(condition) = sess4Condition.num.(condition) + 1;
%     sess4Condition.(condition).id = [sess4Condition.(condition).id; {subjName, sessName}];
%     sess4Condition.(condition).comments = [sess4Condition.(condition).comments; {comment}];
% else
%     sess4Condition.num.(condition) = 1;
%     sess4Condition.(condition).id = {subjName, sessName};
%     sess4Condition.(condition).comments = {comment};
% end

try(sess4Condition.num.(condition));
    sess4Condition.num.(condition) = sess4Condition.num.(condition)+1;
    sess4Condition.(condition).id = [sess4Condition.(condition).id; {subjName,sessName}];
    sess4Condition.(condition).comments = [sess4Condition.(condition).comments; {comment}];
catch
    sess4Condition.num.(condition) = 1;
    sess4Condition.(condition).id = {subjName,sessName};
    sess4Condition.(condition).comments = {comment};
end
end

function nRemTrials = detectBaselineTrials(sessComments, sessNum)
% Detect baseline trials from session comments
baselineIdx = strfind(sessComments{sessNum}, 'trials baseline');
if ~isempty(baselineIdx)
    rangeIdx = strfind(sessComments{sessNum}, '-');
    nRemTrials = str2double(sessComments{sessNum}(rangeIdx+1:baselineIdx-2));
    disp([num2str(nRemTrials), ' baseline trials detected']);
else
    nRemTrials = 0;
end
end

function [data, nRemTrials] = loadNeuralData(neuralPath, bName, subjName, sessName, tmpDate, nRemTrials)
% Load neural data for the session, prioritizing subfolders other than 'no fan'
dateStr = datestr(tmpDate, 'yyyymmdd');
neuralDataPath = fullfile(neuralPath, bName, subjName, sessName);
subfolders = dir(neuralDataPath);

% Filter subfolders
subfolders = subfolders([subfolders.isdir] & ~ismember({subfolders.name}, {'.', '..', '.DS_Store'}));

% Handle cases with subfolders
if ~isempty(subfolders)
    % Exclude 'no fan' subfolder, if present
    validSubfolders = subfolders(~contains({subfolders.name}, 'no fan', 'IgnoreCase', true));
    
    if numel(validSubfolders) > 1
        warning(['Multiple valid subfolders detected for ', sessName, '. Taking the first valid one.']);
    end
    
    % Use the first valid subfolder
    selectedSubfolder = validSubfolders(1).name;
    neuralDataPath = fullfile(neuralDataPath, selectedSubfolder);
    nRemTrials = 0;
end

% Look for the offline_traces.mat file in the selected directory
file = dir(fullfile(neuralDataPath, 'offline_traces.mat'));
if ~isempty(file)
    data = load(fullfile(file.folder, file.name));
else
    data = [];
end
end


function behavData = loadBehavioralData(behaviorPath, bName, subjName, tmpDate, year, month, day)
% Load behavioral data for the session

formats = {'.csv', '.xlsx'};
daystr = num2str(day);
if isscalar(daystr)
    daystr = ['0',daystr];
end
monthstr = num2str(month);
if numel(monthstr) == 1
    monthstr = ['0',monthstr];
end
date_foldername = [num2str(year),' ',monthstr,' ',daystr];


filePatternoptions = {['SingleSessionReport_' bName '_' subjName '_',daystr,'-',num2str(month),'-',num2str(year), '_'], ...
    ['SingleSessionReport_' bName '_' subjName '_',num2str(day),'-',num2str(month),'-',num2str(year), '_'], ...
    ['SingleSessionReport_' bName '_' subjName '_',num2str(year),'-',monthstr,'-',daystr, '_']};

behavData = [];
% readopts = setvaropts(opts,varname,'InputFormat','dd/MM/uuuu');
for fmt = formats
    for fp =filePatternoptions
        file = dir(fullfile(behaviorPath, bName, subjName, 'single sessions', date_foldername, [fp{1}, fmt{1}]));
        if ~isempty(file)
            behavData = readtable(fullfile(file.folder, file.name));
            break;
        end
    end
end
end



function behavDataRT = loadBehavioralDataRT(behaviorPath, bName, subjName, tmpDate, year, month, day)
% Load behavioral data for the session

formats = {'.csv', '.xlsx'};

% Format day with leading zero if needed
daystr = num2str(day);
if numel(daystr) == 1
    daystr = ['0', daystr];
end

% Get 3-letter month abbreviation (Jan, Feb, ...)
monthstr = datestr(datetime(year, month, day), 'mmm');  % e.g., 'Aug'

% Folder name (as used in your directory structure)
date_foldername = [num2str(year), ' ', monthstr, ' ', daystr];

% File pattern options (supporting different possible date formats)
filePatternoptions = { ...
    ['SingleSessionReport_batch111_' subjName '_' daystr '-' monthstr '-' num2str(year)], ...  % e.g. 21-Aug-2024
    ['SingleSessionReport_batch111_' subjName '_' num2str(day) '-' monthstr '-' num2str(year)], ...
    ['SingleSessionReport_batch111_' subjName '_' num2str(year) '-' monthstr '-' daystr] ...
};

behavDataRT = [];

% Try each possible extension and filename pattern
for fmt = formats
    for fp = filePatternoptions
        tmp_dir = fullfile(behaviorPath, bName, ['behavior_data_' subjName], [fp{1}, '*', fmt{1}]);
        file = dir(tmp_dir);
        % The '*' ensures we match files like "_1_" or other suffixes before the extension
        if ~isempty(file)
            behavDataRT = readtable(fullfile(file(1).folder, file(1).name));
            return;
        end
    end
end
end



function [data, isValid] = matchTrials(neuralData, behavData, params, nRemTrials, sessInfo, subjName, sessName, bName)
% Match neural and behavioral trials, remove invalid trials
data.raw = neuralData.data;
data.behavioral = behavData;

% Special handling for batch109
if strcmp(bName, 'batch109') && size(data.raw, 3) ~= size(data.behavioral, 1)
    if strcmp(subjName, 'subject397') && strcmp(sessName, 'sess20240724_trim1') 
        data.raw(:, :, 1) = [];
    else
        nDiff = size(data.behavioral, 1) - size(data.raw, 3);
        data.behavioral(end-nDiff+1:end, :) = [];
    end
end

% Remove baseline trials if needed
if params.remBaselineTrials
    data.raw(:, :, 1:nRemTrials) = [];
    data.behavioral(1:nRemTrials, :) = [];
end
if strcmp(subjName, 'subject398') && startsWith(sessName, 'sess20240723') 
    data.raw(:, :, 1:40) = [];
    data.behavioral(1:40, :) = [];
end

% Remove invalid trials
BP = table2array(data.behavioral(:, 5)); % Behavioral performance
invalidTrials = BP < 0;
disp([num2str(sum(invalidTrials)), ' invalid trials detected']);
data.raw(:, :, invalidTrials) = [];
data.behavioral(invalidTrials, :) = [];

if strcmp(subjName, 'subject357') && strcmp(sessName, 'sess20240724_trim1') 
    data.raw(:, :, end-61:end) = [];
    data.behavioral(end-61:end, :) = [];
end

disp([num2str(size(data.raw,3)), ' remaining trials']);

isValid = size(data.raw, 3) == size(data.behavioral, 1);
if ~isValid
    disp(['Mismatch between neural and behavioral trials for ', sessName]);

end
end

function [data, sessInfo] = updatePerformanceMetrics(data, sessInfo, subjName, sessName, params)
% Update session performance metrics
BP = data.behavioral.correct;
S = data.behavioral.go;

data.behavioral.BP = BP;
data.behavioral.S  = S;
data.behavioral.C  = ~xor(S,BP);

% sessInfo.(subjName).(sessName).performance = mean(BP);
% sessInfo.(subjName).(sessName).BP_go = mean(BP(S == 1));
% sessInfo.(subjName).(sessName).BP_noGo = mean(BP(S == 0));
sessInfo.(subjName).(sessName).performanceNoBaseline = mean(BP);
sessInfo.(subjName).(sessName).performanceNoBaselineNoGo = mean(BP(S == 0));
sessInfo.(subjName).(sessName).performanceNoBaselineGo = mean(BP(S == 1));
end

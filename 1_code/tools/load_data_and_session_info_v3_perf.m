function [data,sessInfo,sess4Condition,sessName] = ...
    load_data_and_session_info_v3_perf(sessIdx,sessions,sessInfo,sessDates,sessComments,sess4Condition,bName,subjName,params,sessions_to_skip)
% Same as load_data_and_session_info_v3.m (old design), with one addition: for the sessions listed in
% params.noReportSessions ({date 'yyyymmdd', subject} rows), whose lick files are compromised and which have
% no SingleSessionReport, the trial-by-trial stimulus (go) and outcome (correct) are read from the
% "<date>_<time>-performance.csv" file of the session folder. These two columns are identical to columns
% 3 and 5 of the SingleSessionReport (checked on 102/25-11-2021, 863/06-12-2022, 863/12-12-2022).
% Reaction times and lick counts are not available for these sessions: RT, nLicksStim and nLicksPost are
% NaN, and sessInfo.hasRT = false. Every other session is loaded exactly as in v3.
% Also: stops with an error if the neural folder of the date is not unique.

sessName = matlab.lang.makeValidName(['sess',sessions.(bName).(subjName)(sessIdx).name]);

if contains(sessName,sessions_to_skip)
    for idx = 1:size(sessions_to_skip,1)
        if contains(sessName,sessions_to_skip{idx,1}) & contains(subjName,sessions_to_skip{idx,2})
            data = [];
            return;
        end
    end
end

sessInfo.(subjName).(sessName) = [];
sessInfo.(subjName).(sessName).batch = str2double(bName(6:end)); 

year = str2double(sessName(5:8));
month = str2double(sessName(9:10));
day = str2double(sessName(11:12));
tmpDate = datetime(year,month,day);

% Get session number in the BetweenSessionData file
sessNum = find(sessDates==tmpDate);

% Find the session type (e.g. expert, trim, etc..) from xlsx comments
tmpSessCondition = [];
for typeIdx = 1:numel(params.conditionsLabels)
    if ~isempty(strfind(sessComments{sessNum},params.conditionsLabels{typeIdx}))
        disp(sessComments{sessNum});
        tmpSessCondition = [tmpSessCondition,params.conditionsLabels{typeIdx}];
    end
end

if isempty(tmpSessCondition) % skip this session
    disp(['Skip ',sessComments{sessNum}])
    data = [];
    return;
end

tmpSessCondition = matlab.lang.makeValidName(tmpSessCondition);
sessInfo.(subjName).(sessName).condition = tmpSessCondition;

try(sess4Condition.num.(tmpSessCondition));
    sess4Condition.num.(tmpSessCondition) = sess4Condition.num.(tmpSessCondition)+1;
    sess4Condition.(tmpSessCondition).id = [sess4Condition.(tmpSessCondition).id; {subjName,sessName}];
    sess4Condition.(tmpSessCondition).comments = [sess4Condition.(tmpSessCondition).comments; {sessComments{sessNum}}];
catch
    sess4Condition.num.(tmpSessCondition) = 1;
    sess4Condition.(tmpSessCondition).id = {subjName,sessName};
    sess4Condition.(tmpSessCondition).comments = {sessComments{sessNum}};
end

% Baseline trials identification
if ~isempty(strfind(sessComments{sessNum},'trials baseline'))
    remIdx = strfind(sessComments{sessNum},'trials baseline');
    startIdx = strfind(sessComments{sessNum},'(');
    nRemTrials = str2num(sessComments{sessNum}(startIdx+1:remIdx-2));
    sessInfo.(subjName).(sessName).baseline_rem = nRemTrials;
    disp([num2str(nRemTrials) ' baseline trials detected']);
else
    nRemTrials = 0;
    sessInfo.(subjName).(sessName).baseline_rem = nRemTrials;
end

% Load data
monthstr = num2str(month);
if numel(monthstr) == 1
    monthstr = ['0',monthstr];
end
daystr = num2str(day);
if numel(daystr) == 1
    daystr = ['0',daystr];
end

dateLabel = [num2str(year),monthstr,daystr];
neuralDataPath = [params.neuralPath,'/',bName,'/',subjName,'/',dateLabel];
filename = dir([neuralDataPath,'*']);
assert(numel(filename) == 1, 'Expected one neural folder %s*, found %d.', neuralDataPath, numel(filename));
if numel(neuralDataPath) % there is an extension in the session name --> go to the subfolder
    neuralData = load([params.neuralPath,'/',bName,'/',subjName,'/',filename.name,'/offline_traces.mat']);
else % session name is complete --> load offline_traces
    neuralData = load([params.neuralPath,'/',bName,'/',subjName,'/offline_traces.mat']);
end

behavDataPath = [params.behaviorPath,'/',bName,'/',subjName,'/single sessions/',num2str(year),' ',monthstr,' ',daystr];
noReport = isfield(params,'noReportSessions') && ~isempty(params.noReportSessions) && ...
    any(strcmp(params.noReportSessions(:,1), dateLabel) & strcmp(params.noReportSessions(:,2), subjName));

if ~noReport
    try
        behavData = readtable([behavDataPath,'/SingleSessionReport_',bName,'_',subjName,'_',num2str(day),'-',num2str(month),'-',num2str(year),'_.xlsx']);

    catch exception
        behavData = readtable([behavDataPath,'/SingleSessionReport_',bName,'_',subjName,'_',daystr,'-',num2str(month),'-',num2str(year),'_.xlsx']);
    end

    % Behavioral data
    S = table2array(behavData(:,3)); % stimuli
    BP = table2array(behavData(:,5)); % single-trial BP
    nLicksStim = table2array(behavData(:,26)); % single-trial nLicks during stimulus presentation
    nLicksPost = table2array(behavData(:,30)); % single-trial nLicks during stimulus presentation
    RT = table2array(behavData(:,24)); % reaction time
    sessInfo.(subjName).(sessName).behaviorSource = "SingleSessionReport";
    sessInfo.(subjName).(sessName).hasRT = true;
else
    perfFile = dir(fullfile(behavDataPath,'*-performance.csv'));   % session folder only, not backup/
    assert(numel(perfFile) == 1, 'Expected one *-performance.csv in %s, found %d.', behavDataPath, numel(perfFile));
    behavData = readtable(fullfile(perfFile.folder,perfFile.name),'VariableNamingRule','preserve');
    assert(all(ismember({'trial_n','go','correct'}, behavData.Properties.VariableNames)), ...
        '%s: columns trial_n, go, correct not found.', perfFile.name);
    assert(isequal(behavData.trial_n(:), (1:height(behavData))'), '%s: trial_n is not 1..%d.', perfFile.name, height(behavData));
    S  = behavData.go;          % = column 3 of the SingleSessionReport
    BP = behavData.correct;     % = column 5 of the SingleSessionReport
    nLicksStim = nan(size(S));
    nLicksPost = nan(size(S));
    RT = nan(size(S));
    sessInfo.(subjName).(sessName).behaviorSource = "performance.csv: " + string(perfFile.name);
    sessInfo.(subjName).(sessName).hasRT = false;
    disp(['No SingleSessionReport: S and BP from ', perfFile.name, '; no reaction times or lick counts.']);
end

data.raw = neuralData.data; clear neuralData;
clear behavData;
C = double(~xor(S,BP));

rm_idxs = find(BP<0);
null_trials = sum(BP==-1);
disp(['There are ',num2str(null_trials),' invalid trials in the task'])
S(rm_idxs)=[];
C(rm_idxs)=[];
BP(rm_idxs)=[];
nLicksStim(rm_idxs)=[];
nLicksPost(rm_idxs)=[];
RT(rm_idxs)=[];
data.raw(:,:,rm_idxs)=[];

% (v3 removed the full behavioral table here; it is never stored in data in this version)
data.behavioral.S = S;
data.behavioral.C = C;
data.behavioral.BP = BP;
data.behavioral.nLicksStim = nLicksStim;
data.behavioral.nLicksPost = nLicksPost;
data.behavioral.RT = RT/1000; % RT are in milliseconds

sessInfo.(subjName).(sessName).performance = mean(BP);
sessInfo.(subjName).(sessName).stim_err = data.behavioral.S(BP==0);
sessInfo.(subjName).(sessName).stim_corr = data.behavioral.S(BP==1);
sessInfo.(subjName).(sessName).BP_go = mean(BP(data.behavioral.S==0));
sessInfo.(subjName).(sessName).BP_noGo = mean(BP(data.behavioral.S==1));

% Count number of cells and trials
sessInfo.(subjName).(sessName).nCells  = size(data.raw,1); % number of cells in the session
sessInfo.(subjName).(sessName).nTrials = size(data.raw,3); % number of trials in the session          


% Remove first trial (not recorded)
data.behavioral.S = data.behavioral.S(2:sessInfo.(subjName).(sessName).nTrials+1); % atm trials start from 2
data.behavioral.C = data.behavioral.C(2:sessInfo.(subjName).(sessName).nTrials+1); % atm trials start from 2
data.behavioral.BP = data.behavioral.BP(2:sessInfo.(subjName).(sessName).nTrials+1);
data.behavioral.nLicksStim = data.behavioral.nLicksStim(2:sessInfo.(subjName).(sessName).nTrials+1);
data.behavioral.nLicksPost = data.behavioral.nLicksPost(2:sessInfo.(subjName).(sessName).nTrials+1);

% Remove baseline trials
if params.remBaselineTrials 
    data.behavioral.S(1:nRemTrials) = [];
    data.behavioral.C(1:nRemTrials) = [];
    data.behavioral.RT(1:nRemTrials) = [];
    data.behavioral.nLicksStim(1:nRemTrials) = [];
    data.behavioral.nLicksPost(1:nRemTrials) = [];
    data.behavioral.BP(1:nRemTrials) = [];
    sessInfo.(subjName).(sessName).performanceNoBaseline = mean(data.behavioral.BP);
    sessInfo.(subjName).(sessName).performanceNoBaselineNoGo = mean(data.behavioral.BP(data.behavioral.S==0));
    sessInfo.(subjName).(sessName).performanceNoBaselineGo = mean(data.behavioral.BP(data.behavioral.S==1));
    sessInfo.(subjName).(sessName).noBaselineStim_err = data.behavioral.S(data.behavioral.BP==0);
    sessInfo.(subjName).(sessName).noBaselineStim_corr = data.behavioral.S(data.behavioral.BP==1);
    sessInfo.(subjName).(sessName).meanC = mean(data.behavioral.C);
    sessInfo.(subjName).(sessName).meanS = mean(data.behavioral.S);
    sessInfo.(subjName).(sessName).S = data.behavioral.S;
    data.raw(:,:,1:nRemTrials)=[];
end

if isscalar(unique(data.behavioral.C)) || (min(histcounts(data.behavioral.C)) < 4)
    disp(['Choice is always the same at', sessName]);
    data = [];
    return;
end

disp('Cells:')
disp(size(data.raw,1))
disp('Trials:')
disp(size(data.raw,3))
disp('Time:')
disp(size(data.raw,2))

sessInfo.(subjName).(sessName).RTs = data.behavioral.RT;
sessInfo.(subjName).(sessName).nLicksStim = data.behavioral.nLicksStim;
sessInfo.(subjName).(sessName).nLicksPost = data.behavioral.nLicksPost;

end


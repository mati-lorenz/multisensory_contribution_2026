function [data,sessInfo,sess4Condition,sessName] = ...
    load_data_and_session_info_v4(sessIdx,sessions,sessInfo,sessDates,sessComments,sess4Condition,bName,subjName,params,sessions_to_skip)
% Function used to load behavioral and neural results
% + matching the number of trials across behav/neural

sessName = matlab.lang.makeValidName(['sess',sessions.(bName).(subjName)(sessIdx).name]);

if contains(sessName,sessions_to_skip)
    for idx = 1:size(sessions_to_skip,1)
        if contains(sessName,sessions_to_skip{idx,1}) && contains(subjName,sessions_to_skip{idx,2})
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
for typenIdx = 1:numel(params.conditionsLabels)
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
    startIdx = strfind(sessComments{sessNum},'-');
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
if numel(neuralDataPath) % there is an extension in the session name --> go to the subfolder
    neuralData = load([params.neuralPath,'/',bName,'/',subjName,'/',filename.name,'/offline_traces.mat']);
else % session name is complete --> load offline_traces
    neuralData = load([params.neuralPath,'/',bName,'/',subjName,'/offline_traces.mat']);
end

% some pre expert sessions have different number of trials, at the moment
% we exclude them, since parames such as stimulus, choice and resposne
% window do not apply to these sessions
if size(neuralData.data,2) ~= numel(params.frames)
    disp(['Number of trial frames (',num2str(size(neuralData.data,2)), ...
        ') does not match the selected number of frames (',num2str(numel(params.frames)),')'])
    data = [];
    return;
end

behavDataPath = [params.behaviorPath,'/',bName,'/',subjName,'/single sessions/',num2str(year),' ',monthstr,' ',daystr];
% Try different formats in which behavioral data were saved
file = dir([behavDataPath,'/SingleSessionReport_',bName(1:8),'_',subjName,'_',daystr,'-',num2str(month),'-',num2str(year),'_.csv']);
if isempty(file) % for the first animals behavioral excel files are in the xlsx format
    file = dir([behavDataPath,'/SingleSessionReport_',bName(1:8),'_',subjName,'_',num2str(day),'-',num2str(month),'-',num2str(year),'_.xlsx']);
end
if isempty(file) % for the first animals behavioral excel files are in the xlsx format
    file = dir([behavDataPath,'/SingleSessionReport_',bName(1:8),'_',subjName,'_',num2str(year),'-',monthstr,'-',daystr,'_.csv']);
end
behavData = readtable([file.folder,'/',file.name]);
% behavData = readtable([behavDataPath,'/SingleSessionReport_',bName,'_',subjName,'_',num2str(day),'-',num2str(month),'-',num2str(year),'_.csv']);

data.raw        = neuralData.data;  % clear neuralData;
data.behavioral = behavData; % clear behavData;


if strcmp(bName,'batch109') % acquisition software for these batches was different
    if size(data.raw,3)~=size(data.behavioral,1)
        % remove last behavioral trial
        n_diff = size(data.behavioral,1)-size(data.raw,3);
        disp(['Removing last ', num2str(n_diff),' trials'])
        data.behavioral(end-n_diff+1:end,:)=[];
        if ~(size(data.raw,3)==size(data.behavioral,1))
            disp(['Skip session: N behav trials (',num2str(size(data.behavioral,1)), ') is different from N neural trials (',num2str(size(data.raw,3)), ')']) 
            data = [];
            return;
        end
    end
end

% Behavioral data
S = table2array(data.behavioral(:,3)); % stimuli
BP = table2array(data.behavioral(:,5)); % single-trial BP
C = double(~xor(S,BP)); % choice

if params.remBaselineTrials
    S(1:nRemTrials) = [];
    C(1:nRemTrials) = [];
    BP(1:nRemTrials) = [];
    data.raw(:,:,1:nRemTrials)=[];
end

% Remove invalid (i.e. null and too fast) trials
rm_idxs = find(BP<0);
null_trials = sum(BP==-1);
disp(['There are ',num2str(null_trials),' invalid trials in the task'])
S(rm_idxs)=[];
C(rm_idxs)=[];
BP(rm_idxs)=[];
data.raw(:,:,rm_idxs)=[];

data=rmfield(data,'behavioral'); % remove full behavioral data table
data.behavioral.S = S;
data.behavioral.C = C;
data.behavioral.BP = BP;

sessInfo.(subjName).(sessName).performance = mean(BP);
% sessInfo.(subjName).(sessName).stim_err = data.behavioral.S(BP==0);
% sessInfo.(subjName).(sessName).stim_corr = data.behavioral.S(BP==1);
sessInfo.(subjName).(sessName).BP_go = mean(BP(data.behavioral.S==1));
sessInfo.(subjName).(sessName).BP_noGo = mean(BP(data.behavioral.S==0));
sessInfo.(subjName).(sessName).mean_lick = mean(C);

% Remove first trial (not recorded)
if ~strcmp(bName,'batch109') 
    data.behavioral.S = data.behavioral.S(2:sessInfo.(subjName).(sessName).nTrials+1); % atm trials start from 2
    data.behavioral.C = data.behavioral.C(2:sessInfo.(subjName).(sessName).nTrials+1); % atm trials start from 2
    data.behavioral.BP = data.behavioral.BP(2:sessInfo.(subjName).(sessName).nTrials+1);
end

% Remove baseline trials
if params.remBaselineTrials 
    % data.behavioral.S(1:nRemTrials) = [];
    % data.behavioral.C(1:nRemTrials) = [];
    % data.behavioral.BP(1:nRemTrials) = [];
    sessInfo.(subjName).(sessName).performanceNoBaseline = mean(data.behavioral.BP);
    sessInfo.(subjName).(sessName).performanceNoBaselineNoGo = mean(data.behavioral.BP(data.behavioral.S==0));
    sessInfo.(subjName).(sessName).performanceNoBaselineGo = mean(data.behavioral.BP(data.behavioral.S==1));
    % sessInfo.(subjName).(sessName).noBaselineStim_err = data.behavioral.S(data.behavioral.BP==0);
    % sessInfo.(subjName).(sessName).noBaselineStim_corr = data.behavioral.S(data.behavioral.BP==1);
    sessInfo.(subjName).(sessName).meanC = mean(data.behavioral.C);
    sessInfo.(subjName).(sessName).meanS = mean(data.behavioral.S);
    sessInfo.(subjName).(sessName).S = data.behavioral.S;
end

% Count number of cells and trials
sessInfo.(subjName).(sessName).nCells = size(data.raw,1); % number of cells in the session
sessInfo.(subjName).(sessName).nTrials = size(data.raw,3); % number of trials in the session      

if size(S,1)==0
    sprintf('%s, %s, %d', bName, subjName, sessIdx)
end


end


function outArray = temporal_rebinning(inArray,newBin,method,timeJump)
% Script used to downsample neural activity over time.
% The script requires a specific data shape as input, so I don't always use
% it

% Inputs:
% inArray = timePoints x nTrials array
% newBin = new time bin in units of the input time bin
% method = either 'sum', 'mean', 'movmean'
% timeJump = only used for movmean (number of time steps by which we shuft the moving window)

if nargin < 3
    method = 'sum';
elseif nargin < 4
    timeJump = newBin;
end

oldTimePoints = size(inArray,1);
nTrials = size(inArray,2);
oldTcount = 1;

if strcmp(method,'sum')
    newTimePoints = oldTimePoints/newBin;
    outArray = zeros(newTimePoints,nTrials);
    for t = 1:newTimePoints
        outArray(t,:) = sum(inArray(oldTcount:oldTcount+newBin-1,:),1);
        oldTcount = oldTcount + newBin;
    end
elseif strcmp(method,'mean')
    newTimePoints = oldTimePoints/newBin;
    outArray = zeros(newTimePoints,nTrials);
    for t = 1:newTimePoints
        outArray(t,:) = nanmean(inArray(oldTcount:oldTcount+newBin-1,:),1);
        oldTcount = oldTcount + newBin;
    end
elseif strcmp(method,'movmean') % moving window average
    newTimePoints = floor((oldTimePoints-(newBin-timeJump))/timeJump);
    outArray = zeros(newTimePoints,nTrials);
    for t = 1:newTimePoints
        outArray(t,:) = mean(inArray(oldTcount:oldTcount+newBin-1,:),1);
        oldTcount = oldTcount + timeJump;
    end
end

end

function [i_sr_corr,i_sr_err] = MI_corrErr(data,sessInfo,i_sr_corr,i_sr_err,subjName,sessName,params,opts)
% Compute mutual information
i_sr_corr.(subjName).(sessName) = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,opts.btsp+1);
i_sr_err.(subjName).(sessName) = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,opts.btsp+1);

nTrials = numel(data.behavioral.S');

%% Select correct and error tials
err_trials = find(data.behavioral.BP == 0);
corr_trials = find(data.behavioral.BP == 1);
nDiff = numel(corr_trials)-numel(err_trials);
corr_trials(1:floor(nDiff/2)) = [];
corr_trials(end-ceil(nDiff/2)+1:end) = [];

shIdxs_corr = nan(params.nShuff,numel(corr_trials));
shIdxs_err = nan(params.nShuff,numel(err_trials));
for sIdx = 1:params.nShuff
    shIdxs_corr(sIdx,:) = randperm(numel(corr_trials));
    shIdxs_err(sIdx,:) = randperm(numel(corr_trials));
end

for cell = 1:sessInfo.(subjName).(sessName).nCells
    for t = 1:params.tFrames
        R_corr=squeeze(data.dF_F0(cell,t,corr_trials));
        i_sr_corr.(subjName).(sessName)(cell,t,1) = cell2mat(information(R_corr',data.behavioral.S(corr_trials)',opts,{'I'}));
        R_err=squeeze(data.dF_F0(cell,t,err_trials));
        i_sr_err.(subjName).(sessName)(cell,t,1) = cell2mat(information(R_err',data.behavioral.S(err_trials)',opts,{'I'}));
        for sIdx = 1:params.nShuff
            RcorrSh = R_corr(shIdxs_corr(sIdx,:));
            i_sr_corr.(subjName).(sessName)(cell,t,1+sIdx) = cell2mat(information(RcorrSh',data.behavioral.S(corr_trials)',opts,{'I'}));
            RerrSh = R_err(shIdxs_err(sIdx,:));
            i_sr_err.(subjName).(sessName)(cell,t,1+sIdx) = cell2mat(information(RerrSh',data.behavioral.S(err_trials)',opts,{'I'}));
        end
    end
end

if params.doPlot
    % Stimulus and choice information plots
    figure()
    subplot(1,2,1)
    hold on
    plot(params.times,mean(i_sr.(subjName).(sessName)(:,:,1),1))
    plot(params.times,prctile(squeeze(mean(i_sr.(subjName).(sessName)(:,:,2:end),1)),params.nullPrctile,2))
    xlabel('Time [s]')
    ylabel('[bits]')
    title('Stimulus info')
    subplot(1,2,2)
    hold on
    plot(params.times,mean(i_rc.(subjName).(sessName)(:,:,1),1))
    plot(params.times,prctile(squeeze(mean(i_rc.(subjName).(sessName)(:,:,2:end),1)),params.nullPrctile,2))
    xlabel('Time [s]')
    ylabel('[bits]')
    title('Choice info')

    sgtitle(['Subj ',subjName(8:end), ' sess ',sessName(5:end), ' ',sessInfo.(subjName).(sessName).condition])

end
            
end


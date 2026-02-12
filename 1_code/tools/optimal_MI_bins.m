function [i_sr_binRange,i_rc_binRange] = ...
    optimal_MI_bins(data,i_sr,i_rc,i_sr_binRange,i_rc_binRange,sessInfo,opts_binRange,subjName,sessName,params)
% Find optimal number of bins for MI in an unsupervised way, based on the 
% elbow of bias corrected MI at peak, varying number of bins. 
% This is just indicative, in the end we might go either for this or for 
% a supervised choice of the number of bins

i_sr_binRange.(subjName).(sessName) = zeros(sessInfo.(subjName).(sessName).nCells,numel(opts_binRange.bins_range));
i_rc_binRange.(subjName).(sessName) = zeros(sessInfo.(subjName).(sessName).nCells,numel(opts_binRange.bins_range));

[~,maxTime_S]=max(mean(i_sr.(subjName).(sessName)(:,:,1),1)); % Find time of maximum info for 2bins
[~,maxTime_C]=max(mean(i_rc.(subjName).(sessName)(:,:,1),1)); % Find time of maximum info for 2bins

for binIdx = 1:numel(opts_binRange.bins_range)
    opts_binRange.n_binsY = opts_binRange.bins_range(binIdx);
    for cell = 1:sessInfo.(subjName).(sessName).nCells
        R=squeeze(data.dF_F0(cell,maxTime_S,:));
        i_sr_binRange.(subjName).(sessName)(cell,binIdx) = cell2mat(information(data.behavioral.S',R',opts_binRange,{'I'}));
        R=squeeze(data.dF_F0(cell,maxTime_C,:));
        i_rc_binRange.(subjName).(sessName)(cell,binIdx) = cell2mat(information(data.behavioral.C',R',opts_binRange,{'I'}));
    end
end

%%
plot_opts_binRange.bins_range = [1 opts_binRange.bins_range]; % adding 1, otherwise is trivial that n_bins = 2 is never selected

% Stim info
info_avg_stim = squeeze(mean(i_sr_binRange.(subjName).(sessName),1));
info_avg_stim = [0 info_avg_stim];
linM_stim = (info_avg_stim(end)-info_avg_stim(1))/(plot_opts_binRange.bins_range(end)-plot_opts_binRange.bins_range(1));
linQ_stim = info_avg_stim(end)-linM_stim*plot_opts_binRange.bins_range(end); % y(2) = m*x(2) + q  % y(1) = m*x(1) + q  --> q = y(1) - m*x(1)
[~,sessInfo.(subjName).(sessName).bins_isr] = max(info_avg_stim-(linM_stim*plot_opts_binRange.bins_range)+linQ_stim);

% Choice info
info_avg_choice = squeeze(mean(i_rc_binRange.(subjName).(sessName),1));
info_avg_choice = [0 info_avg_choice];
linM_choice = (info_avg_choice(end)-info_avg_choice(1))/(plot_opts_binRange.bins_range(end)-plot_opts_binRange.bins_range(1));
linQ_choice = info_avg_choice(end)-linM_choice*plot_opts_binRange.bins_range(end); % y(2) = m*x(2) + q  % y(1) = m*x(1) + q  --> q = y(1) - m*x(1)
[~,sessInfo.(subjName).(sessName).bins_irc] = max(info_avg_choice-(linM_choice*plot_opts_binRange.bins_range)+linQ_choice);

if params.doPlot
    figure()
    subplot(1,2,1)
    plot(plot_opts_binRange.bins_range,info_avg_stim)
    hold on
    plot(plot_opts_binRange.bins_range,(linM_stim*plot_opts_binRange.bins_range)+linQ_stim)
    xline(sessInfo.(subjName).(sessName).bins_isr,'--')
    title('stimulus info')
    xlabel('bins')
    ylabel('bits')

    subplot(1,2,2)
    plot(plot_opts_binRange.bins_range,info_avg_choice)
    hold on
    plot(plot_opts_binRange.bins_range,(linM_choice*plot_opts_binRange.bins_range)+linQ_choice)
    xline(sessInfo.(subjName).(sessName).bins_irc,'--')
    title('choice info')
    xlabel('bins')
    ylabel('bits')

    sgtitle(['Info with #bins subj ',subjName(8:end), ' sess ',sessName(5:end), ' ',sessInfo.(subjName).(sessName).condition])
end
end


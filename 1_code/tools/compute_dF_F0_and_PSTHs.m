function [data,sessInfo,idx] = compute_dF_F0_and_PSTHs(data,sessInfo,subjName,sessName,params)
% Compute dF/F0

% Notice: F0 is computed as the single trial fluorescence
% baseline for each cell. Change the definition here if
% necessary!
F0 = mean(data.raw(:,16:45,:),2); % Compute F0 (Cells x Trials)

data.dF_F0 = (data.raw-F0)./F0;

% remove units with high standard deviation during the baseline period
% across trials (mean standardized baseline activity > 1)
baseline_std = mean(std(data.dF_F0(:,params.baselineTime - 31:45,:),[],3),2)';
noisy_units = baseline_std > 1;
data.dF_F0(noisy_units,:,:) = [];
% if strcmp(sessName,'sess20240813_trim2')
%     traces = reshape(data.dF_F0, [size(data.dF_F0,1), size(data.dF_F0,2)*size(data.dF_F0,3) ]);
%     [keep, ~, ~] = reject_artifact_traces(traces);
%     % [keep, ~, ~] = keep_best_traces(traces,20);
%     data.dF_F0(~keep,:,:) = [];
% end
% traces = reshape(data.dF_F0, [size(data.dF_F0,1), size(data.dF_F0,2)*size(data.dF_F0,3) ]);
% [keep, ~, ~] = reject_artifact_traces(traces);
    % [keep, ~, ~] = keep_best_traces(traces,20);
% data.dF_F0(~keep,:,:) = [];

sessInfo.(subjName).(sessName).nCells = size(data.dF_F0,1);% sessInfo.(subjName).(sessName).nCells-sum(noisy_units);

idx.S0 = find(data.behavioral.S==0);
idx.S1 = find(data.behavioral.S==1);

if params.doPlot
    % Conditional PSTH plot
    for fn = fieldnames(idx)'
        condGrandAvg.raw.(fn{1}) = mean(mean(data.raw(:,:,idx.(fn{1})),3),1);
        condGrandAvg.dF_F0.(fn{1}) = mean(mean(data.dF_F0(:,:,idx.(fn{1})),3),1);
        condGrandSEM.raw.(fn{1}) = std(mean(data.raw(:,:,idx.(fn{1})),3),[],1)/sqrt(sessInfo.(subjName).(sessName).nCells);
        condGrandSEM.dF_F0.(fn{1}) = std(mean(data.dF_F0(:,:,idx.(fn{1})),3),[],1)/sqrt(sessInfo.(subjName).(sessName).nCells);
    end

    figure('Position',[322,246,560,201])
    subplot(1,2,1)
    hold on
    plot(params.times,condGrandAvg.raw.S0)
    shadedErrorBar(params.times,condGrandAvg.raw.S0,condGrandSEM.raw.S0,'b')
    plot(params.times,condGrandAvg.raw.S1)
    shadedErrorBar(params.times,condGrandAvg.raw.S1,condGrandSEM.raw.S1,'r')
    title('Conditional PSTHs raw')
    subplot(1,2,2)
    hold on
    h1=plot(params.times,condGrandAvg.dF_F0.S0,'b');
    shadedErrorBar(params.times,condGrandAvg.dF_F0.S0,condGrandSEM.dF_F0.S0,'b');
    h2=plot(params.times,condGrandAvg.dF_F0.S1,'r');
    shadedErrorBar(params.times,condGrandAvg.dF_F0.S1,condGrandSEM.dF_F0.S1,'r');
    legend([h1 h2],'S=0','S=1')
    title('Conditional PSTHs dF/F0')

    sgtitle(['Subj ',subjName(8:end), ' sess ',sessName(5:end), ' ',sessInfo.(subjName).(sessName).condition])

    % plot example traces
    figure()
    hold on
    reshaped_data = reshape(data.dF_F0,[size(data.dF_F0,1),size(data.dF_F0,2)*size(data.dF_F0,3)]);
    for cell = 1:10
        if size(reshaped_data,2)>13000
            plot(reshaped_data(cell,7000:13000)+2*cell)
        else
            plot(reshaped_data(cell,1:end)+2*cell)
        end
    end
    xlabel('time')
    ylabel('dF/F0')
    sgtitle(['Subj ',subjName(8:end), ' sess ',sessName(5:end), ' ',sessInfo.(subjName).(sessName).condition, ' example cells traces'])

end

end


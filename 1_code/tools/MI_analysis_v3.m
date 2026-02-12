function [i_sr,i_rc,ii,i_sr_fixedLick, i_sr_L_licks, i_sr_H_licks] = MI_analysis_v3(data,sessInfo,i_sr,i_rc,ii,i_sr_fixedLick,i_sr_L_licks,i_sr_H_licks,subjName,sessName,params,opts)
% Compute mutual information
tmp_i_sr = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_i_sr_fixedLick = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_i_sr_L_licks = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_i_sr_H_licks = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);

tmp_i_rc             = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_ii               = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_i_srSh           = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,params.nShuff);
tmp_i_srSh_L_licks   = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,params.nShuff);
tmp_i_srSh_H_licks   = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,params.nShuff);
tmp_i_srSh_fixedLick = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,params.nShuff);

tmp_i_rcSh = tmp_i_srSh; tmp_iiSh = tmp_i_srSh;
nTrials = numel(data.behavioral.S');
shIdxs = nan(params.nShuff,nTrials);
for sIdx = 1:params.nShuff
    shIdxs(sIdx,:) = randperm(nTrials);
end

nShuff = params.nShuff;
nTFrames = params.tFrames;
shuffle_times = 1:10:nTFrames;


% tmp_i_srSh         = zeros(sessInfo.(subjName).(sessName).nCells, length(shuffle_times),opts.btsp);
% tmp_i_srSh_L_licks = zeros(sessInfo.(subjName).(sessName).nCells, length(shuffle_times),opts.btsp);
% tmp_i_srSh_H_licks = zeros(sessInfo.(subjName).(sessName).nCells, length(shuffle_times),opts.btsp);

S = data.behavioral.S';
C = data.behavioral.C';
trials_lick = (data.behavioral.C == 1); % select lick trials
lowLickTrials = find(sessInfo.(subjName).(sessName).nLicksStim <= median(sessInfo.(subjName).(sessName).nLicksStim,'omitnan'));
highLickTrials = find(sessInfo.(subjName).(sessName).nLicksStim > median(sessInfo.(subjName).(sessName).nLicksStim,'omitnan'));

doII = params.doII;
time_opts = opts;
time_opts.computeNullDist = false;
IIopts.verbose = false;
IIopts.bias = 'plugin';
IIopts.btsp = 0; % set to 0 because I implement shuffling by hand in a time-consistent way
IIopts.bin_method = {'none', 'eqpop', 'none'};
IIopts.n_bins = {4}; % number of bins used to discretize neural response, the larger the number of trials the larger we can set this values (but it should be consistent across sessions)
IIopts.computeNulldist = false;
IIopts.suppressWarnings=true;
for cell = 1:sessInfo.(subjName).(sessName).nCells
    dff0 = squeeze(data.dF_F0(cell,:,:));
    parfor it = 1:nTFrames
        %t = shuffle_times(it);
        R = dff0(it,:); %squeeze(data.dF_F0(cell,t,:));

        try
            tmp_i_sr(cell,it) = cell2mat(MI({R,S},{'I(A;B)'},time_opts)); %cell2mat(information(R,data.behavioral.S',opts,{'I'}));
        catch ME
            disp('error at tmp_i_sr, timepoint')% record the iteration index,k
            disp(it)
        end

        try
            tmp_i_rc(cell,it) = cell2mat(MI({R,C},{'I(A;B)'},time_opts)); %cell2mat(information(R,data.behavioral.C',opts,{'I'}));
        catch ME
            disp('error at tmp_i_rc, timepoint')% record the iteration index,k
            disp(it)
        end
        
        try
            tmp_i_sr_fixedLick(cell,it) = cell2mat(MI({R(1,trials_lick),S(1,trials_lick)},{'I(A;B)'},time_opts)); %cell2mat(information(R(trials_lick),data.behavioral.S(trials_lick)',opts,{'I'})); % compute stimulus info within trials where the animal licked (hits + FA)
        catch ME
            disp('error at tmp_i_sr_fixedLick, timepoint')% record the iteration index,k
            disp(it)
        end
        
        
        % Since the distribution of licks is discrete it might matter where
        % the equal is. Computing for stim window 
        % R=squeeze(mean(data.dF_F0(cell,params.resp_tframes(1):params.resp_tframes(2),:),2));
        % [si, ~, si_sh]= MI({R(lowLickTrials)',data.behavioral.S(lowLickTrials)'},{'I(A;B)'},opts);
        % [ci, ~, ci_sh]= MI({R',data.behavioral.C'},{'I(A;B)'},opts);
        try
            tmp_i_sr_L_licks(cell,it) = cell2mat(MI({R(1,lowLickTrials), S(1,lowLickTrials)},{'I(A;B)'},time_opts)); %cell2mat(information(R(lowLickTrials)',data.behavioral.S(lowLickTrials)',opts,{'I'})); % compute stimulus info within trials nLicks during stim was low
        catch ME
            disp('error at tmp_i_sr_L_licks, timepoint')% record the iteration index,k
            disp(it)
        end

        try
            tmp_i_sr_H_licks(cell,it) = cell2mat(MI({R(1,highLickTrials),S(1,highLickTrials)},{'I(A;B)'},time_opts)); %cell2mat(information(R(highLickTrials)',data.behavioral.S(highLickTrials)',opts,{'I'})); % compute stimulus info within trials nLicks during stim was high
        catch ME
            disp('error at tmp_i_sr_H_licks, timepoint')% record the iteration index,k
            disp(it)
        end
        
        
        if mod(it,4)==0
            for sIdx = 1:nShuff
                Rsh = R(shIdxs(sIdx,:));
                % idx = sIdx + 1;
                tmp_i_srSh(cell,it,sIdx)           = cell2mat(MI({Rsh,S}, {'I(A;B)'},time_opts)); %cell2mat(information(Rsh',data.behavioral.S',opts,{'I'}));
                tmp_i_rcSh(cell,it,sIdx)           = cell2mat(MI({Rsh,C}, {'I(A;B)'},time_opts)); %cell2mat(information(Rsh',data.behavioral.C',opts,{'I'}));
                tmp_i_srSh_fixedLick(cell,it,sIdx) = cell2mat(MI({Rsh(1,trials_lick),  S(1,trials_lick)},  {'I(A;B)'}, time_opts)); %cell2mat(information(Rsh(trials_lick)',data.behavioral.S(trials_lick)',opts,{'I'}));
                tmp_i_srSh_L_licks(cell,it,sIdx)   = cell2mat(MI({Rsh(1,lowLickTrials),  S(1,lowLickTrials)},  {'I(A;B)'}, time_opts));  %cell2mat(information(Rsh(lowLickTrials)',data.behavioral.S(lowLickTrials)',opts,{'I'})); % compute stimulus info within trials nLicks during stim was low
                tmp_i_srSh_H_licks(cell,it,sIdx)   = cell2mat(MI({Rsh(1,highLickTrials), S(1,highLickTrials)}, {'I(A;B)'}, time_opts)); %cell2mat(information(Rsh(highLickTrials)',data.behavioral.S(highLickTrials)',opts,{'I'})); % compute stimulus info within trials nLicks during stim was low
            end
        end
        
        if doII
            tmp_ii(cell,it) = cell2mat(II({S,R,C},{'II(A,B,C)'},IIopts));
            if mod(it,4)==0
                for sIdx = 1:nShuff
                    Rsh = R(1,shIdxs(sIdx,:));
                    tmp_iiSh(cell,it,sIdx) = cell2mat(II({S,Rsh,C},{'II(A,B,C)'},IIopts));
                end
            end
        end
    end
end
i_sr.(subjName).(sessName)=cat(3,tmp_i_sr,tmp_i_srSh);
i_sr_fixedLick.(subjName).(sessName)=cat(3,tmp_i_sr_fixedLick,tmp_i_srSh_fixedLick);
i_sr_L_licks.(subjName).(sessName)=cat(3,tmp_i_sr_L_licks,tmp_i_srSh_L_licks);
i_sr_H_licks.(subjName).(sessName)=cat(3,tmp_i_sr_H_licks,tmp_i_srSh_H_licks);
i_rc.(subjName).(sessName)=cat(3,tmp_i_rc,tmp_i_rcSh);
ii.(subjName).(sessName)=cat(3,tmp_ii,tmp_iiSh);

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


function [i_sr,i_rc,ii,info_win] = MI_analysis(data,sessInfo,i_sr,i_rc,ii,info_win,subjName,sessName,params,opts)
% Script implementing the routine to compute mutual and intersection information

% Initialize time-resolved info structures
tmp_i_sr = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_i_rc = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_ii = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);

tmp_i_srSh = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,params.nShuff);
tmp_i_rcSh = tmp_i_srSh;
tmp_iiSh = tmp_i_srSh;

% Initialize non time-resolved info structures (stim window)
tmp_info_stim_win.stim = zeros(sessInfo.(subjName).(sessName).nCells,1);
tmp_info_stim_win.choice = zeros(sessInfo.(subjName).(sessName).nCells,1);
tmp_info_stim_win.ii = zeros(sessInfo.(subjName).(sessName).nCells,1);
tmp_info_stim_win.stimSh = zeros(sessInfo.(subjName).(sessName).nCells,params.nShuff);
tmp_info_stim_win.choiceSh = zeros(sessInfo.(subjName).(sessName).nCells,params.nShuff);
tmp_info_stim_win.iiSh = zeros(sessInfo.(subjName).(sessName).nCells,params.nShuff);

% (choice window)
tmp_info_choice_win = tmp_info_stim_win;

% (response window)
tmp_info_resp_win = tmp_info_choice_win;

nTrials = numel(data.behavioral.S');
shIdxs = nan(params.nShuff,nTrials);
shIdxsS = nan(params.nShuff,nTrials);
shIdxsC = nan(params.nShuff,nTrials);
% shuffle idxs across trials consistently for all cells and time points
for sIdx = 1:params.nShuff
    shIdxs(sIdx,:) = randperm(nTrials);
    shIdxsS(sIdx,:) = randperm(nTrials);
    shIdxsC(sIdx,:) = randperm(nTrials);
end

nShuff = params.nShuff;
nTFrames = params.tFrames;

tmp_i_sr = zeros(sessInfo.(subjName).(sessName).nCells, nTFrames);
% tmp_i_srSh = zeros(sessInfo.(subjName).(sessName).nCells, nTFrames, nShuff);
tmp_i_rc = zeros(sessInfo.(subjName).(sessName).nCells, nTFrames);
% tmp_i_rcSh = zeros(sessInfo.(subjName).(sessName).nCells, nTFrames, nShuff);
IIopts.verbose = false;
IIopts.bias = 'plugin';
IIopts.xtrp = 1;
IIopts.bin_method = {'none', 'eqpop', 'none'};
IIopts.n_bins = {4}; % number of bins used to discretize neural response, the larger the number of trials the larger we can set this values (but it should be consistent across sessions)
IIopts.computeNulldist = false;
IIopts.n_samples = nShuff;
IIopts.pid_constrained = false;
IIopts.suppressWarnings=true;
for cell = 1:sessInfo.(subjName).(sessName).nCells
    % stim window
    R=squeeze(mean(data.dF_F0(cell,params.stim_tframes(1):params.stim_tframes(2),:),2));
    [si, ~, si_sh]= MI({R',data.behavioral.S'},{'I(A;B)'},opts);
    [ci, ~, ci_sh]= MI({R',data.behavioral.C'},{'I(A;B)'},opts);

    tmp_info_stim_win.stim(cell)     = cell2mat(si);
    tmp_info_stim_win.choice(cell)   = cell2mat(ci);
    tmp_info_stim_win.stimSh(cell,:)   = si_sh;
    tmp_info_stim_win.choiceSh(cell,:) = ci_sh;


    % choice window
    R=squeeze(mean(data.dF_F0(cell,params.choice_tframes(1):params.choice_tframes(2),:),2));

    [si, ~, si_sh]= MI({R',data.behavioral.S'},{'I(A;B)'},opts);
    [ci, ~, ci_sh]= MI({R',data.behavioral.C'},{'I(A;B)'},opts);

    tmp_info_choice_win.stim(cell)     = cell2mat(si);
    tmp_info_choice_win.choice(cell)   = cell2mat(ci);
    tmp_info_choice_win.stimSh(cell,:)   = si_sh;
    tmp_info_choice_win.choiceSh(cell,:) = ci_sh;

    % resp window
    R=squeeze(mean(data.dF_F0(cell,params.resp_tframes(1):params.resp_tframes(2),:),2));
    [si, ~, si_sh]= MI({R',data.behavioral.S'},{'I(A;B)'},opts);
    [ci, ~, ci_sh]= MI({R',data.behavioral.C'},{'I(A;B)'},opts);

    tmp_info_resp_win.stim(cell)     = cell2mat(si);
    tmp_info_resp_win.choice(cell)   = cell2mat(ci);
    tmp_info_resp_win.stimSh(cell,:)   = si_sh;
    tmp_info_resp_win.choiceSh(cell,:) = ci_sh;

    if params.doII
        % R=squeeze(mean(data.dF_F0(cell,params.stim_tframes(1):params.stim_tframes(2),:),2));
        % 
        % [iii, ~, ii_sh]= II({data.behavioral.S',R',data.behavioral.C'},{'II(A,B,C)'},IIopts);
        % tmp_info_stim_win.ii(cell)     = cell2mat(iii);
        % tmp_info_stim_win.iiSh(cell,:) = ii_sh;
        % 
        % R=squeeze(mean(data.dF_F0(cell,params.choice_tframes(1):params.choice_tframes(2),:),2));
        % [iii, ~, ii_sh]= II({data.behavioral.S',R',data.behavioral.C'},{'II(A,B,C)'},IIopts);
        % tmp_info_choice_win.ii(cell)     = cell2mat(iii);
        % tmp_info_choice_win.iiSh(cell,:) = ii_sh;
        % 
        % R=squeeze(mean(data.dF_F0(cell,params.resp_tframes(1):params.resp_tframes(2),:),2));
        % [iii, ~, ii_sh]= II({data.behavioral.S',R',data.behavioral.C'},{'II(A,B,C)'},IIopts);
        % tmp_info_resp_win.ii(cell)     = cell2mat(iii);
        % tmp_info_resp_win.iiSh(cell,:) = ii_sh;
    end


    if params.doInfoTime % compute time-resolved info theoretic quantities
        dff0 = squeeze(data.dF_F0(cell,:,:));
        ss = data.behavioral.S';
        cc = data.behavioral.C';
        time_opts = opts;
        time_opts.computeNullDist = false;
        IIopts.computeNulldist    = false;
        IIopts.pid_constrained = true;
        IIopts.chosen_atom = 'Syn';
            
        parfor it = 1:nTFrames
            R = dff0(it,:);
            tmp_i_sr(cell,it) = cell2mat(MI({R,ss},{'I(A;B)'},time_opts));
            tmp_i_rc(cell,it) = cell2mat(MI({R,cc},{'I(A;B)'},time_opts));
            % tmp_ii(cell,it) = cell2mat(II({ss,R,cc},{'II(A,B,C)'},IIopts));
            tmp_1 = cell2mat(PID({ss,R,cc},{'PID_atoms'},IIopts));
            tmp_2 = cell2mat(PID({cc,R,ss},{'PID_atoms'},IIopts));
            tmp_ii(cell,it) = min([tmp_1(2), tmp_2(2)]);

            for sIdx = 1:nShuff
                % ssh = ss(1,shIdxsS(sIdx,:));
                % csh = cc(1,shIdxsC(sIdx,:));
                % Since the distribution of licks is discrete it might matter where
                % the equal is. Computing for stim window
                if (it<46) && (it>15)
                    Rsh = R(1,shIdxs(sIdx,:));
                    tmp_i_srSh(cell,it,sIdx) = cell2mat(MI({Rsh,ss},{'I(A;B)'},time_opts));
                    tmp_i_rcSh(cell,it,sIdx) = cell2mat(MI({Rsh,cc},{'I(A;B)'},time_opts));
                    % tmp_iiSh(cell,it,sIdx)   = cell2mat(II({ssh,Rsh,csh},{'II(A,B,C)'},IIopts));
                    tmp_1 = cell2mat(PID({ss,Rsh,cc},{'PID_atoms'},IIopts));
                    tmp_2 = cell2mat(PID({cc,Rsh,ss},{'PID_atoms'},IIopts));
                    tmp_iiSh(cell,it,sIdx) = min([tmp_1(2), tmp_2(2)]);
                end
            end
        end
    end
end
i_sr.(subjName).(sessName) = cat(3,tmp_i_sr,tmp_i_srSh);
i_rc.(subjName).(sessName) = cat(3,tmp_i_rc,tmp_i_rcSh);
ii.(subjName).(sessName)   = cat(3,tmp_ii,  tmp_iiSh);
% Concatenate original and shuffled info values
info_win.stim.i_sr.(subjName).(sessName)     = cat(2,tmp_info_stim_win.stim,tmp_info_stim_win.stimSh);
info_win.stim.i_rc.(subjName).(sessName)     = cat(2,tmp_info_stim_win.choice,tmp_info_stim_win.choiceSh);
info_win.stim.ii.(subjName).(sessName)       = cat(2,tmp_info_stim_win.ii,tmp_info_stim_win.iiSh);
 
info_win.choice.i_sr.(subjName).(sessName)   = cat(2,tmp_info_choice_win.stim,tmp_info_choice_win.stimSh);
info_win.choice.i_rc.(subjName).(sessName)   = cat(2,tmp_info_choice_win.choice,tmp_info_choice_win.choiceSh);
info_win.choice.ii.(subjName).(sessName)     = cat(2,tmp_info_choice_win.ii,tmp_info_choice_win.iiSh);
 
info_win.response.i_sr.(subjName).(sessName) = cat(2,tmp_info_resp_win.stim,tmp_info_resp_win.stimSh);
info_win.response.i_rc.(subjName).(sessName) = cat(2,tmp_info_resp_win.choice,tmp_info_resp_win.choiceSh);
info_win.response.ii.(subjName).(sessName)   = cat(2,tmp_info_resp_win.ii,tmp_info_resp_win.iiSh);

if params.doPlot
    % Stimulus and choice information plots
    figure()
    subplot(1,2,1)
    hold on
    plot(params.times, mean(i_sr.(subjName).(sessName)(:,:,1),1))
    plot(params.times, prctile(squeeze(mean(i_sr.(subjName).(sessName)(:,:,2:end),1)),params.nullPrctile,2))
    xlabel('Time [s]')
    ylabel('[bits]')
    title('Stimulus info')
    subplot(1,2,2)
    hold on
    plot(params.times, mean(i_rc.(subjName).(sessName)(:,:,1),1))
    plot(params.times, prctile(squeeze(mean(i_rc.(subjName).(sessName)(:,:,2:end),1)),params.nullPrctile,2))
    xlabel('Time [s]')
    ylabel('[bits]')
    title('Choice info')

    sgtitle(['Subj ', subjName(8:end), ' sess ', sessName(5:end), ' ', sessInfo.(subjName).(sessName).condition])

end

end


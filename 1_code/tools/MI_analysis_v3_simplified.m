function [i_sr,i_rc,ii] = MI_analysis_v3_simplified(data,sessInfo,i_sr,i_rc,ii,subjName,sessName,params,opts)
% Compute mutual information
tmp_i_sr = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);

tmp_i_rc             = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
% tmp_i_rl             = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
% tmp_i_rlsmall             = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_ii               = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames);
tmp_i_srSh           = zeros(sessInfo.(subjName).(sessName).nCells, params.tFrames,params.nShuff);
tmp_i_rcSh = tmp_i_srSh;
% tmp_i_rlSh = tmp_i_srSh;
% tmp_i_rlsmallSh = tmp_i_srSh;
tmp_iiSh = tmp_i_srSh;


nTrials = numel(data.behavioral.S');
shIdxs = nan(params.nShuff,nTrials);
for sIdx = 1:params.nShuff
    shIdxs(sIdx,:) = randperm(nTrials);
end

nShuff = params.nShuff;
nTFrames = params.tFrames;


% tmp_i_srSh         = zeros(sessInfo.(subjName).(sessName).nCells, length(shuffle_times),opts.btsp);
% tmp_i_srSh_L_licks = zeros(sessInfo.(subjName).(sessName).nCells, length(shuffle_times),opts.btsp);
% tmp_i_srSh_H_licks = zeros(sessInfo.(subjName).(sessName).nCells, length(shuffle_times),opts.btsp);

S = data.behavioral.S';
C = data.behavioral.C';
L = sessInfo.(subjName).(sessName).nLicksStim';
L(isnan(L))=0;
L = L+1;

Lsmall = L;
Lsmall(Lsmall<=median(L)) = 1;
Lsmall(Lsmall>median(L)) = 2;


doII = params.doII;
time_opts = opts;
time_opts.computeNullDist = false;
IIopts.verbose = false;
IIopts.bias = 'plugin';
IIopts.xtrp = 1;
IIopts.chosen_atom = 'Syn';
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
        
        % try
        %     tmp_i_rl(cell,it) = cell2mat(MI({R,L},{'I(A;B)'},time_opts)); %cell2mat(information(R,data.behavioral.C',opts,{'I'}));
        % catch ME
        %     disp('error at tmp_i_rc, timepoint')% record the iteration index,k
        %     disp(it)
        % end
        % try
        %     tmp_i_rlsmall(cell,it) = cell2mat(MI({R,Lsmall},{'I(A;B)'},time_opts)); %cell2mat(information(R,data.behavioral.C',opts,{'I'}));
        % catch ME
        %     disp('error at tmp_i_rc, timepoint')% record the iteration index,k
        %     disp(it)
        % end

        if (it<46) && (it>15)
            for sIdx = 1:nShuff
                Rsh = R(shIdxs(sIdx,:));
                % idx = sIdx + 1;
                tmp_i_srSh(cell,it,sIdx)           = cell2mat(MI({Rsh,S}, {'I(A;B)'},time_opts)); %cell2mat(information(Rsh',data.behavioral.S',opts,{'I'}));
                tmp_i_rcSh(cell,it,sIdx)           = cell2mat(MI({Rsh,C}, {'I(A;B)'},time_opts)); %cell2mat(information(Rsh',data.behavioral.C',opts,{'I'}));
                % tmp_i_rlSh(cell,it,sIdx)           = cell2mat(MI({Rsh,L}, {'I(A;B)'},time_opts)); %cell2mat(information(Rsh',data.behavioral.C',opts,{'I'}));
                % tmp_i_rlsmallSh(cell,it,sIdx)           = cell2mat(MI({Rsh,Lsmall}, {'I(A;B)'},time_opts)); %cell2mat(information(Rsh',data.behavioral.C',opts,{'I'}));
            end
        end
        
        if doII
            tmp_1 = cell2mat(PID({S;R;C},{'PID_atoms'},IIopts));
            tmp_2 = cell2mat(PID({C;R;S},{'PID_atoms'},IIopts));
            tmp_ii(cell,it) = min([tmp_1(2), tmp_2(2)]); %cell2mat(II({S,R,C},{'II(A,B,C)'},IIopts));
            if it<46
                for sIdx = 1:nShuff
                    Rsh = R(1,shIdxs(sIdx,:));
                    tmp_1 = cell2mat(PID({S;Rsh;C},{'PID_atoms'},IIopts));
                    tmp_2 = cell2mat(PID({C;Rsh;S},{'PID_atoms'},IIopts));
                    tmp_iiSh(cell,it,sIdx) =  min([tmp_1(2), tmp_2(2)]); %cell2mat(II({S,Rsh,C},{'II(A,B,C)'},IIopts));
                end
            end
        end
    end
end
i_sr.(subjName).(sessName)=cat(3,tmp_i_sr,tmp_i_srSh);
i_rc.(subjName).(sessName)=cat(3,tmp_i_rc,tmp_i_rcSh);
% i_rl.(subjName).(sessName)=cat(3,tmp_i_rl,tmp_i_rlSh);
% i_rlsmall.(subjName).(sessName)=cat(3,tmp_i_rlsmall,tmp_i_rlsmallSh);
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


function [keep, report, cleaned] = reject_artifact_traces(X, opts)
% REJECT_ARTIFACT_TRACES  Flag calcium traces with artifacts and keep the rest.

if nargin < 2
    opts = struct;
end

% ---------- defaults ----------
if ~isfield(opts,'zThresh'),         opts.zThresh = 6.0;    end
if ~isfield(opts,'flatStd'),         opts.flatStd = 1e-3;   end
if ~isfield(opts,'flatWin'),         opts.flatWin = 50;     end
if ~isfield(opts,'maxSpikeFrac'),    opts.maxSpikeFrac = 0.01; end
if ~isfield(opts,'maxFlatFrac'),     opts.maxFlatFrac = 0.000001; end
if ~isfield(opts,'stepZ'),           opts.stepZ = 5.0;      end
if ~isfield(opts,'maxSteps'),        opts.maxSteps = 8;     end
if ~isfield(opts,'peakZ'),           opts.peakZ = 5.0;      end
if ~isfield(opts,'maxSpikeDensity'), opts.maxSpikeDensity = 7; end
if ~isfield(opts,'seed'),            opts.seed = 0;         end
if ~isfield(opts,'nExamples'),       opts.nExamples = 35;   end
if ~isfield(opts,'makePlots'),       opts.makePlots = true; end

[n, T] = size(X);

% z-score each row
mu = mean(X, 2, 'omitnan');
sd = std(X, 0, 2, 'omitnan');
sd(sd==0) = 1;
Z = (X - mu) ./ sd;

% ---- metrics ----
% 1) spike fraction
spike_frac = mean(abs(Z) > opts.zThresh, 2, 'omitnan');

% 2) flat fraction
if T >= opts.flatWin
    ws = movstd(X, opts.flatWin, 0, 2, 'Endpoints', 'shrink');
    flat_frac = mean(ws < opts.flatStd, 2, 'omitnan');
else
    flat_frac = zeros(n,1);
end

% 3) step events
dZ = diff(Z,1,2);
step_events = sum(abs(dZ) > opts.stepZ, 2, 'omitnan');

% 4) spike density
hasILM = exist('islocalmax', 'file') == 2;
if hasILM
    lm = islocalmax(Z, 2, 'MinProminence', 0);
    peaks = sum(lm & (Z > opts.peakZ), 2);
else
    mids = Z(:,2:end-1);
    peaks = sum( (mids > Z(:,1:end-2)) & (mids > Z(:,3:end)) & (mids > opts.peakZ), 2 );
end
spike_density_per10k = peaks * (10000 / T);

% decision
bad = (flat_frac  > opts.maxFlatFrac);%  | ...
      % (spike_frac > opts.maxSpikeFrac) | ...
      % (step_events > opts.maxSteps)    | ...
      % (spike_density_per10k > opts.maxSpikeDensity);

keep = ~bad;
cleaned = X(keep,:);

% report table
report = table( (0:n-1)', spike_frac, flat_frac, step_events, spike_density_per10k, keep, ...
    'VariableNames', {'cell_index','spike_frac','flat_frac','step_events','spike_density_per10k','keep'});

% plots
if opts.makePlots
    rng(opts.seed);
    goodIdx = find(keep);
    badIdx  = find(bad);

    % --- Good traces figure ---
    if ~isempty(goodIdx)
        figure('Color','w','Position',[100 100 1200 800]);
        tiledlayout(5,7, 'Padding','compact', 'TileSpacing','compact');
        sel = goodIdx(1:min(opts.nExamples, numel(goodIdx)));
        for i = 1:numel(sel)
            nexttile(i);
            plot(X(sel(i),:), 'LineWidth', 0.5);
            title(sprintf('Good #%d', sel(i)-1),'FontSize',8);
            axis tight; set(gca,'XTick',[],'YTick',[]);
        end
        sgtitle('Artifact detector: good examples (rows=cells, cols=time)');
    end

    % --- Bad traces figure ---
    if ~isempty(badIdx)
        figure('Color','w','Position',[100 100 1200 800]);
        tiledlayout(5,7, 'Padding','compact', 'TileSpacing','compact');
        sel = badIdx(1:min(opts.nExamples, numel(badIdx)));
        for i = 1:numel(sel)
            nexttile(i);
            plot(X(sel(i),:), 'LineWidth', 0.5);
            title(sprintf('Bad #%d', sel(i)-1),'FontSize',8);
            axis tight; set(gca,'XTick',[],'YTick',[]);
        end
        sgtitle('Artifact detector: bad examples (rows=cells, cols=time)');
    end
end
end

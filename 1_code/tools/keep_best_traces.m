function [keep, report, cleaned] = keep_best_traces(X, N, opts)
% KEEP_BEST_TRACES  Keep only the N traces with the "best" artifact scores.
%
%   INPUT
%     X    : [nCells x nTime] calcium traces
%     N    : number of traces to keep (e.g., 5)
%     opts : (optional) struct with same fields as reject_artifact_traces
%
%   OUTPUT
%     keep   : logical vector, true for kept traces
%     report : table of metrics sorted by "goodness"
%     cleaned: X(keep,:)

if nargin < 3
    opts = struct;
end
if nargin < 2
    N = 5;
end

% --- Get metrics from the same logic as reject_artifact_traces ---
[~, metrics] = local_compute_metrics(X, opts);

% metrics is a table with: cell_index, spike_frac, flat_frac, step_events, spike_density_per10k

% Define a "goodness score"
% Lower is better: sum of normalized metrics
normSpikeFrac = metrics.spike_frac / max(metrics.spike_frac);
normFlatFrac  = metrics.flat_frac  / max(metrics.flat_frac);
normSteps     = metrics.step_events / max(metrics.step_events);
normDensity   = metrics.spike_density_per10k / max(metrics.spike_density_per10k);

goodness = normSpikeFrac + normFlatFrac + normSteps + normDensity;

% Sort by goodness
[~, sortIdx] = sort(goodness, 'ascend');  % smallest score = best
bestIdx = sortIdx(1:min(N, numel(sortIdx)));

% Create keep mask
nCells = size(X,1);
keep = false(nCells,1);
keep(bestIdx) = true;

% Prepare cleaned traces
cleaned = X(keep,:);

% Sort the report table by score for output
metrics.goodness = goodness;
report = metrics;
report = sortrows(report, 'goodness', 'ascend');

end

% -------------------------------------------------------------------------
function [keep_dummy, metrics] = local_compute_metrics(X, opts)
% Internal: compute metrics without applying thresholds

if ~isfield(opts,'zThresh'),         opts.zThresh = 6.0;    end
if ~isfield(opts,'flatStd'),         opts.flatStd = 1e-3;   end
if ~isfield(opts,'flatWin'),         opts.flatWin = 50;     end
if ~isfield(opts,'stepZ'),           opts.stepZ = 5.0;      end
if ~isfield(opts,'peakZ'),           opts.peakZ = 5.0;      end

[n, T] = size(X);

% z-score each row
mu = mean(X, 2, 'omitnan');
sd = std(X, 0, 2, 'omitnan');
sd(sd==0) = 1;
Z = (X - mu) ./ sd;

% metrics
spike_frac = mean(abs(Z) > opts.zThresh, 2, 'omitnan');

if T >= opts.flatWin
    ws = movstd(X, opts.flatWin, 0, 2, 'Endpoints', 'shrink');
    flat_frac = mean(ws < opts.flatStd, 2, 'omitnan');
else
    flat_frac = zeros(n,1);
end

dZ = diff(Z,1,2);
step_events = sum(abs(dZ) > opts.stepZ, 2, 'omitnan');

hasILM = exist('islocalmax', 'file') == 2;
if hasILM
    lm = islocalmax(Z, 2, 'MinProminence', 0);
    peaks = sum(lm & (Z > opts.peakZ), 2);
else
    mids = Z(:,2:end-1);
    peaks = sum( (mids > Z(:,1:end-2)) & (mids > Z(:,3:end)) & (mids > opts.peakZ), 2 );
end
spike_density_per10k = peaks * (10000 / T);

keep_dummy = true(n,1); % unused, placeholder
metrics = table( (0:n-1)', spike_frac, flat_frac, step_events, spike_density_per10k, ...
    'VariableNames', {'cell_index','spike_frac','flat_frac','step_events','spike_density_per10k'});
end

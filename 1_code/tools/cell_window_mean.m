function [v, mouseWin] = cell_window_mean(Y, aid, t, barWin, rtVal, rtMouse, fallback, label)
% CELL_WINDOW_MEAN  Per-cell average of Y over the bar-plot window.
%
%   [v, mouseWin] = cell_window_mean(Y, aid, t, barWin, rtVal, rtMouse, fallback, label)
%
%   Y        : nCells x T  per-cell time courses
%   aid      : nCells x 1  mouse of each cell
%   t        : 1 x T       time of each frame, s from stimulus onset
%   barWin   : [t0 t1]     fixed window, frames with t0 <= t < t1
%              'medianRT'  window from stimulus onset (t = 0) to the median RT of the cell's mouse,
%                          i.e. frames with 0 <= t < median RT
%   rtVal    : reaction times (s from stimulus onset) of all trials of the condition's pooled sessions;
%              non-finite and non-positive values (no lick) are ignored
%   rtMouse  : mouse of each entry of rtVal
%   fallback : 'error' (default): stop if a mouse has no RTs in this condition
%              'condition': use the median RT of the whole condition for that mouse, with a warning
%   label    : condition name, for messages and for the output table
%
%   v        : nCells x 1 window average
%   mouseWin : table with one row per mouse: condition, mouse, winStart, winEnd, nRT, source

if nargin < 7 || isempty(fallback), fallback = 'error'; end
if nargin < 8, label = ""; end
aid = string(aid(:)); t = reshape(t, 1, []);
assert(size(Y, 2) == numel(t), 'Y has %d frames but t has %d.', size(Y, 2), numel(t));
[mice, ~, ai] = unique(aid, 'stable');
A = numel(mice);
v = nan(size(Y, 1), 1);
winStart = zeros(A, 1); winEnd = zeros(A, 1); nRT = zeros(A, 1); source = strings(A, 1);

if isnumeric(barWin)
    fr = t >= barWin(1) & t < barWin(2);
    assert(any(fr), 'The bar window [%g %g] s contains no frames.', barWin(1), barWin(2));
    v(:) = mean(Y(:, fr), 2);
    winStart(:) = barWin(1); winEnd(:) = barWin(2); nRT(:) = NaN; source(:) = "fixed";
else
    assert(strcmpi(barWin, 'medianRT'), 'barWin must be [t0 t1] or ''medianRT''.');
    rtVal = rtVal(:); rtMouse = string(rtMouse(:));
    assert(numel(rtVal) == numel(rtMouse), 'rtVal and rtMouse must have the same length.');
    ok = isfinite(rtVal) & rtVal > 0;
    condMed = median(rtVal(ok));
    for a = 1:A
        r = rtVal(ok & rtMouse == mice(a));
        nRT(a) = numel(r);
        if ~isempty(r)
            m = median(r); source(a) = "mouse median";
        elseif strcmp(fallback, 'condition') && ~isnan(condMed)
            m = condMed; source(a) = "condition median (no RTs for this mouse)";
            warning('%s, %s: no reaction times; using the condition median RT (%.3f s) as window end.', label, mice(a), m);
        else
            error(['%s, %s: no reaction times in this condition, so its median-RT window is undefined. ', ...
                'Check that the RT files were loaded for its sessions, or set barRTfallback = ''condition''.'], label, mice(a));
        end
        fr = t >= 0 & t < m;
        assert(any(fr), '%s, %s: median RT %.3f s leaves no frames after stimulus onset.', label, mice(a), m);
        v(ai == a) = mean(Y(ai == a, fr), 2);
        winStart(a) = 0; winEnd(a) = m;
    end
end
mouseWin = table(repmat(string(label), A, 1), mice, winStart, winEnd, nRT, source, ...
    'VariableNames', {'condition', 'mouse', 'winStart', 'winEnd', 'nRT', 'source'});
end
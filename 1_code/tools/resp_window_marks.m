function h = resp_window_marks(ax, stim_off, delays_s, color, lineStyle)
% RESP_WINDOW_MARKS  Response-window onset and offset in a time-resolved panel (new design).
%
%   h = resp_window_marks(ax, stim_off, delays_s, color, lineStyle)
%
%   The response window opens `delay` s after stimulus offset and lasts 1.5 s.
%   stim_off  : stimulus offset on the x axis of the panel (e.g. 1.5 if time is from stimulus onset)
%   delays_s  : delays (s) of the sessions pooled in the panel (sessInfo.delay_ms / 1000)
%   color     : RGB triplet or color name;  lineStyle : e.g. ':' or '--'
%
%   All sessions with the same delay: one line at onset and one at offset, as in the submitted figures.
%   Different delays (e.g. eW, 630 and 730 ms): shaded bands from the earliest to the latest onset and
%   from the earliest to the latest offset.
%   Call it once the y-limits of the axes are final: the bands span the current y-limits, which are frozen.
%   h: handle to use in a legend.

d = unique(round(delays_s(:), 3));
assert(~isempty(d) && all(isfinite(d)), 'resp_window_marks: no delay for this panel.');
on  = stim_off + [min(d), max(d)];
off = on + 1.5;
hold(ax, 'on');
if numel(d) == 1
    h = xline(ax, on(1),  lineStyle, 'Color', color, 'LineWidth', 1.5);
        xline(ax, off(1), lineStyle, 'Color', color, 'LineWidth', 1.5);
else
    yl = ylim(ax); ylim(ax, yl);                         % freeze the limits the bands span
    h  = patch(ax, on([1 2 2 1]),  yl([1 1 2 2]), color, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    h2 = patch(ax, off([1 2 2 1]), yl([1 1 2 2]), color, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    uistack([h h2], 'bottom');
end
end

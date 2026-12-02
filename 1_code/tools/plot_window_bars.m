function plot_window_bars(ax, st, opts)
% PLOT_WINDOW_BARS  Bars with error bars, dots = mouse means, LME significance label per bar.
%
%   plot_window_bars(ax, st, opts)
%
%   st   : struct array from lme_intercept.m, one element per bar
%   opts : colors (nBars x 3), labels (1 x nBars cell), allMice (string, all mice of the figure),
%          mouseCols (numel(allMice) x 3), ylim (1 x 2, common to the figure), title (optional),
%          ylabel (optional), mouseLegend (optional, true: legend of all mice in the 'east' tile),
%          errorbar (optional): 'semMice' (default) bar = mean of mouse means, error = SEM across mice;
%                               'lmeSE'  bar = LME intercept, error = its SE;
%                               'lmeCI'  bar = LME intercept, error = its 95% CI
%   Each mouse keeps its colour and marker across panels and figures (index in opts.allMice).

hold(ax, 'on');
if ~isfield(opts, 'errorbar'), opts.errorbar = 'semMice'; end
nB = numel(st);
yl = opts.ylim; span = diff(yl);
markerList = {'o', 's', '^', 'd', 'v', 'p', 'h', '>', '<'};
for q = 1:nB
    s = st(q); col = opts.colors(min(q, size(opts.colors, 1)), :);
    switch opts.errorbar
        case 'semMice'
            m  = mean(s.mouseMean);
            e  = std(s.mouseMean) / sqrt(numel(s.mouseMean));   % SEM across mice (NaN-free only for >= 2 mice)
            if numel(s.mouseMean) < 2, e = NaN; end
            lo = m - e; hi = m + e;
        case 'lmeSE'
            m = s.est; lo = m - s.se; hi = m + s.se;
        case 'lmeCI'
            m = s.est; lo = s.ci(1); hi = s.ci(2);
        otherwise
            error('opts.errorbar must be ''semMice'', ''lmeSE'' or ''lmeCI''.');
    end
    if ~isnan(m)
        bar(ax, q, m, 0.6, 'FaceColor', col, 'FaceAlpha', 0.35, 'EdgeColor', col, 'LineWidth', 1);
    end
    if ~isnan(lo) && ~isnan(hi)
        errorbar(ax, q, m, m - lo, hi - m, 'k', 'LineWidth', 1, 'CapSize', 6);
    end
    A = numel(s.mice);
    for a = 1:A
        im = find(strcmp(opts.allMice, s.mice(a)), 1);
        xj = q + 0.22 * ((a - (A + 1) / 2) / max(A - 1, 1));
        plot(ax, xj, s.mouseMean(a), markerList{mod(im - 1, numel(markerList)) + 1}, ...
            'MarkerSize', 6, 'MarkerFaceColor', opts.mouseCols(im, :), 'MarkerEdgeColor', 'k');
    end
    % significance label
    if isnan(s.p)
        lab = 'n.a.';
    else
        if     s.p < 0.001, stars = '***';
        elseif s.p < 0.01,  stars = '**';
        elseif s.p < 0.05,  stars = '*';
        else,               stars = 'n.s.';
        end
        lab = sprintf('%s\np=%.2g', stars, s.p);
    end
    yTop = max([hi; s.mouseMean(:); m]);
    text(ax, q, yTop + 0.04 * span, lab, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
end
yline(ax, 0, 'k-');
set(ax, 'XTick', 1:nB, 'XTickLabel', opts.labels, 'TickLabelInterpreter', 'none');
xtickangle(ax, 30);
xlim(ax, [0.4, nB + 0.6]); ylim(ax, yl);
box(ax, 'off');
if isfield(opts, 'title'),  title(ax, opts.title, 'Interpreter', 'none'); end
if isfield(opts, 'ylabel'), ylabel(ax, opts.ylabel); end
if isfield(opts, 'mouseLegend') && opts.mouseLegend
    hM = gobjects(1, numel(opts.allMice));
    for im = 1:numel(opts.allMice)
        hM(im) = plot(ax, NaN, NaN, markerList{mod(im - 1, numel(markerList)) + 1}, 'MarkerSize', 6, ...
            'MarkerFaceColor', opts.mouseCols(im, :), 'MarkerEdgeColor', 'k', 'LineStyle', 'none');
    end
    lgd = legend(ax, hM, cellstr(strrep(opts.allMice(:), 'subject', 'mouse '))', 'FontSize', 8);
    try, lgd.Layout.Tile = 'east'; catch, lgd.Location = 'eastoutside'; end
end
end
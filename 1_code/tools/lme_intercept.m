function [st, tbl] = lme_intercept(V, aid, sid, opts)
% LME_INTERCEPT  Linear mixed model with cells as samples and a random intercept per mouse,
% testing the intercept (population mean) of each column of V.
%
%   [st, tbl] = lme_intercept(V, aid, sid, opts)
%
%   V    : nCells x nQ  per-cell values (e.g. window-averaged bias-corrected information)
%   aid  : nCells x 1   mouse of each cell;  sid : nCells x 1 session of each cell (unique across mice)
%   opts : struct with fields (defaults in brackets)
%          formula    ['y ~ 1 + (1|mouse)'];  e.g. 'y ~ 1 + (1|mouse) + (1|mouse:session)' adds sessions
%          dfMethod   ['satterthwaite']: df of the intercept test, about nMice - 1 when the mouse variance
%                     is not zero; 'residual' = nCells - 1 (treats cells as independent replicates)
%          tail       ['right'] one-sided H1: intercept > 0;  'both' two-sided
%          fitMethod  ['REML']
%          labels     names of the columns of V (for tbl);  group  condition name (for tbl)
%
%   st(q) : est, se, df, tStat, p, ci (95%, two-sided), p_residualDF (same test with df = nCells - 1),
%           p_mouseMeans (one-sample t-test on the mouse means, df = nMice - 1, same tail: cross-check),
%           sigmaMouse (SD of the mouse random intercept), sigmaRes (residual SD), mice, mouseMean,
%           nMice, nSessions, nCells, formula, dfMethod, tail
%   tbl   : one row per column of V
% With fewer than 2 mice the model is not fitted: est = mean of the cells, all statistics NaN.
% If the REML estimate of the mouse variance is 0 (sigmaMouse = 0), the Satterthwaite df approach
% nCells - 1 and the intercept test becomes a cell-level test: compare with p_mouseMeans.

if nargin < 4, opts = struct(); end
if ~isfield(opts, 'formula'),   opts.formula   = 'y ~ 1 + (1|mouse)'; end
if ~isfield(opts, 'dfMethod'),  opts.dfMethod  = 'satterthwaite';     end
if ~isfield(opts, 'tail'),      opts.tail      = 'right';             end
if ~isfield(opts, 'fitMethod'), opts.fitMethod = 'REML';              end
if ~isfield(opts, 'group'),     opts.group     = "";                  end
nQ = size(V, 2);
if ~isfield(opts, 'labels'),    opts.labels    = compose("q%d", 1:nQ); end
assert(any(strcmp(opts.tail, {'right', 'both'})), 'opts.tail must be ''right'' or ''both''.');

aid = string(aid(:)); sid = string(sid(:));
assert(numel(aid) == size(V, 1) && numel(sid) == size(V, 1), 'aid/sid must have one entry per row of V.');
[mice, ~, ai] = unique(aid, 'stable');
A = numel(mice);

st = struct([]);
for q = 1:nQ
    y  = V(:, q);
    mm = accumarray(ai, y, [A 1], @mean);
    s = struct('est', NaN, 'se', NaN, 'df', NaN, 'tStat', NaN, 'p', NaN, 'ci', [NaN NaN], ...
        'p_residualDF', NaN, 'p_mouseMeans', NaN, 'sigmaMouse', NaN, 'sigmaRes', NaN, 'mice', mice, 'mouseMean', mm, ...
        'nMice', A, 'nSessions', numel(unique(sid)), 'nCells', numel(y), ...
        'formula', string(opts.formula), 'dfMethod', string(opts.dfMethod), 'tail', string(opts.tail));
    if A < 2
        s.est = mean(y);
        warning('%s %s: only %d mouse, LME not fitted (no across-mouse inference possible).', ...
            opts.group, opts.labels{q}, A);
    else
        T = table(y, categorical(aid), categorical(sid), 'VariableNames', {'y', 'mouse', 'session'});
        lme = fitlme(T, opts.formula, 'FitMethod', opts.fitMethod);
        [~, names, fe]  = fixedEffects(lme, 'DFMethod', opts.dfMethod, 'Alpha', 0.05);
        [~, ~,     feR] = fixedEffects(lme, 'DFMethod', 'residual',    'Alpha', 0.05);
        r = find(strcmp(names.Name, '(Intercept)'), 1);
        assert(~isempty(r), 'The model formula must contain an intercept.');
        s.est = fe.Estimate(r); s.se = fe.SE(r); s.df = fe.DF(r); s.tStat = fe.tStat(r);
        s.ci  = [fe.Lower(r), fe.Upper(r)];
        if strcmp(opts.tail, 'right')
            s.p            = tcdf(fe.tStat(r),  fe.DF(r),  'upper');
            s.p_residualDF = tcdf(feR.tStat(r), feR.DF(r), 'upper');
        else
            s.p            = fe.pValue(r);
            s.p_residualDF = feR.pValue(r);
        end
        [~, s.p_mouseMeans] = ttest(mm, 0, 'Tail', opts.tail);
        [psi, mse] = covarianceParameters(lme);
        s.sigmaMouse = sqrt(psi{1}(1));      % first grouping variable of the formula (mouse)
        s.sigmaRes   = sqrt(mse);
    end
    if isempty(st), st = s; else, st(q) = s; end %#ok<AGROW>
end

if nargout > 1
    tbl = table(repmat(string(opts.group), nQ, 1), string(opts.labels(:)), [st.nMice]', [st.nSessions]', ...
        [st.nCells]', [st.est]', reshape([st.ci], 2, [])', [st.df]', [st.tStat]', [st.p]', [st.p_residualDF]', ...
        [st.p_mouseMeans]', [st.sigmaMouse]', [st.sigmaRes]', ...
        'VariableNames', {'condition', 'quantity', 'nMice', 'nSessions', 'nCells', 'estimate', 'CI95', ...
        'df', 'tStat', 'p', 'p_residualDF', 'p_mouseMeans', 'sigmaMouse', 'sigmaResidual'});
end
end
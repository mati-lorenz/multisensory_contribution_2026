function [h, qvals, pcrit] = bh_fdr(pvals, q, mode)
%BH_FDR Benjamini-Hochberg FDR control without toolboxes.
%
% [h, qvals, pcrit] = bh_fdr(pvals, q, mode)
%   pvals : vector or array of p-values (NaNs allowed)
%   q     : desired FDR level, e.g. 0.05
%   mode  : 'pdep' (default) for BH under independence/positive dependence
%           'dep'           for Benjamini–Yekutieli (more conservative)
%
% h     : boolean same size as pvals, true = significant
% qvals : BH-adjusted p-values (q-values), same size as pvals
% pcrit : BH critical p-value cutoff (largest p declared significant)

if nargin < 2 || isempty(q), q = 0.05; end
if nargin < 3 || isempty(mode), mode = 'pdep'; end

p = pvals(:);
m = numel(p);

% handle NaNs
isValid = ~isnan(p);
pv = p(isValid);
m0 = numel(pv);

h = false(size(p));
qvals = nan(size(p));
pcrit = NaN;

if m0 == 0
    h = reshape(h, size(pvals));
    qvals = reshape(qvals, size(pvals));
    return
end

% sort p-values
[ps, idx] = sort(pv, 'ascend');

% BY correction factor if needed
if strcmpi(mode, 'dep')
    c_m = sum(1./(1:m0));
else
    c_m = 1;
end

% BH step-up threshold
thresh = ( (1:m0)' / m0 ) * (q / c_m);
k = find(ps <= thresh, 1, 'last');

if ~isempty(k)
    pcrit = ps(k);
    h_sorted = false(m0,1);
    h_sorted(1:k) = true;
else
    h_sorted = false(m0,1);
end

% compute adjusted p-values (q-values)
% q_i = min_{j>=i} (m0/c_m) * p_(j) / j
adj = (m0 / c_m) * ps ./ (1:m0)';
adj = min(1, adj);
adj = flipud(cummin(flipud(adj)));  % enforce monotonicity

% map back
hv = false(m0,1); hv(idx) = h_sorted;
qv = nan(m0,1);   qv(idx) = adj;

h(isValid) = hv;
qvals(isValid) = qv;

h = reshape(h, size(pvals));
qvals = reshape(qvals, size(pvals));
end
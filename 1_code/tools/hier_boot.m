function out = hier_boot(Ys, Zs, aid, sid, opts)
% HIER_BOOT  Hierarchical bootstrap (mice -> sessions -> cells) of a population mean time course,
% with a matched null obtained by resampling the stored trial-shuffled values of the same cells.
%
%   out = hier_boot(Ys, Zs, aid, sid, opts)
%
% Inputs
%   Ys   : cell array {Y1, Y2, ...}, each nCells x T  per-cell values (e.g. bias-corrected information,
%          or Go - No-go dF/F difference). All quantities share the same resamples.
%   Zs   : cell array, same length as Ys. Zs{q} is nCells x nZ: per-cell null samples (shuffled values,
%          pooled over the null frames and shuffles, bias-corrected like Ys{q}). Use [] for quantities
%          without a null (e.g. the single-stimulus PSTHs).
%   aid  : nCells x 1 string, mouse ID of each cell
%   sid  : nCells x 1 string, session ID of each cell (unique across mice, e.g. "subject395/sess2024...")
%   opts : struct with fields
%          B         number of bootstrap resamples (default 20000; the smallest p is 1/(B+1))
%          weighting 'mouse' : each mouse weighs equally (default)
%                    'cell'  : each cell weighs equally (as in the submitted figures)
%          levels    3 : mice -> sessions -> cells (default);  2 : mice -> cells
%          tail      'right' (information, default) or 'both' (Go - No-go difference)
%          seed      random seed (default 0)
%
% Outputs (out(q) for each quantity q)
%   M         1 x T  point estimate (mean over mice of mouse means, or mean over cells)
%   mouseMean A x T  mean of each mouse (cells pooled over its sessions)
%   mice      A x 1  mouse IDs, in the order of mouseMean
%   ci        2 x T  95% bootstrap percentile interval of M
%   Mstar     B x T  resampled population means
%   Nstar     B x 1  resampled population means of the null (empty if no null)
%   nullBand  2 x 1  null percentiles: [5; 95] for tail 'right', [2.5; 97.5] for 'both'
%   p         1 x T  hierarchical test: P*(M* - N* <= 0) (right) or two-sided version.
%                    Uses the resampled real data, so it accounts for variability across mice.
%   p_thr     1 x T  alternative test: observed M against the resampled null N*
%                    (null accounts for mice/cells, the observed mean is fixed)
%   nMice, nSessions, nCells
%
% Each resample draws A mice with replacement; for each drawn mouse, its sessions with replacement
% (levels = 3) and the cells of each drawn session with replacement (or its cells directly, levels = 2).
% N* uses the same drawn cells, each contributing one null sample drawn at random from its row of Z.

if ~isfield(opts, 'B'),         opts.B = 20000;          end
if ~isfield(opts, 'weighting'), opts.weighting = 'mouse'; end
if ~isfield(opts, 'levels'),    opts.levels = 3;          end
if ~isfield(opts, 'tail'),      opts.tail = 'right';      end
if ~isfield(opts, 'seed'),      opts.seed = 0;            end
assert(any(strcmp(opts.weighting, {'mouse', 'cell'})), 'opts.weighting must be ''mouse'' or ''cell''.');
assert(any(opts.levels == [2 3]), 'opts.levels must be 2 or 3.');
assert(any(strcmp(opts.tail, {'right', 'both'})), 'opts.tail must be ''right'' or ''both''.');
B = opts.B;

aid = string(aid(:)); sid = string(sid(:));
nC = numel(aid);
nQ = numel(Ys);
assert(numel(sid) == nC, 'aid and sid must have the same length.');
hasNull = false(1, nQ);
for q = 1:nQ
    assert(size(Ys{q}, 1) == nC, 'Ys{%d} has %d rows but there are %d cell labels.', q, size(Ys{q},1), nC);
    if ~isempty(Zs{q})
        assert(size(Zs{q}, 1) == nC, 'Zs{%d} has %d rows but there are %d cell labels.', q, size(Zs{q},1), nC);
        hasNull(q) = true;
    end
end

% ---- structure: mice -> sessions -> cells ----
[mice, ~, ai] = unique(aid, 'stable');
A = numel(mice);
cellsOfMouse = cell(A, 1);
sessOfMouse  = cell(A, 1);
for a = 1:A
    ca = find(ai == a);
    cellsOfMouse{a} = ca;
    [~, ~, si] = unique(sid(ca), 'stable');
    sessOfMouse{a} = accumarray(si, ca, [], @(x) {x});
end
nSess = sum(cellfun(@numel, sessOfMouse));

% ---- resampling: weights W (shared by all quantities) and null means Nstar ----
% W(b, c) = weight of cell c in resample b (a cell drawn twice gets twice the weight)
rng(opts.seed);
W     = zeros(B, nC);
Nstar = zeros(B, nQ);
for b = 1:B
    am = randi(A, A, 1);
    idxM = cell(A, 1); wtM = cell(A, 1);
    for j = 1:A
        a = am(j);
        if opts.levels == 3
            S  = sessOfMouse{a};
            sd = randi(numel(S), numel(S), 1);
            cc = cell(numel(sd), 1);
            for k = 1:numel(sd)
                cs = S{sd(k)};
                cc{k} = cs(randi(numel(cs), numel(cs), 1));
            end
            cj = vertcat(cc{:});
        else
            ca = cellsOfMouse{a};
            cj = ca(randi(numel(ca), numel(ca), 1));
        end
        idxM{j} = cj;
        if strcmp(opts.weighting, 'mouse')
            wtM{j} = repmat(1 / (A * numel(cj)), numel(cj), 1);
        else
            wtM{j} = ones(numel(cj), 1);
        end
    end
    idx = vertcat(idxM{:}); wt = vertcat(wtM{:});
    if strcmp(opts.weighting, 'cell'), wt = wt / sum(wt); end
    W(b, :) = accumarray(idx, wt, [nC 1])';
    for q = find(hasNull)
        Z  = Zs{q};
        zi = Z(sub2ind(size(Z), idx, randi(size(Z, 2), numel(idx), 1)));   % one null sample per drawn cell
        Nstar(b, q) = wt' * zi;
    end
end

% ---- per quantity ----
out = struct([]);
for q = 1:nQ
    Y = Ys{q};
    mouseMean = zeros(A, size(Y, 2));
    for a = 1:A
        mouseMean(a, :) = mean(Y(cellsOfMouse{a}, :), 1);
    end
    if strcmp(opts.weighting, 'mouse')
        M = mean(mouseMean, 1);
    else
        M = mean(Y, 1);
    end
    Mstar = W * Y;                                      % B x T

    Nq = []; nullBand = [NaN; NaN]; p = nan(size(M)); p_thr = nan(size(M));
    if hasNull(q)
        Nq = Nstar(:, q);
        D  = Mstar - Nq;                                % B x T
        switch opts.tail
            case 'right'
                p        = (1 + sum(D <= 0, 1)) / (B + 1);
                p_thr    = (1 + sum(Nq >= M, 1)) / (B + 1);
                nullBand = reshape(prctile(Nq, [5 95]), 2, 1);
            case 'both'
                pl       = (1 + sum(D <= 0, 1)) / (B + 1);
                pr       = (1 + sum(D >= 0, 1)) / (B + 1);
                p        = min(1, 2 * min(pl, pr));
                tl       = (1 + sum(Nq <= M, 1)) / (B + 1);
                tr       = (1 + sum(Nq >= M, 1)) / (B + 1);
                p_thr    = min(1, 2 * min(tl, tr));
                nullBand = reshape(prctile(Nq, [2.5 97.5]), 2, 1);
        end
    end

    out(q).M = M; out(q).mouseMean = mouseMean; out(q).mice = mice;
    out(q).ci = prctile(Mstar, [2.5 97.5], 1);
    out(q).Mstar = Mstar; out(q).Nstar = Nq; out(q).nullBand = nullBand;
    out(q).p = p; out(q).p_thr = p_thr;
    out(q).nMice = A; out(q).nSessions = nSess; out(q).nCells = nC;
end
end
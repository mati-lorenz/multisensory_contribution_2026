function [Y, Z, reducedSessions] = hb_bias_correct(X, sid, nullFrames, Xref)
% HB_BIAS_CORRECT  Per-session bias correction of time-resolved information, and per-cell null samples.
%
%   [Y, Z, reducedSessions] = hb_bias_correct(X, sid, nullFrames)
%   [Y, Z, reducedSessions] = hb_bias_correct(X, sid, nullFrames, Xref)
%
%   X          : nCells x T x (1 + nShuffles)  information (real in X(:,:,1), shuffles in X(:,:,2:end))
%   sid        : nCells x 1 string, session ID of each cell
%   nullFrames : pre-stimulus frames whose shuffled values form the null
%   Xref       : optional, same size as X. Frames are treated as holding shuffles if Xref holds them
%                (use Xref = i_sr when X = i_sr - ii, whose ii part may have shuffles in other frames)
%
%   Y : nCells x T   real information minus the bias of the cell's session
%   Z : nCells x nZ  shuffled values over the null frames and shuffles, minus the same bias
%                    (nZ = numel(nullFrames) * nShuffles)
%   reducedSessions : sessions in which some null frames hold no shuffles (all zero, e.g. computed with
%                     the 31-45 version of MI_analysis.m); their bias and null samples use only the frames
%                     that do (their null columns are repeated to width nZ)
%
% Bias of a session = mean shuffled information over its cells, the null frames and all shuffles.

if nargin < 4 || isempty(Xref), Xref = X; end
sid = string(sid(:));
[us, ~, si] = unique(sid, 'stable');
nC = size(X, 1); T = size(X, 2); nSh = size(X, 3) - 1;
assert(nSh >= 1, 'X has no shuffled values (third dimension must be 1 + nShuffles).');
assert(isequal(size(Xref), size(X)), 'Xref must have the same size as X.');
nZ = numel(nullFrames) * nSh;

Y = zeros(nC, T);
Z = zeros(nC, nZ);
reducedSessions = strings(0, 1);
for s = 1:numel(us)
    r   = find(si == s);
    okF = reshape(any(any(Xref(r, nullFrames, 2:end) ~= 0, 1), 3), 1, []);   % null frames holding shuffles
    if ~any(okF)
        error('Session %s has no shuffled values in the null frames %d-%d.', us(s), nullFrames(1), nullFrames(end));
    end
    if ~all(okF), reducedSessions(end+1, 1) = us(s); end %#ok<AGROW>
    sh = X(r, nullFrames(okF), 2:end);                    % cells x frames x shuffles
    b  = mean(sh, 'all');
    Y(r, :) = X(r, :, 1) - b;
    zz = reshape(sh - b, numel(r), []);
    Z(r, :) = zz(:, mod(0:nZ-1, size(zz, 2)) + 1);
end
end
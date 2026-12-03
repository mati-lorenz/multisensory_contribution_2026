%% holm_adjust function
function p_h = holm_adjust(p)
    % Returns Holm–Bonferroni adjusted p-values (same length/order as input).
    p = p(:);
    [sp, idx] = sort(p, 'ascend');
    m = numel(p);
    % step-down multipliers: (m - i + 1)
    raw = (m - (1:m)' + 1) .* sp;
    % enforce monotonicity (non-decreasing) across sorted p's
    adj_sorted = cummax(raw);
    % cap at 1
    adj_sorted = min(adj_sorted, 1);
    % unsort back to original order
    p_h = zeros(size(p));
    p_h(idx) = adj_sorted;
end
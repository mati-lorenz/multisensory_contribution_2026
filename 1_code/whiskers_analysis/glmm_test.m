%% GLMM -> pairwise p-values + Bonferroni (FULL coding, no intercept)

clear; clc; 

% %% holm_adjust function
% function p_h = holm_adjust(p)
%     % Returns Holm–Bonferroni adjusted p-values (same length/order as input).
%     p = p(:);
%     [sp, idx] = sort(p, 'ascend');
%     m = numel(p);
%     % step-down multipliers: (m - i + 1)
%     raw = (m - (1:m)' + 1) .* sp;
%     % enforce monotonicity (non-decreasing) across sorted p's
%     adj_sorted = cummax(raw);
%     % cap at 1
%     adj_sorted = min(adj_sorted, 1);
%     % unsort back to original order
%     p_h = zeros(size(p));
%     p_h(idx) = adj_sorted;
% end

% pwd = 'Z:\NBT\Teams\Fellin\ilaria\texture discrimination project\figures\behaviour\2024\codes_paper'; % path to save figures
pwd = 'W:\ilaria\behavior\data';
cd(pwd)
Data = xlsread('glmm_whiskercontact_allmice.csv', 1);

%% ---- Simulate example data: 3 mice × 3 conditions ----
Mouse   = Data(:,3);
Condition  = Data(:,2);
Correct = Data(:,1);

% T = table(double(Correct), Condition, categorical(Mouse), ... 
%     'VariableNames', {'Correct','Condition','Mouse'}); % added by Giorgio 19/11/26

T = table(double(Correct), categorical(Condition), categorical(Mouse), ...
          'VariableNames', {'Correct','Condition','Mouse'});
T.Condition = reordercats(T.Condition, {'2','3', '4', '5', '6', '7','8','9'});  % set order for clean names 
T.Mouse     = removecats(T.Mouse);
T

%% ---- Fit GLMM (FULL coding, no intercept) ----
glme = fitglme(T, 'Correct ~ -1 + Condition + (1|Mouse)', ...
    'Distribution','Binomial','Link','logit', ...
    'FitMethod','Laplace','DummyVarCoding','full');

% glme1 = fitglme(T, 'Correct ~ 1 + Condition + (1|Mouse)', ... 
%     'Distribution','Binomial','Link','logit','FitMethod','Laplace'); % added by Giorgio 19/11/26
%% ---- Pairwise p-values across conditions + Bonferroni ----
levels = categories(T.Condition);
nLev   = numel(levels);
names  = glme.CoefficientNames;

K = nchoosek(nLev,2);
contr = strings(K,1);
pvals  = nan(K,1);
k = 0;

for i = 1:nLev
    for j = (i+1):nLev
        a = levels{i}; b = levels{j};
        k = k + 1;

        L = zeros(1, numel(names));       % test H0: beta_b - beta_a = 0
        idxA = find(strcmp(names, ['Condition_' char(a)]), 1);
        idxB = find(strcmp(names, ['Condition_' char(b)]), 1);
        if isempty(idxA) || isempty(idxB)
            error('Missing coefficients under FULL coding for %s or %s.', a, b);
        end
        L(idxB) =  1; 
        L(idxA) = -1;

        pvals(k) = coefTest(glme, L);     % Wald χ² p-value
        contr(k) = string(a) + " vs " + string(b);
    end
end

alpha = 0.05;
p_bonf = min(pvals * K, 1);               % Bonferroni correction
p_hb = holm_adjust(pvals);               % Holm-Bonferroni correction

sig    = p_bonf < alpha;
sig_hb = p_hb < alpha;

results = table(contr, pvals, p_bonf, p_hb, sig, sig_hb, ...
    'VariableNames', {'Contrast','p_raw','p_bonf','p_hb','sig_bonf_0_05','sig_hb_0_05'});

disp('=== Pairwise p-values (raw and Bonferroni-corrected) ===');
disp(results);

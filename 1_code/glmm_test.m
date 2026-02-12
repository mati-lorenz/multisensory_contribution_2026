%% GLMM -> pairwise p-values + Bonferroni (FULL coding, no intercept)

clear; clc; rng(1);

%% ---- Simulate example data: 3 mice × 3 conditions ----
mice   = {'M1','M2','M3'};
conds  = {'A','B','C', 'D'};
nPer   = 150;

mu_mouse = struct('M1', -0.2, 'M2', 0.5, 'M3', 0.0);   % mouse baselines (log-odds)
beta_cond = struct('A', 0.0, 'B', 0.4, 'C', -0.3, 'D', 0.8);     % condition shifts (log-odds)

N = numel(mice)*numel(conds)*nPer;
Correct  = false(N,1); Condition = strings(N,1); Mouse = strings(N,1);
row = 0;
for im = 1:numel(mice)
    for ic = 1:numel(conds)
        m = mice{im}; c = conds{ic};
        lp = mu_mouse.(m) + beta_cond.(c);
        p  = 1 ./ (1 + exp(-lp));
        y  = rand(nPer,1) < p;
        idx = (row+1):(row+nPer);
        Correct(idx)   = y;
        Condition(idx) = c;
        Mouse(idx)     = m;
        row = row + nPer;
    end
end
T = table(double(Correct), categorical(Condition), categorical(Mouse), ...
          'VariableNames', {'Correct','Condition','Mouse'});
T.Condition = reordercats(T.Condition, {'A','B','C','D'});  % set order for clean names
T.Mouse     = removecats(T.Mouse);
T


%%

Traw = readmatrix('~/Downloads/glmm_eW+MMZ.csv');Traw = Traw(:,1:3);
T = table(double(Traw(:,1)), categorical(Traw(:,2)), categorical(Traw(:,3)), ...
          'VariableNames', {'Correct','Condition','Mouse'});
% T.Condition = reordercats(T.Condition, {'pre','post'});  % set order for clean names
% T.Mouse     = removecats(T.Mouse);
T
%% ---- Fit GLMM (FULL coding, no intercept) ----
glme = fitglme(T, 'Correct ~ -1 + Condition + (1|Mouse)', ...
    'Distribution','Binomial','Link','logit', ...
    'FitMethod','Laplace','DummyVarCoding','full');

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


%%
%% GLMM pairwise contrasts with Bonferroni & Holm corrections
% Expects columns: Correct (0/1), Condition (text/categorical), Mouse (text/categorical)
% If your CSV already has these column names, they'll be used; otherwise the first 3 columns are taken.

csvPath = '~/Downloads/glmm_eW+MMZ.csv';   % <-- change if needed
alpha   = 0.001;

%% --- Load data robustly ---
Traw = readtable(csvPath);

if all(ismember({'Correct','Condition','Mouse'}, Traw.Properties.VariableNames))
    y     = Traw.Correct;
    cond  = Traw.Condition;
    mouse = Traw.Mouse;
else
    y     = Traw{:,1};
    cond  = Traw{:,2};
    mouse = Traw{:,3};
end

T = table( double(y), categorical(cond), categorical(mouse), ...
           'VariableNames', {'Correct','Condition','Mouse'});

% Optional: set a specific order for conditions (uncomment & edit)
% T.Condition = reordercats(T.Condition, {'pre','post'});

% Hygiene: drop unused levels
T.Condition = removecats(T.Condition);
T.Mouse     = removecats(T.Mouse);

% Validate binary outcome
uY = unique(T.Correct);
if ~all(ismember(uY, [0;1]))
    error('Column "Correct" must contain only 0/1. Found values: %s', mat2str(uY'));
end

%% --- Fit GLMM (FULL coding, no intercept) ---
glme = fitglme(T, 'Correct ~ -1 + Condition + (1|Mouse)', ...
    'Distribution','Binomial','Link','logit', ...
    'FitMethod','Laplace','DummyVarCoding','full');

disp('=== GLMM summary ===');
disp(glme);

%% --- Pairwise p-values across conditions + multiplicity adjustments ---
levels = categories(T.Condition);
nLev   = numel(levels);
if nLev < 2
    error('Need at least two observed levels of Condition; found %d.', nLev);
end
names = glme.CoefficientNames;
K     = nchoosek(nLev, 2);

contr   = strings(K,1);
p_raw   = nan(K,1);
OR      = nan(K,1);
CI_low  = nan(K,1);
CI_high = nan(K,1);

beta = fixedEffects(glme);                 % fixed-effect coefficients (vector)
CovB = glme.CoefficientCovariance;         % covariance of fixed effects

k = 0;
for i = 1:nLev
    for j = (i+1):nLev
        a = levels{i}; b = levels{j};
        k = k + 1;

        % Indices for the two level coefficients (FULL coding => one beta per level)
        idxA = find(strcmp(names, ['Condition_' char(a)]), 1);
        idxB = find(strcmp(names, ['Condition_' char(b)]), 1);
        if isempty(idxA) || isempty(idxB)
            error('Missing coefficients under FULL coding for "%s" or "%s".', a, b);
        end

        % Contrast vector for H0: beta_b - beta_a = 0
        L = zeros(1, numel(names));
        L(idxB) =  1; 
        L(idxA) = -1;

        % Wald chi-square test via coefTest
        p_raw(k) = coefTest(glme, L);

        % Effect size as odds ratio with 95% CI
        delta   = L * beta;                 % log-odds difference
        SEd     = sqrt(L * CovB * L');      % standard error of contrast
        z       = 1.96;                     % ~95% normal quantile
        OR(k)      = exp(delta);
        CI_low(k)  = exp(delta - z*SEd);
        CI_high(k) = exp(delta + z*SEd);

        contr(k) = string(a) + " vs " + string(b);
    end
end

% Multiple-testing adjustments
p_bonf   = min(p_raw * K, 1);              % Bonferroni
p_hb     = holm_adjust(p_raw);             % Holm–Bonferroni (step-down)
sig_bonf = p_bonf < alpha;
sig_hb   = p_hb   < alpha;

results = table(contr, p_raw, p_bonf, p_hb, sig_bonf, sig_hb, OR, CI_low, CI_high, ...
    'VariableNames', {'Contrast','p_raw','p_bonf','p_hb','sig_bonf_0_001','sig_hb_0_001', ...
                      'odds_ratio','OR_CI95_low','OR_CI95_high'});

results = sortrows(results, 'p_raw');

disp('=== Pairwise p-values (raw, Bonferroni, Holm) and OR (95% CI) ===');
disp(results);

%% --- Local function: Holm–Bonferroni adjusted p-values
% function p_h = holm_adjust(p)
%     % Returns Holm–Bonferroni adjusted p-values (same order as input).
%     p = p(:);
%     [sp, idx] = sort(p, 'ascend');
%     m = numel(p);
%     % Step-down multipliers: (m - i + 1) * p_(i)
%     mult = (m - (1:m)' + 1) .* sp;
%     % Enforce monotonicity across sorted p's
%     adj_sorted = cummax(mult);
%     % Cap at 1
%     adj_sorted = min(adj_sorted, 1);
%     % Map back to original order
%     p_h = zeros(size(p));
%     p_h(idx) = adj_sorted;
% end
%% === GLMM sanity checks & alternative tests ===
% Expects CSV with columns: Correct (0/1), Condition, Mouse
csvPath = '~/Downloads/glmm_eW+MMZ.csv';
alpha   = 0.05;

%% --- Load robustly ---
Traw = readtable(csvPath);
if all(ismember({'Correct','Condition','Mouse'}, Traw.Properties.VariableNames))
    y     = Traw.Correct;
    cond  = Traw.Condition;
    mouse = Traw.Mouse;
else
    y     = Traw{:,1}; cond = Traw{:,2}; mouse = Traw{:,3};
end

T = table( double(y), categorical(cond), categorical(mouse), ...
           'VariableNames', {'Correct','Condition','Mouse'});

% hygiene
T.Condition = removecats(T.Condition);
T.Mouse     = removecats(T.Mouse);

uY = unique(T.Correct);
if ~all(ismember(uY,[0;1])), error('Correct must be 0/1. Found: %s', mat2str(uY')); end
if numel(categories(T.Condition)) ~= 2, error('This script assumes exactly 2 Condition levels.'); end

%% --- Per-mouse, per-condition summaries (look for separation) ---
G = groupsummary(T, {'Mouse','Condition'}, 'sum', 'Correct');
G.successes = G.sum_Correct;
G.n         = G.GroupCount;
G.prop      = G.successes ./ G.n;

disp('=== Per-mouse × condition counts & proportions ===');
disp(G(:,{'Mouse','Condition','successes','n','prop'}));

is_extreme = (G.prop < 0.01 | G.prop > 0.99);
if any(is_extreme)
    fprintf('WARNING: near-complete separation in %d/%d cells.\n', sum(is_extreme), height(G));
end

%% --- Your GLMM (no intercept, full coding) ---
glme = fitglme(T, 'Correct ~ -1 + Condition + (1|Mouse)', ...
    'Distribution','Binomial','Link','logit', ...
    'FitMethod','Laplace','DummyVarCoding','full');

disp('=== GLMM (your model) summary ===');
disp(glme);

% Pairwise contrast (there is only one with 2 levels)
levels = categories(T.Condition);
names  = glme.CoefficientNames;
idxA = find(strcmp(names, ['Condition_' char(levels{1})]),1);
idxB = find(strcmp(names, ['Condition_' char(levels{2})]),1);
L = zeros(1,numel(names)); L(idxB)=1; L(idxA)=-1;

p_glmm = coefTest(glme, L);
beta   = fixedEffects(glme);
CovB   = glme.CoefficientCovariance;
delta  = L*beta; SEd = sqrt(L*CovB*L');
OR     = exp(delta);
CI95   = exp(delta + [-1 1]*1.96*SEd);

fprintf('\n=== GLMM contrast (%s vs %s) ===\n', levels{1}, levels{2});
fprintf('Wald p = %.3g | log-odds diff = %.4f | OR = %.3f [%.3f, %.3f]\n', p_glmm, delta, OR, CI95(1), CI95(2));

%% --- Overdispersion diagnostic (binomial should have phi ~ 1) ---
% Try API with name/value; if unavailable, compute Pearson residuals manually.
try
    r = residuals(glme, 'ResidualType','Pearson', 'Conditional', true);
catch
    % Fallback: r_Pearson = (y - mu) ./ sqrt(mu*(1-mu)) using conditional fit
    mu = fitted(glme, 'Conditional', true);         % predicted probabilities
    y  = T.Correct;                                  % 0/1 response
    denom = sqrt(max(mu .* (1 - mu), eps));          % guard against 0
    r = (y - mu) ./ denom;
end

% Degrees of freedom for Pearson dispersion: N - p (p = # fixed effects)
N  = glme.NumObservations;
p  = numel(glme.CoefficientNames);   % same as length of fixedEffects(glme)
df = max(N - p, 1);
phi = sum(r.^2) / df;

fprintf('\nOverdispersion (Pearson chi^2 / df): phi = %.3f\n', phi);
if phi > 1.5
    fprintf('NOTE: phi >> 1 suggests extra-binomial variation (SEs may be too small).\n');
end

%% --- Likelihood-ratio test (nested models) ---
glme0 = fitglme(T, 'Correct ~ -1 + (1|Mouse)', ...
    'Distribution','Binomial','Link','logit', ...
    'FitMethod','Laplace','DummyVarCoding','full');
cmp = compare(glme0, glme);   % Chi^2 df=1 under large-sample theory
disp('=== LRT: Null (no Condition) vs Full ===');
disp(cmp);

%% --- Alternative 1: GLM with Mouse as FIXED effect (no random effects) ---
glm_fe = fitglm(T, 'Correct ~ Condition + Mouse', ...
    'Distribution','binomial','Link','logit');  % default dummy coding
rowCond = contains(glm_fe.CoefficientNames,'Condition_');  % single row since 2 levels
p_glm_fe = glm_fe.Coefficients.pValue(rowCond);
b_glm_fe = glm_fe.Coefficients.Estimate(rowCond);
se_glm_fe = glm_fe.Coefficients.SE(rowCond);
OR_fe   = exp(b_glm_fe);
CI_fe   = exp(b_glm_fe + [-1 1]*1.96*se_glm_fe);

fprintf('\n=== GLM (Mouse fixed effect) ===\n');
fprintf('Condition p = %.3g | OR = %.3f [%.3f, %.3f]\n', p_glm_fe, OR_fe, CI_fe(1), CI_fe(2));

%% --- Alternative 2: Aggregate to mouse×condition (binomial GLM with weights) ---
G.Prop = G.successes ./ G.n;
glm_agg = fitglm(G, 'Prop ~ Condition + Mouse', ...
    'Distribution','binomial','Link','logit','Weights', G.n);
rowCondA = contains(glm_agg.CoefficientNames,'Condition_');
p_glm_agg = glm_agg.Coefficients.pValue(rowCondA);
b_glm_agg = glm_agg.Coefficients.Estimate(rowCondA);
se_glm_agg= glm_agg.Coefficients.SE(rowCondA);
OR_agg    = exp(b_glm_agg);
CI_agg    = exp(b_glm_agg + [-1 1]*1.96*se_glm_agg);

fprintf('\n=== Aggregated binomial GLM (weights = trials) ===\n');
fprintf('Condition p = %.3g | OR = %.3f [%.3f, %.3f]\n', p_glm_agg, OR_agg, CI_agg(1), CI_agg(2));

%% --- Mouse-level paired check (3 pairs). Caution: n=3 is tiny. ---
W = unstack(G(:,{'Mouse','Condition','Prop'}),'Prop','Condition');  % wide by condition
vn = W.Properties.VariableNames; vn = vn(~strcmp(vn,'Mouse'));
if numel(vn)==2
    logit = @(p) log(p./(1-p));
    d = logit(W.(vn{2})) - logit(W.(vn{1}));
    [~,p_t,~,stats_t] = ttest(d);
    fprintf('\n=== Mouse-level paired t-test on logit proportions ===\n');
    fprintf('mean Δlogit = %.3f (SD %.3f), t(%d)=%.3f, p=%.3g\n', mean(d,'omitnan'), std(d,'omitnan'), numel(d)-1, stats_t.tstat, p_t);
else
    fprintf('\nPaired test skipped: expected exactly 2 condition columns after unstack.\n');
end

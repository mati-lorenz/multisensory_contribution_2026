function [d, isDefault] = session_delay_ms(si, subj, sess)
% SESSION_DELAY_MS  Delay (ms) between stimulus offset and response-window onset of a new-design session.
%
%   [d, isDefault] = session_delay_ms(sessInfo.(subj).(sess), subj, sess)
%
%   sessInfo.delay_ms when present (d_analysis_new_design_patch_v2.m), otherwise the default 630 ms,
%   with one printed line naming the session. 395/0701-0702 had a 730 ms delay: for these the field
%   is required and its absence is an error, not a default.

defaultDelay = 630;
known730 = {'subject395', 'sess20240701'; 'subject395', 'sess20240702'};

if isfield(si, 'delay_ms') && isscalar(si.delay_ms) && isfinite(si.delay_ms)
    d = si.delay_ms; isDefault = false;
    return
end
is730 = strcmp(known730(:, 1), subj) & cellfun(@(p) startsWith(sess, p), known730(:, 2));
assert(~any(is730), ['%s %s: no delay_ms in sessInfo, and this session had a 730 ms delay, not the ', ...
    '630 ms default (use the results of d_analysis_new_design_patch_v2.m).'], subj, sess);
d = defaultDelay; isDefault = true;
fprintf('  delay_ms absent: %s %s -> %d ms\n', subj, sess, defaultDelay);
end

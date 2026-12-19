%% ========================================================================
% LinAmp_SimSeq_BadTrial_Check_Comb_v3.m
% RAT linearity vs AMPLITUDE | STEP 2b: CHECK THE PAIRED (Sim / Seq) TRIALS | Comb v3
% v3: v2 + Sim trial selection (Sim conditions only; Seq always uses all trials):
%       Sim_Trial_Mode = 'all'      : every Sim trial (as v2)
%                        'session'  : only Sim trials whose RECORDING trial number is in
%                                     Sim_Session_Range, e.g. [1 499] = before the first pause
%                        'relative' : only the Sim trials of each condition listed in
%                                     Sim_Relative_Range, e.g. 1:25 or 30:50 (numbers as in the
%                                     panels: time order, both stim orders merged)
%     Trials outside the selection are not plotted, not flagged and not used for the
%     statistics or the linearity preview. Trial numbers keep the FULL numbering, so the
%     paste block still works with LinAmp_SimSeq_BadTrials_Comb_v1.
%     The pauses in the recording (gap > 2 x the median trial interval) are printed.
% v2: v1 + Clip_Mode for the LINEARITY parts only (preview table, panel
%     titles, prediction line, amplitude curves). Zeros are always counted.
%       'none'    : as v1
%       'channel' : each channel's trial-averaged net count < 0 -> 0
%                   (actual, A and B separately), then averaged over the range
%       'trial'   : each trial's response (mean over the range channels,
%                   = one dot in the RESPONSE panels) < 0 -> 0, for the
%                   actual, single A and single B trials, then averaged
%     The bad-trial RULES and the dots always use the unclipped values.
%     The preview table prints the ratio of all three modes side by side.
% Layout: COMBINED folder = one Single folder + one SimSeq folder (Sim and Seq
% trials in the same recording, e.g. DX013, DX019). Only PTD 0 (Sim) and
% PTD = Seq_PTD_ms (Seq, default 5 ms) are used; all other PTDs (ISI data)
% are ignored. The two Sim stimulation-row orders (A+B / B+A) are the same
% stimulation and are merged into ONE Sim condition; the Seq orders stay
% separate (A->B, B->A).
% NOTHING IS SAVED - enter the final lists with LinAmp_SimSeq_BadTrials_Comb_v1.m
% Run it AFTER the single bad trials are entered (the prediction uses the
% clean single trials).
%
% CONDITIONS
%   Sim : pair x amplitude (PTD 0)
%   Seq : stim ORDER x amplitude x PTD - a Seq folder with both orders
%         (A->B and B->A) gives two separate conditions.
%
% PER-TRIAL VALUES (over Channel_Range, the same channels for every amplitude)
%   RESPONSE : mean baseline-corrected count per channel in analysis_win_ms
%              (from the FIRST pulse), baseline_win_ms scaled to the window
%   MAX CHN  : largest single-channel baseline-corrected count
%   BASELINE : mean raw baseline count per channel
%
% PREDICTION (from the clean single trials of the Single folder)
%   first channel A + second channel B, matched to the actual window
%   analysis_win_ms from the first pulse:
%     A : analysis_win_ms after its own pulse                       e.g. [0 20]
%     B : [max(0, start - PTD), end - PTD] after its own pulse      e.g. [0 15] for PTD 5
%         (Sim: PTD = 0 -> [0 20]); nothing before B's own pulse is counted
%   each net count uses the baseline scaled to its own window length;
%   predicted = mean A + mean B.
%   Shown as a thick dark line on the RESPONSE panels (display only).
%
% RULES (switchable; group = one condition; MAD never below the floors)
%   LOW, HIGH, RESP-MAD, MAXCH, BASE-ABS, BASE-MAD
%
% OUTPUT
%   1. condition list + distribution table
%   2. flags + REFERENCE list (rule and value of every NEW flagged trial)
%   3. PASTE BLOCK for LinAmp_SimSeq_BadTrials_Comb_v1.m:
%        [A B], Amp(uA), PTD(ms), [relative trials]   (saved + NEW flagged)
%   4. LINEARITY PREVIEW: actual / predicted per condition (now vs without NEW)
%   Figures: grid layout like LinAmp_Single_BadTrial_Check_v2 (Figure_Layout),
%   + one AMPLITUDE CURVE figure (Plot_Amp_Curve): left = actual and predicted
%   response vs amplitude per condition group (Sim, Seq A->B, Seq B->A ...),
%   right = linearity ratio (actual / predicted) vs amplitude;
%   solid = kept now, dashed / open = without NEW flagged.
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

Single_Folder = '/Volumes/MACData/Data/Data_Xia/DX014/Xia_Single1';
SimSeq_Folder = '/Volumes/MACData/Data/Data_Xia/DX014/Xia_Seq_Sim1';
Seq_PTD_ms    = 5;            % amplitude analysis: Sim = PTD 0, Seq = PTD Seq_PTD_ms; all other PTDs are ignored

Electrode_Type = 2;           % 0 single shank rigid | 1 single shank flex | 2 four-shank | 3 hybrid
FS_fallback    = 30000;

% ---- responding channels: ONE range used for every amplitude (map positions) ----
Channel_Range = [1:16];          % CHOOSE with LinAmp_ChnRange_Check_Comb_v1 (responding channels, e.g. the stim shank)

BadTrial_Tag = 'Amps';     % bad-trial file = <folder name>_BadTrials_<Tag>.mat (e.g. 'Amps', later 'ISI')
Amps_To_Check = [];           % [] = every amplitude in the Sim / Seq folders

baseline_win_ms = [-50 -5];
analysis_win_ms = [0 20];

% ---- rules (spikes per channel per trial) ----
Use_LowRule      = false;  lowThreshold     = 0;
Use_HighRule     = true;   highThreshold    = 5;
Use_RespMADRule  = true;   respMAD_k        = 4;
Use_MaxChRule    = true;   maxChThreshold   = 20;
Use_BaseAbsRule  = true;   baseAbsThreshold = 3;
Use_BaseMADRule  = true;   baseMAD_k        = 4;
respMAD_floor    = 0.3;    % smallest MAD used by RESP-MAD (spikes/chn)
baseMAD_floor    = 0.3;    % smallest MAD used by BASE-MAD (spikes/chn)
Exclude_ExistingBad_FromStats = false;

% ---- prediction display ----
Show_Linearity_Limits = true;      % purple dotted lines at predicted x Linearity_Limits (display only)
Linearity_Limits      = [0.5 2];

% ---- negative net counts (linearity parts only, NOT the bad-trial rules) ----
Clip_Mode                = 'none';  % 'none' | 'channel' (per-channel mean < 0 -> 0) | 'trial' (per-trial response < 0 -> 0); zeros counted
Show_Other_In_Ratio_Plot = true;     % amplitude-curve ratio panel: also draw the other two modes (thin, kept now)

% ---- Sim trial selection (Sim only; Seq always uses all trials) ----
Sim_Trial_Mode     = 'relative';  % 'all' | 'session' (recording trial numbers) | 'relative' (trial numbers within each Sim condition)
Sim_Session_Range  = [1 499];    % 'session': first and last RECORDING trial to use, e.g. [1 499] = before the first pause
Sim_Relative_Range = 1:25;       % 'relative': which Sim trials of each condition, e.g. 1:25 or 30:50 (as numbered in the panels)

% ---- amplitude curve figure ----
Plot_Amp_Curve = true;

% ---- printout ----
Print_All_Rows = false;       % true = also print conditions with no bad trials ([])

% ---- figures ----
Figure_Layout         = 'measure'; % 'measure' (per condition group x measure, panels = amps) | 'amp' (per group x amp, panels = measures)
Trial_Measure         = [1 3];   % 1 RESPONSE | 2 MAX CHN | 3 BASELINE
Panel_Cols            = 'auto';
Max_Panels_Per_Figure = 9;
YLim_Mode             = 'data';    % 'data' | 'all'
Label_All_Trials      = true;
Marker_Size_Kept      = 6;
Marker_Size_Flagged   = 8;
Label_FontSize        = 7;
Figure_Window_Style   = 'docked';
Amp_Tol_uA            = 1e-3;

%% =========================== CHECK SETTINGS ===========================

assert(numel(baseline_win_ms) == 2 && diff(baseline_win_ms) > 0, 'baseline_win_ms must be [start end].');
assert(numel(analysis_win_ms) == 2 && diff(analysis_win_ms) > 0, 'analysis_win_ms must be [start end].');
assert(any(strcmpi(Figure_Layout, {'measure','amp'})), 'Figure_Layout must be ''measure'' or ''amp''.');
assert(any(strcmpi(YLim_Mode, {'data','all'})), 'YLim_Mode must be ''data'' or ''all''.');
Trial_Measure = unique(Trial_Measure(:)');
assert(~isempty(Trial_Measure) && all(ismember(Trial_Measure, 1:3)), 'Trial_Measure may only contain 1, 2, 3.');
assert(~isempty(Single_Folder), 'Single_Folder is needed for the prediction.');
assert(~isempty(SimSeq_Folder), 'Set SimSeq_Folder.');
tol = 1e-4;
Clip_Mode = lower(Clip_Mode);
assert(any(strcmp(Clip_Mode, {'none', 'channel', 'trial'})), 'Clip_Mode must be ''none'', ''channel'' or ''trial''.');
modeList = {'none', 'channel', 'trial'};  modeIdx = find(strcmp(modeList, Clip_Mode));
Sim_Trial_Mode = lower(Sim_Trial_Mode);
assert(any(strcmp(Sim_Trial_Mode, {'all', 'session', 'relative'})), 'Sim_Trial_Mode must be ''all'', ''session'' or ''relative''.');
if strcmp(Sim_Trial_Mode, 'session'), assert(numel(Sim_Session_Range) == 2 && diff(Sim_Session_Range) >= 0, 'Sim_Session_Range must be [first last].'); end
if strcmp(Sim_Trial_Mode, 'relative'), assert(~isempty(Sim_Relative_Range) && all(Sim_Relative_Range >= 1), 'Sim_Relative_Range must list trial numbers >= 1.'); end

%% =============================== LOAD =================================

DS = loadDataset_(Single_Folder, 'Single', Electrode_Type, FS_fallback);
assert(DS.sim_stim == 1, 'Single_Folder is not a single-pulse folder: %s', Single_Folder);
[DS.bad, DS.hasBadFile] = savedBad_(DS, BadTrial_Tag);
if ~DS.hasBadFile
    warning('LAS:nosinglebad', 'No %s_BadTrials_%s.mat in the Single folder - the prediction uses ALL single trials.', DS.base_name, BadTrial_Tag);
end
PF = {SimSeq_Folder};  PN = {'SimSeq'};
DP = cell(1, numel(PF));
for s = 1:numel(PF)
    DP{s} = loadDataset_(PF{s}, PN{s}, Electrode_Type, FS_fallback);
    assert(DP{s}.sim_stim >= 2, '%s folder is not a paired folder (simultaneous_stim = %d).', PN{s}, DP{s}.sim_stim);
    [DP{s}.bad, DP{s}.hasBadFile] = savedBad_(DP{s}, BadTrial_Tag);
end

%% ======================== CONDITIONS ==================================

P = struct('src', {}, 'type', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'trials', {});
for s = 1:numel(DP)
    d = DP{s};
    for si = 1:size(d.uniqueComb, 1)
        st = d.uniqueComb(si, d.uniqueComb(si, :) > 0);
        if numel(st) ~= 2, continue; end
        for ai = 1:numel(d.Amps)
            a = d.Amps(ai);
            if a == 0, continue; end
            if ~isempty(Amps_To_Check) && ~any(abs(Amps_To_Check - a) < Amp_Tol_uA), continue; end
            for pj = 1:numel(d.PTDs_ms)
                tr = find(d.combClass == si & d.ampIdx == ai & d.ptdIdx == pj);
                if isempty(tr), continue; end
                ptd = d.PTDs_ms(pj);
                if abs(ptd) < tol, ty = 'sim'; else, ty = 'seq'; end
                if strcmp(ty, 'seq') && abs(ptd - Seq_PTD_ms) > 1e-3, continue; end
                P(end+1) = struct('src', s, 'type', ty, 'stim', double(st(:)'), 'amp', a, 'ptd', ptd, 'trials', tr(:)'); %#ok<SAGROW>
            end
        end
    end
end
assert(~isempty(P), 'No paired conditions left (check Amps_To_* and Seq_PTD_ms).');
% ---- Sim: both stimulation-row orders are the SAME stimulation -> one condition ----
isSimP = strcmp({P.type}, 'sim');  dropP = false(1, numel(P));
for c = find(isSimP)
    if dropP(c), continue; end
    same = find(isSimP & ~dropP & arrayfun(@(q) isequal(sort(q.stim), sort(P(c).stim)) && abs(q.amp - P(c).amp) < Amp_Tol_uA, P));
    P(c).trials = sort([P(same).trials]);  P(c).stim = sort(P(c).stim);
    dropP(same(same ~= c)) = true;
end
P = P(~dropP);
typeRank = double(strcmp({P.type}, 'seq'));
[~, o] = sortrows([typeRank(:), arrayfun(@(p) p.stim(1), P)', [P.ptd]', [P.amp]']);
P = P(o);
nC = numel(P);

%% ======================== PER-TRIAL VALUES ============================

T_c = []; T_rel = []; T_abs = []; T_metric = []; T_maxch = []; T_base = []; T_exist = false(0, 1); T_corr = [];
for c = 1:nC
    d = DP{P(c).src};
    chans = rangeFor_(Channel_Range, numel(d.map));
    ids = P(c).trials(:);
    [m1, m2, m3, mc] = trialVals_(d, ids, chans, baseline_win_ms, analysis_win_ms);
    T_corr = [T_corr; mc];                              %#ok<AGROW>
    n = numel(ids);
    T_c = [T_c; repmat(c, n, 1)];                       %#ok<AGROW>
    T_rel = [T_rel; (1:n)'];                            %#ok<AGROW>
    T_abs = [T_abs; ids];                               %#ok<AGROW>
    T_metric = [T_metric; m1];                          %#ok<AGROW>
    T_maxch = [T_maxch; m2];                            %#ok<AGROW>
    T_base = [T_base; m3];                              %#ok<AGROW>
    T_exist = [T_exist; ismember(ids, d.bad)];          %#ok<AGROW>
end
nTot = numel(T_c);

% ---- Sim trial selection ----
T_use = true(nTot, 1);
for c = 1:nC
    if ~strcmp(P(c).type, 'sim') || strcmp(Sim_Trial_Mode, 'all'), continue; end
    sel = find(T_c == c);
    switch Sim_Trial_Mode
        case 'session',  T_use(sel) = T_abs(sel) >= Sim_Session_Range(1) & T_abs(sel) <= Sim_Session_Range(2);
        case 'relative', T_use(sel) = ismember(T_rel(sel), Sim_Relative_Range);
    end
end
trigAll = DP{1}.trig_ms(:);  iti = diff(trigAll);
pauseBefore = find(iti > 2 * median(iti)) + 1;

%% ======================== PREDICTION (clean singles) ==================

for c = 1:nC
    chans = rangeFor_(Channel_Range, numel(DS.map));
    A = P(c).stim(1);  B = P(c).stim(end);
    idsA = singleIds_(DS, A, P(c).amp, Amp_Tol_uA);
    idsB = singleIds_(DS, B, P(c).amp, Amp_Tol_uA);
    P(c).nA = numel(idsA);  P(c).nB = numel(idsB);
    P(c).predA = NaN;  P(c).predB = NaN;  P(c).pred = NaN;  P(c).predSE = NaN;
    P(c).predM = nan(1, 3);  P(c).predAM = nan(1, 3);  P(c).predBM = nan(1, 3);  P(c).nNegA = 0;  P(c).nNegB = 0;
    if isempty(idsA) || isempty(idsB), continue; end
    [mA, ~, ~, cA] = trialVals_(DS, idsA, chans, baseline_win_ms, analysis_win_ms);
    winB = [max(0, analysis_win_ms(1) - P(c).ptd), analysis_win_ms(2) - P(c).ptd];
    P(c).winB = winB;
    [mB, ~, ~, cB] = trialVals_(DS, idsB, chans, baseline_win_ms, winB);
    [pA0, seA] = mean_se_(mA);  [pB0, seB] = mean_se_(mB);
    chA = mean(cA, 1);  chB = mean(cB, 1);
    P(c).nNegA = sum(chA < 0);  P(c).nNegB = sum(chB < 0);
    P(c).predAM = [pA0, mean(max(chA, 0)), mean(max(mA, 0))];
    P(c).predBM = [pB0, mean(max(chB, 0)), mean(max(mB, 0))];
    P(c).predM  = P(c).predAM + P(c).predBM;
    P(c).predA = P(c).predAM(modeIdx);  P(c).predB = P(c).predBM(modeIdx);
    P(c).pred = P(c).predA + P(c).predB;  P(c).predSE = sqrt(seA^2 + seB^2);   % SE: unclipped trials
end

%% ======================== STATS + FLAGS ===============================

use_stat = true(nTot, 1);
if Exclude_ExistingBad_FromStats, use_stat = ~T_exist; end
rMed = nan(nC, 1); rMad = nan(nC, 1); bMed = nan(nC, 1); bMad = nan(nC, 1);
for c = 1:nC
    s = T_c == c & use_stat & T_use;
    if ~any(s), s = T_c == c & T_use; end
    if ~any(s), s = T_c == c; end
    rMed(c) = median(T_metric(s));  rMad(c) = median(abs(T_metric(s) - rMed(c)));
    bMed(c) = median(T_base(s));    bMad(c) = median(abs(T_base(s) - bMed(c)));
end
rMad = max(rMad, respMAD_floor);  bMad = max(bMad, baseMAD_floor);
g = T_c;
isLow     = Use_LowRule     & (T_metric < lowThreshold);
isHigh    = Use_HighRule    & (T_metric > highThreshold);
isRespMAD = Use_RespMADRule & (abs(T_metric - rMed(g)) > respMAD_k * rMad(g));
isMaxCh   = Use_MaxChRule   & (T_maxch > maxChThreshold);
isBaseAbs = Use_BaseAbsRule & (T_base > baseAbsThreshold);
isBaseMAD = Use_BaseMADRule & (T_base > bMed(g) + baseMAD_k * bMad(g));
anyRule = isLow | isHigh | isRespMAD | isMaxCh | isBaseAbs | isBaseMAD;
anyRule = anyRule & T_use;          % trials outside the Sim selection are never flagged
isNew   = anyRule & ~T_exist;

%% =============================== PRINT ================================

fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - PAIRED BAD-TRIAL CHECK (Comb v3)  -  nothing is saved\n');
fprintf('============================================================\n');
fprintf('Single : %s\n         %s | saved single bad trials: %s\n', DS.folder, DS.spike_file, ...
    ternary_(DS.hasBadFile, sprintf('%d', numel(DS.bad)), 'NONE (prediction uses all single trials)'));
for s = 1:numel(DP)
    fprintf('%-6s : %s\n         %s | %d trials | saved bad: %s\n', PN{s}, DP{s}.folder, DP{s}.spike_file, DP{s}.n_Trials, ...
        ternary_(DP{s}.hasBadFile, sprintf('%d', numel(DP{s}.bad)), 'none yet'));
end
fprintf('Window %s ms from the first pulse, baseline %s ms | prediction: A in %s, B in [max(0, start - PTD), end - PTD] after its own pulse\n', ...
    mat2str(analysis_win_ms), mat2str(baseline_win_ms), mat2str(analysis_win_ms));
fprintf('Pauses in the recording (gap > 2 x median trial interval) before trial(s): %s\n', ternary_(isempty(pauseBefore), 'none', mat2str(pauseBefore(:)')));
switch Sim_Trial_Mode
    case 'all',      fprintf('Sim trials: ALL\n');
    case 'session',  fprintf('Sim trials: recording trials %d-%d only (Seq: all trials)\n', Sim_Session_Range(1), Sim_Session_Range(2));
    case 'relative', fprintf('Sim trials: trials %s of each Sim condition only (Seq: all trials)\n', listTxt_(Sim_Relative_Range(:)'));
end
for c = find(strcmp({P.type}, 'sim'))
    fprintf('  %-24s used %2d of %2d trials\n', condLbl_(P(c)), sum(T_c == c & T_use), sum(T_c == c));
end
fprintf('Negative net counts (linearity parts only): Clip_Mode = ''%s'' (none = as v1; channel = per-channel mean < 0 -> 0; trial = per-trial response < 0 -> 0)\n', Clip_Mode);
fprintf('Rules: LOW(<%g) %s | HIGH(>%g) %s | RESP-MAD(k=%g, MAD >= %g) %s | MAXCH(>%g) %s | BASE-ABS(>%g) %s | BASE-MAD(k=%g, MAD >= %g) %s\n', ...
    lowThreshold, onoff_(Use_LowRule), highThreshold, onoff_(Use_HighRule), respMAD_k, respMAD_floor, onoff_(Use_RespMADRule), ...
    maxChThreshold, onoff_(Use_MaxChRule), baseAbsThreshold, onoff_(Use_BaseAbsRule), baseMAD_k, baseMAD_floor, onoff_(Use_BaseMADRule));

fprintf('\n------------------------------------------------------------\n');
fprintf('1. Conditions + distribution (spikes per channel per trial)\n');
fprintf('------------------------------------------------------------\n');
fprintf('%-24s %4s %5s | %7s %6s %7s %7s | %7s %7s | %7s %7s | %8s\n', ...
    'condition', 'N', 'Saved', 'RespMed', 'MAD', 'Min', 'Max', 'MaxMed', 'MaxMax', 'BasMed', 'BasMax', 'pred A+B');
for c = 1:nC
    sel = T_c == c & T_use;  s2 = sel & use_stat;  if ~any(s2), s2 = sel; end
    m = T_metric(s2);
    fprintf('%-24s %4d %5d | %7.3g %6.3g %7.3g %7.3g | %7.3g %7.3g | %7.3g %7.3g | %8.3g\n', condLbl_(P(c)), sum(sel), sum(T_exist(sel)), ...
        median(m), median(abs(m - median(m))), min(m), max(m), median(T_maxch(s2)), max(T_maxch(s2)), ...
        median(T_base(s2)), max(T_base(s2)), P(c).pred);
end

fprintf('\n------------------------------------------------------------\n');
fprintf('2. Flags\n');
fprintf('------------------------------------------------------------\n');
fprintf('  LOW %d | HIGH %d | RESP-MAD %d | MAXCH %d | BASE-ABS %d | BASE-MAD %d\n', ...
    sum(isLow), sum(isHigh), sum(isRespMAD), sum(isMaxCh), sum(isBaseAbs), sum(isBaseMAD));
fprintf('  flagged %d of %d trials (%.1f%%) | NEW %d | already saved %d\n', sum(anyRule), nTot, 100 * sum(anyRule) / nTot, sum(isNew), sum(T_exist));
fprintf('\nREFERENCE (NEW flagged trials and why; not for pasting)\n');
fprintf('  [A B], Amp, PTD, [new flagged]   %% rel trial: rule (RESPONSE / MAX CHN / BASELINE)\n');
if ~any(isNew), fprintf('  (no new flagged trials)\n'); end
for c = 1:nC
    sel = find(isNew & T_c == c);
    if isempty(sel), continue; end
    why = cell(1, numel(sel));
    for q = 1:numel(sel)
        k = sel(q);  rt = {};
        if isLow(k),     rt{end+1} = 'LOW'; end      %#ok<SAGROW>
        if isHigh(k),    rt{end+1} = 'HIGH'; end     %#ok<SAGROW>
        if isRespMAD(k), rt{end+1} = 'RESP-MAD'; end %#ok<SAGROW>
        if isMaxCh(k),   rt{end+1} = 'MAXCH'; end    %#ok<SAGROW>
        if isBaseAbs(k), rt{end+1} = 'BASE-ABS'; end %#ok<SAGROW>
        if isBaseMAD(k), rt{end+1} = 'BASE-MAD'; end %#ok<SAGROW>
        why{q} = sprintf('%d: %s (%.2g / %.2g / %.2g)', T_rel(k), strjoin(rt, '+'), T_metric(k), T_maxch(k), T_base(k));
    end
    fprintf('  %s, %g, %g, %s   %% %s\n', mat2str(P(c).stim), P(c).amp, P(c).ptd, listTxt_(sort(T_rel(sel))'), strjoin(why, ' | '));
end

fprintf('\n------------------------------------------------------------\n');
fprintf('3. PASTE BLOCK for LinAmp_SimSeq_BadTrials_Comb_v1.m  (list = saved + NEW flagged; edit before saving)\n');
fprintf('------------------------------------------------------------\n');
fprintf('%%%% -------- copy from here --------\n');
fprintf('simseq_folder = ''%s'';\n', SimSeq_Folder);
fprintf('pair_bad = {\n');
fprintf('  %% [A B]     Amp(uA)  PTD(ms)  trials\n');
nRows = 0;
for c = 1:nC
    sel = T_c == c;
    lst = sort(T_rel(sel & (isNew | T_exist)))';
    if isempty(lst) && ~Print_All_Rows, continue; end
    fprintf('    %-10s %-8s %-8s %s;\n', [mat2str(P(c).stim) ','], sprintf('%g,', P(c).amp), sprintf('%g,', P(c).ptd), listTxt_(lst));
    nRows = nRows + 1;
end
fprintf('};\n');
fprintf('%%%% -------- copy to here --------\n');
if nRows == 0, fprintf('(no condition has bad trials - set Print_All_Rows = true to print every condition with [])\n'); end

fprintf('\n------------------------------------------------------------\n');
fprintf('4. LINEARITY PREVIEW  (actual / predicted, spikes per channel per trial; ratio 1 = linear)\n');
fprintf('   now = without saved bad | clean = also without NEW flagged | pred = clean single A + B\n');
fprintf('------------------------------------------------------------\n');
fprintf('   linearity values: Clip_Mode = ''%s''\n', Clip_Mode);
fprintf('%-24s | %5s %5s | %8s %8s | %8s %7s | %8s %8s | %-13s || %-13s %-13s %-13s\n', 'condition', 'nA', 'nB', 'pred A', 'pred B', 'pred', 'err', ...
    'act now', 'act cln', 'ratio', 'none', 'channel', 'trial');
for c = 1:nC
    sN = T_c == c & ~T_exist & T_use;  sC = sN & ~isNew;
    aN = actMean_(T_corr, T_metric, sN, Clip_Mode);  aC = actMean_(T_corr, T_metric, sC, Clip_Mode);
    rN = aN / P(c).pred;  rC = aC / P(c).pred;
    rr = cell(1, 3);
    for mI = 1:3
        rr{mI} = sprintf('%.2f -> %.2f', actMean_(T_corr, T_metric, sN, modeList{mI}) / P(c).predM(mI), ...
            actMean_(T_corr, T_metric, sC, modeList{mI}) / P(c).predM(mI));
    end
    fprintf('%-24s | %5d %5d | %8.3g %8.3g | %8.3g %7.2g | %8.3g %8.3g | %-13s || %-13s %-13s %-13s\n', condLbl_(P(c)), P(c).nA, P(c).nB, ...
        P(c).predA, P(c).predB, P(c).pred, P(c).predSE, aN, aC, sprintf('%.2f -> %.2f', rN, rC), rr{:});
end
fprintf('  (ratio: now -> clean; a prediction near 0 makes the ratio unstable)\n');
fprintf('  (none / channel / trial = the ratio under each Clip_Mode, for comparison)\n');

%% ============================== FIGURES ===============================

set(0, 'DefaultFigureWindowStyle', Figure_Window_Style);
C = struct('col_good', [0.20 0.45 0.80], 'col_new', [0.85 0.15 0.15], 'col_old', [0.55 0.55 0.55], ...
    'ms_kept', Marker_Size_Kept, 'ms_flag', Marker_Size_Flagged, 'fs', Label_FontSize, 'label_all', Label_All_Trials, ...
    'Use_High', Use_HighRule, 'high', highThreshold, 'Use_Low', Use_LowRule, 'low', lowThreshold, ...
    'Use_RespMAD', Use_RespMADRule, 'respK', respMAD_k, 'Use_MaxCh', Use_MaxChRule, 'maxch', maxChThreshold, ...
    'Use_BaseAbs', Use_BaseAbsRule, 'baseAbs', baseAbsThreshold, 'Use_BaseMAD', Use_BaseMADRule, 'baseK', baseMAD_k);
mName = {'RESPONSE (mean corrected count / chn)', 'MAX CHN (largest corrected count)', 'BASELINE (mean count / chn)'};
mShort = {'RESPONSE', 'MAX CHN', 'BASELINE'};
keyTxt = sprintf(['blue = kept, red = NEW flagged, grey x = saved bad | grey line = median, dotted = %g x MAD, ' ...
    'orange = fixed thresholds | thick dark line = predicted A + B (clean singles)%s'], respMAD_k, ...
    ternary_(Show_Linearity_Limits, sprintf(', purple dotted = predicted x %s', mat2str(Linearity_Limits)), ''));

grpKey = arrayfun(@(p) sprintf('%d|%s|%g', p.src, mat2str(p.stim), p.ptd), P, 'UniformOutput', false);
[~, gFirst, gOf] = unique(grpKey, 'stable');
for gi = 1:numel(gFirst)
    cs = find(gOf(:)' == gi);
    p0 = P(cs(1));
    gName = sprintf('%s %s%s', ternary_(strcmp(p0.type, 'sim'), 'Sim', 'Seq'), stimTxt_(p0), ternary_(strcmp(p0.type, 'seq'), sprintf(' PTD %g', p0.ptd), ''));
    switch lower(Figure_Layout)
        case 'measure', figGroups = num2cell(Trial_Measure);
        otherwise,      figGroups = num2cell(cs);
    end
    for fi = 1:numel(figGroups)
        if strcmpi(Figure_Layout, 'measure')
            [cc, mm] = ndgrid(cs, figGroups{fi});
            fname = sprintf('%s | %s', gName, mShort{figGroups{fi}});
            ftitle = sprintf('%s | %s | %s', gName, mName{figGroups{fi}}, DP{p0.src}.base_name);
        else
            [mm, cc] = ndgrid(Trial_Measure, figGroups{fi});
            fname = sprintf('%s | %g uA', gName, P(figGroups{fi}).amp);
            ftitle = sprintf('%s | %g uA | %s', gName, P(figGroups{fi}).amp, DP{p0.src}.base_name);
        end
        panels = [cc(:), mm(:)];
        nP = size(panels, 1);
        nPages = ceil(nP / Max_Panels_Per_Figure);
        for pg = 1:nPages
            pIdx = (pg-1)*Max_Panels_Per_Figure + 1 : min(pg*Max_Panels_Per_Figure, nP);
            nHere = numel(pIdx);
            if ischar(Panel_Cols), nCol = ceil(sqrt(nHere)); else, nCol = min(max(1, round(Panel_Cols)), nHere); end
            nRow = ceil(nHere / nCol);
            pgTxt = '';  if nPages > 1, pgTxt = sprintf(' (%d/%d)', pg, nPages); end
            fig = figure('Color', 'w', 'Name', [fname pgTxt], 'NumberTitle', 'off');
            tl = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
            for q = 1:nHere
                c = panels(pIdx(q), 1);  m = panels(pIdx(q), 2);
                sel = T_c == c & T_use;
                ax = nexttile(tl);  hold(ax, 'on');
                if ~any(sel)
                    title(ax, sprintf('%s | %g uA | no trials in the Sim selection', condLbl_(P(c)), P(c).amp), 'FontSize', 9, 'Interpreter', 'none');
                    axis(ax, 'off');  continue;
                end
                y = pickMeasure_(m, T_metric(sel), T_maxch(sel), T_base(sel));
                extraY = [];
                if m == 1 && isfinite(P(c).pred)
                    plot(ax, [0 max(T_rel(sel)) + 1], P(c).pred * [1 1], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 2.5);
                    extraY = P(c).pred;
                    if Show_Linearity_Limits
                        for L = Linearity_Limits(:)'
                            plot(ax, [0 max(T_rel(sel)) + 1], P(c).pred * L * [1 1], ':', 'Color', [0.5 0.2 0.7], 'LineWidth', 1.3);
                            extraY = [extraY, P(c).pred * L]; %#ok<AGROW>
                        end
                    end
                end
                hS = plotTrials_(ax, T_rel(sel), y, T_exist(sel), isNew(sel), C);
                addRuleLines_(ax, m, rMed(c), rMad(c), bMed(c), bMad(c), C);
                nx = max(T_rel(sel));
                stepX = 1;  if nCol >= 3, stepX = 2; end
                set(ax, 'XTick', 1:stepX:nx, 'XGrid', 'on', 'GridAlpha', 0.12, 'FontSize', 8);
                xlim(ax, [0 nx + 1]);
                setYLim_(ax, m, [y(:); extraY(:)], rMed(c), rMad(c), bMed(c), bMad(c), C, YLim_Mode);
                ttl = sprintf('%s | %g uA | %s | n = %d (%d new, %d saved)', condLbl_(P(c)), P(c).amp, mShort{m}, ...
                    sum(sel), sum(isNew(sel)), sum(T_exist(sel)));
                if m == 1 && isfinite(P(c).pred)
                    sN = sel & ~T_exist;
                    a1_ = actMean_(T_corr, T_metric, sN, Clip_Mode);  a2_ = actMean_(T_corr, T_metric, sN & ~isNew, Clip_Mode);
                    ttl = {ttl, sprintf('pred %.2f | actual %.2f -> %.2f w/o new | ratio %.2f -> %.2f%s', P(c).pred, ...
                        a1_, a2_, a1_ / P(c).pred, a2_ / P(c).pred, ternary_(strcmp(Clip_Mode, 'none'), '', sprintf(' (clip: %s)', Clip_Mode)))};
                end
                title(ax, ttl, 'FontSize', 9, 'Interpreter', 'none');
                ylabel(ax, mShort{m}, 'FontSize', 8);
                xlabel(ax, 'trial # (relative)', 'FontSize', 8);
                if q == 1
                    legend(ax, hS, {'kept', 'NEW flagged', 'saved bad'}, 'Location', 'northeast', 'Box', 'on', 'FontSize', 7);
                end
                box(ax, 'off');
            end
            title(tl, {[ftitle pgTxt], keyTxt}, 'FontSize', 9, 'Interpreter', 'none');
        end
    end
end
if Plot_Amp_Curve
    grpCol = [0.85 0.2 0.2; 0.45 0.2 0.75; 0.9 0.5 0.0; 0 0.55 0.55; 0.4 0.4 0.4];
    fig = figure('Color', 'w', 'Name', 'Amplitude curves', 'NumberTitle', 'off');
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    axR = nexttile(tl);  hold(axR, 'on');
    axL = nexttile(tl);  hold(axL, 'on');
    hR = gobjects(0);  lR = {};  hL = gobjects(0);  lL = {};
    for gi = 1:numel(gFirst)
        cs = find(gOf(:)' == gi);
        [~, o2] = sort([P(cs).amp]);  cs = cs(o2);
        col = grpCol(mod(gi-1, size(grpCol, 1)) + 1, :);
        p0 = P(cs(1));
        gName = sprintf('%s %s%s', ternary_(strcmp(p0.type, 'sim'), 'Sim', 'Seq'), stimTxt_(p0), ternary_(strcmp(p0.type, 'seq'), sprintf(' PTD %g', p0.ptd), ''));
        xa = [P(cs).amp];
        aN = nan(size(cs));  eN = aN;  aC = aN;  eC = aN;  aO = nan(numel(cs), 3);
        for q = 1:numel(cs)
            sN = T_c == cs(q) & ~T_exist & T_use;  sC = sN & ~isNew;
            [aN(q), eN(q)] = mean_se_(T_metric(sN));
            [aC(q), eC(q)] = mean_se_(T_metric(sC));
            aN(q) = actMean_(T_corr, T_metric, sN, Clip_Mode);  aC(q) = actMean_(T_corr, T_metric, sC, Clip_Mode);
            for mI = 1:3, aO(q, mI) = actMean_(T_corr, T_metric, sN, modeList{mI}); end
        end
        pO = reshape([P(cs).predM], 3, [])';
        pr = [P(cs).pred];  pe = [P(cs).predSE];
        h1 = errorbar(axR, xa, aN, eN, '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.8, 'MarkerSize', 6, 'CapSize', 5);
        h2 = errorbar(axR, xa, aC, eC, '--o', 'Color', col, 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'MarkerSize', 6, 'CapSize', 5);
        h3 = errorbar(axR, xa, pr, pe, ':s', 'Color', 0.55 * col, 'MarkerFaceColor', 0.55 * col, 'LineWidth', 1.6, 'MarkerSize', 6, 'CapSize', 5);
        hR = [hR, h1, h2, h3]; %#ok<AGROW>
        lR = [lR, {[gName ' actual, kept now'], [gName ' actual, w/o NEW'], [gName ' predicted A + B']}]; %#ok<AGROW>
        k1 = plot(axL, xa, aN ./ pr, '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.8, 'MarkerSize', 6);
        k2 = plot(axL, xa, aC ./ pr, '--o', 'Color', col, 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'MarkerSize', 6);
        hL = [hL, k1, k2]; %#ok<AGROW>
        lL = [lL, {[gName ', kept now'], [gName ', w/o NEW']}]; %#ok<AGROW>
        if Show_Other_In_Ratio_Plot
            mk = {'s', 'd', '^'};  lsty = {'-.', ':', ':'};
            for mI = setdiff(1:3, modeIdx)
                k3 = plot(axL, xa, (aO(:, mI) ./ pO(:, mI))', [lsty{mI} mk{mI}], 'Color', col, 'LineWidth', 1.0, 'MarkerSize', 5);
                hL = [hL, k3]; %#ok<AGROW>
                lL = [lL, {sprintf('%s, kept now, clip: %s', gName, modeList{mI})}]; %#ok<AGROW>
            end
        end
    end
    allA = unique([P.amp]);
    yline(axR, 0, ':', 'Color', [0.5 0.5 0.5]);
    set(axR, 'XTick', allA);  xlim(axR, [min(allA) - 0.5, max(allA) + 0.5]);
    xlabel(axR, 'amplitude (uA)');  ylabel(axR, 'spikes / chn / trial (over the channel range)');
    title(axR, 'RESPONSE vs amplitude: actual (solid / dashed) and predicted A + B (dotted, dark)', 'FontSize', 9);
    legend(axR, hR, lR, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'none');
    grid(axR, 'on');  axR.GridAlpha = 0.12;  box(axR, 'off');
    yline(axL, 1, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
    set(axL, 'XTick', allA);  xlim(axL, [min(allA) - 0.5, max(allA) + 0.5]);
    ylim([0.1 1.2]);
    xlabel(axL, 'amplitude (uA)');  ylabel(axL, 'linearity ratio (actual / predicted)');
    title(axL, sprintf('LINEARITY RATIO vs amplitude (clip: %s; 1 = linear; unstable when the prediction is near 0)', Clip_Mode), 'FontSize', 9);
    legend(axL, hL, lL, 'Location', 'best', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'none');
    grid(axL, 'on');  axL.GridAlpha = 0.12;  box(axL, 'off');
    title(tl, sprintf('%s | window %s ms from the first pulse | prediction from clean single trials | error = SE (prediction: sqrt(SE_A^2 + SE_B^2))', ...
        DS.base_name, mat2str(analysis_win_ms)), 'FontSize', 9, 'Interpreter', 'none');
end
fprintf('\nDone. Nothing was saved.\n');

%% =============================== HELPERS ==============================

function D = loadDataset_(folder, srcName, Electrode_Type, FS_fallback)
assert(isfolder(folder), 'Folder not found: %s', folder);
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe), fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true)); end
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s', folder);
assert(numel(fe) == 1, 'More than one *_exp_datafile_*.mat in %s', folder);
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
[~, fname] = fileparts(regexprep(folder, '[\\/]+$', ''));
D.folder = folder;  D.base_name = fname;  D.exp_file = fe(1).name;
D.sim_stim = double(E.simultaneous_stim);  D.n_Trials = double(E.n_Trials);
if any(strcmp(srcName, {'Seq', 'SimSeq'})), pats = {'*.sp_xia_stitched.mat', '*.sp_xia_filtered.mat'};
else, pats = {'*.sp_xia_filtered.mat', '*.sp_xia_stitched.mat'};
end
sf = '';
for k = 1:numel(pats)
    d = dir(fullfile(folder, pats{k}));
    if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
    if ~isempty(d), sf = fullfile(folder, d(1).name); break; end
end
assert(~isempty(sf), 'No spike file (%s) in %s', strjoin(pats, ' / '), folder);
if any(strcmp(srcName, {'Seq', 'SimSeq'})) && contains(sf, 'filtered')
    warning('LAS:nostitch', 'No stitched file in %s: using the FILTERED file (not stitched).', folder);
end
D.spike_file = sf;
vn = who('-file', sf);
if ismember('sp_clipped', vn), L = load(sf, 'sp_clipped'); raw = L.sp_clipped;
elseif ismember('sp_waveforms', vn), L = load(sf, 'sp_waveforms'); raw = L.sp_waveforms;
else, error('%s holds neither sp_clipped nor sp_waveforms.', sf);
end
D.nCh = numel(raw);  D.sp = cell(D.nCh, 1);
for ch = 1:D.nCh
    if isempty(raw{ch}), D.sp{ch} = zeros(0, 1); continue; end
    t = double(raw{ch}(:, 1));  D.sp{ch} = sort(t(isfinite(t)));
end
if ismember('fs', vn), L = load(sf, 'fs'); D.FS = double(L.fs);
elseif ismember('FS', vn), L = load(sf, 'FS'); D.FS = double(L.FS);
else, D.FS = FS_fallback;
end
D.map = double(ChnMap(Electrode_Type, D.nCh));  D.map = D.map(:)';
ft = dir(fullfile(folder, '*.trig.dat'));
if ~isempty(ft), ft = ft(~startsWith({ft.name}, '.')); end
assert(~isempty(ft), 'No *.trig.dat in %s', folder);
fid = fopen(fullfile(folder, ft(1).name), 'r');  trig = fread(fid, [1 inf], 'double');  fclose(fid);
assert(numel(trig) >= D.n_Trials, '%d triggers for %d trials in %s', numel(trig), D.n_Trials, folder);
D.trig_ms = trig(1:D.n_Trials) / D.FS * 1000;
SP = E.StimParams;  ns = D.sim_stim;  nT = D.n_Trials;
ampAll = double(cell2mat(SP(2:end, 16)));
trialAmp = ampAll(1:ns:end);  trialAmp = trialAmp(1:nT);  trialAmp(trialAmp == -1) = 0;
[D.Amps, ~, D.ampIdx] = unique(trialAmp(:));
if ns >= 2
    ptdAll = double(cell2mat(SP(2:end, 6)));
    tp = ptdAll(2:ns:end);  tp = tp(1:nT);
    [P_, ~, D.ptdIdx] = unique(tp(:));
    D.PTDs_ms = P_ / 1000;
else
    D.PTDs_ms = 0;  D.ptdIdx = ones(nT, 1);
end
names = SP(2:end, 1);  names = names(1:nT*ns);
[isM, idx] = ismember(names, E.E_MAP(2:end));
assert(all(isM), '%d stimulation entries could not be mapped through E_MAP (%s).', sum(~isM), folder);
seq = zeros(nT, ns);
for t = 1:nT
    m = idx((t-1)*ns + (1:ns));  m = m(m > 0);
    seq(t, 1:numel(m)) = m(:)';
end
[D.uniqueComb, ~, D.combClass] = unique(seq, 'rows', 'stable');
end

function [bad, has] = savedBad_(D, tag)
bad = zeros(0, 1);
f = fullfile(D.folder, sprintf('%s_BadTrials_%s.mat', D.base_name, tag));
has = isfile(f);
if ~has, return; end
L = load(f);
if isfield(L, 'AllBadAbsoluteTrialIDs'), bad = double(L.AllBadAbsoluteTrialIDs(:)); end
end

function ids = singleIds_(DS, ch, amp, atol)
ids = zeros(0, 1);
si = find(DS.uniqueComb(:, 1) == ch & sum(DS.uniqueComb > 0, 2) == 1, 1);
ai = find(abs(DS.Amps - amp) < atol, 1);
if isempty(si) || isempty(ai), return; end
ids = find(DS.combClass == si & DS.ampIdx == ai);
ids = ids(~ismember(ids, DS.bad));
end

function chans = rangeFor_(rg, nMap)
chans = unique(double(rg(:)'));
chans = chans(chans >= 1 & chans <= nMap);
end

function [metric, maxch, base, corr] = trialVals_(D, ids, chans, bw, aw)
ids = ids(:);  t0 = D.trig_ms(ids);  t0 = t0(:);
nT = numel(ids);  sc = diff(aw) / diff(bw);
corr = zeros(nT, numel(chans));  bas = zeros(nT, numel(chans));
for c = 1:numel(chans)
    st = chanSpikes_(D, chans(c));
    if isempty(st), continue; end
    b0 = count_less_than(st, t0 + bw(1));  b1 = count_less_than(st, t0 + bw(2));
    a0 = count_less_than(st, t0 + aw(1));  a1 = count_less_than(st, t0 + aw(2));
    corr(:, c) = (a1 - a0) - (b1 - b0) * sc;
    bas(:, c) = b1 - b0;
end
metric = mean(corr, 2);  maxch = max(corr, [], 2);  base = mean(bas, 2);
end

function s = chanSpikes_(D, ch)
s = zeros(0, 1);
if ch < 1 || ch > numel(D.map), return; end
ph = D.map(ch);
if ~isfinite(ph) || ph < 1 || ph > D.nCh, return; end
s = D.sp{ph};
end

function n = count_less_than(st, t)
n_st = numel(st);
lo = zeros(size(t));  hi = repmat(n_st, size(t));
while any(lo(:) < hi(:))
    active = lo < hi;
    mid = floor((lo + hi) / 2);
    idx = min(max(mid + 1, 1), n_st);
    val = st(idx);
    go_right = active & (val < t);
    go_left  = active & ~(val < t);
    lo(go_right) = mid(go_right) + 1;
    hi(go_left)  = mid(go_left);
end
n = lo;
end

function s = stimTxt_(p)
if strcmp(p.type, 'sim'), sep = '+'; else, sep = '->'; end
s = strjoin(arrayfun(@(x) sprintf('Ch%d', x), p.stim, 'UniformOutput', false), sep);
end

function s = condLbl_(p)
if strcmp(p.type, 'sim')
    s = sprintf('Sim %s %guA', stimTxt_(p), p.amp);
else
    s = sprintf('Seq %s %guA %gms', stimTxt_(p), p.amp, p.ptd);
end
end

function y = pickMeasure_(m, metric, maxch, base)
switch m
    case 1, y = metric;
    case 2, y = maxch;
    otherwise, y = base;
end
end

function h = plotTrials_(ax, x, y, ex, nw, C)
good = ~ex & ~nw;
h = gobjects(1, 3);
h(1) = plot(ax, nanIfEmpty_(x(good)), nanIfEmpty_(y(good)), 'o', 'Color', C.col_good, 'MarkerFaceColor', C.col_good, 'MarkerSize', C.ms_kept);
h(2) = plot(ax, nanIfEmpty_(x(nw)), nanIfEmpty_(y(nw)), 'o', 'Color', C.col_new, 'MarkerFaceColor', C.col_new, 'MarkerSize', C.ms_flag);
h(3) = plot(ax, nanIfEmpty_(x(ex)), nanIfEmpty_(y(ex)), 'x', 'Color', C.col_old, 'MarkerSize', C.ms_flag, 'LineWidth', 1.5);
if C.label_all
    for k = 1:numel(x)
        if nw(k), fw = 'bold'; else, fw = 'normal'; end
        text(ax, x(k), y(k), sprintf('%d', x(k)), 'Color', [0 0 0], 'FontSize', C.fs, 'FontWeight', fw, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'on');
    end
end
end

function v = nanIfEmpty_(v)
if isempty(v), v = NaN; end
end

function addRuleLines_(ax, m, rmed, rmad, bmed, bmad, C)
if m == 1
    if ~isnan(rmed)
        yline(ax, rmed, '-', 'Color', [0.4 0.4 0.4]);
        if C.Use_RespMAD && rmad > 0
            yline(ax, rmed + C.respK*rmad, ':', 'Color', [0.3 0.3 0.3]);
            yline(ax, rmed - C.respK*rmad, ':', 'Color', [0.3 0.3 0.3]);
        end
    end
    if C.Use_High, yline(ax, C.high, '--', 'Color', [0.8 0.4 0.0]); end
    if C.Use_Low,  yline(ax, C.low,  '--', 'Color', [0.8 0.4 0.0]); end
elseif m == 2
    if C.Use_MaxCh, yline(ax, C.maxch, '--', 'Color', [0.8 0.4 0.0]); end
else
    if ~isnan(bmed), yline(ax, bmed, '-', 'Color', [0.4 0.4 0.4]); end
    if C.Use_BaseMAD && bmad > 0, yline(ax, bmed + C.baseK*bmad, ':', 'Color', [0.3 0.3 0.3]); end
    if C.Use_BaseAbs, yline(ax, C.baseAbs, '--', 'Color', [0.8 0.4 0.0]); end
end
end

function setYLim_(ax, m, y, rmed, rmad, bmed, bmad, C, mode)
% y-axis from the trials and the median / MAD lines; fixed thresholds outside
% the axis are written at the edge (YLim_Mode = 'data') or included ('all')
v = y(:);
fixedV = [];  fixedL = {};
if m == 1
    if isfinite(rmed), v = [v; rmed]; end
    if C.Use_RespMAD && rmad > 0, v = [v; rmed + C.respK*rmad; rmed - C.respK*rmad]; end
    if C.Use_High, fixedV(end+1) = C.high; fixedL{end+1} = 'HIGH'; end
    if C.Use_Low,  fixedV(end+1) = C.low;  fixedL{end+1} = 'LOW';  end
elseif m == 2
    if C.Use_MaxCh, fixedV(end+1) = C.maxch; fixedL{end+1} = 'MAXCH'; end
else
    if isfinite(bmed), v = [v; bmed]; end
    if C.Use_BaseMAD && bmad > 0, v = [v; bmed + C.baseK*bmad]; end
    if C.Use_BaseAbs, fixedV(end+1) = C.baseAbs; fixedL{end+1} = 'BASE-ABS'; end
end
if strcmpi(mode, 'all'), v = [v; fixedV(:)]; end
v = v(isfinite(v));
if isempty(v), v = [0 1]; end
lo = min(v);  hi = max(v);  span = hi - lo;
if span <= 0, span = max(abs(hi), 1) * 0.5; end
yl = [lo - 0.08*span, hi + 0.18*span];
ylim(ax, yl);
xl = xlim(ax);
for k = 1:numel(fixedV)
    if fixedV(k) > yl(2)
        text(ax, xl(1), yl(2), [' ' fixedL{k} ' ' num2str(fixedV(k)) ' \uparrow'], 'Color', [0.8 0.4 0], 'FontSize', 7, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
    elseif fixedV(k) < yl(1)
        text(ax, xl(1), yl(1), [' ' fixedL{k} ' ' num2str(fixedV(k)) ' \downarrow'], 'Color', [0.8 0.4 0], 'FontSize', 7, ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
    end
end
end

function yl = padY_(ax)
yl = ylim(ax);  span = diff(yl);
if span <= 0, span = 1; end
yl = [yl(1) - 0.03*span, yl(2) + 0.10*span];
end

function a = actMean_(T_corr, T_metric, sel, mode)
% mean actual response per channel per trial over the range channels
if ~any(sel), a = NaN; return; end
switch mode
    case 'channel', a = mean(max(mean(T_corr(sel, :), 1), 0));   % per-channel mean < 0 -> 0
    case 'trial',   a = mean(max(T_metric(sel), 0));             % per-trial response < 0 -> 0
    otherwise,      a = mean(T_metric(sel));
end
end

function [m, se] = mean_se_(v)
v = v(~isnan(v));
if isempty(v), m = NaN; se = NaN; return; end
m = mean(v);
if numel(v) < 2, se = 0; else, se = std(v) / sqrt(numel(v)); end
end

function s = listTxt_(v)
s = ['[' strjoin(arrayfun(@(x) sprintf('%d', x), v, 'UniformOutput', false), ' ') ']'];
end

function s = onoff_(flag)
if flag, s = 'ON'; else, s = 'OFF'; end
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

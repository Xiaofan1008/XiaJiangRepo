%% ========================================================================
% LinAmp_Single_BadTrial_Check_v2.m
% RAT linearity vs AMPLITUDE | STEP 2a: CHECK THE SINGLE-ELECTRODE TRIALS | v2
% Works for both layouts (the Single folder is always on its own).
% NOTHING IS SAVED - enter the final lists with LinAmp_Single_BadTrials_v1.m
%
% PER-TRIAL VALUES (over the channel range of that amplitude, Channel_Range_By_Amp)
%   RESPONSE : mean baseline-corrected count per channel (analysis_win_ms,
%              baseline_win_ms scaled to the window length)
%   MAX CHN  : largest single-channel baseline-corrected count
%   BASELINE : mean raw baseline count per channel
%
% RULES (switchable; group for the MAD rules = one stim channel x amplitude;
%   the MAD is never smaller than respMAD_floor / baseMAD_floor)
%   LOW, HIGH, RESP-MAD (two-sided k*MAD), MAXCH, BASE-ABS, BASE-MAD
%
% EXISTING BAD TRIALS
%   <folder name>_BadTrials_<BadTrial_Tag>.mat (if it exists): those trials are grey
%   crosses, left out of the statistics, and kept in the paste lists.
%
% OUTPUT
%   1. distribution table per stim channel x amplitude
%   2. flag counts + REFERENCE list (one row per condition, with the rule and
%      value of every flagged trial)
%   3. PASTE BLOCK for LinAmp_Single_BadTrials_v1.m:
%        StimCh, Amp(uA), [relative trials]   (saved + NEW flagged)
%   4. prediction table A + B per amplitude (kept now vs without NEW flagged)
%   Figures (Figure_Layout):
%     'measure' : one figure per stim channel x measure (RESPONSE / MAX CHN /
%                 BASELINE), rows = amplitudes                      (default)
%     'amp'     : one figure per stim channel x amplitude, rows = measures
%     'all'     : one figure per stim channel, rows = amplitudes, columns = measures (v1)
%   every trial numbered, + one prediction figure (A, B and A + B vs amplitude, line curves).
%   Panels are laid out in a grid (Panel_Cols, 'auto' = about square),
%   at most Max_Panels_Per_Figure per figure (more -> next figure), and the
%   y-axis follows the trials (YLim_Mode = 'data'): a fixed threshold outside
%   the axis is written at the top/bottom edge in orange instead of
%   squeezing the trials.
%   Relative trial = position within its stim channel x amplitude condition,
%   in recording order.
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

Single_Folder  = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Single2';
Electrode_Type = 1;           % 0 single shank rigid | 1 single shank flex | 2 four-shank | 3 hybrid
FS_fallback    = 30000;

% ---- the channel range per amplitude (same table as the range check) ----
Channel_Range_By_Amp = {
  %  Amp(uA)   channels
     1,        [18:32];
     2,        [18:32];
     3,        [18:32];
     4,        [18:32];
     5,        [18:32];
};

BadTrial_Tag = 'Amps';     % bad-trial file = <folder name>_BadTrials_<Tag>.mat (e.g. 'Amps', later 'ISI')
Amps_To_Check     = [1 2 3 4 5];   % [] = every amplitude in the folder
Channels_To_Check = [];            % stim channels, [] = all
Pair_Channels     = [];            % [A B] for the prediction; [] = auto (if the folder has exactly 2 stim channels)

baseline_win_ms = [-50 -5];
analysis_win_ms = [0 20];

% ---- rules (spikes per channel per trial) ----
Use_LowRule      = false;  lowThreshold     = 0;
Use_HighRule     = true;   highThreshold    = 5;
Use_RespMADRule  = true;   respMAD_k        = 4;
Use_MaxChRule    = true;   maxChThreshold   = 20;
Use_BaseAbsRule  = true;   baseAbsThreshold = 3;
Use_BaseMADRule  = true;   baseMAD_k        = 4;
respMAD_floor    = 0.3;    % smallest MAD used by RESP-MAD (spikes/chn): stops the band collapsing when most trials are 0
baseMAD_floor    = 0.3;    % smallest MAD used by BASE-MAD (spikes/chn)
Exclude_ExistingBad_FromStats = true;

% ---- printout ----
Print_All_Rows = false;       % true = also print conditions with no bad trials ([])

% ---- figures ----
Figure_Layout       = 'measure'; % 'measure' | 'amp' | 'all'
Panel_Cols          = 'auto';    % 'auto' (about square grid) or a number, e.g. 2
Max_Panels_Per_Figure = 6;       % more panels -> continued in the next figure
YLim_Mode           = 'data';    % 'data' (trials + median/MAD lines) | 'all' (also the fixed thresholds)
Trial_Measure       = [1 2 3];   % 1 RESPONSE | 2 MAX CHN | 3 BASELINE
Plot_Prediction     = true;
Label_All_Trials    = true;
Marker_Size_Kept    = 6;
Marker_Size_Flagged = 8;
Label_FontSize      = 7;
Figure_Window_Style = 'docked';   % 'docked' | 'normal'
Amp_Tol_uA          = 1e-3;

%% =========================== CHECK SETTINGS ===========================

assert(numel(baseline_win_ms) == 2 && diff(baseline_win_ms) > 0, 'baseline_win_ms must be [start end].');
assert(numel(analysis_win_ms) == 2 && diff(analysis_win_ms) > 0, 'analysis_win_ms must be [start end].');
assert(iscell(Channel_Range_By_Amp) && size(Channel_Range_By_Amp, 2) == 2, 'Channel_Range_By_Amp must be a cell with 2 columns: Amp, channels.');
Trial_Measure = unique(Trial_Measure(:)');
assert(~isempty(Trial_Measure) && all(ismember(Trial_Measure, 1:3)), 'Trial_Measure may only contain 1, 2, 3.');
assert(any(strcmpi(Figure_Layout, {'measure','amp','all'})), 'Figure_Layout must be ''measure'', ''amp'' or ''all''.');
assert(any(strcmpi(YLim_Mode, {'data','all'})), 'YLim_Mode must be ''data'' or ''all''.');
rangeAmps = cellfun(@double, Channel_Range_By_Amp(:, 1))';
scale_factor = diff(analysis_win_ms) / diff(baseline_win_ms);

%% =============================== LOAD =================================

D = loadSingle_(Single_Folder, Electrode_Type, FS_fallback);
assert(D.sim_stim == 1, 'This is not a single-pulse folder (simultaneous_stim = %d): %s', D.sim_stim, Single_Folder);
badFile = fullfile(D.folder, sprintf('%s_BadTrials_%s.mat', D.base_name, BadTrial_Tag));
savedBad = [];
if isfile(badFile)
    L = load(badFile);
    if isfield(L, 'AllBadAbsoluteTrialIDs'), savedBad = double(L.AllBadAbsoluteTrialIDs(:)); end
end

%% ======================== PER-TRIAL VALUES ============================

T_stim = []; T_amp = []; T_rel = []; T_abs = []; T_metric = []; T_maxch = []; T_base = []; T_exist = false(0, 1);
T_nch = [];
missingRange = [];
for si = 1:size(D.uniqueComb, 1)
    sc = D.uniqueComb(si, D.uniqueComb(si, :) > 0);
    if numel(sc) ~= 1, continue; end
    if ~isempty(Channels_To_Check) && ~ismember(sc, Channels_To_Check), continue; end
    for ai = 1:numel(D.Amps)
        a = D.Amps(ai);
        if a == 0, continue; end
        if ~isempty(Amps_To_Check) && ~any(abs(Amps_To_Check - a) < Amp_Tol_uA), continue; end
        ids = find(D.combClass == si & D.ampIdx == ai);
        if isempty(ids), continue; end
        k = find(abs(rangeAmps - a) < Amp_Tol_uA, 1);
        if isempty(k), missingRange(end+1) = a; continue; end %#ok<SAGROW>
        chans = unique(double(Channel_Range_By_Amp{k, 2}(:)'));
        chans = chans(chans >= 1 & chans <= numel(D.map));
        nT = numel(ids);  t0 = D.trig_ms(ids);  t0 = t0(:);
        corr_counts = zeros(nT, numel(chans));  base_counts = zeros(nT, numel(chans));
        for c = 1:numel(chans)
            st = chanSpikes_(D, chans(c));
            if isempty(st), continue; end
            b0 = count_less_than(st, t0 + baseline_win_ms(1));  b1 = count_less_than(st, t0 + baseline_win_ms(2));
            a0 = count_less_than(st, t0 + analysis_win_ms(1));  a1 = count_less_than(st, t0 + analysis_win_ms(2));
            corr_counts(:, c) = (a1 - a0) - (b1 - b0) * scale_factor;
            base_counts(:, c) = b1 - b0;
        end
        T_stim   = [T_stim;   repmat(sc, nT, 1)];                  %#ok<AGROW>
        T_amp    = [T_amp;    repmat(a, nT, 1)];                   %#ok<AGROW>
        T_rel    = [T_rel;    (1:nT)'];                            %#ok<AGROW>
        T_abs    = [T_abs;    ids(:)];                             %#ok<AGROW>
        T_metric = [T_metric; mean(corr_counts, 2)];               %#ok<AGROW>
        T_maxch  = [T_maxch;  max(corr_counts, [], 2)];            %#ok<AGROW>
        T_base   = [T_base;   mean(base_counts, 2)];               %#ok<AGROW>
        T_exist  = [T_exist;  ismember(ids(:), savedBad)];         %#ok<AGROW>
        T_nch    = [T_nch;    repmat(numel(chans), nT, 1)];        %#ok<AGROW>
    end
end
if ~isempty(missingRange)
    error('No row in Channel_Range_By_Amp for %s uA. Add them, or leave them out of Amps_To_Check.', mat2str(unique(missingRange)));
end
assert(~isempty(T_stim), 'No single-pulse trials left. Amplitudes in this folder: %s uA', mat2str(D.Amps(:)'));
T_amp = round(T_amp * 1000) / 1000;
stims = unique(T_stim(:)');
amps  = unique(T_amp(:)');
nTot  = numel(T_stim);

%% ======================== STATS + FLAGS ===============================

use_stat = true(nTot, 1);
if Exclude_ExistingBad_FromStats, use_stat = ~T_exist; end
[~, ~, grp] = unique([T_stim, T_amp], 'rows');
nG = max(grp);
rMed = nan(nG, 1); rMad = nan(nG, 1); bMed = nan(nG, 1); bMad = nan(nG, 1);
for g = 1:nG
    s = grp == g & use_stat;
    if ~any(s), s = grp == g; end
    rMed(g) = median(T_metric(s));  rMad(g) = median(abs(T_metric(s) - rMed(g)));
    bMed(g) = median(T_base(s));    bMad(g) = median(abs(T_base(s) - bMed(g)));
end
rMad = max(rMad, respMAD_floor);  bMad = max(bMad, baseMAD_floor);
isLow     = Use_LowRule     & (T_metric < lowThreshold);
isHigh    = Use_HighRule    & (T_metric > highThreshold);
isRespMAD = Use_RespMADRule & (rMad(grp) > 0) & (abs(T_metric - rMed(grp)) > respMAD_k * rMad(grp));
isMaxCh   = Use_MaxChRule   & (T_maxch > maxChThreshold);
isBaseAbs = Use_BaseAbsRule & (T_base > baseAbsThreshold);
isBaseMAD = Use_BaseMADRule & (bMad(grp) > 0) & (T_base > bMed(grp) + baseMAD_k * bMad(grp));
anyRule = isLow | isHigh | isRespMAD | isMaxCh | isBaseAbs | isBaseMAD;
isNew   = anyRule & ~T_exist;

if isempty(Pair_Channels) && numel(stims) == 2, Pair_Channels = stims; end

%% =============================== PRINT ================================

fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - SINGLE BAD-TRIAL CHECK (v2)  -  nothing is saved\n');
fprintf('============================================================\n');
fprintf('Folder : %s\nSpikes : %s\nExp    : %s | %d trials | probe (exp file): %s\n', D.folder, D.spike_file, D.exp_file, D.n_Trials, D.probe);
fprintf('Saved bad trials: %s\n', ternary_(isfile(badFile), sprintf('%d (%s)', numel(savedBad), badFile), 'none yet'));
fprintf('Window %s ms, baseline %s ms | stim channels %s | amplitudes %s uA\n', mat2str(analysis_win_ms), mat2str(baseline_win_ms), ...
    mat2str(stims), mat2str(amps));
fprintf('Rules: LOW(<%g) %s | HIGH(>%g) %s | RESP-MAD(k=%g, MAD >= %g) %s | MAXCH(>%g) %s | BASE-ABS(>%g) %s | BASE-MAD(k=%g, MAD >= %g) %s\n', ...
    lowThreshold, onoff_(Use_LowRule), highThreshold, onoff_(Use_HighRule), respMAD_k, respMAD_floor, onoff_(Use_RespMADRule), ...
    maxChThreshold, onoff_(Use_MaxChRule), baseAbsThreshold, onoff_(Use_BaseAbsRule), baseMAD_k, baseMAD_floor, onoff_(Use_BaseMADRule));

fprintf('\n------------------------------------------------------------\n');
fprintf('1. Distribution per stim channel x amplitude (spikes per channel per trial)\n');
fprintf('------------------------------------------------------------\n');
fprintf('%-6s %-8s %4s %5s %5s | %7s %6s %7s %7s | %7s %7s | %7s %6s %7s\n', ...
    'Stim', 'Amp(uA)', 'nCh', 'N', 'Saved', 'RespMed', 'MAD', 'Min', 'Max', 'MaxMed', 'MaxMax', 'BasMed', 'MAD', 'BasMax');
for e = stims
    for a = amps
        sel = T_stim == e & T_amp == a;
        if ~any(sel), continue; end
        s2 = sel & use_stat;  if ~any(s2), s2 = sel; end
        m = T_metric(s2);
        fprintf('Ch%-4d %-8g %4d %5d %5d | %7.3g %6.3g %7.3g %7.3g | %7.3g %7.3g | %7.3g %6.3g %7.3g\n', ...
            e, a, T_nch(find(sel, 1)), sum(sel), sum(T_exist(sel)), median(m), median(abs(m - median(m))), min(m), max(m), ...
            median(T_maxch(s2)), max(T_maxch(s2)), median(T_base(s2)), median(abs(T_base(s2) - median(T_base(s2)))), max(T_base(s2)));
    end
end

fprintf('\n------------------------------------------------------------\n');
fprintf('2. Flags\n');
fprintf('------------------------------------------------------------\n');
fprintf('  LOW %d | HIGH %d | RESP-MAD %d | MAXCH %d | BASE-ABS %d | BASE-MAD %d\n', ...
    sum(isLow), sum(isHigh), sum(isRespMAD), sum(isMaxCh), sum(isBaseAbs), sum(isBaseMAD));
fprintf('  flagged %d of %d trials (%.1f%%) | NEW %d | already saved %d\n', sum(anyRule), nTot, 100 * sum(anyRule) / nTot, sum(isNew), sum(T_exist));
fprintf('\nREFERENCE (NEW flagged trials and why; not for pasting)\n');
fprintf('  StimCh, Amp, [new flagged]   %% rel trial: rule (RESPONSE / MAX CHN / BASELINE)\n');
if ~any(isNew), fprintf('  (no new flagged trials)\n'); end
for e = stims
    for a = amps
        sel = find(isNew & T_stim == e & T_amp == a);
        if isempty(sel), continue; end
        why = cell(1, numel(sel));
        for q = 1:numel(sel)
            k = sel(q);
            rt = {};
            if isLow(k),     rt{end+1} = 'LOW'; end      %#ok<SAGROW>
            if isHigh(k),    rt{end+1} = 'HIGH'; end     %#ok<SAGROW>
            if isRespMAD(k), rt{end+1} = 'RESP-MAD'; end %#ok<SAGROW>
            if isMaxCh(k),   rt{end+1} = 'MAXCH'; end    %#ok<SAGROW>
            if isBaseAbs(k), rt{end+1} = 'BASE-ABS'; end %#ok<SAGROW>
            if isBaseMAD(k), rt{end+1} = 'BASE-MAD'; end %#ok<SAGROW>
            why{q} = sprintf('%d: %s (%.2g / %.2g / %.2g)', T_rel(k), strjoin(rt, '+'), T_metric(k), T_maxch(k), T_base(k));
        end
        fprintf('  %d, %g, %s   %% %s\n', e, a, listTxt_(sort(T_rel(sel))'), strjoin(why, ' | '));
    end
end

fprintf('\n------------------------------------------------------------\n');
fprintf('3. PASTE BLOCK for LinAmp_Single_BadTrials_v1.m  (list = saved + NEW flagged; edit before saving)\n');
fprintf('------------------------------------------------------------\n');
fprintf('%%%% -------- copy from here --------\n');
fprintf('single_folder = ''%s'';\n', D.folder);
fprintf('single_bad = {\n');
fprintf('  %% StimCh  Amp(uA)  trials\n');
nRows = 0;
for e = stims
    for a = amps
        sel = T_stim == e & T_amp == a;
        if ~any(sel), continue; end
        lst = sort(T_rel(sel & (isNew | T_exist)))';
        if isempty(lst) && ~Print_All_Rows, continue; end
        fprintf('     %-8s %-8s %s;\n', sprintf('%d,', e), sprintf('%g,', a), listTxt_(lst));
        nRows = nRows + 1;
    end
end
fprintf('};\n');
fprintf('%%%% -------- copy to here --------\n');
if nRows == 0, fprintf('(no condition has bad trials - set Print_All_Rows = true to print every condition with [])\n'); end

Pred = struct('amp', {}, 'A_now', {}, 'B_now', {}, 'A_cln', {}, 'B_cln', {}, 'e_now', {}, 'e_cln', {});
if numel(Pair_Channels) == 2
    pA = Pair_Channels(1);  pB = Pair_Channels(2);
    fprintf('\n------------------------------------------------------------\n');
    fprintf('4. PREDICTION = mean Ch%d + mean Ch%d (spikes per channel per trial)\n', pA, pB);
    fprintf('   now = without saved bad | clean = also without NEW flagged | err = sqrt(SE_A^2 + SE_B^2)\n');
    fprintf('------------------------------------------------------------\n');
    fprintf('%-8s | %4s %4s | %7s %7s | %8s %7s | %8s %7s | %7s\n', 'Amp(uA)', 'nA', 'nB', 'meanA', 'meanB', 'pred now', 'err', 'pred cln', 'err', 'change');
    for a = amps
        sA = T_stim == pA & T_amp == a & ~T_exist;  sB = T_stim == pB & T_amp == a & ~T_exist;
        if ~any(sA) || ~any(sB), continue; end
        [An, seAn] = mean_se_(T_metric(sA));  [Bn, seBn] = mean_se_(T_metric(sB));
        [Ac, seAc] = mean_se_(T_metric(sA & ~isNew));  [Bc, seBc] = mean_se_(T_metric(sB & ~isNew));
        P = struct('amp', a, 'A_now', An, 'B_now', Bn, 'A_cln', Ac, 'B_cln', Bc, ...
            'e_now', sqrt(seAn^2 + seBn^2), 'e_cln', sqrt(seAc^2 + seBc^2));
        Pred(end+1) = P; %#ok<SAGROW>
        pn = An + Bn;  pc = Ac + Bc;
        if pn ~= 0 && isfinite(pc), chg = sprintf('%+.0f%%', 100 * (pc - pn) / abs(pn)); else, chg = 'n/a'; end
        fprintf('%-8g | %4d %4d | %7.3g %7.3g | %8.3g %7.2g | %8.3g %7.2g | %7s\n', a, sum(sA), sum(sB), An, Bn, pn, P.e_now, pc, P.e_cln, chg);
    end
elseif ~isempty(Pair_Channels)
    warning('Pair_Channels must be [A B] - prediction skipped.');
end

%% ============================== FIGURES ===============================

set(0, 'DefaultFigureWindowStyle', Figure_Window_Style);
C = struct('col_good', [0.20 0.45 0.80], 'col_new', [0.85 0.15 0.15], 'col_old', [0.55 0.55 0.55], ...
    'ms_kept', Marker_Size_Kept, 'ms_flag', Marker_Size_Flagged, 'fs', Label_FontSize, 'label_all', Label_All_Trials, ...
    'Use_High', Use_HighRule, 'high', highThreshold, 'Use_Low', Use_LowRule, 'low', lowThreshold, ...
    'Use_RespMAD', Use_RespMADRule, 'respK', respMAD_k, 'Use_MaxCh', Use_MaxChRule, 'maxch', maxChThreshold, ...
    'Use_BaseAbs', Use_BaseAbsRule, 'baseAbs', baseAbsThreshold, 'Use_BaseMAD', Use_BaseMADRule, 'baseK', baseMAD_k);
mName = {'RESPONSE (mean corrected count / chn)', 'MAX CHN (largest corrected count)', 'BASELINE (mean count / chn)'};
mShort = {'RESPONSE', 'MAX CHN', 'BASELINE'};
nM = numel(Trial_Measure);
keyTxt = sprintf('blue = kept, red = NEW flagged, grey x = saved bad | grey line = median, dotted = %g x MAD, orange dashed = fixed thresholds', respMAD_k);

for e = stims
    ampsE = amps(arrayfun(@(a) any(T_stim == e & T_amp == a), amps));
    switch lower(Figure_Layout)
        case 'measure', groups = num2cell(Trial_Measure);
        case 'amp',     groups = num2cell(ampsE);
        otherwise,      groups = {[]};
    end
    for gi = 1:numel(groups)
        switch lower(Figure_Layout)
            case 'measure'
                [aa, mm] = ndgrid(ampsE, groups{gi});
                fname = sprintf('Ch%d | %s', e, mShort{groups{gi}});
                ftitle = sprintf('Single Ch%d | %s | %s', e, mName{groups{gi}}, D.base_name);
            case 'amp'
                [mm, aa] = ndgrid(Trial_Measure, groups{gi});
                fname = sprintf('Ch%d | %g uA', e, groups{gi});
                ftitle = sprintf('Single Ch%d | %g uA | %s', e, groups{gi}, D.base_name);
            otherwise
                [mm, aa] = ndgrid(Trial_Measure, ampsE);
                fname = sprintf('Ch%d', e);
                ftitle = sprintf('Single Ch%d | %s', e, D.base_name);
        end
        panels = [aa(:), mm(:)];
        nP = size(panels, 1);
        nPages = ceil(nP / Max_Panels_Per_Figure);
        for pg = 1:nPages
            pIdx = (pg-1)*Max_Panels_Per_Figure + 1 : min(pg*Max_Panels_Per_Figure, nP);
            nHere = numel(pIdx);
            if ~ischar(Panel_Cols)
                nCol = min(max(1, round(Panel_Cols)), nHere);
            elseif strcmpi(Figure_Layout, 'all')
                nCol = min(numel(Trial_Measure), nHere);
            else
                nCol = ceil(sqrt(nHere));
            end
            nRow = ceil(nHere / nCol);
            pgTxt = '';
            if nPages > 1, pgTxt = sprintf(' (%d/%d)', pg, nPages); end
            fig = figure('Color', 'w', 'Name', [fname pgTxt], 'NumberTitle', 'off');
            tl = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
            for q = 1:nHere
                a = panels(pIdx(q), 1);  m = panels(pIdx(q), 2);
                sel = T_stim == e & T_amp == a;
                g = grp(find(sel, 1));
                ax = nexttile(tl);  hold(ax, 'on');
                y = pickMeasure_(m, T_metric(sel), T_maxch(sel), T_base(sel));
                hS = plotTrials_(ax, T_rel(sel), y, T_exist(sel), isNew(sel), C);
                addRuleLines_(ax, m, rMed(g), rMad(g), bMed(g), bMad(g), C);
                nx = max(T_rel(sel));
                stepX = 1;  if nCol >= 3, stepX = 2; end
                set(ax, 'XTick', 1:stepX:nx, 'XGrid', 'on', 'GridAlpha', 0.12, 'FontSize', 8);
                xlim(ax, [0 nx + 1]);
                setYLim_(ax, m, y, rMed(g), rMad(g), bMed(g), bMad(g), C, YLim_Mode);
                title(ax, sprintf('Ch%d | %g uA | %s | n = %d (%d new, %d saved)', e, a, mShort{m}, ...
                    sum(sel), sum(isNew(sel)), sum(T_exist(sel))), 'FontSize', 9, 'Interpreter', 'none');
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

if Plot_Prediction && ~isempty(Pred)
    fig = figure('Color', 'w', 'Name', sprintf('Prediction Ch%d + Ch%d', Pair_Channels(1), Pair_Channels(2)), 'NumberTitle', 'off');
    ax = axes(fig);  hold(ax, 'on');
    xa = [Pred.amp];
    totN = [Pred.A_now] + [Pred.B_now];  totC = [Pred.A_cln] + [Pred.B_cln];
    h = gobjects(1, 6);
    h(1) = errorbar(ax, xa, totN, [Pred.e_now], '-o', 'Color', [0 0 0], 'MarkerFaceColor', [0 0 0], 'LineWidth', 1.8, 'MarkerSize', 7, 'CapSize', 6);
    h(2) = errorbar(ax, xa, totC, [Pred.e_cln], '--o', 'Color', [0 0 0], 'MarkerFaceColor', 'w', 'LineWidth', 1.4, 'MarkerSize', 7, 'CapSize', 6);
    h(3) = plot(ax, xa, [Pred.A_now], '-o', 'Color', [0 0.45 0.85], 'MarkerFaceColor', [0 0.45 0.85], 'LineWidth', 1.2, 'MarkerSize', 5);
    h(4) = plot(ax, xa, [Pred.A_cln], '--o', 'Color', [0 0.45 0.85], 'MarkerFaceColor', 'w', 'LineWidth', 1.0, 'MarkerSize', 5);
    h(5) = plot(ax, xa, [Pred.B_now], '-o', 'Color', [0 0.6 0.3], 'MarkerFaceColor', [0 0.6 0.3], 'LineWidth', 1.2, 'MarkerSize', 5);
    h(6) = plot(ax, xa, [Pred.B_cln], '--o', 'Color', [0 0.6 0.3], 'MarkerFaceColor', 'w', 'LineWidth', 1.0, 'MarkerSize', 5);
    for k = 1:numel(xa)
        text(ax, xa(k), totN(k) + Pred(k).e_now, sprintf(' %.2f', totN(k)), 'VerticalAlignment', 'bottom', 'FontSize', 8);
    end
    yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
    set(ax, 'XTick', xa);  xlim(ax, [min(xa) - 0.5, max(xa) + 0.5]);
    xlabel(ax, 'amplitude (uA)');  ylabel(ax, 'spikes / chn / trial');
    legend(ax, h, {sprintf('A + B (Ch%d + Ch%d), kept now', Pair_Channels(1), Pair_Channels(2)), 'A + B, w/o NEW flagged', ...
        sprintf('A = Ch%d, kept now', Pair_Channels(1)), sprintf('A = Ch%d, w/o NEW flagged', Pair_Channels(1)), ...
        sprintf('B = Ch%d, kept now', Pair_Channels(2)), sprintf('B = Ch%d, w/o NEW flagged', Pair_Channels(2))}, ...
        'Location', 'northwest', 'Box', 'off');
    title(ax, sprintf('PREDICTION Ch%d + Ch%d vs amplitude | solid = kept now, dashed/open = without NEW flagged | error = sqrt(SE_A^2 + SE_B^2)', ...
        Pair_Channels(1), Pair_Channels(2)), 'FontSize', 9, 'Interpreter', 'none');
    box(ax, 'off');  grid(ax, 'on');  ax.GridAlpha = 0.12;
end
fprintf('\nDone. Nothing was saved.\n');

%% =============================== HELPERS ==============================

function D = loadSingle_(folder, Electrode_Type, FS_fallback)
assert(isfolder(folder), 'Folder not found: %s', folder);
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe), fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true)); end
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s', folder);
assert(numel(fe) == 1, 'More than one *_exp_datafile_*.mat in %s', folder);
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
[~, fname] = fileparts(regexprep(folder, '[\\/]+$', ''));
D.folder = folder;  D.base_name = fname;  D.exp_file = fe(1).name;
D.probe = '';
if iscell(E.E_MAP) && ~isempty(E.E_MAP) && ischar(E.E_MAP{1}), D.probe = E.E_MAP{1}; end
D.sim_stim = double(E.simultaneous_stim);  D.n_Trials = double(E.n_Trials);

d = dir(fullfile(folder, '*.sp_xia_filtered.mat'));
if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
assert(~isempty(d), 'No *.sp_xia_filtered.mat in %s (run the SSD split or the filtering first).', folder);
D.spike_file = fullfile(folder, d(1).name);
vn = who('-file', D.spike_file);
if ismember('sp_clipped', vn), L = load(D.spike_file, 'sp_clipped'); raw = L.sp_clipped;
elseif ismember('sp_waveforms', vn), L = load(D.spike_file, 'sp_waveforms'); raw = L.sp_waveforms;
else, error('%s holds neither sp_clipped nor sp_waveforms.', D.spike_file);
end
D.nCh = numel(raw);  D.sp = cell(D.nCh, 1);
for ch = 1:D.nCh
    if isempty(raw{ch}), D.sp{ch} = zeros(0, 1); continue; end
    t = double(raw{ch}(:, 1));  D.sp{ch} = sort(t(isfinite(t)));
end
if ismember('fs', vn), L = load(D.spike_file, 'fs'); D.FS = double(L.fs);
elseif ismember('FS', vn), L = load(D.spike_file, 'FS'); D.FS = double(L.FS);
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

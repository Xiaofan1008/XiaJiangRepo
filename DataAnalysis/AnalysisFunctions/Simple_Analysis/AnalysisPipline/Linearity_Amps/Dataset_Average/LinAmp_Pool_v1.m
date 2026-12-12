%% ========================================================================
% LinAmp_Pool_v1.m
% RAT linearity vs AMPLITUDE | STEP 5: POOL ACROSS DATASETS (plot only) | v1
% Reads the files saved by LinAmp_Linearity_Save_Sep_v1 / v2 and averages
% across pairs. NOTHING IS SAVED (a save version comes later).
%
% UNIT = one pair (one file). Channels are not counted as n.
%
% PER FILE
%   rows of LinAmp.Table (one per Sim / Seq condition)
%   animal       : taken from the file name (text before the first '_')
%   Include      : used if present (Use_Include); older files without it -> all true
%   PE, PE_noise : taken from the Table, or recomputed from the saved per-trial
%                  counts (Results.NetAct / NetA / NetB) for older files
%   Pool_Min_Good_Trials : optional extra rule here (same for every file)
%
% SEQ ORDERS (Average_Seq_Orders)
%   true  : A->B and B->A of one pair are averaged (log2 ratio, LI, PE) so
%           each pair counts once
%   false : kept separate as 'Seq low->high' (lower channel number first)
%           and 'Seq high->low'  (single shank: channel 1 = tip, deepest)
%
% AVERAGES per amplitude x condition type (n = pairs, 95% CI = bootstrap
% across pairs):
%   ratio : geometric mean = 2^mean(log2 ratio)  (2x and 0.5x average to 1)
%   LI    : mean
%   PE    : mean, with the mean noise level
% Amplitudes with fewer than Min_Pairs_Per_Amp pairs are drawn open / faint
% and get no statistics.
%
% FIGURES
%   1. linearity ratio vs amplitude (log axis), pairs thin, mean +- CI bold
%   2. LI vs amplitude
%   3. pattern error vs amplitude (dashed = mean noise level)
%   4. paired Sim - Seq: log2(ratio Sim / ratio Seq) per pair, mean +- CI,
%      Wilcoxon signed-rank p per amplitude (exact; no toolbox needed)
%   5. actual vs predicted (range sums), each pair normalised by its largest
%      prediction; colour = amplitude, o = Sim, ^ = Seq
%   6. SPIKE COUNT vs AMPLITUDE: actual (solid) and predicted A + B (dotted)
%      per condition type, mean across pairs +- 95% CI (Count_Unit), thin
%      lines = single pairs (actual)
%   7. (optional, Plot_Count_vs_Linearity) linearity vs response size: ratio (log) against the spike count of
%      every pair x amplitude (Count_Measure), colour = amplitude, plus the
%      geometric mean ratio in N_Count_Bins quantile bins per condition type.
%      The PREDICTED count is the default x: using the actual count would
%      correlate with the ratio by construction (ratio = actual / predicted).
% ========================================================================

clear; clc;

%% ============================ USER SETTINGS ===========================

Result_Folder = '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Linearity_Amps';
Files = {
    'DX010_LinAmp_Xia_Exp1_Seq1.mat'
    'DX011_LinAmp_Xia_Exp1_Seq1_5ms.mat'
    'DX011_LinAmp_Xia_Exp1_Seq2_5ms.mat'
    'DX011_LinAmp_Xia_Exp1_Seq3.mat'
    'DX011_LinAmp_Xia_Exp1_Seq4_5ms_new.mat'
    'DX011_LinAmp_Xia_Exp1_Seq5_5ms.mat'
    'DX011_LinAmp_Xia_Exp1_Seq6_5ms.mat'
    'DX011_LinAmp_Xia_Exp1_seq7_excluded.mat'
    'DX011_LinAmp_Xia_Exp1_Seq8_Excluded.mat'
    'DX011_LinAmp_Xia_Exp1_Seq9.mat'
    'DX012_LinAmp_Xia_Exp1_Seq1_5ms.mat'
    'DX012_LinAmp_Xia_Exp1_Seq2_5ms_excluded.mat'
    'DX012_LinAmp_Xia_Exp1_Seq4_5ms.mat'
    'DX012_LinAmp_Xia_Exp1_Seq6_5ms.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim1.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim2.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim3_Excluded.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim4.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim5.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim6.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim7.mat'
    'DX013_LinAmp_Xia_Exp1_Seq_Sim8.mat'
};

Average_Seq_Orders   = true;
Use_Include          = true;    % honour each file's Include column
Pool_Min_Good_Trials = 0;       % extra rule: leave out rows with fewer good trials (Sim/Seq, A or B); 0 = off
Min_Pairs_Per_Amp    = 3;       % fewer pairs at an amplitude -> drawn open / faint, no statistics
Ratio_Axis           = 'linear';   % ratio y axis: 'log' (fold change, 0.5 and 2 equally far from 1) | 'linear' (display only; still the geometric mean)
Count_Unit    = 'per_ch';       % figure 6: 'per_ch' (net spikes / trial per range channel) | 'sum' (summed over the range)
Plot_Count_vs_Linearity = false;% figure 7 on / off
Count_Measure = 'pred_per_ch'; % x of figure 7: 'pred_per_ch' | 'pred_sum' | 'actual_per_ch' | 'actual_sum' (net spikes / trial)
N_Count_Bins  = 4;              % quantile bins per condition type for the binned mean in figure 6
N_Boot    = 2000;               % bootstrap across pairs
Boot_Seed = 1;

Figure_Window_Style = 'docked';
Amp_Tol_uA          = 1e-3;

%% =============================== LOAD =================================

rng(Boot_Seed);
assert(~isempty(Files), 'Files is empty.');
Rows = struct('animal', {}, 'file', {}, 'pair', {}, 'type', {}, 'chA', {}, 'chB', {}, 'amp', {}, 'ptd', {}, ...
    'nAct', {}, 'nA', {}, 'nB', {}, 'nCh', {}, 'actual', {}, 'pred', {}, 'ratio', {}, 'LI', {}, 'PE', {}, 'PE_noise', {}, ...
    'include', {}, 'why', {});
fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - POOLED (v1)  -  nothing is saved\n');
fprintf('============================================================\n');
fprintf('%-3s %-42s %-7s %5s %5s  %-22s %s\n', '#', 'file', 'animal', 'rows', 'used', 'amplitudes (uA)', 'note');
for fi = 1:numel(Files)
    fp = fullfile(Result_Folder, Files{fi});
    assert(isfile(fp), 'File not found: %s', fp);
    S = load(fp, 'LinAmp');  LA = S.LinAmp;  T = LA.Table;  R = LA.Results;
    vn = T.Properties.VariableNames;
    [~, fname] = fileparts(Files{fi});
    animal = char(regexp(fname, '^[^_]+', 'match', 'once'));
    note = {};
    if isfield(LA.Meta, 'animal') && ~strcmp(char(LA.Meta.animal), animal)
        note{end+1} = sprintf('Meta.animal = %s, using %s (file name)', char(LA.Meta.animal), animal);
    end
    hasInc = ismember('Include', vn);
    if ~hasInc, note{end+1} = 'no Include (all used)'; end %#ok<SAGROW>
    hasPE = ismember('PE', vn);
    if ~hasPE, note{end+1} = 'PE recomputed'; end %#ok<SAGROW>
    nUsed = 0;
    for c = 1:height(T)
        r = struct();
        r.animal = animal;  r.file = fname;  r.pair = sprintf('%s | %s', animal, fname);
        r.type = lower(char(T.Type{c}));  r.chA = T.ChA(c);  r.chB = T.ChB(c);
        r.amp = T.Amp_uA(c);  r.ptd = T.PTD_ms(c);
        r.nAct = T.nAct(c);  r.nA = T.nA(c);  r.nB = T.nB(c);  r.nCh = T.nRangeCh(c);
        r.actual = T.Actual(c);  r.pred = T.Pred(c);  r.ratio = T.Ratio(c);  r.LI = T.LI(c);
        if hasPE
            r.PE = T.PE(c);  r.PE_noise = T.PE_noise(c);
        else
            [r.PE, r.PE_noise] = peFromResults_(R(c));
        end
        r.include = true;  r.why = '';
        if hasInc && Use_Include && ~T.Include(c)
            r.include = false;  r.why = 'Include = false in file';
        end
        if r.include && Pool_Min_Good_Trials > 0 && min([r.nAct r.nA r.nB]) < Pool_Min_Good_Trials
            r.include = false;  r.why = sprintf('few trials (%d/%d/%d)', r.nAct, r.nA, r.nB);
        end
        if r.include && ~(isfinite(r.ratio) && r.ratio > 0)
            r.include = false;  r.why = sprintf('ratio %.3g (no log)', r.ratio);
        end
        nUsed = nUsed + r.include;
        Rows(end+1) = r; %#ok<SAGROW>
    end
    fprintf('%-3d %-42s %-7s %5d %5d  %-22s %s\n', fi, fname, animal, height(T), nUsed, mat2str(unique(T.Amp_uA)'), strjoin(note, ', '));
end
fprintf('Animals: %s | pairs (files): %d | rows used: %d of %d\n', strjoin(unique({Rows.animal}), ', '), numel(Files), sum([Rows.include]), numel(Rows));
if any(~[Rows.include])
    fprintf('\nRows left out:\n');
    for k = find(~[Rows.include])
        fprintf('  %-50s %-4s %s %5g uA %4g ms  %s\n', Rows(k).pair, Rows(k).type, sprintf('Ch%d-Ch%d', Rows(k).chA, Rows(k).chB), Rows(k).amp, Rows(k).ptd, Rows(k).why);
    end
end

%% ======================== CONDITION GROUPS ============================
% one value per pair x group x amplitude (Seq orders averaged if asked)

U = Rows([Rows.include]);
ptds = unique([U(strcmp({U.type}, 'seq')).ptd]);
multiPTD = numel(ptds) > 1;
for k = 1:numel(U)
    if strcmp(U(k).type, 'sim')
        U(k).group = 'Sim';
    elseif Average_Seq_Orders
        U(k).group = ternary_(multiPTD, sprintf('Seq %g ms', U(k).ptd), 'Seq');
    else
        ord = ternary_(U(k).chA < U(k).chB, 'low->high', 'high->low');
        U(k).group = ternary_(multiPTD, sprintf('Seq %s %g ms', ord, U(k).ptd), sprintf('Seq %s', ord));
    end
end
groups = unique({U.group}, 'stable');
groups = [groups(strcmp(groups, 'Sim')), sort(groups(~strcmp(groups, 'Sim')))];
pairs = unique({U.pair}, 'stable');
amps = unique(round([U.amp] / Amp_Tol_uA) * Amp_Tol_uA);
nG = numel(groups);  nP = numel(pairs);  nAm = numel(amps);

% V.(measure)(pair, amp, group)
V = struct('logr', nan(nP, nAm, nG), 'LI', nan(nP, nAm, nG), 'PE', nan(nP, nAm, nG), 'PEn', nan(nP, nAm, nG), ...
    'act', nan(nP, nAm, nG), 'pred', nan(nP, nAm, nG), 'nch', nan(nP, nAm, nG), 'nOrd', zeros(nP, nAm, nG));
for k = 1:numel(U)
    p = find(strcmp(pairs, U(k).pair));  a = find(abs(amps - U(k).amp) < Amp_Tol_uA);  g = find(strcmp(groups, U(k).group));
    n0 = V.nOrd(p, a, g);
    V.logr(p, a, g) = runMean_(V.logr(p, a, g), n0, log2(U(k).ratio));
    V.LI(p, a, g)   = runMean_(V.LI(p, a, g), n0, U(k).LI);
    V.PE(p, a, g)   = runMean_(V.PE(p, a, g), n0, U(k).PE);
    V.PEn(p, a, g)  = runMean_(V.PEn(p, a, g), n0, U(k).PE_noise);
    V.act(p, a, g)  = runMean_(V.act(p, a, g), n0, U(k).actual);
    V.pred(p, a, g) = runMean_(V.pred(p, a, g), n0, U(k).pred);
    V.nch(p, a, g)  = U(k).nCh;
    V.nOrd(p, a, g) = n0 + 1;
end
pairAnimal = cellfun(@(s) strtrim(extractBefore(s, '|')), pairs, 'UniformOutput', false);
animals = unique(pairAnimal, 'stable');

%% ======================== SUMMARY + STATISTICS ========================

Sm = struct('group', {}, 'amp', {}, 'n', {}, 'gm', {}, 'gm_CI', {}, 'LI', {}, 'LI_CI', {}, 'PE', {}, 'PE_CI', {}, 'PEn', {}, 'ok', {});
for g = 1:nG
    for a = 1:nAm
        lr = V.logr(:, a, g);  ok = isfinite(lr);  n = sum(ok);
        if n == 0, continue; end
        s = struct('group', groups{g}, 'amp', amps(a), 'n', n, 'gm', 2^mean(lr(ok)), 'gm_CI', [NaN NaN], ...
            'LI', mean(V.LI(ok, a, g)), 'LI_CI', [NaN NaN], 'PE', mean(V.PE(ok, a, g)), 'PE_CI', [NaN NaN], ...
            'PEn', mean(V.PEn(ok, a, g)), 'ok', n >= Min_Pairs_Per_Amp);
        if s.ok && N_Boot > 0
            idx = find(ok);  B = idx(randi(n, n, N_Boot));
            if n == 1, B = B(:)'; end
            s.gm_CI = 2.^prc_(mean(reshape(V.logr(B, a, g), n, N_Boot), 1), [2.5 97.5]);
            s.LI_CI = prc_(mean(reshape(V.LI(B, a, g), n, N_Boot), 1), [2.5 97.5]);
            s.PE_CI = prc_(mean(reshape(V.PE(B, a, g), n, N_Boot), 1), [2.5 97.5]);
        end
        Sm(end+1) = s; %#ok<SAGROW>
    end
end
fprintf('\n--- SUMMARY per condition type x amplitude (n = pairs; CI = bootstrap across pairs) ---\n');
fprintf('%-18s %6s %3s | %-24s | %-22s | %-20s %6s\n', 'type', 'amp', 'n', 'ratio (geo mean) [CI]', 'LI [CI]', 'PE [CI]', 'noise');
for s = Sm
    fprintf('%-18s %6g %3d | %6.2f %-17s | %6.2f %-15s | %5.2f %-14s %6.2f%s\n', s.group, s.amp, s.n, s.gm, ciTxt_(s.gm_CI), s.LI, ciTxt_(s.LI_CI), ...
        s.PE, ciTxt_(s.PE_CI), s.PEn, ternary_(s.ok, '', sprintf('   (n < %d: no CI)', Min_Pairs_Per_Amp)));
end

% paired Sim - Seq
gSim = find(strcmp(groups, 'Sim'));  gSeq = find(startsWith(groups, 'Seq'));
Dt = struct('seq', {}, 'amp', {}, 'd', {}, 'n', {}, 'mean', {}, 'CI', {}, 'p', {});
if ~isempty(gSim)
    for g2 = gSeq
        for a = 1:nAm
            d = V.logr(:, a, gSim) - V.logr(:, a, g2);  ok = isfinite(d);  n = sum(ok);
            if n == 0, continue; end
            t = struct('seq', groups{g2}, 'amp', amps(a), 'd', d, 'n', n, 'mean', mean(d(ok)), 'CI', [NaN NaN], 'p', NaN);
            if n >= Min_Pairs_Per_Amp
                idx = find(ok);  B = idx(randi(n, n, N_Boot));
                t.CI = prc_(mean(reshape(d(B), n, N_Boot), 1), [2.5 97.5]);
                t.p = signrank_exact_(d(ok));
            end
            Dt(end+1) = t; %#ok<SAGROW>
        end
    end
    fprintf('\n--- PAIRED Sim vs Seq: d = log2(ratio Sim / ratio Seq) per pair (d < 0: Sim less supralinear / more sublinear than Seq) ---\n');
    fprintf('%-18s %6s %3s | %7s %-17s | %8s | %s\n', 'compared with', 'amp', 'n', 'mean d', '[CI]', 'ratio', 'signed-rank p');
    for t = Dt
        fprintf('%-18s %6g %3d | %7.2f %-17s | %8.2f | %s\n', t.seq, t.amp, t.n, t.mean, ciTxt_(t.CI), 2^t.mean, ternary_(isnan(t.p), '-', sprintf('%.4f', t.p)));
    end
end

%% ============================== FIGURES ===============================

set(0, 'DefaultFigureWindowStyle', Figure_Window_Style);
grpCol = [0.85 0.2 0.2; 0.45 0.2 0.75; 0.9 0.5 0.0; 0 0.55 0.55; 0.4 0.4 0.4];
animMk = {'o', 's', '^', 'd', 'v', 'p', 'h', '>'};
jit = @(g) (g - (nG + 1) / 2) * 0.12;
nTxt = sprintf('%d pairs from %d animal(s): %s', nP, numel(animals), strjoin(animals, ', '));

% ---- 1-3: ratio, LI, PE vs amplitude ----
meas = {'logr', 'LI', 'PE'};
ttl  = {'Linearity ratio (geometric mean across pairs, 95% CI)', 'Linearity index LI (mean across pairs, 95% CI)', ...
        'Pattern error (mean across pairs, 95% CI; dashed = mean noise level)'};
assert(any(strcmpi(Ratio_Axis, {'log', 'linear'})), 'Ratio_Axis must be ''log'' or ''linear''.');
ylab = {sprintf('actual / predicted (%s scale)', lower(Ratio_Axis)), 'LI = (actual - pred) / (actual + pred)', 'pattern error  \Sigma|actual - pred| / \Sigma pred'};
for mi = 1:3
    fig = figure('Color', 'w', 'Name', ['Pooled | ' meas{mi}], 'NumberTitle', 'off');
    ax = axes(fig);  hold(ax, 'on');
    hL = gobjects(0);  lL = {};
    for g = 1:nG
        col = grpCol(mod(g-1, size(grpCol, 1)) + 1, :);
        Y = V.(meas{mi})(:, :, g);
        for p = 1:nP
            ok = isfinite(Y(p, :));
            if ~any(ok), continue; end
            yv = Y(p, ok);  if mi == 1, yv = 2.^yv; end
            am = find(strcmp(animals, pairAnimal{p}));
            plot(ax, amps(ok) + jit(g), yv, '-', 'Color', [col 0.25], 'LineWidth', 0.8, ...
                'Marker', animMk{mod(am-1, numel(animMk)) + 1}, 'MarkerSize', 4, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', 0.4 * col + 0.6);
        end
        sg = Sm(strcmp({Sm.group}, groups{g}));
        if isempty(sg), continue; end
        xa = [sg.amp] + jit(g);  okA = [sg.ok];
        switch mi
            case 1, ym = [sg.gm];  ci = reshape([sg.gm_CI], 2, []);
            case 2, ym = [sg.LI];  ci = reshape([sg.LI_CI], 2, []);
            otherwise, ym = [sg.PE];  ci = reshape([sg.PE_CI], 2, []);
        end
        hL(end+1) = errorbar(ax, xa(okA), ym(okA), ym(okA) - ci(1, okA), ci(2, okA) - ym(okA), '-o', 'Color', col, ...
            'MarkerFaceColor', col, 'LineWidth', 2.2, 'MarkerSize', 8, 'CapSize', 6); %#ok<SAGROW>
        lL{end+1} = groups{g}; %#ok<SAGROW>
        if any(~okA), plot(ax, xa(~okA), ym(~okA), 'o', 'Color', col, 'MarkerSize', 8, 'LineWidth', 1.5); end
        if mi == 3
            pn = [sg.PEn];
            hL(end+1) = plot(ax, xa(okA), pn(okA), '--', 'Color', 0.55 * col, 'LineWidth', 1.5); %#ok<SAGROW>
            lL{end+1} = [groups{g} ' noise level']; %#ok<SAGROW>
        end
        for q = 1:numel(sg)
            yTop = ternary_(isfinite(ci(2, q)), ci(2, q), ym(q));
            text(ax, xa(q), yTop, sprintf('n=%d', sg(q).n), 'Color', col, 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
    end
    switch mi
        case 1
            set(ax, 'YScale', lower(Ratio_Axis));  yline(ax, 1, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
            if strcmpi(Ratio_Axis, 'log'), set(ax, 'YTick', [0.125 0.25 0.5 0.75 1 1.5 2 4 8]); end
        case 2
            yline(ax, 0, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
        otherwise
            yline(ax, 0, '-', 'Color', [0.6 0.6 0.6]);
    end
    set(ax, 'XTick', amps);  xlim(ax, [min(amps) - 0.6, max(amps) + 0.6]);
    xlabel(ax, 'amplitude (uA)');  ylabel(ax, ylab{mi});
    title(ax, {ttl{mi}, sprintf('%s | thin = single pairs (marker = animal) | open = n < %d', nTxt, Min_Pairs_Per_Amp)}, 'FontSize', 9, 'Interpreter', 'tex');
    legend(ax, hL, lL, 'Location', 'best', 'Box', 'off');
    grid(ax, 'on');  ax.GridAlpha = 0.12;  box(ax, 'off');
end

% ---- 4: paired Sim - Seq ----
if ~isempty(Dt)
    fig = figure('Color', 'w', 'Name', 'Pooled | Sim - Seq', 'NumberTitle', 'off');
    ax = axes(fig);  hold(ax, 'on');
    seqNames = unique({Dt.seq}, 'stable');  hL = gobjects(0);  lL = {};
    for si = 1:numel(seqNames)
        col = grpCol(mod(find(strcmp(groups, seqNames{si})) - 1, size(grpCol, 1)) + 1, :);
        off = (si - (numel(seqNames) + 1) / 2) * 0.25;
        dd = Dt(strcmp({Dt.seq}, seqNames{si}));
        for t = dd
            ok = find(isfinite(t.d));
            for p = ok(:)'
                am = find(strcmp(animals, pairAnimal{p}));
                plot(ax, t.amp + off + (rand - 0.5) * 0.12, t.d(p), animMk{mod(am-1, numel(animMk)) + 1}, 'Color', 0.4 * col + 0.6, 'MarkerSize', 5);
            end
        end
        okA = arrayfun(@(t) t.n >= Min_Pairs_Per_Amp, dd);
        xa = [dd.amp] + off;  ym = [dd.mean];  ci = reshape([dd.CI], 2, []);
        hL(end+1) = errorbar(ax, xa(okA), ym(okA), ym(okA) - ci(1, okA), ci(2, okA) - ym(okA), 'o', 'Color', col, ...
            'MarkerFaceColor', col, 'LineWidth', 2, 'MarkerSize', 8, 'CapSize', 6); %#ok<SAGROW>
        lL{end+1} = sprintf('Sim vs %s', seqNames{si}); %#ok<SAGROW>
        for q = find(okA)
            text(ax, xa(q), ci(2, q), sprintf('n=%d\np=%.3g', dd(q).n, dd(q).p), 'Color', col, 'FontSize', 7, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
    end
    yline(ax, 0, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
    set(ax, 'XTick', amps);  xlim(ax, [min(amps) - 0.6, max(amps) + 0.6]);
    xlabel(ax, 'amplitude (uA)');  ylabel(ax, 'log_2(ratio Sim / ratio Seq)');
    title(ax, {'Paired Sim vs Seq per pair (mean +- 95% CI; Wilcoxon signed-rank p)', ...
        sprintf('< 0: Sim less supralinear / more sublinear than Seq | %s', nTxt)}, 'FontSize', 9);
    legend(ax, hL, lL, 'Location', 'best', 'Box', 'off');
    grid(ax, 'on');  ax.GridAlpha = 0.12;  box(ax, 'off');
end

% ---- 5: normalised actual vs predicted ----
fig = figure('Color', 'w', 'Name', 'Pooled | actual vs predicted', 'NumberTitle', 'off');
ax = axes(fig);  hold(ax, 'on');
ampCol = parula(nAm + 1);  ampCol = ampCol(1:nAm, :);
gMk = {'o', '^', 's', 'd', 'v'};
for p = 1:nP
    pr = V.pred(p, :, :);  nrm = max(pr(:), [], 'omitnan');
    if ~(isfinite(nrm) && nrm > 0), continue; end
    for g = 1:nG
        for a = 1:nAm
            if ~isfinite(V.pred(p, a, g)), continue; end
            scatter(ax, V.pred(p, a, g) / nrm, V.act(p, a, g) / nrm, 45, ampCol(a, :), 'filled', 'Marker', gMk{mod(g-1, numel(gMk)) + 1}, ...
                'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.8);
        end
    end
end
lim = [min([0, ax.XLim(1), ax.YLim(1)]), max([1.05, ax.XLim(2), ax.YLim(2)])];
plot(ax, lim, lim, 'k--');  xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
hL = gobjects(0);  lL = {};
for g = 1:nG, hL(end+1) = plot(ax, NaN, NaN, gMk{mod(g-1, numel(gMk)) + 1}, 'Color', 'k'); lL{end+1} = groups{g}; end %#ok<SAGROW>
for a = 1:nAm, hL(end+1) = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', ampCol(a, :), 'MarkerEdgeColor', ampCol(a, :)); lL{end+1} = sprintf('%g uA', amps(a)); end %#ok<SAGROW>
legend(ax, hL, lL, 'Location', 'eastoutside', 'Box', 'off');
xlabel(ax, 'predicted A + B (range sum, / largest prediction of the pair)');
ylabel(ax, 'actual (range sum, / largest prediction of the pair)');
title(ax, {'Actual vs predicted, every pair x amplitude (dashed = linear)', nTxt}, 'FontSize', 9);
grid(ax, 'on');  ax.GridAlpha = 0.12;
% ---- 6: spike count vs amplitude (actual and predicted) ----
switch lower(Count_Unit)
    case 'per_ch', CA = V.act ./ V.nch;  CP = V.pred ./ V.nch;  cl = 'net spikes / trial per channel';
    case 'sum',    CA = V.act;           CP = V.pred;           cl = 'net spikes / trial (sum over the range)';
    otherwise, error('Count_Unit must be ''per_ch'' or ''sum''.');
end
fig = figure('Color', 'w', 'Name', 'Pooled | spike count vs amplitude', 'NumberTitle', 'off');
ax = axes(fig);  hold(ax, 'on');
hL = gobjects(0);  lL = {};
fprintf('\n--- SPIKE COUNT vs AMPLITUDE (%s; mean across pairs [95%% CI]) ---\n', cl);
fprintf('%-18s %6s %3s | %-24s | %-24s | %6s\n', 'type', 'amp', 'n', 'actual [CI]', 'predicted A + B [CI]', 'ratio');
for g = 1:nG
    col = grpCol(mod(g-1, size(grpCol, 1)) + 1, :);
    for p = 1:nP
        ok = isfinite(CA(p, :, g));
        if any(ok), plot(ax, amps(ok) + jit(g), CA(p, ok, g), '-', 'Color', [col 0.18], 'LineWidth', 0.7); end
    end
    mA = nan(1, nAm);  mP = mA;  ciA = nan(2, nAm);  ciP = ciA;  nn = zeros(1, nAm);
    for a = 1:nAm
        ya = CA(:, a, g);  yp = CP(:, a, g);  ok = isfinite(ya) & isfinite(yp);  n = sum(ok);  nn(a) = n;
        if n == 0, continue; end
        mA(a) = mean(ya(ok));  mP(a) = mean(yp(ok));
        if n >= Min_Pairs_Per_Amp && N_Boot > 0
            idx = find(ok);  B = idx(randi(n, n, N_Boot));
            ciA(:, a) = prc_(mean(reshape(ya(B), n, N_Boot), 1), [2.5 97.5])';
            ciP(:, a) = prc_(mean(reshape(yp(B), n, N_Boot), 1), [2.5 97.5])';
        end
        fprintf('%-18s %6g %3d | %7.3f %-16s | %7.3f %-16s | %6.2f\n', groups{g}, amps(a), n, mA(a), ciTxt_(ciA(:, a)'), mP(a), ciTxt_(ciP(:, a)'), mA(a) / mP(a));
    end
    okA = nn >= Min_Pairs_Per_Amp;  xa = amps + jit(g);
    hL(end+1) = errorbar(ax, xa(okA), mA(okA), mA(okA) - ciA(1, okA), ciA(2, okA) - mA(okA), '-o', 'Color', col, ...
        'MarkerFaceColor', col, 'LineWidth', 2.2, 'MarkerSize', 7, 'CapSize', 5); %#ok<SAGROW>
    hL(end+1) = errorbar(ax, xa(okA), mP(okA), mP(okA) - ciP(1, okA), ciP(2, okA) - mP(okA), ':s', 'Color', 0.55 * col, ...
        'MarkerFaceColor', 0.55 * col, 'LineWidth', 2, 'MarkerSize', 7, 'CapSize', 5); %#ok<SAGROW>
    lL = [lL, {[groups{g} ' actual'], [groups{g} ' predicted A + B']}]; %#ok<AGROW>
    if any(~okA & nn > 0)
        q = ~okA & nn > 0;
        plot(ax, xa(q), mA(q), 'o', 'Color', col, 'MarkerSize', 7);  plot(ax, xa(q), mP(q), 's', 'Color', 0.55 * col, 'MarkerSize', 7);
    end
    for a = find(nn > 0)
        text(ax, xa(a), max([mA(a), mP(a), ciA(2, a), ciP(2, a)], [], 'omitnan'), sprintf('n=%d', nn(a)), 'Color', col, 'FontSize', 7, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
set(ax, 'XTick', amps);  xlim(ax, [min(amps) - 0.6, max(amps) + 0.6]);
xlabel(ax, 'amplitude (uA)');  ylabel(ax, cl);
title(ax, {'Spike count vs amplitude: actual (solid) and predicted A + B (dotted), mean across pairs +- 95% CI', ...
    sprintf('%s | thin = single pairs (actual) | open = n < %d', nTxt, Min_Pairs_Per_Amp)}, 'FontSize', 9);
legend(ax, hL, lL, 'Location', 'northwest', 'Box', 'off');
grid(ax, 'on');  ax.GridAlpha = 0.12;  box(ax, 'off');

% ---- 7: linearity vs response size (optional) ----
if Plot_Count_vs_Linearity
switch lower(Count_Measure)
    case 'pred_per_ch',   X = V.pred ./ V.nch;  xl = 'predicted A + B, net spikes / trial per channel';
    case 'pred_sum',      X = V.pred;           xl = 'predicted A + B, net spikes / trial (range sum)';
    case 'actual_per_ch', X = V.act ./ V.nch;   xl = 'actual, net spikes / trial per channel';
    case 'actual_sum',    X = V.act;            xl = 'actual, net spikes / trial (range sum)';
    otherwise, error('Count_Measure must be pred_per_ch, pred_sum, actual_per_ch or actual_sum.');
end
fig = figure('Color', 'w', 'Name', 'Pooled | linearity vs spike count', 'NumberTitle', 'off');
ax = axes(fig);  hold(ax, 'on');
hL = gobjects(0);  lL = {};
fprintf('\n--- LINEARITY vs RESPONSE SIZE (%s; %d quantile bins per type) ---\n', Count_Measure, N_Count_Bins);
fprintf('%-18s %4s | %-21s | %3s | %6s %-17s\n', 'type', 'bin', 'count range', 'n', 'ratio', '[CI]');
for g = 1:nG
    col = grpCol(mod(g-1, size(grpCol, 1)) + 1, :);
    x = X(:, :, g);  y = V.logr(:, :, g);  aIdx = repmat(1:nAm, nP, 1);
    ok = isfinite(x) & isfinite(y) & x > 0;
    if ~any(ok(:)), continue; end
    for q = find(ok)'
        scatter(ax, x(q), 2^y(q), 40, ampCol(aIdx(q), :), 'filled', 'Marker', gMk{mod(g-1, numel(gMk)) + 1}, ...
            'MarkerEdgeColor', 0.6 * col, 'MarkerFaceAlpha', 0.75);
    end
    xv = x(ok);  yv = y(ok);
    edges = prc_(xv, linspace(0, 100, N_Count_Bins + 1));  edges(end) = edges(end) + eps(edges(end));
    bx = nan(1, N_Count_Bins);  by = bx;  bl = bx;  bh = bx;
    for b = 1:N_Count_Bins
        in = xv >= edges(b) & xv < edges(b + 1);
        if ~any(in), continue; end
        bx(b) = 2^mean(log2(xv(in)));  by(b) = 2^mean(yv(in));
        if sum(in) >= 3 && N_Boot > 0
            ib = find(in);  B = ib(randi(numel(ib), numel(ib), N_Boot));
            ci = 2.^prc_(mean(reshape(yv(B), numel(ib), N_Boot), 1), [2.5 97.5]);  bl(b) = ci(1);  bh(b) = ci(2);
        end
        fprintf('%-18s %4d | %-21s | %3d | %6.2f %-17s\n', groups{g}, b, sprintf('%.3g - %.3g', edges(b), edges(b + 1)), sum(in), by(b), ciTxt_([bl(b) bh(b)]));
    end
    okb = isfinite(bx);
    hL(end+1) = errorbar(ax, bx(okb), by(okb), by(okb) - bl(okb), bh(okb) - by(okb), '-', 'Color', col, 'LineWidth', 2.5, ...
        'Marker', gMk{mod(g-1, numel(gMk)) + 1}, 'MarkerSize', 10, 'MarkerFaceColor', col, 'CapSize', 6); %#ok<SAGROW>
    lL{end+1} = sprintf('%s (binned mean)', groups{g}); %#ok<SAGROW>
end
for a = 1:nAm, hL(end+1) = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', ampCol(a, :), 'MarkerEdgeColor', ampCol(a, :)); lL{end+1} = sprintf('%g uA', amps(a)); end %#ok<SAGROW>
set(ax, 'XScale', 'log', 'YScale', lower(Ratio_Axis));
if strcmpi(Ratio_Axis, 'log'), set(ax, 'YTick', [0.125 0.25 0.5 0.75 1 1.5 2 4 8]); end
yline(ax, 1, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
xlabel(ax, xl);  ylabel(ax, sprintf('linearity ratio (actual / predicted, %s scale)', lower(Ratio_Axis)));
title(ax, {'Linearity vs response size: every pair x amplitude (colour = amplitude) + binned geometric mean (95% CI)', nTxt}, 'FontSize', 9);
legend(ax, hL, lL, 'Location', 'eastoutside', 'Box', 'off');
grid(ax, 'on');  ax.GridAlpha = 0.12;  box(ax, 'off');
if startsWith(lower(Count_Measure), 'actual')
    fprintf('(note: x = actual count and y = actual / predicted share the actual count, so they correlate by construction)\n');
end
end

fprintf('\nDone. Nothing was saved.\n');

%% =============================== HELPERS ==============================

function [PE, PEn] = peFromResults_(r)
% pattern error + noise level from the saved per-trial counts (older files)
PE = NaN;  PEn = NaN;
need = {'range', 'act_ch', 'pred_ch', 'NetAct', 'NetA', 'NetB'};
if ~all(isfield(r, need)), return; end
rg = r.range;  ps = sum(r.pred_ch(rg));
if ~(ps > 0), return; end
PE = sum(abs(r.act_ch(rg) - r.pred_ch(rg))) / ps;
se = sqrt(var(r.NetAct(:, rg), 0, 1) / max(1, size(r.NetAct, 1)) + var(r.NetA(:, rg), 0, 1) / max(1, size(r.NetA, 1)) + ...
    var(r.NetB(:, rg), 0, 1) / max(1, size(r.NetB, 1)));
PEn = sum(sqrt(2/pi) * se) / ps;
end

function m = runMean_(m0, n0, x)
if n0 == 0 || ~isfinite(m0), m = x; else, m = (m0 * n0 + x) / (n0 + 1); end
end

function p = signrank_exact_(d)
% two-sided Wilcoxon signed-rank p (exact for n <= 20, normal approx above)
d = d(isfinite(d) & d ~= 0);  n = numel(d);
if n == 0, p = 1; return; end
[~, ~, rk] = unique(abs(d));
r = zeros(n, 1);  ad = abs(d(:));
for u = unique(rk)'
    idx = find(rk == u);  pos = sum(ad < ad(idx(1))) + (1:numel(idx));
    r(idx) = mean(pos);
end
W = sum(r(d(:) > 0));
if n <= 20
    S = dec2bin(0:2^n - 1) == '1';
    Wall = S * r;
    p = min(1, 2 * min(mean(Wall <= W + 1e-9), mean(Wall >= W - 1e-9)));
else
    mu = n * (n + 1) / 4;  sd = sqrt(n * (n + 1) * (2 * n + 1) / 24);
    z = (W - mu) / sd;  p = min(1, erfc(abs(z) / sqrt(2)));
end
end

function q = prc_(x, p)
x = sort(x(isfinite(x)));  x = x(:)';
if isempty(x), q = nan(size(p)); return; end
n = numel(x);  pos = 1 + (n - 1) * p / 100;
lo = floor(pos);  hi = ceil(pos);  w = pos - lo;
q = x(lo) .* (1 - w) + x(hi) .* w;
q = reshape(q, size(p));
end

function s = ciTxt_(ci)
if all(isfinite(ci)), s = sprintf('[%.2f %.2f]', ci); else, s = ''; end
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

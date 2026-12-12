%% ========================================================================
% LinAmp_Sim_EarlyWindow_Check_v1.m
% RAT linearity vs AMPLITUDE | CHECK: is the early Sim deficit real or a detection loss?
% Works for BOTH layouts: 'sep'  = Single + Sim + Seq folders
%                         'comb' = Single + SimSeq folder (Sim and Seq in one recording)
% NOTHING IS SAVED.
%
% QUESTION
%   In some datasets Sim (PTD 0) gives fewer spikes in the first ms than
%   single A alone. Two explanations:
%   (1) fewer neurons fire          -> real, physiological interference
%   (2) neurons fire but are missed -> the larger Sim artefact lets the
%       amplifier settle more slowly, spikes ride on a distorted baseline,
%       look smaller / less spike-like and fewer cross the threshold
%
% WHAT IS SHOWN (per dataset, per amplitude)
%   Fig 1  Fine PSTH summed over Channel_Range, baseline subtracted:
%          Single A, Single B, A+B (dotted), Sim, Seq (reference).
%          Yellow band = Early_Win_ms.
%   Fig 2  Spikes in the EARLY window:
%          row 1  mean normalized waveform
%          row 2  CDF of normalized spike size (peak-to-peak / channel's
%                 median baseline spike size)
%          row 3  CDF of shape similarity (correlation with the channel's
%                 mean baseline spike; 1 = same shape)
%          Groups: Baseline (Sim recording, [-50 -5] ms), Single A, Single B,
%          Sim, Seq (first pulse only, if Early_Win_ms ends before Seq_PTD_ms;
%          A->B order if recorded, else B->A).
%   Fig 3  Summary over all datasets: Sim / stronger single and Sim / (A+B),
%          early and late windows.
%
% HOW TO READ
%   (2) detection loss : Sim early spikes are SMALLER or LESS SPIKE-LIKE than
%       Single early spikes (Sim CDF shifted right in size / left in shape),
%       and the deficit is limited to the early window.
%   (1) real reduction : Sim early spikes have the SAME size and shape as
%       Single early spikes, only fewer of them.
%   Fig 3: a deficit in every animal at a similar size points to (1); a
%   deficit mainly in one animal points to the recording.
%
% NORMALIZATION
%   Each spike is divided by the median peak-to-peak size of the baseline
%   spikes ([-50 -5] ms, all good trials) of the same channel in the SAME
%   recording, so recordings with different gain / noise can be compared.
%   Channels with < Min_Baseline_Spikes baseline spikes are left out of Fig 2.
%
% FILES
%   Spikes   : Single / Sim -> *.sp_xia_filtered.mat | Seq / SimSeq -> *.sp_xia_stitched.mat
%   Waveforms: Single / Sim -> *.sp_xia_waveforms_filtered.mat
%              Seq / SimSeq -> *.sp_xia_waveforms_stitched.mat
%              (column 1 = spike time, columns 2:end = waveform)
%   Bad trials (BadTrial_Mode = 'auto'): <folder name>_BadTrials_<BadTrial_Tag>.mat
% ========================================================================

clearvars -except SEW_cache; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

R = '/Volumes/MACData/Data/Data_Xia/';
% ---- one row per dataset ----
% 'sep' : {Single folder, Sim folder,    Seq folder, Electrode_Type, Channel_Range, 'sep'}
% 'comb': {Single folder, SimSeq folder, '',         Electrode_Type, Channel_Range, 'comb'}
Datasets = {
    [R 'DX013/Xia_Exp1_Single5'], [R 'DX013/Xia_Exp1_Seq_Sim5'], '', 2, [4:16 18 25:27 31], 'comb';
};
Seq_PTD_ms   = 5;             % Seq = this PTD only (reference curve)
Amps_To_Show = [];            % [] = all, e.g. [5 10]

% ---- trials ----
BadTrial_Mode = 'auto';       % 'none' | 'auto'
BadTrial_Tag  = 'Amps';

% ---- windows (ms from the first pulse) ----
baseline_win_ms = [-50 -5];
Early_Win_ms    = [1 5];      % where the Sim deficit is; ends before Seq_PTD_ms so Seq = pulse A only
Late_Win_ms     = [6 20];

% ---- figures ----
Plot_PSTH      = true;
Plot_Waveforms = true;
Plot_Summary   = true;
PSTH_Range_ms  = [-2 20];
PSTH_Bin_ms    = 0.25;
Min_Baseline_Spikes = 30;     % per channel, for a reliable size / shape reference
Figure_Window_Style = 'docked';   % 'docked' | 'normal'

Reuse_Loaded_Data   = true;
FS_fallback         = 30000;
Condition_Tolerance = 1e-4;

%% =========================== CHECK SETTINGS ===========================

assert(size(Datasets, 2) == 6, 'Each Datasets row needs 6 entries: {Single, Sim/SimSeq, Seq, Electrode_Type, Channel_Range, Layout}.');
assert(all(ismember(lower(Datasets(:, 6)), {'sep', 'comb'})), 'Layout must be ''sep'' or ''comb''.');
assert(any(strcmp(BadTrial_Mode, {'none', 'auto'})), 'BadTrial_Mode must be ''none'' or ''auto''.');
assert(diff(Early_Win_ms) > 0 && diff(Late_Win_ms) > 0 && diff(baseline_win_ms) > 0, 'Windows must be [start end].');
tol = Condition_Tolerance;
nDS = size(Datasets, 1);
useSeqWF = Early_Win_ms(2) <= Seq_PTD_ms;
if ~useSeqWF
    fprintf('Note: Early_Win_ms ends after Seq_PTD_ms, so the Seq waveform group is skipped (second pulse inside).\n');
end

COL.base = [0.55 0.55 0.55];  COL.A = [0.00 0.45 0.74];  COL.B = [0.47 0.67 0.19];
COL.sum  = [0 0 0];           COL.sim = [0.85 0.20 0.10]; COL.seq = [0.49 0.18 0.56];

%% =============================== LOAD =================================

keyParts = {};
for k = 1:nDS
    keyParts{end+1} = sprintf('%s|%s|%s|%d|%s', Datasets{k, 1}, Datasets{k, 2}, Datasets{k, 3}, Datasets{k, 4}, lower(Datasets{k, 6})); %#ok<SAGROW>
end
cacheKey = sprintf('%s#wf%d#%s#%s#%s', strjoin(keyParts, '#'), Plot_Waveforms, BadTrial_Mode, BadTrial_Tag, mat2str(baseline_win_ms));
if Reuse_Loaded_Data && exist('SEW_cache', 'var') && isstruct(SEW_cache) && isfield(SEW_cache, 'key') && strcmp(SEW_cache.key, cacheKey)
    DS = SEW_cache.DS;
    fprintf('Reusing the data loaded in the previous run.\n');
else
    DS = cell(1, nDS);
    for k = 1:nDS
        DS{k} = loadPair_(Datasets(k, :), Plot_Waveforms, FS_fallback, BadTrial_Mode, BadTrial_Tag, baseline_win_ms, tol);
    end
    SEW_cache = struct('key', cacheKey, 'DS', {DS});
end

%% ============================== ANALYSE ===============================

edges = PSTH_Range_ms(1):PSTH_Bin_ms:PSTH_Range_ms(2);
ctr   = edges(1:end-1) + PSTH_Bin_ms / 2;
S = struct('label', {}, 'amp', {}, 'eMax', {}, 'eSum', {}, 'lMax', {}, 'lSum', {});

fprintf('\nSIM EARLY-WINDOW CHECK  -  nothing is saved\n');
fprintf('Net counts = spikes per trial summed over Channel_Range, baseline subtracted.\n');
fprintf('EARLY = %s ms | LATE = %s ms | Seq PTD = %g ms\n', mat2str(Early_Win_ms), mat2str(Late_Win_ms), Seq_PTD_ms);

for k = 1:nDS
    P = DS{k};
    chs = unique(double(Datasets{k, 5}(:)'));
    U = P.C;
    if isempty(U), warning('SEW:nocond', 'No conditions in %s.', P.label); continue; end
    U = U(arrayfun(@(u) strcmp(u.type, 'single') || abs(u.ptd) < tol || abs(u.ptd - Seq_PTD_ms) < tol, U));
    U = mergeOrders_(U, tol);
    for u = 1:numel(U), U(u).good = setdiff(U(u).trials, P.bad{U(u).src}); end
    isSim = strcmp({U.type}, 'sim');
    if ~any(isSim), warning('SEW:nosim', 'No Sim condition in %s.', P.label); continue; end
    pairs = unique(cell2mat(arrayfun(@(u) sort(u.stim), U(isSim)', 'UniformOutput', false)), 'rows');

    for pI = 1:size(pairs, 1)
        p = pairs(pI, :);
        amps = unique([U(isSim & arrayfun(@(u) isequal(sort(u.stim), p), U)).amp]);
        if ~isempty(Amps_To_Show), amps = amps(ismember(round(amps * 1000), round(Amps_To_Show * 1000))); end
        if isempty(amps), continue; end
        nA = numel(amps);
        lab = sprintf('%s  Ch%d+Ch%d', P.label, p(1), p(2));

        fprintf('\n=================================================================================\n');
        fprintf('%s | %s | range %s (%d ch)\n', lab, P.layout, fmtList_(chs), numel(chs));
        fprintf('A = Ch%d, B = Ch%d\n', p(1), p(2));
        fprintf('  Amp | nSim  nA  nB nSeq | EARLY:    A      B    A+B    Sim    Seq | Sim/max Sim/sum Seq/1st | LATE: Sim/max Sim/sum\n');

        if Plot_PSTH
            f1 = newFig_(sprintf('PSTH %s', lab), Figure_Window_Style);
            nc1 = min(nA, 3);  nr1 = ceil(nA / nc1);
        end
        if Plot_Waveforms
            f2 = newFig_(sprintf('Waveforms %s', lab), Figure_Window_Style);
            WFrows = {};
        end

        for ai = 1:nA
            amp = amps(ai);
            iS = findCond_(U, 'sim',    p,    amp, tol);
            iA = findCond_(U, 'single', p(1), amp, tol);
            iB = findCond_(U, 'single', p(2), amp, tol);
            iQ = findSeq_(U, p, amp, tol);           % A->B if recorded, else B->A
            cS = pick_(U, iS);  cA = pick_(U, iA);  cB = pick_(U, iB);  cQ = pick_(U, iQ);
            if isempty(cQ), c1 = [];  q1 = p(1); else, q1 = cQ.stim(1);  c1 = pick_(U, findCond_(U, 'single', q1, amp, tol)); end

            e = [winNet_(P, cA, chs, Early_Win_ms, baseline_win_ms), winNet_(P, cB, chs, Early_Win_ms, baseline_win_ms), ...
                 winNet_(P, cS, chs, Early_Win_ms, baseline_win_ms), winNet_(P, cQ, chs, Early_Win_ms, baseline_win_ms)];
            l = [winNet_(P, cA, chs, Late_Win_ms, baseline_win_ms), winNet_(P, cB, chs, Late_Win_ms, baseline_win_ms), ...
                 winNet_(P, cS, chs, Late_Win_ms, baseline_win_ms)];
            eMax = e(3) / max(e(1:2));  eSum = e(3) / (e(1) + e(2));
            qA = e(4) / winNet_(P, c1, chs, Early_Win_ms, baseline_win_ms);   % Seq early / single of its first pulse
            lMax = l(3) / max(l(1:2));  lSum = l(3) / (l(1) + l(2));
            fprintf('%5g | %4d %3d %3d %4d | %12.2f %6.2f %6.2f %6.2f %6.2f | %7.2f %7.2f %7.2f | %12.2f %7.2f\n', ...
                amp, nGood_(cS), nGood_(cA), nGood_(cB), nGood_(cQ), e(1), e(2), e(1) + e(2), e(3), e(4), eMax, eSum, qA, lMax, lSum);
            S(end+1) = struct('label', lab, 'amp', amp, 'eMax', eMax, 'eSum', eSum, 'lMax', lMax, 'lSum', lSum); %#ok<SAGROW>

            % ---- Fig 1: fine PSTH ----
            if Plot_PSTH
                figure(f1);  ax = subplot(nr1, nc1, ai);  hold(ax, 'on');
                hA = psthNet_(P, cA, chs, edges, baseline_win_ms) / PSTH_Bin_ms;
                hB = psthNet_(P, cB, chs, edges, baseline_win_ms) / PSTH_Bin_ms;
                hS = psthNet_(P, cS, chs, edges, baseline_win_ms) / PSTH_Bin_ms;
                hQ = psthNet_(P, cQ, chs, edges, baseline_win_ms) / PSTH_Bin_ms;
                yl = [min([hA hB hS hQ hA + hB 0], [], 'omitnan'), max([hA hB hS hQ hA + hB 1e-3], [], 'omitnan')];
                patch(ax, Early_Win_ms([1 2 2 1]), yl([1 1 2 2]) .* [1 1 1.05 1.05], [1 0.95 0.7], 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(ax, ctr, hA, '-', 'Color', COL.A, 'LineWidth', 1.2, 'DisplayName', sprintf('Single A (Ch%d)', p(1)));
                plot(ax, ctr, hB, '-', 'Color', COL.B, 'LineWidth', 1.2, 'DisplayName', sprintf('Single B (Ch%d)', p(2)));
                plot(ax, ctr, hA + hB, ':', 'Color', COL.sum, 'LineWidth', 1.5, 'DisplayName', 'A + B');
                plot(ax, ctr, hS, '-', 'Color', COL.sim, 'LineWidth', 1.8, 'DisplayName', 'Sim');
                if ~all(isnan(hQ)), plot(ax, ctr, hQ, '-', 'Color', COL.seq, 'LineWidth', 1.0, 'DisplayName', sprintf('Seq %g ms (Ch%d first)', Seq_PTD_ms, q1)); end
                xline(ax, 0, 'k-', 'HandleVisibility', 'off');
                xlim(ax, PSTH_Range_ms);  ylim(ax, yl .* [1 1.05]);
                xlabel(ax, 'Time from first pulse (ms)');  ylabel(ax, 'Net spikes / trial / ms (sum)');
                title(ax, {sprintf('%g uA', amp), sprintf('early: Sim/max %.2f | Sim/sum %.2f', eMax, eSum)}, 'FontWeight', 'normal');
                if ai == 1, legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 7); end
                box(ax, 'off');
            end

            % ---- Fig 2: waveforms ----
            if Plot_Waveforms
                G = struct('name', {}, 'col', {}, 'g', {});
                G(end+1) = struct('name', 'Baseline', 'col', COL.base, 'g', wfGroup_(P, cS, chs, baseline_win_ms, Min_Baseline_Spikes));
                G(end+1) = struct('name', 'Single A', 'col', COL.A,    'g', wfGroup_(P, cA, chs, Early_Win_ms, Min_Baseline_Spikes));
                G(end+1) = struct('name', 'Single B', 'col', COL.B,    'g', wfGroup_(P, cB, chs, Early_Win_ms, Min_Baseline_Spikes));
                G(end+1) = struct('name', 'Sim',      'col', COL.sim,  'g', wfGroup_(P, cS, chs, Early_Win_ms, Min_Baseline_Spikes));
                if useSeqWF
                    G(end+1) = struct('name', sprintf('Seq 1st Ch%d', q1), 'col', COL.seq, 'g', wfGroup_(P, cQ, chs, Early_Win_ms, Min_Baseline_Spikes));
                end
                WFrows{end+1} = {amp, G}; %#ok<SAGROW>
                figure(f2);
                for r = 1:3
                    ax = subplot(3, nA, (r - 1) * nA + ai);  hold(ax, 'on');
                    for gI = 1:numel(G)
                        g = G(gI).g;  if isempty(g.size), continue; end
                        nm = sprintf('%s (n=%d)', G(gI).name, numel(g.size));
                        switch r
                            case 1
                                tms = (1:size(g.wave, 2)) / g.fs * 1000;
                                plot(ax, tms, mean(g.wave, 1), '-', 'Color', G(gI).col, 'LineWidth', 1.4, 'DisplayName', nm);
                            case 2
                                [x, y] = ecdf_(g.size);  plot(ax, x, y, '-', 'Color', G(gI).col, 'LineWidth', 1.4, 'DisplayName', nm);
                            case 3
                                [x, y] = ecdf_(g.corr);  plot(ax, x, y, '-', 'Color', G(gI).col, 'LineWidth', 1.4, 'DisplayName', nm);
                        end
                    end
                    switch r
                        case 1
                            title(ax, sprintf('%g uA | spikes in %s ms', amp, mat2str(Early_Win_ms)), 'FontWeight', 'normal');
                            xlabel(ax, 'ms');  ylabel(ax, 'Normalized waveform');
                            legend(ax, 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);
                        case 2
                            xlabel(ax, 'Spike size / baseline median');  ylabel(ax, 'Cumulative fraction');  xlim(ax, [0 3]);
                        case 3
                            xlabel(ax, 'Shape similarity (r)');  ylabel(ax, 'Cumulative fraction');  xlim(ax, [0 1]);
                    end
                    box(ax, 'off');  grid(ax, 'on');
                end
            end
        end

        if Plot_Waveforms && ~isempty(WFrows)
            fprintf('\n  Waveforms in the EARLY window (median [IQR], n spikes)\n');
            fprintf('  Amp | group         | size / baseline        | shape r                | n\n');
            for w = 1:numel(WFrows)
                G = WFrows{w}{2};
                for gI = 1:numel(G)
                    g = G(gI).g;
                    if isempty(g.size)
                        fprintf('%5g | %-13s | %-22s | %-22s | %d\n', WFrows{w}{1}, G(gI).name, '-', '-', 0);
                    else
                        fprintf('%5g | %-13s | %5.2f [%4.2f %4.2f]     | %5.2f [%4.2f %4.2f]     | %d\n', WFrows{w}{1}, G(gI).name, ...
                            median(g.size), q_(g.size, 0.25), q_(g.size, 0.75), median(g.corr), q_(g.corr, 0.25), q_(g.corr, 0.75), numel(g.size));
                    end
                end
            end
            g0 = WFrows{1}{2}(1).g;
            if g0.nSkip > 0
                fprintf('  (%d range channel(s) left out: fewer than %d baseline spikes)\n', g0.nSkip, Min_Baseline_Spikes);
            end
        end
        if Plot_PSTH
            figure(f1);  sgtitle(sprintf('%s | range %s', lab, fmtList_(chs)), 'Interpreter', 'none', 'FontSize', 10);
        end
        if Plot_Waveforms
            figure(f2);  sgtitle(sprintf('%s | early-window spikes', lab), 'Interpreter', 'none', 'FontSize', 10);
        end
    end
end

%% ============================== SUMMARY ===============================

if Plot_Summary && ~isempty(S)
    f3 = newFig_('Summary Sim early deficit', Figure_Window_Style);
    labs = unique({S.label}, 'stable');
    cm = lines(numel(labs));
    ttl = {sprintf('EARLY %s ms: Sim / stronger single', mat2str(Early_Win_ms)), sprintf('LATE %s ms: Sim / stronger single', mat2str(Late_Win_ms)), ...
           sprintf('EARLY %s ms: Sim / (A+B)', mat2str(Early_Win_ms)),           sprintf('LATE %s ms: Sim / (A+B)', mat2str(Late_Win_ms))};
    fld = {'eMax', 'lMax', 'eSum', 'lSum'};
    for pI = 1:4
        ax = subplot(2, 2, pI);  hold(ax, 'on');
        for li = 1:numel(labs)
            m = strcmp({S.label}, labs{li});
            plot(ax, [S(m).amp], [S(m).(fld{pI})], 'o-', 'Color', cm(li, :), 'MarkerFaceColor', cm(li, :), 'LineWidth', 1.2, 'DisplayName', labs{li});
        end
        yline(ax, 1, 'k--', 'HandleVisibility', 'off');
        xlabel(ax, 'Amplitude (uA)');  ylabel(ax, 'Ratio');  title(ax, ttl{pI}, 'FontWeight', 'normal');
        if pI == 1, legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'none'); end
        box(ax, 'off');  grid(ax, 'on');
    end
    sgtitle('Sim early deficit across datasets (ratio < 1 for Sim / stronger single = Sim below one pulse alone)', 'FontSize', 10);
end
fprintf('\nDone.\n');


%% =========================== LOCAL FUNCTIONS ==========================

function P = loadPair_(row, doWF, FSf, badMode, badTag, bw, tol)
layout = lower(row{6});  et = row{4};
if strcmp(layout, 'comb')
    names = {'Single', 'SimSeq'};  folders = row(1:2);
else
    names = {'Single', 'Sim', 'Seq'};  folders = row(1:3);
end
keep = ~cellfun(@isempty, folders);  names = names(keep);  folders = folders(keep);
pf = regexprep(row{2}, '[\\/]+$', '');
[par, fn] = fileparts(pf);  [~, an] = fileparts(par);
P.label = sprintf('%s %s', an, fn);  P.layout = layout;  P.et = et;  P.names = names;
P.D = cell(1, numel(names));  P.W = cell(1, numel(names));  P.bad = cell(1, numel(names));  P.C = [];
for s = 1:numel(names)
    fprintf('Loading %s (%s)\n', folders{s}, names{s});
    D = loadDataset_(folders{s}, names{s}, et, FSf);
    P.D{s} = D;
    P.bad{s} = getBad_(D, badMode, badTag);
    P.C = [P.C, buildConds_(D, s, et, tol)];
    if doWF, P.W{s} = loadWF_(D, names{s}, bw, P.bad{s}); end
end
end

function W = loadWF_(D, name, bw, bad)
W = [];
if any(strcmp(name, {'Seq', 'SimSeq'}))
    pats = {'*.sp_xia_waveforms_stitched.mat', '*.sp_xia_waveforms_filtered.mat'};
else
    pats = {'*.sp_xia_waveforms_filtered.mat', '*.sp_xia_waveforms_stitched.mat'};
end
f = '';
for k = 1:numel(pats)
    d = dir(fullfile(D.folder, pats{k}));
    if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
    if ~isempty(d), f = fullfile(D.folder, d(1).name); break; end
end
if isempty(f)
    warning('SEW:nowf', 'No waveform file in %s - waveform check skipped for it.', D.folder);
    return;
end
L = load(f, 'sp_waveforms');  raw = L.sp_waveforms;
W.file = f;  W.fs = D.FS;
vn = who('-file', f);
if ismember('fs', vn), L2 = load(f, 'fs'); W.fs = double(L2.fs); end
n = numel(raw);
W.t = cell(n, 1);  W.w = cell(n, 1);
for ph = 1:n
    if isempty(raw{ph}) || size(raw{ph}, 2) < 3
        W.t{ph} = zeros(0, 1);  W.w{ph} = zeros(0, 0);  continue;
    end
    M = double(raw{ph});
    [t, o] = sort(M(:, 1));
    W.t{ph} = t;  W.w{ph} = M(o, 2:end);
end
% ---- baseline reference per raw channel (all good trials of this recording) ----
tt = D.trig_ms(setdiff(1:D.n_Trials, bad));
W.refAmp = nan(n, 1);  W.refTpl = cell(n, 1);  W.refN = zeros(n, 1);
for ph = 1:n
    idx = winIdx_(W.t{ph}, tt, bw);
    W.refN(ph) = numel(idx);
    if numel(idx) < 5, continue; end
    w = W.w{ph}(idx, :);
    W.refAmp(ph) = median(max(w, [], 2) - min(w, [], 2));
    W.refTpl{ph} = mean(w, 1);
end
end

function U = mergeOrders_(U, tol)
% Sim: both stimulation-row orders of the same pair + amplitude -> one condition (Seq orders stay separate)
drop = false(1, numel(U));
for u = 1:numel(U)
    if drop(u) || ~strcmp(U(u).type, 'sim'), continue; end
    same = find(~drop & arrayfun(@(q) strcmp(q.type, U(u).type) && q.src == U(u).src && ...
        isequal(sort(q.stim), sort(U(u).stim)) && abs(q.amp - U(u).amp) < tol && abs(q.ptd - U(u).ptd) < tol, U));
    U(u).trials = sort([U(same).trials]);  U(u).stim = sort(U(u).stim);
    drop(same(same ~= u)) = true;
end
U = U(~drop);
end

function i = findCond_(U, type, stim, amp, tol)
i = find(arrayfun(@(u) strcmp(u.type, type) && isequal(sort(u.stim), sort(stim(:)')) && abs(u.amp - amp) < tol, U), 1);
end

function i = findSeq_(U, p, amp, tol)
i = find(arrayfun(@(u) strcmp(u.type, 'seq') && isequal(u.stim, p(:)') && abs(u.amp - amp) < tol, U), 1);
if isempty(i), i = find(arrayfun(@(u) strcmp(u.type, 'seq') && isequal(u.stim, fliplr(p(:)')) && abs(u.amp - amp) < tol, U), 1); end
end

function c = pick_(U, i)
if isempty(i), c = []; else, c = U(i); end
end

function n = nGood_(c)
if isempty(c), n = 0; else, n = numel(c.good); end
end

function v = winNet_(P, c, chs, w, bw)
v = NaN;
if isempty(c) || isempty(c.good), return; end
D = P.D{c.src};  tt = D.trig_ms(c.good);  v = 0;
for ch = chs, v = v + netCount_(chanSpikes_(D, ch), tt, bw, w); end
end

function h = psthNet_(P, c, chs, edges, bw)
h = nan(1, numel(edges) - 1);
if isempty(c) || isempty(c.good), return; end
D = P.D{c.src};  tt = D.trig_ms(c.good);  n = numel(tt);  h(:) = 0;
for ch = chs
    s = chanSpikes_(D, ch);
    b = cnt_(s, tt, bw) / n / diff(bw);
    h = h + cnt_(s, tt, edges) / n - b * diff(edges);
end
end

function G = wfGroup_(P, c, chs, win, minBase)
G = struct('size', zeros(0, 1), 'corr', zeros(0, 1), 'wave', zeros(0, 0), 'fs', NaN, 'nSkip', 0);
if isempty(c) || isempty(c.good), return; end
D = P.D{c.src};  W = P.W{c.src};
if isempty(W), return; end
G.fs = W.fs;
tt = D.trig_ms(c.good);
sz = {};  cr = {};  wv = {};
for ch = chs
    if ch < 1 || ch > numel(D.map), continue; end
    ph = D.map(ch);
    if ~isfinite(ph) || ph < 1 || ph > numel(W.t), continue; end
    if W.refN(ph) < minBase || ~isfinite(W.refAmp(ph)) || W.refAmp(ph) <= 0
        G.nSkip = G.nSkip + 1;  continue;
    end
    idx = winIdx_(W.t{ph}, tt, win);
    if isempty(idx), continue; end
    w = W.w{ph}(idx, :) / W.refAmp(ph);
    tc = W.refTpl{ph} - mean(W.refTpl{ph});
    wc = w - mean(w, 2);
    r = (wc * tc') ./ (sqrt(sum(wc .^ 2, 2)) * norm(tc) + eps);
    sz{end+1} = max(w, [], 2) - min(w, [], 2); %#ok<AGROW>
    cr{end+1} = r;   %#ok<AGROW>
    wv{end+1} = w;   %#ok<AGROW>
end
if ~isempty(sz)
    G.size = vertcat(sz{:});  G.corr = vertcat(cr{:});  G.wave = vertcat(wv{:});
end
end

function idx = winIdx_(t, tt, w)
idx = zeros(0, 1);
if isempty(t) || isempty(tt), return; end
parts = cell(numel(tt), 1);
for i = 1:numel(tt)
    a = lb_(t, tt(i) + w(1));  b = lb_(t, tt(i) + w(2));
    if b > a, parts{i} = (a:b-1)'; end
end
idx = vertcat(parts{:});
if isempty(idx), idx = zeros(0, 1); end
end

function [x, y] = ecdf_(v)
v = sort(v(isfinite(v)));  n = numel(v);
x = [v(1); v];  y = [0; (1:n)' / n];
end

function v = q_(x, p)
x = sort(x(isfinite(x)));  n = numel(x);
if n == 0, v = NaN; return; end
pos = 1 + (n - 1) * p;  lo = floor(pos);  hi = ceil(pos);
v = x(lo) + (pos - lo) * (x(hi) - x(lo));
end

function fig = newFig_(name, style)
if strcmpi(style, 'docked')
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'docked');
else
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'normal', ...
        'Units', 'normalized', 'Position', [0.02 0.05 0.96 0.88]);
end
end

function D = loadDataset_(folder, srcName, Electrode_Type, FS_fallback)
assert(isfolder(folder), 'Folder not found: %s', folder);
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe)
    fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true));
end
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s', folder);
assert(numel(fe) == 1, 'More than one *_exp_datafile_*.mat in %s', folder);
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
[~, fname] = fileparts(regexprep(folder, '[\\/]+$', ''));
D.folder = folder;
D.base_name = fname;
D.exp_file = fe(1).name;
D.probe = '';
if iscell(E.E_MAP) && ~isempty(E.E_MAP) && ischar(E.E_MAP{1}), D.probe = E.E_MAP{1}; end
D.sim_stim = double(E.simultaneous_stim);
D.n_Trials = double(E.n_Trials);

if any(strcmp(srcName, {'Seq', 'SimSeq'}))
    pats = {'*.sp_xia_stitched.mat', '*.sp_xia_filtered.mat'};
else
    pats = {'*.sp_xia_filtered.mat', '*.sp_xia_stitched.mat'};
end
spike_file = '';
for k = 1:numel(pats)
    d = dir(fullfile(folder, pats{k}));
    if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
    if ~isempty(d), spike_file = fullfile(folder, d(1).name); break; end
end
assert(~isempty(spike_file), 'No spike file (%s) in %s', strjoin(pats, ' / '), folder);
if any(strcmp(srcName, {'Seq', 'SimSeq'})) && contains(spike_file, 'filtered')
    warning('LAC:nostitch', 'No stitched file in %s: using the FILTERED file (not stitched).', folder);
end
D.spike_file = spike_file;
vn = who('-file', spike_file);
if ismember('sp_clipped', vn)
    L = load(spike_file, 'sp_clipped');  raw = L.sp_clipped;
elseif ismember('sp_waveforms', vn)
    L = load(spike_file, 'sp_waveforms');  raw = L.sp_waveforms;
else
    error('%s holds neither sp_clipped nor sp_waveforms.', spike_file);
end
D.nCh = numel(raw);
D.sp = cell(D.nCh, 1);
for ch = 1:D.nCh
    if isempty(raw{ch}), D.sp{ch} = zeros(0, 1); continue; end
    t = double(raw{ch}(:, 1));  t = t(isfinite(t));
    D.sp{ch} = sort(t(:));
end
if ismember('fs', vn), L = load(spike_file, 'fs'); D.FS = double(L.fs);
elseif ismember('FS', vn), L = load(spike_file, 'FS'); D.FS = double(L.FS);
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

function C = buildConds_(D, srcIdx, Electrode_Type, tol)
C = struct('src', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'type', {}, 'trials', {}, 'dist', {}, 'good', {}, 'net', {});
for si = 1:size(D.uniqueComb, 1)
    st = D.uniqueComb(si, D.uniqueComb(si, :) > 0);
    if isempty(st), continue; end
    dist = NaN;
    if numel(st) == 2
        try, dist = ChnPairDistance(st(1), st(2), Electrode_Type); catch, end
    end
    for ai = 1:numel(D.Amps)
        if D.Amps(ai) == 0, continue; end
        for pj = 1:numel(D.PTDs_ms)
            tr = find(D.combClass == si & D.ampIdx == ai & D.ptdIdx == pj);
            if isempty(tr), continue; end
            ptd = D.PTDs_ms(pj);
            if D.sim_stim == 1, ty = 'single'; elseif abs(ptd) < tol, ty = 'sim'; else, ty = 'seq'; end
            k = numel(C) + 1;
            C(k).src = srcIdx;  C(k).stim = double(st(:)');  C(k).amp = D.Amps(ai);  C(k).ptd = ptd;
            C(k).type = ty;  C(k).trials = tr(:)';  C(k).dist = dist;  C(k).good = [];  C(k).net = [];
        end
    end
end
end

function bad = getBad_(D, mode, tag)
bad = [];
if strcmp(mode, 'none'), return; end
cands = {sprintf('%s_BadTrials_%s.mat', D.base_name, tag)};
f = '';
for k = 1:numel(cands)
    if isfile(fullfile(D.folder, cands{k})), f = fullfile(D.folder, cands{k}); break; end
end
if isempty(f), return; end
L = load(f);
if isfield(L, 'AllBadAbsoluteTrialIDs')
    bad = double(L.AllBadAbsoluteTrialIDs(:)');
else
    warning('LAC:badfile', '%s has no AllBadAbsoluteTrialIDs - no trials excluded.', f);
end
end

function s = chanSpikes_(D, ch)
s = zeros(0, 1);
if ch < 1 || ch > numel(D.map), return; end
ph = D.map(ch);
if ~isfinite(ph) || ph < 1 || ph > D.nCh, return; end
s = D.sp{ph};
end

function c = cnt_(s, tt, edges)
c = zeros(1, numel(edges) - 1);
if isempty(s), return; end
for i = 1:numel(tt)
    a = lb_(s, tt(i) + edges(1));  b = lb_(s, tt(i) + edges(end));
    if b > a, c = c + histcounts(s(a:b-1) - tt(i), edges); end
end
end

function i = lb_(s, x)
lo = 1;  hi = numel(s) + 1;
while lo < hi
    m = floor((lo + hi) / 2);
    if s(m) < x, lo = m + 1; else, hi = m; end
end
i = lo;
end

function n = netCount_(s, tt, bw, aw)
if isempty(s) || isempty(tt), n = 0; return; end
sc = diff(aw) / diff(bw);  c = 0;
for i = 1:numel(tt)
    c = c + (lb_(s, tt(i) + aw(2)) - lb_(s, tt(i) + aw(1))) - sc * (lb_(s, tt(i) + bw(2)) - lb_(s, tt(i) + bw(1)));
end
n = c / numel(tt);
end

function s = fmtList_(v)
v = sort(v(:)');
if isempty(v), s = '[]'; return; end
parts = {};  i = 1;
while i <= numel(v)
    j = i;
    while j < numel(v) && v(j+1) == v(j) + 1, j = j + 1; end
    if j == i,       parts{end+1} = sprintf('%d', v(i));          %#ok<AGROW>
    elseif j == i+1, parts{end+1} = sprintf('%d %d', v(i), v(j)); %#ok<AGROW>
    else,            parts{end+1} = sprintf('%d:%d', v(i), v(j)); %#ok<AGROW>
    end
    i = j + 1;
end
s = ['[' strjoin(parts, ' ') ']'];
end


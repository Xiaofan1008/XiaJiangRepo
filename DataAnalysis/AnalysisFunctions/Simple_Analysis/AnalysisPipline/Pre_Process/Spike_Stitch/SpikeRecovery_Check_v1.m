%% ========================================================================
% SpikeRecovery_Check_v1.m
% Check the output of SpikeRecovery_v1 (sequential stitching). Enter only
% the two FOLDERS; the files are found from the folder names:
%   Single : <single>.sp_xia_filtered.mat
%   Seq    : <seq>.sp_xia_filtered.mat (before stitching)
%            <seq>.sp_xia_stitched.mat (after stitching; holds blank_end_ms)
%   + *.trig.dat and *_exp_datafile_*.mat in each folder
%
% 1. NUMERIC CHECK (every Seq trial x every channel; printed per PTD)
%    The single trial used for each Seq trial is rebuilt exactly as in
%    SpikeRecovery_v1 (same amplitude, first stim channel matched by name,
%    cycling through the single trials within each amplitude x set x PTD).
%    COPIED    : single-trial spikes in [0, blank_end) found in the stitched trial  -> should be 100%
%    LEFTOVER  : stitched spikes in [0, blank_end) that are NOT copies            -> should be 0
%    AFTER     : filtered Seq spikes in [blank_end, After_Win_ms) still present   -> should be 100%
%    ADDED     : stitched spikes in [blank_end, After_Win_ms) not in the filtered -> should be 0
%    SIM       : Sim trials (PTD 0) identical before / after                      -> should be 0 differences
%    blank_end source: detected first spike vs the fallback (PTD + fallback ms).
%
% 2. RASTER FIGURES (as SpikeRecovery_RasterCheck_v1), per channel x amplitude x set x PTD:
%    single source | Sim | Seq stitched (orange = copied, black = original) | PSTH overlay
% NOTHING IS SAVED.
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions/'));

%% ============================ USER SETTINGS ===========================

Single_Folder  = '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single7';
Seq_Folder     = '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim7';
Electrode_Type = 2;           % 0 single shank rigid | 1 single shank flex | 2 four-shank | 3 hybrid

% ---- numeric check ----
After_Win_ms = 50;            % AFTER / ADDED checked from blank_end to this (ms after the first pulse)
Time_Tol_ms  = 1e-6;          % copied spike times are exact; this only absorbs rounding

% ---- raster figures ----
Plot_Rasters    = true;
Plot_Channels   = [];         % map positions; [] = the N_Auto_Channels channels with the largest single response
N_Auto_Channels = 3;
Plot_Amps       = [];         % [] = the largest amplitude
Plot_PTDs       = [];         % [] = the smallest PTD > 0
Plot_Sets       = [];         % sequential set numbers as printed; [] = all
Max_Figures     = 20;
ras_win   = [-10 50];         % ms
bin_ms    = 1;
smooth_ms = 2;                % Gaussian SD (ms) for the PSTH; 0 = none

%% =============================== LOAD =================================

S1 = loadDS_(Single_Folder, '.sp_xia_filtered.mat');
Q  = loadDS_(Seq_Folder,    '.sp_xia_filtered.mat');
fSt = fullfile(Q.folder, [Q.base '.sp_xia_stitched.mat']);
assert(isfile(fSt), 'Missing %s', fSt);
L = load(fSt);
assert(isfield(L, 'blank_end_ms'), '%s has no blank_end_ms - it was not made by SpikeRecovery_v1.', fSt);
spSt = L.sp_clipped;  blank_end = L.blank_end_ms;
fallback_ms = NaN;
if isfield(L, 'Stitch_params') && isfield(L.Stitch_params, 'artifact_blank_fallback_ms'), fallback_ms = L.Stitch_params.artifact_blank_fallback_ms; end
nCh = numel(Q.sp);
assert(numel(spSt) == nCh && numel(S1.sp) == nCh, 'Channel counts differ: single %d, seq filtered %d, stitched %d.', numel(S1.sp), nCh, numel(spSt));
for ch = 1:nCh, spSt{ch} = sortcol_(spSt{ch}); end

fprintf('SPIKE RECOVERY CHECK  -  nothing is saved\n');
fprintf('Single   : %s\n', S1.file);
fprintf('Seq      : %s\n', Q.file);
fprintf('Stitched : %s\n', fSt);
if isfield(L, 'Stitch_params') && isfield(L.Stitch_params, 'single_wf_file')
    fprintf('Stitched from single file: %s\n', L.Stitch_params.single_wf_file);
end
fprintf('Fallback: PTD + %g ms\n', fallback_ms);

%% ====================== REBUILD THE TRIAL PAIRING =====================

isSim = Q.ptd == 0;
[uc, ~, cls] = unique(Q.comb, 'rows', 'stable');
nSets = size(uc, 1);
pairS = nan(Q.nT, 1);
uA = unique(Q.amp);  uP = unique(Q.ptd(~isSim));
for a = 1:numel(uA)
    mA = S1.amp == uA(a);
    for s = 1:nSets
        sv = uc(s, uc(s, :) > 0);
        if isempty(sv), continue; end
        nm = Q.emap{sv(1) + 1};
        iS = find(strcmp(S1.emap(2:end), nm));
        if isempty(iS), continue; end
        sTr = find(mA & cellfun(@(x) ismember(iS, x), S1.stimCh));
        if isempty(sTr), continue; end
        for p = 1:numel(uP)
            g = find(Q.amp == uA(a) & cls == s & Q.ptd == uP(p) & ~isSim);
            for gi = 1:numel(g), pairS(g(gi)) = sTr(mod(gi - 1, numel(sTr)) + 1); end
        end
    end
end
fprintf('\nSequential sets:\n');
for s = 1:nSets
    sv = uc(s, uc(s, :) > 0);
    fprintf('  [%d] %s%s\n', s, strjoin(arrayfun(@(x) sprintf('Ch%d', x), sv, 'UniformOutput', false), '->'), ternary_(numel(sv) < 2, ' (single channel)', ''));
end

%% =========================== NUMERIC CHECK ============================

K = struct('ptd', num2cell(uP(:)'), 'nTr', 0, 'nBl', 0, 'nDet', 0, 'beList', [], 'src', 0, 'cop', 0, 'inBl', 0, 'left', 0, ...
    'aft', 0, 'aftKept', 0, 'aftAdd', 0);
nNoPair = 0;
for tr = find(~isSim(:))'
    p = find(uP == Q.ptd(tr));
    if ~isfinite(pairS(tr)), nNoPair = nNoPair + 1; continue; end
    K(p).nTr = K(p).nTr + 1;
    t0q = Q.trig(tr);  t0s = S1.trig(pairS(tr));
    for ch = 1:nCh
        be = blank_end{ch}(tr);
        if ~isfinite(be), continue; end
        K(p).nBl = K(p).nBl + 1;  K(p).beList(end+1) = be;
        if ~(isfinite(fallback_ms) && abs(be - (Q.ptd(tr) + fallback_ms)) < 1e-9), K(p).nDet = K(p).nDet + 1; end
        src = rel_(S1.sp{ch}, t0s, 0, be);
        stB = rel_(spSt{ch}, t0q, 0, be);
        K(p).src  = K(p).src + numel(src);
        K(p).cop  = K(p).cop + sum(ismembertol(src, stB, Time_Tol_ms, 'DataScale', 1));
        K(p).inBl = K(p).inBl + numel(stB);
        K(p).left = K(p).left + sum(~ismembertol(stB, src, Time_Tol_ms, 'DataScale', 1));
        fa = rel_(Q.sp{ch}, t0q, be, After_Win_ms);
        sa = rel_(spSt{ch}, t0q, be, After_Win_ms);
        K(p).aft     = K(p).aft + numel(fa);
        K(p).aftKept = K(p).aftKept + sum(ismembertol(fa, sa, Time_Tol_ms, 'DataScale', 1));
        K(p).aftAdd  = K(p).aftAdd + sum(~ismembertol(sa, fa, Time_Tol_ms, 'DataScale', 1));
    end
end
% ---- Sim trials untouched ----
nSimTr = sum(isSim);  simSp = 0;  simDiff = 0;
for tr = find(isSim(:))'
    for ch = 1:nCh
        a = rel_(Q.sp{ch}, Q.trig(tr), -50, 100);  b = rel_(spSt{ch}, Q.trig(tr), -50, 100);
        simSp = simSp + numel(a);
        simDiff = simDiff + sum(~ismembertol(a, b, Time_Tol_ms, 'DataScale', 1)) + sum(~ismembertol(b, a, Time_Tol_ms, 'DataScale', 1));
    end
end

fprintf('\n------------------------------------------------------------------------------------------------------\n');
fprintf('NUMERIC CHECK (all channels; should be: COPIED 100%%, LEFTOVER 0, AFTER kept 100%%, ADDED 0)\n');
fprintf('------------------------------------------------------------------------------------------------------\n');
fprintf('%6s | %6s | %8s | %-24s | %-20s | %8s | %-20s | %6s\n', 'PTD', 'trials', 'ch x tr', 'blank end: detected, med', 'COPIED', 'LEFTOVER', 'AFTER kept', 'ADDED');
allOK = true;
for p = 1:numel(K)
    k = K(p);
    if k.nTr == 0, continue; end
    cp = 100 * k.cop / max(1, k.src);  ak = 100 * k.aftKept / max(1, k.aft);
    ok = k.cop == k.src && k.left == 0 && k.aftKept == k.aft && k.aftAdd == 0;
    allOK = allOK && ok;
    fprintf('%6g | %6d | %8d | %5.1f%%, %6.2f ms %-8s | %7d/%-7d %5.1f%% | %8d | %7d/%-7d %5.1f%% | %6d %s\n', k.ptd, k.nTr, k.nBl, ...
        100 * k.nDet / max(1, k.nBl), median(k.beList), '', k.cop, k.src, cp, k.left, k.aftKept, k.aft, ak, k.aftAdd, ternary_(ok, 'OK', '<- CHECK'));
end
simOK = simDiff == 0;  allOK = allOK && simOK;
fprintf('Sim (PTD 0): %d trials, %d spikes compared, %d differences %s\n', nSimTr, simSp, simDiff, ternary_(simOK, 'OK', '<- CHECK'));
if nNoPair > 0, fprintf('%d Seq trial(s) had no matching single trial (not stitched).\n', nNoPair); allOK = false; end
fprintf('\nRESULT: %s\n', ternary_(allOK, 'PASS - every Seq trial got its full single-trial copy and nothing else changed', 'CHECK - see the rows marked above'));
fprintf('(detected = blank end from the first spike after the 2nd pulse; otherwise the fallback PTD + %g ms)\n', fallback_ms);

%% ============================== FIGURES ===============================

if Plot_Rasters
    d = ChnMap(Electrode_Type, nCh);  d = d(:)';
    amps = Plot_Amps;   if isempty(amps), amps = max(uA); end
    ptds = Plot_PTDs;   if isempty(ptds), ptds = min(uP); end
    sets = Plot_Sets;   if isempty(sets), sets = 1:nSets; end
    sets = sets(arrayfun(@(s) sum(uc(s, :) > 0) >= 2, sets));
    chans = Plot_Channels;
    if isempty(chans)
        r = zeros(1, numel(d));
        tS = find(S1.amp == max(amps));
        for m = 1:numel(d)
            r(m) = numel(rel_(S1.sp{d(m)}, S1.trig(tS), 2, 15)) - numel(rel_(S1.sp{d(m)}, S1.trig(tS), -50, -5)) * 13 / 45;
        end
        [~, o] = sort(r, 'descend');  chans = o(1:min(N_Auto_Channels, numel(o)));
        fprintf('\nRaster channels (largest single response at %g uA, map positions): %s\n', max(amps), mat2str(chans));
    end
    edges = ras_win(1):bin_ms:ras_win(2);  ctr = edges(1:end-1) + bin_ms / 2;
    if smooth_ms > 0
        gx = -3 * smooth_ms:bin_ms:3 * smooth_ms;  gk = exp(-0.5 * (gx / smooth_ms) .^ 2);  gk = gk / sum(gk);
    else
        gk = 1;
    end
    C = struct('single', [0.30 0.45 0.75], 'sim', [0.30 0.65 0.30], 'orig', [0.20 0.20 0.20], 'sub', [0.90 0.45 0.10]);
    nFig = 0;
    for ich = chans
        ch = d(ich);
        for amp = amps
            for s = sets
                sv = uc(s, uc(s, :) > 0);
                lab = strjoin(arrayfun(@(x) sprintf('Ch%d', x), sv, 'UniformOutput', false), '->');
                simTr = find(Q.amp == amp & isSim & arrayfun(@(t) isequal(sort(Q.comb(t, Q.comb(t, :) > 0)), sort(sv)), (1:Q.nT)'));
                for ptd = ptds
                    if nFig >= Max_Figures, break; end
                    g = find(Q.amp == amp & cls == s & Q.ptd == ptd & ~isSim);
                    sTr = pairS(g);  sTr = unique(sTr(isfinite(sTr)), 'stable');
                    if isempty(g), continue; end
                    nFig = nFig + 1;
                    figure('Color', 'w', 'Name', sprintf('map ch %d | %s | %g uA | PTD %g', ich, lab, amp, ptd), 'Position', [200 80 800 900]);
                    tl = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
                    title(tl, sprintf('map ch %d (phys %d) | %s | %g uA | PTD %g ms', ich, ch, lab, amp, ptd), 'FontSize', 12);
                    ax = nexttile(tl);  rasterRows_(ax, S1.sp{ch}, S1.trig(sTr), ras_win, [], C.single, C.single);
                    title(ax, sprintf('Single Ch%d (source, %d trials)', sv(1), numel(sTr)), 'FontSize', 10);
                    ax = nexttile(tl);  rasterRows_(ax, Q.sp{ch}, Q.trig(simTr), ras_win, [], C.sim, C.sim);
                    title(ax, sprintf('Sim (untouched, %d trials)', numel(simTr)), 'FontSize', 10);
                    ax = nexttile(tl);  rasterRows_(ax, spSt{ch}, Q.trig(g), ras_win, blank_end{ch}(g), C.orig, C.sub);
                    be = blank_end{ch}(g);  be = median(be(isfinite(be)));
                    if isfinite(be), xline(ax, be, '--', 'Color', [0.5 0.5 0.5]); end
                    xline(ax, ptd, 'k:');
                    title(ax, sprintf('Seq STITCHED (orange = copied, black = original; %d trials; dashed = median blank end)', numel(g)), 'FontSize', 10);
                    ax = nexttile(tl);  hold(ax, 'on');  box(ax, 'off');
                    hs = conv(psthCnt_(S1.sp{ch}, S1.trig(sTr), edges), gk, 'same') / max(1, numel(sTr)) / (bin_ms / 1000);
                    hm = conv(psthCnt_(Q.sp{ch}, Q.trig(simTr), edges), gk, 'same') / max(1, numel(simTr)) / (bin_ms / 1000);
                    hq = conv(psthCnt_(spSt{ch}, Q.trig(g), edges), gk, 'same') / max(1, numel(g)) / (bin_ms / 1000);
                    plot(ax, ctr, hs, 'Color', C.single, 'LineWidth', 2, 'DisplayName', 'Single (source)');
                    plot(ax, ctr, hm, 'Color', C.sim, 'LineWidth', 2, 'DisplayName', 'Sim');
                    plot(ax, ctr, hq, 'Color', C.sub, 'LineWidth', 2, 'DisplayName', 'Seq stitched');
                    xline(ax, 0, 'r--', 'HandleVisibility', 'off');  xline(ax, ptd, 'k:', 'HandleVisibility', 'off');
                    xlim(ax, ras_win);  xlabel(ax, 'time from first pulse (ms)');  ylabel(ax, 'rate (sp/s)');
                    legend(ax, 'Box', 'off', 'Location', 'northeast');
                end
            end
        end
    end
    if nFig >= Max_Figures, fprintf('Stopped at Max_Figures = %d.\n', Max_Figures); end
end
fprintf('\nDone. Nothing was saved.\n');

%% =========================== LOCAL FUNCTIONS ==========================

function D = loadDS_(folder, suffix)
folder = regexprep(folder, '[\\/]+$', '');
[~, D.base] = fileparts(folder);  D.folder = folder;
D.file = fullfile(folder, [D.base suffix]);
assert(isfile(D.file), 'Missing %s', D.file);
L = load(D.file, 'sp_clipped');  D.sp = L.sp_clipped;
for ch = 1:numel(D.sp), D.sp{ch} = sortcol_(D.sp{ch}); end
FS = 30000;
w = whos('-file', D.file);
if any(strcmp({w.name}, 'fs')), F = load(D.file, 'fs'); FS = double(F.fs); end
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));  fe = fe(~startsWith({fe.name}, '.'));
assert(numel(fe) == 1, 'Need exactly one *_exp_datafile_*.mat in %s', folder);
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
ft = dir(fullfile(folder, '*.trig.dat'));  ft = ft(~startsWith({ft.name}, '.'));
assert(~isempty(ft), 'No *.trig.dat in %s', folder);
fid = fopen(fullfile(folder, ft(1).name), 'r');  trig = fread(fid, [1 inf], 'double');  fclose(fid);
nT = double(E.n_Trials);  ns = double(E.simultaneous_stim);
D.nT = nT;  D.trig = trig(1:nT)' / FS * 1000;  D.emap = E.E_MAP;
SP = E.StimParams;
amp = cell2mat(SP(2:end, 16));  D.amp = amp(1:ns:end);  D.amp = D.amp(1:nT);
if ns > 1, ptd = cell2mat(SP(3:ns:end, 6)) / 1000;  D.ptd = ptd(1:nT); else, D.ptd = zeros(nT, 1); end
[~, idx] = ismember(SP(2:end, 1), E.E_MAP(2:end));
D.stimCh = cell(nT, 1);  D.comb = zeros(nT, ns);
for t = 1:nT
    v = idx((t - 1) * ns + (1:ns));  v = v(v > 0);
    D.stimCh{t} = v(:)';  D.comb(t, 1:numel(v)) = v(:)';
end
end

function s = sortcol_(x)
if isempty(x), s = zeros(0, 1); else, s = sort(double(x(:, 1))); end
end

function r = rel_(s, t0, a, b)
% spike times relative to t0 in [a, b)
if isempty(s) || isempty(t0), r = zeros(0, 1); return; end
r = cell(numel(t0), 1);
for i = 1:numel(t0)
    i0 = lb_(s, t0(i) + a);  i1 = lb_(s, t0(i) + b);
    r{i} = s(i0:i1-1) - t0(i);
end
r = vertcat(r{:});
if isempty(r), r = zeros(0, 1); end
end

function c = psthCnt_(s, t0, edges)
c = zeros(1, numel(edges) - 1);
for i = 1:numel(t0)
    x = rel_(s, t0(i), edges(1), edges(end));
    if ~isempty(x), c = c + histcounts(x, edges); end
end
end

function rasterRows_(ax, s, t0, win, be, colOrig, colSub)
hold(ax, 'on');  box(ax, 'off');
for i = 1:numel(t0)
    x = rel_(s, t0(i), win(1), win(2));
    if isempty(x), continue; end
    isSub = false(size(x));
    if ~isempty(be) && isfinite(be(i)), isSub = x >= 0 & x < be(i); end
    if any(~isSub), plot(ax, [x(~isSub) x(~isSub)]', repmat([i - 1; i - 0.2], 1, sum(~isSub)), 'Color', colOrig, 'LineWidth', 1.2); end
    if any(isSub),  plot(ax, [x(isSub) x(isSub)]', repmat([i - 1; i - 0.2], 1, sum(isSub)), 'Color', colSub, 'LineWidth', 1.2); end
end
xline(ax, 0, 'r--');
xlim(ax, win);  ylim(ax, [0 max(1, numel(t0))]);  ylabel(ax, 'trial');
end

function i = lb_(s, x)
lo = 1;  hi = numel(s) + 1;
while lo < hi
    m = floor((lo + hi) / 2);
    if s(m) < x, lo = m + 1; else, hi = m; end
end
i = lo;
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

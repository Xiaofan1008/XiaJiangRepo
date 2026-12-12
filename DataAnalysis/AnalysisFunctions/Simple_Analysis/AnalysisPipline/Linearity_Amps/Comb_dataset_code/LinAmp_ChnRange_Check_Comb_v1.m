%% ========================================================================
% LinAmp_ChnRange_Check_Comb_v1.m
% RAT linearity vs AMPLITUDE | STEP 1: CHOOSE THE CHANNEL RANGE PER AMPLITUDE | Comb v1
% Layout: COMBINED folder = one Single folder + one SimSeq folder (Sim and Seq
% trials in the same recording, e.g. DX013, DX019). Only PTD 0 (Sim) and
% PTD = Seq_PTD_ms (Seq, default 5 ms) are used; all other PTDs (ISI data)
% are ignored. The two Sim stimulation-row orders (A+B / B+A) are the same
% stimulation and are merged into ONE Sim condition; the Seq orders stay
% separate (A->B, B->A).
% NOTHING IS SAVED.
%
% WHAT IS SHOWN
%   1. Compare figures (Plot_AmpCompare): one figure per amplitude, every
%      channel, PSTHs of Single A, Single B, Sim and Seq overlaid, legend at
%      the top, net count of each curve in the tile title.
%   2. Overview figures (Plot_Overview): one per amplitude, rows = conditions,
%      columns = channels, colour + number = net count.
%   Channels inside Channel_Range (one range for all amplitudes) get a GREEN
%   FRAME (compare) / green box (overview).
%
% NET COUNT
%   Mean over trials of the spikes in analysis_win_ms minus the baseline
%   spikes in baseline_win_ms scaled to the window length. The window starts
%   at the FIRST pulse for every condition (Seq included).
%
% FILES
%   Spike file (auto): Seq -> *.sp_xia_stitched.mat
%                      Single / Sim -> *.sp_xia_filtered.mat
%   Bad trials (BadTrial_Mode = 'auto'): <folder name>_BadTrials_<BadTrial_Tag>.mat
%   (AllBadAbsoluteTrialIDs), e.g. Xia_Exp1_Seq1_BadTrials_Amps.mat
% ========================================================================

clearvars -except LAC_cache; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

Single_Folder = '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single8';
SimSeq_Folder = '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim8';
Seq_PTD_ms    = 5;            % amplitude analysis: Sim = PTD 0, Seq = PTD Seq_PTD_ms; all other PTDs are ignored

Electrode_Type = 2;           % 0 single shank rigid | 1 single shank flex | 2 four-shank | 3 hybrid
Channels_To_Plot = 1:64;      % channels plotted (map positions)
FS_fallback    = 30000;

% ---- responding channels: ONE range used for every amplitude (map positions) ----
Channel_Range = 1:64;          % CHOOSE with LinAmp_ChnRange_Check_Comb_v1 (responding channels, e.g. the stim shank)

% ---- amplitudes to show ----
Amps_To_Show  = [];           % [] = all, e.g. [1 5]

% ---- counting (the same windows as the linearity analysis) ----
baseline_win_ms = [-50 -5];
analysis_win_ms = [0 20];
BadTrial_Mode   = 'none';     % 'none' | 'auto'
BadTrial_Tag = 'Amps';     % bad-trial file = <folder name>_BadTrials_<Tag>.mat (e.g. 'Amps', later 'ISI')

% ---- figures ----
Plot_AmpCompare   = true;
Plot_Overview     = true;
Tiles_Per_Figure  = 64;       % channels per figure (96 = all in one figure)
nTileCols         = 8;
Channel_Order     = 'depth';  % 'depth' (superficial first) | 'number' | 'shank' (type 2/3)
xRange_ms         = [-50 60];
binMs             = 1;
curveSmooth_ms    = 2;        % display only (Gaussian SD, ms); 0 = raw bins
YLim_Min_Hz       = 20;
Tile_FontSize     = 7;
Title_Two_Lines   = true;
Show_Range_Frame  = false;    % true = green frame on the channels inside Channel_Range (stim channels are always marked in red)     % true: 'ch N' on line 1, net counts on line 2
Figure_Window_Style     = 'docked';   % 'docked' | 'normal'
Build_Figures_Invisibly = true;
Max_Figures       = 150;

Reuse_Loaded_Data   = true;
Condition_Tolerance = 1e-4;

%% =========================== CHECK SETTINGS ===========================

assert(any(strcmp(BadTrial_Mode, {'none','auto'})), 'BadTrial_Mode must be ''none'' or ''auto''.');
assert(any(strcmpi(Channel_Order, {'depth','number','shank'})), 'Channel_Order must be ''depth'', ''number'' or ''shank''.');
assert(any(strcmpi(Figure_Window_Style, {'docked','normal'})), 'Figure_Window_Style must be ''docked'' or ''normal''.');
assert(numel(baseline_win_ms) == 2 && diff(baseline_win_ms) > 0, 'baseline_win_ms must be [start end].');
assert(numel(analysis_win_ms) == 2 && diff(analysis_win_ms) > 0, 'analysis_win_ms must be [start end].');
tol = Condition_Tolerance;
rangeAll = unique(double(Channel_Range(:)'));
rangeOf = @(amp) rangeAll;

Src = struct('name', {'Single', 'SimSeq'}, 'folder', {Single_Folder, SimSeq_Folder});
Src = Src(~cellfun(@isempty, {Src.folder}));
assert(~isempty(Src), 'Set Single_Folder and/or SimSeq_Folder.');
nS = numel(Src);

%% =============================== LOAD =================================

cacheKey = sprintf('%d|', Electrode_Type);
for s = 1:nS, cacheKey = [cacheKey, sprintf('%s=%s|', Src(s).name, Src(s).folder)]; end %#ok<AGROW>
if Reuse_Loaded_Data && exist('LAC_cache', 'var') && isstruct(LAC_cache) && isfield(LAC_cache, 'key') && strcmp(LAC_cache.key, cacheKey)
    D = LAC_cache.D;  Cs = LAC_cache.Cs;
    fprintf('Reusing the data loaded in the previous run.\n');
else
    D = cell(1, nS);  Cs = cell(1, nS);
    for s = 1:nS
        D{s} = loadDataset_(Src(s).folder, Src(s).name, Electrode_Type, FS_fallback);
        Cs{s} = buildConds_(D{s}, s, Electrode_Type, tol);
    end
    LAC_cache = struct('key', cacheKey, 'D', {D}, 'Cs', {Cs});
end
nChAll = cellfun(@(d) d.nCh, D);
if numel(unique(nChAll)) > 1
    warning('LAC:nch', 'The folders have different channel counts (%s).', mat2str(nChAll));
end

chUse = unique(double(Channels_To_Plot(:)'));
chUse = chUse(chUse >= 1 & chUse <= numel(D{1}.map));
assert(~isempty(chUse), 'No valid channel in Channels_To_Plot.');
nChUse = numel(chUse);
chOrd = orderCh_(chUse, Electrode_Type, Channel_Order);

%% ======================= CONDITIONS + PAIR =============================

U = [Cs{:}];
% ---- keep single + Sim (PTD 0) + Seq (PTD = Seq_PTD_ms) only ----
U = U(arrayfun(@(u) strcmp(u.type, 'single') || abs(u.ptd) < 1e-3 || abs(u.ptd - Seq_PTD_ms) < 1e-3, U));
% ---- Sim: both stimulation-row orders are the SAME stimulation -> one condition ----
isSimU = strcmp({U.type}, 'sim');  dropU = false(1, numel(U));
for u = find(isSimU)
    if dropU(u), continue; end
    same = find(isSimU & ~dropU & arrayfun(@(q) q.src == U(u).src && isequal(sort(q.stim), sort(U(u).stim)) && abs(q.amp - U(u).amp) < tol, U));
    U(u).trials = sort([U(same).trials]);  U(u).stim = sort(U(u).stim);
    dropU(same(same ~= u)) = true;
end
U = U(~dropU);
assert(~isempty(U), 'No conditions found.');
typeRank = cellfun(@(t) find(strcmp(t, {'single','sim','seq'})), {U.type});
stimKey  = arrayfun(@(u) u.stim(1), U);
[~, o] = sortrows([[U.amp]', typeRank(:), stimKey(:)]);
U = U(o);

pairStim = [];
iSeq = find(strcmp({U.type}, 'seq'), 1);
iSim = find(strcmp({U.type}, 'sim'), 1);
if ~isempty(iSeq), pairStim = U(iSeq).stim; elseif ~isempty(iSim), pairStim = U(iSim).stim; end
pairDist = NaN;
if numel(pairStim) == 2
    try, pairDist = ChnPairDistance(pairStim(1), pairStim(2), Electrode_Type); catch, end
end

%% =============================== PRINT ================================

fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - CHANNEL RANGE CHECK (Comb v1)  -  nothing is saved\n');
fprintf('============================================================\n');
for s = 1:nS
    d = D{s};
    stimTxt = cell(1, size(d.uniqueComb, 1));
    for k = 1:size(d.uniqueComb, 1)
        stimTxt{k} = stimText_(d.uniqueComb(k, d.uniqueComb(k, :) > 0), '->');
    end
    fprintf('%-6s : %s\n         spikes: %s\n         %d trials | amps %s uA | stim %s | PTD %s ms | probe (exp file): %s\n', Src(s).name, d.folder, ...
        d.spike_file, d.n_Trials, mat2str(d.Amps(:)'), strjoin(stimTxt, ', '), mat2str(d.PTDs_ms(:)'), d.probe);
end
fprintf('Electrode_Type = %d (0 = I-Series NN rigid, 1 = FLEXIBLE I-Series NN, 2 = 4SHANK FLEXIBLE, 3 = HYBRID)\n', Electrode_Type);
if ~isempty(pairStim)
    fprintf('Pair   : A = Ch%d (first pulse), B = Ch%d | %s um apart\n', pairStim(1), pairStim(end), num2str(pairDist));
end
fprintf('Net count : spikes/trial in [%g,%g) ms minus baseline [%g,%g) ms scaled | bad trials: %s\n', ...
    analysis_win_ms, baseline_win_ms, BadTrial_Mode);
fprintf('Ranges    :');
fprintf('  %s (all amplitudes)', fmtList_(rangeAll));
fprintf('\n');

ampsAll = unique([U.amp]);
fprintf('\n--- AMPLITUDE COVERAGE (trials per condition) ---\n');
fprintf('  %7s', 'amp uA');
if ~isempty(pairStim)
    fprintf('  %12s  %12s', sprintf('Single Ch%d', pairStim(1)), sprintf('Single Ch%d', pairStim(end)));
end
fprintf('  %6s  %6s\n', 'Sim', 'Seq');
for a = ampsAll
    fprintf('  %7g', a);
    if ~isempty(pairStim)
        for pc = [pairStim(1) pairStim(end)]
            k = find(strcmp({U.type}, 'single') & abs([U.amp] - a) < tol & arrayfun(@(u) u.stim(1) == pc, U), 1);
            if isempty(k), fprintf('  %12s', '-'); else, fprintf('  %12d', numel(U(k).trials)); end
        end
    end
    for ty = {'sim', 'seq'}
        k = find(strcmp({U.type}, ty{1}) & abs([U.amp] - a) < tol);
        if isempty(k), fprintf('  %6s', '-'); else, fprintf('  %6d', sum(arrayfun(@(u) numel(u.trials), U(k)))); end
    end
    fprintf('\n');
end

%% ========================= SELECT CONDITIONS ==========================

ampSel = true(1, numel(U));
if ~isempty(Amps_To_Show), ampSel = arrayfun(@(u) any(abs(u.amp - double(Amps_To_Show(:)')) < tol), U); end
assert(any(ampSel), 'No condition matches Amps_To_Show.');
ampList = unique([U(ampSel).amp]);
nPages = ceil(nChUse / Tiles_Per_Figure);
nFigEst = (Plot_AmpCompare * nPages + Plot_Overview) * numel(ampList);
if nFigEst > Max_Figures
    error('These settings would open about %d figures (Max_Figures = %d). Narrow the selection or raise Max_Figures.', nFigEst, Max_Figures);
end

%% ======================= NET COUNT PER CHANNEL ========================

for u = find(ampSel)
    d = D{U(u).src};
    good = setdiff(U(u).trials, getBad_(d, BadTrial_Mode, BadTrial_Tag));
    U(u).good = good(:)';
    U(u).net = nan(1, nChUse);
    if isempty(U(u).good), continue; end
    tt = d.trig_ms(U(u).good);
    for ci = 1:nChUse
        U(u).net(ci) = netCount_(chanSpikes_(d, chUse(ci)), tt, baseline_win_ms, analysis_win_ms);
    end
end

fprintf('\n--- NET COUNT INSIDE vs OUTSIDE THE RANGE (spikes/trial, summed over channels | mean per channel) ---\n');
fprintf('  %-34s %7s   %-20s %-20s %s\n', 'condition', 'trials', 'inside range', 'outside range', '% inside');
for u = find(ampSel)
    x = U(u).net;  rg = rangeOf(U(u).amp);  inR = ismember(chUse, rg);
    pos = max(x, 0);  pIn = 100 * sum(pos(inR), 'omitnan') / max(sum(pos, 'omitnan'), eps);
    fprintf('  %-34s %3d/%-3d %8.2f | %7.3f   %8.2f | %7.3f   %5.1f\n', condLabel_(U(u)), numel(U(u).good), numel(U(u).trials), ...
        sum(x(inR), 'omitnan'), mean(x(inR), 'omitnan'), sum(x(~inR), 'omitnan'), mean(x(~inR), 'omitnan'), pIn);
end
fprintf('  (%% inside = share of the POSITIVE net counts that falls inside the range)\n');

%% ============================ FIGURE SETUP ============================

edgesP = xRange_ms(1):binMs:xRange_ms(2);
if edgesP(end) < xRange_ms(2), edgesP(end+1) = edgesP(end) + binMs; end
gk = 1;
if curveSmooth_ms > 0
    sdb = curveSmooth_ms / binMs;  xg = -ceil(4*sdb):ceil(4*sdb);
    gk = exp(-0.5*(xg/sdb).^2);  gk = gk / sum(gk);
end
O = struct('edges', edgesP, 'binMs', binMs, 'g', gk, 'aw', analysis_win_ms, 'yMin', YLim_Min_Hz, ...
    'nCols', nTileCols, 'font', Tile_FontSize, 'xr', xRange_ms, 'twoLines', Title_Two_Lines, ...
    'stim', pairStim, 'showRange', Show_Range_Frame);
typeCol = struct('single', [0 0 0], 'sim', [0.85 0.2 0.2], 'seq', [0.45 0.2 0.75]);
smTxt = ternary_(curveSmooth_ms > 0, sprintf(', smoothed %g ms', curveSmooth_ms), '');

%% ======================= AMPLITUDE COMPARE FIGURES ====================

if Plot_AmpCompare
    extraCol = [0.85 0.45 0; 0 0.55 0.55; 0.6 0.6 0.1; 0.3 0.3 0.3];
    for a = ampList
        ua = find(ampSel & abs([U.amp] - a) < tol & arrayfun(@(x) ~isempty(x.good), U));
        if isempty(ua), continue; end
        C = struct('d', {}, 'tt', {}, 'col', {}, 'lbl', {}, 'name', {}, 'net', {}, 'raster', {});
        nExtra = 0;  pulses = 0;
        for u = ua
            d = D{U(u).src};
            switch U(u).type
                case 'single'
                    if ~isempty(pairStim) && U(u).stim(1) == pairStim(1)
                        col = [0 0.45 0.85];  lbl = 'A';
                    elseif ~isempty(pairStim) && U(u).stim(1) == pairStim(end)
                        col = [0 0.6 0.3];    lbl = 'B';
                    else
                        nExtra = nExtra + 1;  col = extraCol(mod(nExtra-1, size(extraCol, 1)) + 1, :);
                        lbl = sprintf('Ch%d', U(u).stim(1));
                    end
                    nmTxt = sprintf('%s = Single Ch%d', lbl, U(u).stim(1));
                case 'sim'
                    col = typeCol.sim;  lbl = 'Sim';
                    nmTxt = sprintf('Sim %s', stimText_(U(u).stim, '+'));
                otherwise
                    col = typeCol.seq;  lbl = 'Seq';
                    if ~isempty(pairStim) && ~isequal(U(u).stim, pairStim)
                        col = [0.85 0.45 0];  lbl = sprintf('Seq%d>%d', U(u).stim(1), U(u).stim(end));
                    end
                    nmTxt = sprintf('%s %s (PTD %g ms)', lbl, stimText_(U(u).stim, '->'), U(u).ptd);
                    pulses = unique([pulses U(u).ptd]);
            end
            nmTxt = sprintf('%s, %d tr', nmTxt, numel(U(u).good));
            C(end+1) = struct('d', d, 'tt', d.trig_ms(U(u).good), 'col', col, 'lbl', lbl, 'name', nmTxt, ...
                'net', U(u).net, 'raster', false); %#ok<SAGROW>
        end
        rg = rangeOf(a);
        for pg = 1:nPages
            idxPg = (pg-1)*Tiles_Per_Figure + 1 : min(pg*Tiles_Per_Figure, nChUse);
            fig = newFig_(sprintf('Compare | %g uA | page %d/%d', a, pg, nPages), Figure_Window_Style, Build_Figures_Invisibly);
            [hL, axL] = drawTiles_(fig, chOrd(idxPg), chUse, rg, C, pulses, O);
            hdr = sprintf(['%g uA | page %d/%d | range: %s | PSTH %g ms bins%s | yellow = analysis window [%g,%g) ms, ' ...
                'red lines = pulses | title: net count (spikes/trial) per curve | RED tile = stim channel (A / B) | green frame = inside the range (Show_Range_Frame)'], ...
                a, pg, nPages, fmtList_(rg), binMs, smTxt, analysis_win_ms);
            annotation(fig, 'textbox', [0 0.968 1 0.03], 'String', hdr, ...
                'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 9, 'Interpreter', 'none');
            if ~isempty(hL)
                lg = legend(axL, hL, [{C.name}, {'analysis window'}], 'Orientation', 'horizontal', ...
                    'FontSize', 9, 'Interpreter', 'none', 'Box', 'off', 'AutoUpdate', 'off');
                lg.Units = 'normalized';
                lg.Position(1:2) = [max(0.01, 0.5 - lg.Position(3)/2), 0.935];
            end
            if Build_Figures_Invisibly, fig.Visible = 'on'; end
            drawnow limitrate;
        end
    end
end

%% ========================== OVERVIEW FIGURES ==========================

if Plot_Overview
    for a = ampList
        ua = find(ampSel & abs([U.amp] - a) < tol);
        if isempty(ua), continue; end
        rows = arrayfun(@(u) condShort_(U(u)), ua, 'UniformOutput', false);
        V = nan(numel(ua), numel(chOrd));
        for r = 1:numel(ua), V(r, :) = U(ua(r)).net(arrayfun(@(c) find(chUse == c, 1), chOrd)); end
        rg = rangeOf(a);
        fig = newFig_(sprintf('Overview | %g uA', a), Figure_Window_Style, Build_Figures_Invisibly);
        ax = axes('Parent', fig, 'Position', [0.14 0.10 0.78 0.80]);
        imagesc(ax, V);  hold(ax, 'on');
        av = sort(abs(V(isfinite(V))));  cmax = 1;
        if ~isempty(av), cmax = av(max(1, ceil(0.98 * numel(av)))); end
        if ~isfinite(cmax) || cmax <= 0, cmax = 1; end
        caxis(ax, [-cmax cmax]);  colormap(ax, divMap_());
        cb = colorbar(ax);  cb.Label.String = 'net count (spikes/trial)';
        if ~isempty(pairStim)
            sl = {'A', 'B'};  sch = [pairStim(1) pairStim(end)];
            for q = 1:2
                cx = find(chOrd == sch(q), 1);
                if isempty(cx), continue; end
                rectangle(ax, 'Position', [cx - 0.5, 0.5, 1, size(V, 1)], 'EdgeColor', [0.85 0 0], 'LineWidth', 2, 'LineStyle', '--');
                text(ax, cx, 0.45, ['STIM ' sl{q}], 'Color', [0.85 0 0], 'FontWeight', 'bold', 'FontSize', 8, ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
            end
        end
        inPos = find(ismember(chOrd, rg));
        if ~isempty(inPos)
            br = [1 find(diff(inPos) > 1) + 1; find(diff(inPos) > 1), numel(inPos)];
            for j = 1:size(br, 2)
                x0 = inPos(br(1, j)) - 0.5;  x1 = inPos(br(2, j)) + 0.5;
                rectangle(ax, 'Position', [x0, 0.5, x1 - x0, size(V, 1)], 'EdgeColor', [0 0.65 0.15], 'LineWidth', 2.5);
            end
        end
        if numel(chOrd) <= 48
            for r = 1:size(V, 1)
                for c = 1:size(V, 2)
                    if isfinite(V(r, c)), text(ax, c, r, sprintf('%.1f', V(r, c)), 'HorizontalAlignment', 'center', 'FontSize', 6); end
                end
            end
        end
        nx = numel(chOrd);  stepX = max(1, ceil(nx / 48));
        set(ax, 'XTick', 1:stepX:nx, 'XTickLabel', arrayfun(@num2str, chOrd(1:stepX:nx), 'UniformOutput', false), ...
            'YTick', 1:size(V, 1), 'YTickLabel', rows, 'TickLabelInterpreter', 'none', 'FontSize', 8);
        xlabel(ax, sprintf('channel (%s order)', Channel_Order));
        title(ax, sprintf('%g uA | net count per channel | green box = range %s', a, fmtList_(rg)), 'FontSize', 10, 'Interpreter', 'none');
        if Build_Figures_Invisibly, fig.Visible = 'on'; end
        drawnow limitrate;
    end
end

%% =============================== HELPERS ==============================

function [hLeg, axLeg] = drawTiles_(fig, chPg, chUse, rg, C, pulses, O)
hLeg = [];  axLeg = [];
nR = ceil(numel(chPg) / O.nCols);
mL = 0.025; mR = 0.008; mB = 0.03; mT = 0.08; gx = 0.010; gy = 0.040;
tw = (1 - mL - mR - (O.nCols-1)*gx) / O.nCols;
th = (1 - mB - mT - (nR-1)*gy) / nR;
ctr = O.edges(1:end-1) + O.binMs/2;
nm = numel(C);
nTall = sum(arrayfun(@(c) numel(c.tt) * c.raster, C));
for kk = 1:numel(chPg)
    ch = chPg(kk);  ci = find(chUse == ch, 1);
    col_ = mod(kk-1, O.nCols);  row_ = floor((kk-1) / O.nCols);
    pos = [mL + col_*(tw+gx), 1 - mT - (row_+1)*th - row_*gy, tw, 0.82*th];
    ax = axes('Parent', fig, 'Position', pos);  hold(ax, 'on');
    rateD = cell(1, nm);  S_ = cell(1, nm);  ymax = 1;
    for k = 1:nm
        S_{k} = chanSpikes_(C(k).d, ch);
        rateD{k} = conv(cnt_(S_{k}, C(k).tt, O.edges) / max(numel(C(k).tt), 1) / O.binMs * 1000, O.g, 'same');
        ymax = max([ymax; rateD{k}(:)]);
    end
    ymax = max(ymax * 1.15, O.yMin);
    hP = patch(ax, O.aw([1 2 2 1]), [0 0 ymax ymax], [1 0.85 0.2], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    if nTall > 0
        row0 = 0;
        for k = 1:nm
            if ~C(k).raster, continue; end
            X = [];  Y = [];  s = S_{k};  tt = C(k).tt;
            for i = 1:numel(tt)
                if isempty(s), break; end
                a_ = lb_(s, tt(i) + O.xr(1));  b_ = lb_(s, tt(i) + O.xr(2));
                rel = s(a_:b_-1) - tt(i);
                if isempty(rel), continue; end
                y1 = ymax*(row0+i-1+0.1)/nTall;  y2 = ymax*(row0+i-0.1)/nTall;
                X = [X, [rel(:)'; rel(:)'; nan(1, numel(rel))]]; %#ok<AGROW>
                Y = [Y, [y1 + zeros(1, numel(rel)); y2 + zeros(1, numel(rel)); nan(1, numel(rel))]]; %#ok<AGROW>
            end
            if ~isempty(X), plot(ax, X(:), Y(:), '-', 'Color', 0.35*C(k).col + 0.65, 'LineWidth', 0.5); end
            row0 = row0 + numel(tt);
        end
    end
    for tp = pulses(:)', plot(ax, [tp tp], [0 ymax], '-', 'Color', [0.85 0.3 0.3], 'LineWidth', 0.7); end
    tags = cell(1, nm);  hC = gobjects(1, nm);
    for k = 1:nm
        hC(k) = plot(ax, ctr, rateD{k}, '-', 'Color', C(k).col, 'LineWidth', 1.1);
        if isempty(C(k).lbl), tags{k} = sprintf('%+.2f', C(k).net(ci));
        else, tags{k} = sprintf('%s %+.2f', C(k).lbl, C(k).net(ci)); end
    end
    xlim(ax, O.xr);  ylim(ax, [0 ymax]);
    set(ax, 'FontSize', O.font, 'Box', 'off', 'TickLength', [0.02 0.02]);
    if row_ < nR-1, set(ax, 'XTickLabel', []); end
    inR = ismember(ch, rg) && O.showRange;
    stimLbl = '';
    if ~isempty(O.stim) && ch == O.stim(1), stimLbl = 'STIM A | '; end
    if numel(O.stim) >= 2 && ch == O.stim(end), stimLbl = 'STIM B | '; end
    if O.twoLines
        ttl = {sprintf('%sch %d', stimLbl, ch), strjoin(tags, '  ')};
    else
        ttl = sprintf('%sch %d | %s', stimLbl, ch, strjoin(tags, ' '));
    end
    tcol = [0.3 0.3 0.3];
    if inR, tcol = [0 0.5 0.1]; end
    if ~isempty(stimLbl), tcol = [0.85 0 0];  set(ax, 'Color', [1 0.92 0.92]); end
    title(ax, ttl, 'FontSize', O.font, 'Color', tcol, 'FontWeight', 'bold', 'Interpreter', 'none');
    if kk == 1, hLeg = [hC, hP];  axLeg = ax; end
    if inR
        annotation(fig, 'rectangle', [pos(1)-0.003, pos(2)-0.004, pos(3)+0.006, th+0.002], 'Color', [0 0.65 0.15], 'LineWidth', 1.8);
    end
    if ~isempty(stimLbl)
        annotation(fig, 'rectangle', [pos(1)-0.005, pos(2)-0.006, pos(3)+0.010, th+0.006], 'Color', [0.85 0 0], 'LineWidth', 2.5);
    end
end
end

function n = netCount_(s, tt, bw, aw)
if isempty(s) || isempty(tt), n = 0; return; end
sc = diff(aw) / diff(bw);  c = 0;
for i = 1:numel(tt)
    c = c + (lb_(s, tt(i) + aw(2)) - lb_(s, tt(i) + aw(1))) - sc * (lb_(s, tt(i) + bw(2)) - lb_(s, tt(i) + bw(1)));
end
n = c / numel(tt);
end

function cm = divMap_()
n = 128;  t = linspace(0, 1, n)';
lo = [0.15 0.35 0.75];  mid = [1 1 1];  hi = [0.80 0.15 0.10];
cm = [lo + (mid - lo) .* t; mid + (hi - mid) .* t(2:end)];
end

function fig = newFig_(name, style, invisible)
vis = 'on';  if invisible, vis = 'off'; end
if strcmpi(style, 'docked')
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'docked', 'Visible', vis);
else
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'normal', ...
        'Units', 'normalized', 'Position', [0.01 0.03 0.98 0.92], 'Visible', vis);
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

function s = stimText_(st, sep)
if nargin < 2 || isempty(sep), sep = '+'; end
s = strjoin(arrayfun(@(x) sprintf('Ch%d', x), st, 'UniformOutput', false), sep);
end

function s = condLabel_(cc)
switch cc.type
    case 'single', s = sprintf('Single %s | %g uA', stimText_(cc.stim), cc.amp);
    case 'sim',    s = sprintf('Sim %s | %g uA', stimText_(cc.stim, '+'), cc.amp);
    otherwise,     s = sprintf('Seq %s | %g uA | PTD %g ms', stimText_(cc.stim, '->'), cc.amp, cc.ptd);
end
end

function s = condShort_(cc)
switch cc.type
    case 'single', s = sprintf('Single %s', stimText_(cc.stim));
    case 'sim',    s = sprintf('Sim %s', stimText_(cc.stim, '+'));
    otherwise,     s = sprintf('Seq %s %gms', stimText_(cc.stim, '->'), cc.ptd);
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

function [ord, lbl] = orderCh_(ch, et, mode)
ch = sort(ch(:)');
switch lower(mode)
    case 'number'
        ord = ch;
    case 'depth'
        if et == 0 || et == 1
            ord = sort(ch, 'descend');
        else
            groups = {16:-1:1, 48:-1:33, 64:-1:49, 32:-1:17, 96:-1:65};
            ord = [];
            for gI = 1:numel(groups), ord = [ord, groups{gI}(ismember(groups{gI}, ch))]; end %#ok<AGROW>
            ord = [ord, setdiff(ch, ord, 'stable')];
        end
    otherwise
        if et == 2 || et == 3
            groups = {1:16, 33:48, 49:64, 17:32, 65:96};
            ord = [];
            for gI = 1:numel(groups), ord = [ord, groups{gI}(ismember(groups{gI}, ch))]; end %#ok<AGROW>
            ord = [ord, setdiff(ch, ord, 'stable')];
        else
            ord = ch;
        end
end
lbl = cell(1, numel(ord));
for k = 1:numel(ord), lbl{k} = shankLabel_(ord(k), et); end
end

function s = shankLabel_(ch, et)
s = '';
try
    [~, y, grp] = ChnMap2Coord(ch, et);
catch
    return;
end
if isempty(grp), return; end
if strcmp(grp, 'single_shank')
    if isfinite(y), s = sprintf('%gum', y); else, s = 'SS'; end
    return;
end
if ch <= 16, sh = 1; elseif ch <= 32, sh = 4; elseif ch <= 48, sh = 2; else, sh = 3; end
s = sprintf('S%d %gum', sh, y);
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

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

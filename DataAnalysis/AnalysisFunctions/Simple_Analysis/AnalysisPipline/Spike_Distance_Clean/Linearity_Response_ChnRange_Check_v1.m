%% ========================================================================
% Linearity_Response_ChnRange_Check_v1.m
% RAT linearity data | PROCEDURE 1, STEP 1: CHOOSE THE CHANNEL RANGE PER AMPLITUDE | v1
%
% PURPOSE
%   Look at the responses of ALL channels, one figure per condition, to decide
%   the fixed channel range per amplitude used by the response-strength
%   linearity analysis (bad-trial checks + Linearity_Dist_FixAmp).
%   NOTHING IS SAVED. No responding-channel rule, no recommendation: the range
%   is your decision from the responses.
%
%   Check all blocks of one session together (e.g. S1_100_400um + S1_500_700um):
%   run once with the Single folders in Blocks, once with the SimSeq folders.
%
% WHAT IS SHOWN
%   Tile figure (one per condition; Tiles_Per_Figure channels per figure,
%   default 96 = every channel in ONE figure, 12 x 8):
%     PSTH (B1 black, B2 blue) with the raster behind it (lighter), pulse lines
%     (red), the ANALYSIS WINDOW (yellow, the window the linearity counts use).
%     Tile title: channel, shank + um from tip, and per block the NET COUNT =
%     mean baseline-corrected spikes per trial in analysis_win_ms (baseline
%     scaled to the window length) - the number the linearity analysis uses.
%     Channels inside the range of that amplitude (Channel_Range_By_Amp) get a
%     GREEN FRAME, so you can try a range and see what it includes.
%   Overview figure (Plot_Overview, one per amplitude):
%     rows = every condition at that amplitude (all sets, PTDs, blocks),
%     columns = channels, colour = net count; the range is boxed in green.
%     Compares all distances at once.
%
% PRINTOUT
%   SET LIST (numbers for Sets_To_Show), condition table, and per condition
%   the summed / mean net count of the channels inside vs outside the range.
%
% BAD TRIALS
%   BadTrial_Mode = 'none' (default) | 'auto' (uses <base>_<amp>uA_BadTrials.mat
%   if it exists, otherwise <base>_BadTrials.mat; AllBadAbsoluteTrialIDs).
% ========================================================================

clearvars -except LRC_cache; clc;   % LRC_cache keeps the loaded data between runs (Reuse_Loaded_Data)
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

% ---- the blocks of ONE session: all Single folders, OR all SimSeq folders ----
%   spike_file : '' = auto (*.sp_xia_stitched.mat for SimSeq, *.sp_xia_filtered.mat for Single)
%   tag        : '' = taken from the folder name (e.g. 100_400um)
Blocks = struct('folder', {}, 'spike_file', {}, 'tag', {});
Blocks(1).folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';
Blocks(2).folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';
% SimSeq run:
% Blocks(1).folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_SimSeq1';
% Blocks(2).folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_SimSeq1';

Electrode_Type = 3;           % 0 rigid | 1 flexible | 2 four-shank | 3 64chn+32chn hybrid
Channel_Range  = 1:64;        % channels PLOTTED (map positions)
FS_fallback    = 30000;

% ---- the range you are trying out, per amplitude (green frame / box) ----
Channel_Range_By_Amp = {
  %  Amp(uA)   channels
     3,        1:16;
     5,        1:16;
     10,       1:16;
};

% ---- conditions to show ([] = all) ----
Sets_To_Show = [];            % set numbers from the printed SET LIST, e.g. [1 3]
Amps_To_Show = [];            % e.g. 5
PTDs_To_Show = [];            % e.g. [0 5]  (ignored for Single runs)

% ---- counting (the same windows as the linearity analysis) ----
baseline_win_ms = [-50 -5];
analysis_win_ms = [0 20];
BadTrial_Mode   = 'none';     % 'none' | 'auto'

% ---- figures ----
Plot_Tiles        = true;
Plot_Overview     = true;     % one channel x condition overview per amplitude
Tiles_Per_Figure  = 96;       % channels per figure: 96 = all in one figure; 64 / 32 = smaller pages
nTileCols         = 8;
Channel_Order     = 'number'; % 'number' (1, 2, 3, ...) | 'shank' (S1, S2, S3, S4, single shank)
Show_Raster       = true;     % false = PSTH only (faster)
xRange_ms         = [-50 60];
binMs             = 1;
curveSmooth_ms    = 2;        % display only (Gaussian SD, ms); 0 = raw bins
YLim_Min_Hz       = 20;       % smallest y-axis top (spikes/s)
Tile_FontSize     = 6;
Figure_Window_Style     = 'docked';   % 'docked' | 'normal'
Build_Figures_Invisibly = true;
Max_Figures       = 150;

Reuse_Loaded_Data   = true;   % reuse the data of the previous run if the Blocks are the same
Condition_Tolerance = 1e-4;

%% =========================== CHECK SETTINGS ===========================

assert(~isempty(Blocks), 'Blocks is empty.');
assert(any(strcmp(BadTrial_Mode, {'none','auto'})), 'BadTrial_Mode must be ''none'' or ''auto''.');
assert(any(strcmpi(Channel_Order, {'number','shank'})), 'Channel_Order must be ''number'' or ''shank''.');
assert(any(strcmpi(Figure_Window_Style, {'docked','normal'})), 'Figure_Window_Style must be ''docked'' or ''normal''.');
assert(numel(baseline_win_ms) == 2 && diff(baseline_win_ms) > 0, 'baseline_win_ms must be [start end].');
assert(numel(analysis_win_ms) == 2 && diff(analysis_win_ms) > 0, 'analysis_win_ms must be [start end].');
assert(iscell(Channel_Range_By_Amp) && (isempty(Channel_Range_By_Amp) || size(Channel_Range_By_Amp, 2) == 2), ...
    'Channel_Range_By_Amp must be a cell with 2 columns: Amp, channels.');
tol = Condition_Tolerance;
for b = 1:numel(Blocks)
    if ~isfield(Blocks, 'spike_file') || isempty(Blocks(b).spike_file), Blocks(b).spike_file = ''; end
    if ~isfield(Blocks, 'tag') || isempty(Blocks(b).tag), Blocks(b).tag = ''; end
end
rangeAmps = cellfun(@double, Channel_Range_By_Amp(:, 1))';
rangeOf = @(amp) rangeLookup_(Channel_Range_By_Amp, rangeAmps, amp, tol);

%% =============================== LOAD =================================

nB = numel(Blocks);
cacheKey = sprintf('%d|', Electrode_Type);
for b = 1:nB, cacheKey = [cacheKey, sprintf('%s|%s|', Blocks(b).folder, Blocks(b).spike_file)]; end %#ok<AGROW>
if Reuse_Loaded_Data && exist('LRC_cache', 'var') && isstruct(LRC_cache) && isfield(LRC_cache, 'key') && strcmp(LRC_cache.key, cacheKey)
    D = LRC_cache.D;  Cs = LRC_cache.Cs;
    for b = 1:nB, if isempty(Blocks(b).tag), Blocks(b).tag = LRC_cache.tags{b}; end, end
    fprintf('Reusing the data loaded in the previous run.\n');
else
    D = cell(1, nB);  Cs = cell(1, nB);
    for b = 1:nB
        D{b} = loadDataset_(Blocks(b).folder, Blocks(b).spike_file, Electrode_Type, FS_fallback);
        if isempty(Blocks(b).tag), Blocks(b).tag = autoTag_(Blocks(b).folder, b); end
        Cs{b} = buildConds_(D{b}, Electrode_Type, tol);
    end
    LRC_cache = struct('key', cacheKey, 'D', {D}, 'Cs', {Cs}, 'tags', {{Blocks.tag}});
end
isPairedDS = D{1}.sim_stim >= 2;
assert(all(cellfun(@(d) (d.sim_stim >= 2) == isPairedDS, D)), ...
    'All blocks must be the same type (all Single folders OR all SimSeq folders).');

chUse = unique(double(Channel_Range(:)'));
chUse = chUse(chUse >= 1 & chUse <= numel(D{1}.map));
assert(~isempty(chUse), 'No valid channel in Channel_Range.');
nChUse = numel(chUse);
[chOrd, grpLbl] = orderCh_(chUse, Electrode_Type, Channel_Order);

%% ===================== UNIFIED CONDITIONS + SET NUMBERS ================

U = struct('type', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'dist', {}, 'mem', {});
for b = 1:nB
    Cb = Cs{b};
    for c = 1:numel(Cb)
        u = find(arrayfun(@(x) strcmp(x.type, Cb(c).type) && isequal(x.stim, Cb(c).stim) && ...
            abs(x.amp - Cb(c).amp) < tol && abs(x.ptd - Cb(c).ptd) < tol, U), 1);
        if isempty(u)
            u = numel(U) + 1;
            U(u).type = Cb(c).type;  U(u).stim = Cb(c).stim;  U(u).amp = Cb(c).amp;
            U(u).ptd = Cb(c).ptd;    U(u).dist = Cb(c).dist;  U(u).mem = zeros(0, 2);
        end
        U(u).mem(end+1, :) = [b c];
    end
end
setKeyU = arrayfun(@(x) mat2str(x.stim), U, 'UniformOutput', false);
[setKeys, setFirst, setOfU] = unique(setKeyU, 'stable');
setOfU = setOfU(:)';  nSets = numel(setKeys);

%% =============================== PRINT ================================

fprintf('\n============================================================\n');
fprintf('LINEARITY RESPONSE - CHANNEL RANGE CHECK (v1)  -  nothing is saved\n');
fprintf('============================================================\n');
fprintf('Type : %s run, %d block(s)\n', ternary_(isPairedDS, 'SIMSEQ (paired)', 'SINGLE'), nB);
for b = 1:nB
    fprintf('  B%d = %-12s %s\n        spikes: %s | %d trials\n', b, Blocks(b).tag, Blocks(b).folder, D{b}.spike_file, D{b}.n_Trials);
end
fprintf('Net count : spikes/trial in [%g,%g) ms minus baseline [%g,%g) ms scaled to the window | bad trials: %s\n', ...
    analysis_win_ms, baseline_win_ms, BadTrial_Mode);
fprintf('Ranges    :');
for k = 1:numel(rangeAmps), fprintf('  %g uA -> %s', rangeAmps(k), fmtList_(double(Channel_Range_By_Amp{k, 2}))); end
fprintf('\n');

fprintf('\n--- SET LIST (use these numbers in Sets_To_Show) ---\n');
for si = 1:nSets
    u0 = setFirst(si);  blks = [];
    for u = find(setOfU == si), blks = union(blks, U(u).mem(:,1)'); end
    fprintf('  Set %2d : %-12s %s | %s\n', si, strjoin(arrayfun(@(x) sprintf('Ch%d', x), U(u0).stim, 'UniformOutput', false), '->'), ...
        ternary_(isfinite(U(u0).dist), sprintf('%4g um', U(u0).dist), '      '), ...
        strjoin(arrayfun(@(b) sprintf('B%d %s', b, Blocks(b).tag), blks, 'UniformOutput', false), ' + '));
end

%% ========================= SELECT CONDITIONS ==========================

sel = true(1, numel(U));
for u = 1:numel(U)
    if ~isempty(Sets_To_Show), sel(u) = ismember(setOfU(u), double(Sets_To_Show(:)')); end
    if ~isempty(Amps_To_Show), sel(u) = sel(u) && any(abs(U(u).amp - double(Amps_To_Show(:)')) < tol); end
    if isPairedDS && ~isempty(PTDs_To_Show), sel(u) = sel(u) && any(abs(U(u).ptd - double(PTDs_To_Show(:)')) < tol); end
end
selU = find(sel);
assert(~isempty(selU), 'No condition matches Sets_To_Show / Amps_To_Show / PTDs_To_Show.');
nPages = ceil(nChUse / Tiles_Per_Figure);
nFigEst = Plot_Tiles * numel(selU) * nPages + Plot_Overview * numel(unique(arrayfun(@(u) U(u).amp, selU)));
if nFigEst > Max_Figures
    error('These settings would open about %d figures (Max_Figures = %d). Narrow the selection or raise Max_Figures.', nFigEst, Max_Figures);
end

%% ======================= NET COUNT PER CHANNEL ========================

Res = struct('u', {}, 'm', {});
for q = 1:numel(selU)
    u = selU(q);  M = struct('b', {}, 'good', {}, 'nTot', {}, 'net', {});
    for k = 1:size(U(u).mem, 1)
        b = U(u).mem(k, 1);  cc = Cs{b}(U(u).mem(k, 2));
        good = setdiff(cc.trials, getBad_(D{b}, cc.amp, BadTrial_Mode));  good = good(:)';
        net = nan(1, nChUse);
        if numel(good) >= 1
            tt = D{b}.trig_ms(good);
            for ci = 1:nChUse, net(ci) = netCount_(chanSpikes_(D{b}, chUse(ci)), tt, baseline_win_ms, analysis_win_ms); end
        end
        M(end+1) = struct('b', b, 'good', good, 'nTot', numel(cc.trials), 'net', net); %#ok<SAGROW>
    end
    Res(q).u = u;  Res(q).m = M;
end

fprintf('\n--- NET COUNT INSIDE vs OUTSIDE THE RANGE (spikes/trial, summed over channels | mean per channel) ---\n');
fprintf('  %4s %-28s %-4s %6s   %-22s %-22s %s\n', 'set', 'condition', 'blk', 'trials', 'inside range', 'outside range', '% inside');
for q = 1:numel(Res)
    uu = U(Res(q).u);  rg = rangeOf(uu.amp);  inR = ismember(chUse, rg);
    for k = 1:numel(Res(q).m)
        m = Res(q).m(k);  x = m.net;
        sIn = sum(x(inR), 'omitnan');  sOut = sum(x(~inR), 'omitnan');
        pos = max(x, 0);  pIn = 100 * sum(pos(inR), 'omitnan') / max(sum(pos, 'omitnan'), eps);
        fprintf('  %4d %-28s B%-3d %3d/%-3d %8.2f | %7.3f    %8.2f | %7.3f    %5.1f\n', setOfU(Res(q).u), condLabel_(uu), m.b, ...
            numel(m.good), m.nTot, sIn, mean(x(inR), 'omitnan'), sOut, mean(x(~inR), 'omitnan'), pIn);
    end
end
fprintf('  (%% inside = share of the POSITIVE net counts that falls inside the range)\n');
if isempty(rangeAmps), fprintf('  (Channel_Range_By_Amp is empty - every channel counts as outside)\n'); end

%% ============================ TILE FIGURES ============================

blkCol = [0 0 0; 0 0.45 0.85; 0.55 0.2 0.7; 0.85 0.45 0; 0 0.55 0.4];
blkCol = blkCol(mod((1:nB)-1, size(blkCol,1)) + 1, :);
if Plot_Tiles
    edgesP = xRange_ms(1):binMs:xRange_ms(2);
    if edgesP(end) < xRange_ms(2), edgesP(end+1) = edgesP(end) + binMs; end
    ctr = edgesP(1:end-1) + binMs/2;
    g = 1;
    if curveSmooth_ms > 0
        sdb = curveSmooth_ms / binMs;  xg = -ceil(4*sdb):ceil(4*sdb);
        g = exp(-0.5*(xg/sdb).^2);  g = g / sum(g);
    end
    for q = 1:numel(Res)
        uu = U(Res(q).u);  M = Res(q).m(arrayfun(@(m) numel(m.good) >= 1, Res(q).m));
        if isempty(M), continue; end
        nm = numel(M);  rg = rangeOf(uu.amp);
        TT = cell(1, nm);  for k = 1:nm, TT{k} = D{M(k).b}.trig_ms(M(k).good); end
        nTall = sum(cellfun(@numel, TT));
        pulses = 0;  if isPairedDS, pulses = unique([0 uu.ptd]); end
        blkTxt = strjoin(arrayfun(@(k) sprintf('B%d %s (%d tr)', M(k).b, Blocks(M(k).b).tag, numel(TT{k})), 1:nm, 'UniformOutput', false), ', ');
        for pg = 1:nPages
            idxPg = (pg-1)*Tiles_Per_Figure + 1 : min(pg*Tiles_Per_Figure, nChUse);
            chPg = chOrd(idxPg);  nR = ceil(numel(chPg) / nTileCols);
            fig = newFig_(sprintf('Set %d | %s | page %d/%d', setOfU(Res(q).u), condLabel_(uu), pg, nPages), ...
                Figure_Window_Style, [0.01 0.03 0.98 0.92], Build_Figures_Invisibly);
            mL = 0.025; mR = 0.008; mB = 0.03; mT = 0.06; gx = 0.010; gy = 0.028;
            tw = (1 - mL - mR - (nTileCols-1)*gx) / nTileCols;
            th = (1 - mB - mT - (nR-1)*gy) / nR;
            for kk = 1:numel(chPg)
                ch = chPg(kk);  ci = find(chUse == ch, 1);
                col_ = mod(kk-1, nTileCols);  row_ = floor((kk-1)/nTileCols);
                pos = [mL + col_*(tw+gx), 1 - mT - (row_+1)*th - row_*gy, tw, 0.82*th];
                ax = axes('Parent', fig, 'Position', pos);  hold(ax, 'on');
                rateD = cell(1, nm);  S_ = cell(1, nm);  ymax = 1;
                for k = 1:nm
                    S_{k} = chanSpikes_(D{M(k).b}, ch);
                    rateD{k} = conv(cnt_(S_{k}, TT{k}, edgesP) / numel(TT{k}) / binMs * 1000, g, 'same');
                    ymax = max([ymax; rateD{k}(:)]);
                end
                ymax = max(ymax * 1.15, YLim_Min_Hz);
                patch(ax, analysis_win_ms([1 2 2 1]), [0 0 ymax ymax], [1 0.85 0.2], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
                if Show_Raster
                    row0 = 0;
                    for k = 1:nm
                        X = [];  Y = [];  s = S_{k};  tt = TT{k};
                        for i = 1:numel(tt)
                            if isempty(s), break; end
                            a_ = lb_(s, tt(i) + xRange_ms(1));  b_ = lb_(s, tt(i) + xRange_ms(2));
                            rel = s(a_:b_-1) - tt(i);
                            if isempty(rel), continue; end
                            y1 = ymax*(row0+i-1+0.1)/nTall;  y2 = ymax*(row0+i-0.1)/nTall;
                            X = [X, [rel(:)'; rel(:)'; nan(1, numel(rel))]]; %#ok<AGROW>
                            Y = [Y, [y1 + zeros(1, numel(rel)); y2 + zeros(1, numel(rel)); nan(1, numel(rel))]]; %#ok<AGROW>
                        end
                        if ~isempty(X), plot(ax, X(:), Y(:), '-', 'Color', 0.35*blkCol(M(k).b,:) + 0.65, 'LineWidth', 0.5); end
                        row0 = row0 + numel(tt);
                    end
                end
                for tp = pulses, plot(ax, [tp tp], [0 ymax], '-', 'Color', [0.85 0.3 0.3], 'LineWidth', 0.7); end
                tags = cell(1, nm);
                for k = 1:nm
                    plot(ax, ctr, rateD{k}, '-', 'Color', blkCol(M(k).b, :), 'LineWidth', 1.1);
                    tags{k} = sprintf('B%d %+.2f', M(k).b, M(k).net(ci));
                end
                xlim(ax, xRange_ms);  ylim(ax, [0 ymax]);
                set(ax, 'FontSize', Tile_FontSize, 'Box', 'off', 'TickLength', [0.02 0.02]);
                if row_ < nR-1, set(ax, 'XTickLabel', []); end
                inR = ismember(ch, rg);
                title(ax, sprintf('ch %d %s | %s', ch, grpLbl{idxPg(kk)}, strjoin(tags, ' ')), ...
                    'FontSize', Tile_FontSize, 'Color', ternary_(inR, [0 0.5 0.1], [0.3 0.3 0.3]), 'FontWeight', 'bold', 'Interpreter', 'none');
                if inR
                    annotation(fig, 'rectangle', [pos(1)-0.003, pos(2)-0.004, pos(3)+0.006, th+0.002], ...
                        'Color', [0 0.65 0.15], 'LineWidth', 1.8);
                end
            end
            annotation(fig, 'textbox', [0 0.955 1 0.045], 'String', sprintf(['Set %d | %s | page %d/%d | %s | range %g uA: %s\n' ...
                'PSTH per block (B1 black, B2 blue; %g ms bins%s), raster behind (lighter) | yellow = analysis window [%g,%g) ms, red = pulses | ' ...
                'title: net count (spikes/trial, baseline-corrected) per block | GREEN FRAME = inside the range'], ...
                setOfU(Res(q).u), condLabel_(uu), pg, nPages, blkTxt, uu.amp, fmtList_(rg), binMs, ...
                ternary_(curveSmooth_ms > 0, sprintf(', smoothed %g ms', curveSmooth_ms), ''), analysis_win_ms), ...
                'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 9, 'Interpreter', 'none');
            if Build_Figures_Invisibly, fig.Visible = 'on'; end
            drawnow limitrate;
        end
    end
end

%% ========================== OVERVIEW FIGURES ==========================

if Plot_Overview
    ampList = unique(arrayfun(@(r) U(r.u).amp, Res));
    for a = ampList(:)'
        rows = {};  V = [];
        for q = find(arrayfun(@(r) abs(U(r.u).amp - a) < tol, Res))
            uu = U(Res(q).u);
            for k = 1:numel(Res(q).m)
                m = Res(q).m(k);
                rows{end+1} = sprintf('S%d %s%s B%d', setOfU(Res(q).u), stimText_(uu), ternary_(isPairedDS, sprintf(' %gms', uu.ptd), ''), m.b); %#ok<SAGROW>
                V(end+1, :) = m.net(arrayfun(@(c) find(chUse == c, 1), chOrd)); %#ok<SAGROW>
            end
        end
        if isempty(V), continue; end
        rg = rangeOf(a);
        fig = newFig_(sprintf('Overview | %g uA', a), Figure_Window_Style, [0.05 0.05 0.9 0.8], Build_Figures_Invisibly);
        ax = axes('Parent', fig, 'Position', [0.14 0.08 0.80 0.82]);
        imagesc(ax, V);  hold(ax, 'on');
        av = sort(abs(V(isfinite(V))));  cmax = 1;
        if ~isempty(av), cmax = av(max(1, ceil(0.98 * numel(av)))); end
        if ~isfinite(cmax) || cmax <= 0, cmax = 1; end
        caxis(ax, [-cmax cmax]);  colormap(ax, divMap_());
        cb = colorbar(ax);  cb.Label.String = 'net count (spikes/trial)';
        inPos = find(ismember(chOrd, rg));
        if ~isempty(inPos)
            br = [1 find(diff(inPos) > 1) + 1; find(diff(inPos) > 1), numel(inPos)];
            for j = 1:size(br, 2)
                x0 = inPos(br(1, j)) - 0.5;  x1 = inPos(br(2, j)) + 0.5;
                rectangle(ax, 'Position', [x0, 0.5, x1 - x0, size(V, 1)], 'EdgeColor', [0 0.65 0.15], 'LineWidth', 2.5);
            end
        end
        nx = numel(chOrd);  stepX = max(1, ceil(nx / 48));
        set(ax, 'XTick', 1:stepX:nx, 'XTickLabel', arrayfun(@num2str, chOrd(1:stepX:nx), 'UniformOutput', false), ...
            'YTick', 1:size(V, 1), 'YTickLabel', rows, 'TickLabelInterpreter', 'none', 'FontSize', 7);
        xlabel(ax, sprintf('channel (%s order)', Channel_Order));
        title(ax, sprintf('%g uA | net count per channel, every condition shown | green box = range %s', a, fmtList_(rg)), ...
            'FontSize', 10, 'Interpreter', 'none');
        if Build_Figures_Invisibly, fig.Visible = 'on'; end
        drawnow limitrate;
    end
end

%% =============================== HELPERS ==============================

function rg = rangeLookup_(T, amps, amp, tol)
rg = [];
k = find(abs(amps - amp) < tol, 1);
if isempty(k)
    warning('LRC:norange', 'No range for %g uA in Channel_Range_By_Amp - no channel framed.', amp);
else
    rg = unique(double(T{k, 2}(:)'));
end
end

function n = netCount_(s, tt, bw, aw)
% mean over trials of (spikes in aw) - (spikes in bw) * |aw| / |bw|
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

function fig = newFig_(name, style, posNorm, invisible)
vis = 'on';  if invisible, vis = 'off'; end
if strcmpi(style, 'docked')
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'docked', 'Visible', vis);
else
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'normal', ...
        'Units', 'normalized', 'Position', posNorm, 'Visible', vis);
end
end

function t = autoTag_(folder, b)
[~, nm] = fileparts(regexprep(folder, '[\\/]+$', ''));
tk = regexp(nm, '(\d+_\d+u?m|\d+u?m)', 'match', 'once');
if isempty(tk), t = sprintf('block%d', b); else, t = tk; end
end

function D = loadDataset_(folder, spike_file, Electrode_Type, FS_fallback)
assert(isfolder(folder), 'Folder not found: %s', folder);
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe)
    fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true));
end
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s', folder);
assert(numel(fe) == 1, 'More than one *_exp_datafile_*.mat in %s', folder);
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
D.folder = folder;
D.base_name = regexprep(fe(1).name, '_exp_datafile_\d+\.mat$', '');
D.sim_stim = double(E.simultaneous_stim);
D.n_Trials = double(E.n_Trials);

% ---- spike file ----
if isempty(spike_file)
    if D.sim_stim >= 2, pats = {'*.sp_xia_stitched.mat', '*.sp_xia_filtered.mat'}; else, pats = {'*.sp_xia_filtered.mat'}; end
    for k = 1:numel(pats)
        d = dir(fullfile(folder, pats{k}));
        if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
        if ~isempty(d), spike_file = fullfile(folder, d(1).name); break; end
    end
    assert(~isempty(spike_file), 'No spike file (%s) in %s', strjoin(pats, ' / '), folder);
    if D.sim_stim >= 2 && contains(spike_file, 'filtered')
        warning('RC2:nostitch', 'No stitched file in %s: using the FILTERED file (sequential trials are not stitched).', folder);
    end
end
assert(isfile(spike_file), 'Spike file not found: %s', spike_file);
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

% ---- map position -> physical channel ----
D.map = double(ChnMap(Electrode_Type, D.nCh));  D.map = D.map(:)';

% ---- triggers ----
ft = dir(fullfile(folder, '*.trig.dat'));
if ~isempty(ft), ft = ft(~startsWith({ft.name}, '.')); end
if isempty(ft)
    old = pwd;  cd(folder);
    try
        cleanTrig_sabquick;
    catch err
        cd(old);  rethrow(err);
    end
    cd(old);
    ft = dir(fullfile(folder, '*.trig.dat'));
    if ~isempty(ft), ft = ft(~startsWith({ft.name}, '.')); end
end
assert(~isempty(ft), 'No *.trig.dat in %s', folder);
fid = fopen(fullfile(folder, ft(1).name), 'r');  trig = fread(fid, [1 inf], 'double');  fclose(fid);
assert(numel(trig) >= D.n_Trials, '%d triggers for %d trials in %s', numel(trig), D.n_Trials, folder);
D.trig_ms = trig(1:D.n_Trials) / D.FS * 1000;

% ---- decode amplitude, PTD, stimulation order (as RespChn_Ref_v1) ----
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

function C = buildConds_(D, Electrode_Type, tol)
C = struct('setIdx', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'type', {}, 'trials', {}, 'dist', {});
for si = 1:size(D.uniqueComb, 1)
    st = D.uniqueComb(si, D.uniqueComb(si, :) > 0);
    if isempty(st), continue; end
    dist = NaN;
    if numel(st) == 2, dist = ChnPairDistance(st(1), st(2), Electrode_Type); end
    for ai = 1:numel(D.Amps)
        for pj = 1:numel(D.PTDs_ms)
            tr = find(D.combClass == si & D.ampIdx == ai & D.ptdIdx == pj);
            if isempty(tr), continue; end
            ptd = D.PTDs_ms(pj);
            if D.sim_stim == 1, ty = 'single'; elseif abs(ptd) < tol, ty = 'sim'; else, ty = 'seq'; end
            k = numel(C) + 1;
            C(k).setIdx = si;  C(k).stim = double(st(:)');  C(k).amp = D.Amps(ai);  C(k).ptd = ptd;
            C(k).type = ty;  C(k).trials = tr(:)';  C(k).dist = dist;
        end
    end
end
end

function s = stimText_(cc)
switch cc.type
    case 'single', s = sprintf('Ch%d', cc.stim(1));
    case 'sim',    s = strjoin(arrayfun(@(x) sprintf('Ch%d', x), cc.stim, 'UniformOutput', false), '+');
    otherwise,     s = strjoin(arrayfun(@(x) sprintf('Ch%d', x), cc.stim, 'UniformOutput', false), '->');
end
end

function s = condLabel_(cc)
switch cc.type
    case 'single'
        s = sprintf('%s | %g uA | single', stimText_(cc), cc.amp);
    otherwise
        s = sprintf('%s | %g uA | PTD %g ms | %s', stimText_(cc), cc.amp, cc.ptd, cc.type);
        if isfinite(cc.dist), s = sprintf('%s | %g um', s, cc.dist); end
end
end

function bad = getBad_(D, amp, mode)
bad = [];
if strcmp(mode, 'none'), return; end
cands = {sprintf('%s_%suA_BadTrials_Response.mat', D.base_name, num2str(amp)), ...
         sprintf('%s_BadTrials_Response.mat', D.base_name), ...
         sprintf('%s_%suA_BadTrials.mat', D.base_name, num2str(amp)), ...   % older name
         sprintf('%s_BadTrials.mat', D.base_name)};                         % older name
f = '';
for k = 1:numel(cands)
    if isfile(fullfile(D.folder, cands{k})), f = fullfile(D.folder, cands{k}); break; end
end
if isempty(f), return; end
L = load(f);
if isfield(L, 'AllBadAbsoluteTrialIDs')
    bad = double(L.AllBadAbsoluteTrialIDs(:)');
else
    warning('RC2:badfile', '%s has no AllBadAbsoluteTrialIDs - no trials excluded.', f);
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
% ord = channels in plotting order; lbl = shank + um from tip for each of them
if strcmpi(mode, 'shank') && (et == 2 || et == 3)
    groups = {1:16, 33:48, 49:64, 17:32, 65:96};
    ord = [];
    for gI = 1:numel(groups), ord = [ord, groups{gI}(ismember(groups{gI}, ch))]; end %#ok<AGROW>
    ord = [ord, setdiff(ch, ord, 'stable')];
else
    ord = sort(ch);
end
lbl = cell(1, numel(ord));
for k = 1:numel(ord), lbl{k} = shankLabel_(ord(k), et); end
end

function s = shankLabel_(ch, et)
[~, y, grp] = ChnMap2Coord(ch, et);
if isempty(grp), s = ''; return; end
if strcmp(grp, 'single_shank'), s = sprintf('SS %gum', y); return; end
if ch <= 16, sh = 1; elseif ch <= 32, sh = 4; elseif ch <= 48, sh = 2; else, sh = 3; end
s = sprintf('S%d %gum', sh, y);
end

function s = distStr_(d)
if isfinite(d), s = sprintf('%g', d); else, s = '-'; end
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

function s = pad_(txt, w)
s = repmat(' ', 1, max(0, w - numel(txt)));
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end


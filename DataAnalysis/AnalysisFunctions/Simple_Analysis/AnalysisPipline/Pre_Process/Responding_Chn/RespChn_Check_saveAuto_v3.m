%% ========================================================================
% RespChn_Check_saveAuto_v3.m
% RAT linearity data | RESPONDING-CHANNEL CHECK (figures + recommendation + AUTO FILE) | v3
%
% PURPOSE
%   Check ALL BLOCKS OF ONE SESSION TOGETHER (e.g. S1_100_400um + S1_500_700um,
%   recorded one after the other and split only to avoid crashes). Run it once
%   for the Single folders of the session, then once for the SimSeq folders.
%   For every condition it plots every channel (raster + PSTH tiles) with an
%   automatic recommendation as the tile title colour.
%   NEW IN v3: the recommendation of every checked condition is SAVED to an AUTO
%   file per block, <base>_RespChnAuto.mat (Save_Auto = true), and the script
%   prints a SET LIST (select sets by number with Sets_To_Show), the auto lists
%   for reference, and clean paste-ready rows  StimCh, Amp, [PTD], Add, Remove, Block  for
%   RespChn_Override_v1, which turns auto list + your corrections into the final
%   <base>_RespondingChannels.mat. The final file is NEVER written by this script.
%   Re-running merges: checked conditions are added / replaced in the auto file,
%   the others are kept. Show_Tiles = 'uncertain' draws only uncertain channels.
%   Replaces RespChn_Ref_v1 (printout only) + Plot_AllOneFigure_BadTrailAdd_v2.
%
% BLOCKS AND SHARED CONDITIONS
%   A condition = what was stimulated (stim channels in firing order +
%   amplitude + PTD), not a Set number. If the same condition was recorded in
%   more than one block (e.g. single Ch1, the anchor of every pair), it is
%   shown ONCE: both blocks in the same tiles (B1 black, B2 blue, ...), each
%   block with its own recommendation, and the printout reports where the
%   blocks agree / disagree. Each block is DECIDED ON ITS OWN DATA: the
%   paste-ready block has one row per block (block column 'B1', 'B2', ...), and
%   the entry script saves each row only into its own block. Optional figure:
%   B1 vs B2 net response per channel for shared conditions (anchor stability).
%   All channel numbers (stim and recording) are MAP POSITIONS (ChnMap order).
%
% RULE (per channel, per condition, per block; windows relative to the trigger)
%   Per-trial firing rate in baseline_win_ms and in resp_win_ms.
%   1 RESP : the response test, chosen with Response_Test:
%            'window' : mean response FR >= mean baseline FR + k_SD * max(SD baseline FR, sdFloor_Hz)
%                       and above the baseline mean (same rule as RespChn_Ref_v1)
%            'bins'   : at least bin_minConsec CONSECUTIVE PSTH bins (bin_ms) inside resp_win_ms
%                       above baseline-bin mean + bin_kSD * max(SD of baseline bins, bin_sdFloor_Hz)
%                       -> catches short sharp peaks that the window mean dilutes
%            'either' : passes if the window test OR the bin test passes (default)
%   2 DROP : the same test still passes after removing the DropTopN trials with
%            the most response spikes -> a few burst trials cannot create a channel
%   3 FRAC : fraction of trials whose response count is above the count
%            expected from baseline >= minFracResp -> the response is in many trials
%   4 SAFE : the old safeguards (min total spikes, min fraction of trials with
%            a spike, min response FR)
%   RECOMMENDED = 1 & 2 & 3 & 4 ;  FRAGILE = 1 & 4, but 2 or 3 fails.
%   Tile title: GREEN = recommended in every block, ORANGE = recommended or
%   fragile in some block only (look closely), grey = none.
%   All thresholds are PLACEHOLDERS - adjust after looking at the figures.
%
% BAD TRIALS
%   BadTrial_Mode = 'none' (default; responding channels are decided BEFORE
%   the bad-trial step) | 'auto' (per amplitude: <base>_<amp>uA_BadTrials.mat
%   if it exists, otherwise <base>_BadTrials.mat; AllBadAbsoluteTrialIDs).
%
% PREDICTION OVERLAY (SimSeq runs only, optional, DISPLAY ONLY)
%   If a block's single_folder is set, its tiles also show the predicted PSTH
%   (magenta dashed): paired baseline + (single A - baseline) + (single B
%   shifted by the PTD - baseline), same channel, same amplitude, same block.
%   It never changes the recommendation (paired data only).
%
% FIGURES
%   Tiles     : per condition, Tiles_Per_Figure channels per figure (default 64 =
%               the whole four-shank array in one figure, the single shank in a
%               second one; docked as tabs like Plot_AllOneFigure), in plain channel
%               order (Channel_Order = 'number') or physical shank order ('shank':
%               S1 1-16, S2 33-48, S3 49-64, S4 17-32, single shank SS 65-96).
%               PSTH curve per block (B1 black, B2 blue, ...), raster behind it
%               (blocks stacked, lighter colours), dotted = baseline mean,
%               dashed = rule threshold (block colour), yellow = response window,
%               red = pulses, magenta dashed = prediction.
%               Title: channel, shank + um from tip, then per block REC / frag / - and net FR.
%
% PRINTOUT
%   condition table (stim, distance, amp, PTD, trials per block), the
%   recommended / fragile lists per block and their agreement, and a
%   PASTE-READY block: one row per condition PER BLOCK, with the block column:
%       paired  [StimA StimB], Amp, PTD, [channels], 'B1';
%       single  StimCh, Amp, [channels], 'B1';
% ========================================================================

clearvars -except RC2_cache; clc;   % RC2_cache keeps the loaded data between runs (Reuse_Loaded_Data)
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

% ---- the blocks of ONE session: all Single folders, OR all SimSeq folders ----
%   folder        : the dataset folder
%   spike_file    : '' = auto (*.sp_xia_stitched.mat for SimSeq, *.sp_xia_filtered.mat for Single)
%   single_folder : SimSeq runs only - the SAME block's Single folder for the
%                   prediction overlay ('' = no overlay)
%   tag           : '' = taken from the folder name (e.g. 100_400um)
Blocks = struct('folder', {}, 'spike_file', {}, 'single_folder', {}, 'tag', {});


% Single Respond Chn 
% Blocks(1).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';
% Blocks(1).single_folder = '';
% Blocks(2).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';
% Blocks(2).single_folder = '';

% SimSeq Respond Chs (second run):
Blocks(1).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_SimSeq1';
Blocks(1).single_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';
Blocks(2).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_SimSeq1';
Blocks(2).single_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';

Electrode_Type = 3;           % 0 rigid | 1 flexible | 2 four-shank | 3 64chn+32chn hybrid
Channel_Range  = 1:96;        % map positions checked and plotted
FS_fallback    = 30000;

% ---- conditions to check ([] / {} = all) ----
Sets_To_Show   = [11:14];          % SET NUMBERS from the printed SET LIST, e.g. [1 2] (one set = one stim channel
                              % order, e.g. Ch1->Ch3; its reverse Ch3->Ch1 is another set)
StimCh_To_Show = {};          % or by stim channels: SimSeq {[1 3],[3 1]} | Single {1, 3}  (both empty = all)
Amps_To_Show   = [];          % e.g. [5 10]
PTDs_To_Show   = [];          % e.g. [0 5]   (ignored for Single runs)

% ---- bad trials ----
BadTrial_Mode  = 'none';      % 'none' | 'auto'

% ---- rule (PLACEHOLDERS) ----
baseline_win_ms = [-50 -10];
resp_win_ms     = [2 20];
k_SD            = 3;
sdFloor_Hz      = 0;          % floor on the baseline SD (spikes/s); 0 = same as RespChn_Ref_v1
Use_DropTopN    = true;   DropTopN    = 2;
Use_FracResp    = true;   minFracResp = 0.25;
Use_Safeguards  = true;
min_total_post_spikes       = 2;
min_frac_trials_with_spikes = 0.13;
min_abs_post_FR             = 5;
% which test decides rule 1 (and rule 2):
Response_Test  = 'bins';    % 'window' | 'bins' | 'either' (see the header)
bin_ms         = 1;           % PSTH bin of the bin test (ms)
bin_kSD        = 3;           % bin threshold = baseline-bin mean + bin_kSD * max(SD of baseline bins, bin_sdFloor_Hz)
bin_minConsec  = 2;           % consecutive bins above it inside resp_win_ms
bin_sdFloor_Hz = 10;          % floor on the SD of the baseline bins (spikes/s)

% ---- printout ----
Print_Channel_Table = false;  % true = one line per channel per condition per block (long)

% ---- auto file ----
Save_Auto        = true;      % save the recommendation of every checked condition to <base>_RespChnAuto.mat
Uncertain_Margin = 0.2;       % 'uncertain' = fragile, the two tests disagree, or within +-20% of a threshold

% ---- figures ----
Plot_Tiles       = true;
Show_Tiles       = 'all';     % 'all' = every channel (default) | 'uncertain' = only the uncertain channels
Plot_BlockCompare = true;     % shared conditions only: B1 vs B2 net response per channel (anchor stability)
Tiles_Per_Figure = 64;        % CHANNELS PER FIGURE (any number): 64 = four-shank array in one figure (8 x 8),
                              % single shank in a second; 32 = one figure per two shanks; 96 = all in one
                              % (which channels at all: Channel_Range, e.g. 1:64 = four-shank only)
nTileCols        = 8;
Channel_Order    = 'shank';  % 'number' = plain channel order 1, 2, 3, ... (default)
                              % 'shank'  = physical shank order S1 (1-16), S2 (33-48), S3 (49-64), S4 (17-32), single shank
Figure_Window_Style     = 'docked';  % 'docked' = every figure is a tab in one window (as Plot_AllOneFigure) | 'normal'
Build_Figures_Invisibly = true;      % build off-screen, then show (faster)
Show_Raster      = true;
xRange_ms        = [-50 60];
binMs            = 1;
curveSmooth_ms   = 2;         % display only (Gaussian SD, ms); 0 = raw bins
Tile_FontSize    = 7;
YLim_Mode        = 'curve';   % 'curve' = y axis fits the PSTH / prediction curves (thresholds above it are drawn
                              %           at the top edge with a small ^ marker) | 'all' = also fit the thresholds
YLim_Min_Hz      = 20;        % smallest y-axis top (spikes/s), so flat channels are not blown up
Max_Figures      = 150;       % stop before opening more figures than this (narrow the selection)

Condition_Tolerance = 1e-4;

% ---- speed ----
Reuse_Loaded_Data = true;     % true = if the same Blocks were loaded in the previous run, reuse them
                              % (only selection + plotting is redone); false = always reload from disk

%% =========================== CHECK SETTINGS ===========================

assert(~isempty(Blocks), 'Blocks is empty.');
assert(any(strcmp(BadTrial_Mode, {'none','auto'})), 'BadTrial_Mode must be ''none'' or ''auto''.');
assert(any(strcmpi(Response_Test, {'window','bins','either'})), 'Response_Test must be ''window'', ''bins'' or ''either''.');
assert(bin_ms > 0 && bin_minConsec >= 1, 'bin_ms > 0 and bin_minConsec >= 1.');
assert(any(strcmpi(YLim_Mode, {'curve','all'})), 'YLim_Mode must be ''curve'' or ''all''.');
assert(any(strcmpi(Show_Tiles, {'all','uncertain'})), 'Show_Tiles must be ''all'' or ''uncertain''.');
assert(any(strcmpi(Channel_Order, {'number','shank'})), 'Channel_Order must be ''number'' or ''shank''.');
assert(any(strcmpi(Figure_Window_Style, {'docked','normal'})), 'Figure_Window_Style must be ''docked'' or ''normal''.');
assert(numel(baseline_win_ms) == 2 && diff(baseline_win_ms) > 0, 'baseline_win_ms must be [start end].');
assert(numel(resp_win_ms) == 2 && diff(resp_win_ms) > 0, 'resp_win_ms must be [start end].');
assert(numel(xRange_ms) == 2 && diff(xRange_ms) > 0, 'xRange_ms must be [start end].');
assert(binMs > 0 && Tiles_Per_Figure >= 1 && nTileCols >= 1, 'binMs, Tiles_Per_Figure and nTileCols must be positive.');
if ~iscell(StimCh_To_Show), StimCh_To_Show = num2cell(StimCh_To_Show); end
tol = Condition_Tolerance;

Rule = struct('bw', baseline_win_ms, 'pw', resp_win_ms, 'k_SD', k_SD, 'sdFloor', sdFloor_Hz, ...
    'useDrop', Use_DropTopN, 'dropN', DropTopN, 'useFrac', Use_FracResp, 'minFrac', minFracResp, ...
    'useSafe', Use_Safeguards, 'minTot', min_total_post_spikes, 'minFracSpk', min_frac_trials_with_spikes, ...
    'minFR', min_abs_post_FR, 'test', lower(Response_Test), 'binMs', bin_ms, 'bin_kSD', bin_kSD, ...
    'bin_minConsec', bin_minConsec, 'bin_sdFloor', bin_sdFloor_Hz, 'uncMargin', Uncertain_Margin);

%% =============================== LOAD =================================

nB = numel(Blocks);
cacheKey = sprintf('%d|', Electrode_Type);
for b = 1:nB
    cacheKey = [cacheKey, sprintf('%s|%s|%s|', Blocks(b).folder, char(Blocks(b).spike_file), char(Blocks(b).single_folder))]; %#ok<AGROW>
end
if Reuse_Loaded_Data && exist('RC2_cache', 'var') && isstruct(RC2_cache) && isfield(RC2_cache, 'key') && strcmp(RC2_cache.key, cacheKey)
    D = RC2_cache.D;  Cs = RC2_cache.Cs;  DS = RC2_cache.DS;  CSs = RC2_cache.CSs;  haveS = RC2_cache.haveS;
    for b = 1:nB, if isempty(Blocks(b).tag), Blocks(b).tag = RC2_cache.tags{b}; end, end
    isPairedDS = D{1}.sim_stim >= 2;
    fprintf('Reusing the data loaded in the previous run (Reuse_Loaded_Data = true).\n');
else
    D = cell(1, nB);  Cs = cell(1, nB);  DS = cell(1, nB);  CSs = cell(1, nB);  haveS = false(1, nB);
    for b = 1:nB
        D{b} = loadDataset_(Blocks(b).folder, Blocks(b).spike_file, Electrode_Type, FS_fallback);
        if isempty(Blocks(b).tag), Blocks(b).tag = autoTag_(Blocks(b).folder, b); end
        Cs{b} = buildConds_(D{b}, Electrode_Type, tol);
    end
    isPairedDS = D{1}.sim_stim >= 2;
    assert(all(cellfun(@(d) (d.sim_stim >= 2) == isPairedDS, D)), ...
        'All blocks must be the same type (all Single folders OR all SimSeq folders).');
    if any(cellfun(@(d) d.nCh ~= D{1}.nCh, D))
        warning('RC2:nch', 'The blocks have different channel counts - check that they belong to the same session.');
    end
    for b = 1:nB
        if isPairedDS && ~isempty(Blocks(b).single_folder)
            DS{b} = loadDataset_(Blocks(b).single_folder, '', Electrode_Type, FS_fallback);
            assert(DS{b}.sim_stim == 1, 'single_folder of block %d is not a single-pulse dataset.', b);
            CSs{b} = buildConds_(DS{b}, Electrode_Type, tol);
            haveS(b) = true;
        end
    end
    RC2_cache = struct('key', cacheKey, 'D', {D}, 'Cs', {Cs}, 'DS', {DS}, 'CSs', {CSs}, 'haveS', haveS, ...
        'tags', {{Blocks.tag}});
end

chUse = unique(double(Channel_Range(:)'));
okCh  = chUse >= 1 & chUse <= numel(D{1}.map);
if any(~okCh)
    warning('RC2:range', 'Channels outside the map (1-%d) ignored: %s', numel(D{1}.map), fmtList_(chUse(~okCh)));
end
chUse = chUse(okCh);
assert(~isempty(chUse), 'No valid channel in Channel_Range.');
nChUse = numel(chUse);

%% ===================== UNIFIED CONDITIONS OVER BLOCKS ==================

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

% session-wide set number = one stimulation channel combination (in firing order), numbered as first seen
setKeyU = arrayfun(@(x) mat2str(x.stim), U, 'UniformOutput', false);
[setKeys, setFirst, setOfU] = unique(setKeyU, 'stable');
setOfU = setOfU(:)';
nSets = numel(setKeys);

%% ============================ PRINT HEADER ============================

fprintf('\n============================================================\n');
fprintf('RESPONDING-CHANNEL CHECK (v2)  -  nothing is saved\n');
fprintf('============================================================\n');
fprintf('Type : %s run, %d block(s)\n', ternary_(isPairedDS, 'SIMSEQ (paired)', 'SINGLE'), nB);
for b = 1:nB
    fprintf('  B%d = %-12s %s\n        spikes: %s | %d trials\n', b, Blocks(b).tag, Blocks(b).folder, D{b}.spike_file, D{b}.n_Trials);
    if haveS(b), fprintf('        prediction from: %s\n', DS{b}.spike_file); end
end
fprintf('Bad trials : %s\n', BadTrial_Mode);
fprintf('Rule       : baseline [%g,%g) ms, response [%g,%g) ms | MEAN: mu + %g*max(SD,%g Hz)', ...
    baseline_win_ms, resp_win_ms, k_SD, sdFloor_Hz);
fprintf(' | test: %s', Response_Test);
if ~strcmpi(Response_Test, 'window')
    fprintf(' (bins: %g ms, mu + %g*max(SD,%g Hz), >= %d consecutive)', bin_ms, bin_kSD, bin_sdFloor_Hz, bin_minConsec);
end
if Use_DropTopN, fprintf(' | DROP top %d', DropTopN); end
if Use_FracResp, fprintf(' | FRAC >= %.2f', minFracResp); end
if Use_Safeguards
    fprintf(' | SAFE (spikes >= %g, trials with spike >= %.2f, FR >= %g Hz)', ...
        min_total_post_spikes, min_frac_trials_with_spikes, min_abs_post_FR);
end
fprintf('\n');

fprintf('\n--- SET LIST (use these numbers in Sets_To_Show) ---\n');
for si = 1:nSets
    u0 = setFirst(si);  blks = unique(U(u0).mem(:,1))';
    for u = find(setOfU == si), blks = union(blks, U(u).mem(:,1)'); end
    fprintf('  Set %2d : %-12s %s | %s\n', si, strjoin(arrayfun(@(x) sprintf('Ch%d', x), U(u0).stim, 'UniformOutput', false), '->'), ...
        ternary_(isfinite(U(u0).dist), sprintf('%4g um', U(u0).dist), '      '), ...
        strjoin(arrayfun(@(b) sprintf('B%d %s', b, Blocks(b).tag), blks, 'UniformOutput', false), ' + '));
end

fprintf('\n--- CONDITIONS IN THIS SESSION (trials per block; - = not recorded in that block) ---\n');
fprintf('  %4s %-12s %9s %8s %8s   %s\n', 'set', 'stim', 'dist(um)', 'amp(uA)', 'PTD(ms)', strjoin(arrayfun(@(b) sprintf('B%d', b), 1:nB, 'UniformOutput', false), '   '));
for u = 1:numel(U)
    nTr = repmat({'  -'}, 1, nB);
    for k = 1:size(U(u).mem, 1)
        nTr{U(u).mem(k,1)} = sprintf('%3d', numel(Cs{U(u).mem(k,1)}(U(u).mem(k,2)).trials));
    end
    fprintf('  %4d %-12s %9s %8g %8s   %s%s\n', setOfU(u), stimText_(U(u)), distStr_(U(u).dist), U(u).amp, ...
        ternary_(isPairedDS, sprintf('%g', U(u).ptd), '-'), strjoin(nTr, '   '), ternary_(size(U(u).mem,1) > 1, '   <- shared', ''));
end

%% ========================= SELECT CONDITIONS ==========================

sel = true(1, numel(U));
for u = 1:numel(U)
    if ~isempty(Sets_To_Show)
        sel(u) = ismember(setOfU(u), double(Sets_To_Show(:)'));
    end
    if ~isempty(StimCh_To_Show)
        sel(u) = sel(u) && any(cellfun(@(v) isequal(double(v(:)'), U(u).stim), StimCh_To_Show));
    end
    if ~isempty(Amps_To_Show)
        sel(u) = sel(u) && any(abs(U(u).amp - double(Amps_To_Show(:)')) < tol);
    end
    if isPairedDS && ~isempty(PTDs_To_Show)
        sel(u) = sel(u) && any(abs(U(u).ptd - double(PTDs_To_Show(:)')) < tol);
    end
end
selU = find(sel);
assert(~isempty(selU), 'No condition matches Sets_To_Show / StimCh_To_Show / Amps_To_Show / PTDs_To_Show.');

nPages = ceil(nChUse / Tiles_Per_Figure);
nFigEst = Plot_Tiles * numel(selU) * nPages;
if nFigEst > Max_Figures
    error(['These settings would open about %d figures (Max_Figures = %d).\n' ...
        'Narrow Sets_To_Show / StimCh_To_Show / Amps_To_Show / PTDs_To_Show, or raise Max_Figures.'], nFigEst, Max_Figures);
end

%% ============================== ANALYSE ===============================

Res = struct('u', {}, 'm', {});
for q = 1:numel(selU)
    u = selU(q);
    nm = size(U(u).mem, 1);
    M = repmat(newMem_(), 1, nm);
    for k = 1:nm
        b = U(u).mem(k, 1);  c = U(u).mem(k, 2);  cc = Cs{b}(c);
        M(k).b = b;  M(k).c = c;
        good = setdiff(cc.trials, getBad_(D{b}, cc.amp, BadTrial_Mode));
        M(k).good = good(:)';
        M(k).nBad = numel(cc.trials) - numel(good);
        M(k).skip = numel(good) < 3;
        if M(k).skip, continue; end
        tt = D{b}.trig_ms(M(k).good);
        stc = cell(1, nChUse);
        for ci = 1:nChUse
            stc{ci} = chanStats_(chanSpikes_(D{b}, chUse(ci)), tt, Rule);
        end
        st = [stc{:}];
        M(k).st = st;
        M(k).rec = chUse([st.rec]);
        M(k).fragile = chUse([st.fragile]);
        % prediction (display only)
        if haveS(b) && numel(cc.stim) == 2
            CSb = CSs{b};
            ia = find(arrayfun(@(j) isequal(CSb(j).stim, cc.stim(1)) && abs(CSb(j).amp - cc.amp) < tol, 1:numel(CSb)), 1);
            ib = find(arrayfun(@(j) isequal(CSb(j).stim, cc.stim(2)) && abs(CSb(j).amp - cc.amp) < tol, 1:numel(CSb)), 1);
            if isempty(ia) || isempty(ib)
                M(k).pred.note = sprintf('no single Ch%d and/or Ch%d at %g uA', cc.stim(1), cc.stim(2), cc.amp);
            else
                badS = getBad_(DS{b}, cc.amp, BadTrial_Mode);
                gA = setdiff(CSb(ia).trials, badS);  gB = setdiff(CSb(ib).trials, badS);
                if numel(gA) < 3 || numel(gB) < 3
                    M(k).pred.note = 'too few single trials';
                else
                    M(k).pred = struct('ok', true, 'note', '', 'ttA', DS{b}.trig_ms(gA(:)'), 'ttB', DS{b}.trig_ms(gB(:)'), ...
                        'nA', numel(gA), 'nB', numel(gB));
                end
            end
        end
    end
    Res(q).u = u;  Res(q).m = M;
end

%% =============================== PRINT ================================

fprintf('\n--- RECOMMENDATION PER CONDITION AND BLOCK ---\n');
for q = 1:numel(Res)
    uu = U(Res(q).u);  M = Res(q).m;
    fprintf('\nSet %d | %s\n', setOfU(Res(q).u), condLabel_(uu));
    recSets = {};  tags = {};
    for k = 1:numel(M)
        b = M(k).b;  cc = Cs{b}(M(k).c);
        fprintf('  B%d %-11s trials %d/%d', b, Blocks(b).tag, numel(M(k).good), numel(cc.trials));
        if M(k).nBad > 0, fprintf(' (%d bad excluded)', M(k).nBad); end
        if M(k).skip, fprintf(' | fewer than 3 usable trials - skipped\n'); continue; end
        fprintf('\n     recommended (%2d/%d): %s\n', numel(M(k).rec), nChUse, fmtList_(M(k).rec));
        fprintf('     fragile     (%2d)   : %s\n', numel(M(k).fragile), fmtList_(M(k).fragile));
        if haveS(b) && numel(cc.stim) == 2
            if M(k).pred.ok
                fprintf('     prediction  : single Ch%d (%d trials) + single Ch%d (%d trials)\n', cc.stim(1), M(k).pred.nA, cc.stim(2), M(k).pred.nB);
            else
                fprintf('     prediction  : not shown (%s)\n', M(k).pred.note);
            end
        end
        if Print_Channel_Table
            fprintf('       ch   base(Hz)  SD(Hz)  thr(Hz)  resp(Hz)  net(Hz)  %%resp  WIN BIN DROP FRAC SAFE\n');
            for ci = 1:nChUse
                x = M(k).st(ci);
                fprintf('      %3d   %7.1f  %6.1f  %7.1f  %8.1f  %7.1f  %5.0f    %s   %s    %s    %s    %s   %s\n', chUse(ci), ...
                    x.muB, x.sdB, x.thr, x.postFR, x.netFR, 100*x.fracResp, yn_(x.winPass), yn_(x.binPass), yn_(x.passDrop), ...
                    yn_(x.passFrac), yn_(x.passSafe), ternary_(x.rec, 'REC', ternary_(x.fragile, 'fragile', '')));
            end
        end
        recSets{end+1} = M(k).rec;  tags{end+1} = sprintf('B%d', b); %#ok<SAGROW>
    end
    if isempty(recSets), continue; end
    both = recSets{1};
    for k = 2:numel(recSets), both = intersect(both, recSets{k}); end
    if numel(recSets) > 1
        fprintf('  AGREEMENT : in every block (%d): %s\n', numel(both), fmtList_(both));
        for k = 1:numel(recSets)
            only = setdiff(recSets{k}, both);
            fprintf('              only %s      (%d): %s\n', tags{k}, numel(only), fmtList_(only));
        end
    end
end

%% ============================ SAVE AUTO FILE ==========================

if Save_Auto
    fprintf('\n--- AUTO FILE (recommendations only - NOT the final lists) ---\n');
    for b = 1:nB
        newA = [];
        for q = 1:numel(Res)
            uu = U(Res(q).u);  M = Res(q).m;
            for k = 1:numel(M)
                if M(k).b ~= b || M(k).skip, continue; end
                cc = Cs{b}(M(k).c);  st = M(k).st;
                a_ = autoRec_(cc, numel(M(k).good), numel(D{b}.map), chUse, st, M(k).rec, M(k).fragile, Rule, BadTrial_Mode);
                if isempty(newA), newA = a_; else, newA(end+1) = a_; end %#ok<AGROW>
            end
        end
        if isempty(newA), continue; end
        f = fullfile(D{b}.folder, sprintf('%s_RespChnAuto.mat', D{b}.base_name));
        RespChnAuto = newA([]);
        if isfile(f)
            L = load(f);
            if isfield(L, 'RespChnAuto') && ~isempty(L.RespChnAuto), RespChnAuto = L.RespChnAuto; end
        end
        nNew = 0;  nRep = 0;
        for j = 1:numel(newA)
            kk = [];
            for i = 1:numel(RespChnAuto)
                if isequal(double(RespChnAuto(i).stimChannels(:)'), newA(j).stimChannels) && ...
                        abs(RespChnAuto(i).amp - newA(j).amp) < tol && abs(RespChnAuto(i).ptd_ms - newA(j).ptd_ms) < tol
                    kk = i;  break;
                end
            end
            if isempty(kk)
                if isempty(RespChnAuto), RespChnAuto = newA(j); else, RespChnAuto(end+1) = newA(j); end %#ok<AGROW>
                nNew = nNew + 1;
            else
                RespChnAuto(kk) = newA(j);  nRep = nRep + 1;
            end
        end
        save(f, 'RespChnAuto');
        fprintf('  B%d %s : %d new, %d replaced, %d conditions in file\n', b, f, nNew, nRep, numel(RespChnAuto));
    end
end

%% ============================ OVERRIDE ROWS ===========================

fprintf('\n--- AUTO LISTS (reference only - do not paste) ---\n');
for q = 1:numel(Res)
    uu = U(Res(q).u);  M = Res(q).m;
    for k = 1:numel(M)
        if M(k).skip, continue; end
        fprintf('  Set %2d | %-28s | B%d %-10s | auto (%2d): %s\n', setOfU(Res(q).u), condLabel_(uu), M(k).b, Blocks(M(k).b).tag, ...
            numel(M(k).rec), fmtList_(M(k).rec));
        if ~isempty(M(k).fragile)
            fprintf('  %6s   %-28s   %-13s   fragile  : %s\n', '', '', '', fmtList_(M(k).fragile));
        end
    end
end
if ~Save_Auto, fprintf('\nWARNING: Save_Auto = false - these conditions are NOT in the auto file; the override script will refuse them.\n'); end

fprintf('\n--- PASTE-READY ROWS for RespChn_Override_v1 (copy everything between the lines) ---\n');
fprintf('%%%% -------- copy from here --------\n');
for q = 1:numel(Res)
    uu = U(Res(q).u);  M = Res(q).m;
    for k = 1:numel(M)
        if M(k).skip, continue; end
        bt = sprintf('''B%d''', M(k).b);
        if isPairedDS
            fprintf('  [%d %d],%s %g,%s %g,%s [],  [],  %s;\n', uu.stim(1), uu.stim(2), pad_(sprintf('[%d %d]', uu.stim), 9), ...
                uu.amp, pad_(sprintf('%g', uu.amp), 7), uu.ptd, pad_(sprintf('%g', uu.ptd), 7), bt);
        else
            fprintf('  %d,%s %g,%s [],  [],  %s;\n', uu.stim(1), pad_(sprintf('%d', uu.stim(1)), 6), uu.amp, ...
                pad_(sprintf('%g', uu.amp), 7), bt);
        end
    end
end
fprintf('%%%% -------- copy to here --------\n');
fprintf('\n(The final lists are written only by RespChn_Override_v1.)\n');

%% ============================ TILE FIGURES ============================

blkCol = [0 0 0; 0 0.45 0.85; 0.55 0.2 0.7; 0.85 0.45 0; 0 0.55 0.4];
blkCol = blkCol(mod((1:nB)-1, size(blkCol,1)) + 1, :);
if Plot_Tiles
    [chOrd, grpLbl] = orderCh_(chUse, Electrode_Type, Channel_Order);
    edgesP = xRange_ms(1):binMs:xRange_ms(2);
    if edgesP(end) < xRange_ms(2), edgesP(end+1) = edgesP(end) + binMs; end
    ctr = edgesP(1:end-1) + binMs/2;
    g = 1;
    if curveSmooth_ms > 0
        sdb = curveSmooth_ms / binMs;  xg = -ceil(4*sdb):ceil(4*sdb);
        g = exp(-0.5*(xg/sdb).^2);  g = g / sum(g);
    end
    for q = 1:numel(Res)
        uu = U(Res(q).u);
        M = Res(q).m(~[Res(q).m.skip]);
        if isempty(M), continue; end
        nm = numel(M);
        TT = cell(1, nm);  for k = 1:nm, TT{k} = D{M(k).b}.trig_ms(M(k).good); end
        nTall = sum(cellfun(@numel, TT));
        pulses = 0;  if isPairedDS, pulses = unique([0 uu.ptd]); end
        blkTxt = strjoin(arrayfun(@(k) sprintf('B%d %s (%d tr)', M(k).b, Blocks(M(k).b).tag, numel(TT{k})), 1:nm, 'UniformOutput', false), ', ');
        if strcmpi(Show_Tiles, 'uncertain')
            keepCh = [];
            for k = 1:nm, keepCh = union(keepCh, chUse([M(k).st.uncertain])); end
            posQ = find(ismember(chOrd, keepCh));
            if isempty(posQ), fprintf('%s: no uncertain channel - no figure.\n', condLabel_(uu)); continue; end
        else
            posQ = 1:numel(chOrd);
        end
        nPq = ceil(numel(posQ) / Tiles_Per_Figure);
        for pg = 1:nPq
            idxPg = posQ((pg-1)*Tiles_Per_Figure + 1 : min(pg*Tiles_Per_Figure, numel(posQ)));
            chPg  = chOrd(idxPg);
            nR = ceil(numel(chPg) / nTileCols);
            fig = newFig_(sprintf('Set %d | %s | ch page %d/%d%s', setOfU(Res(q).u), condLabel_(uu), pg, nPq, ternary_(strcmpi(Show_Tiles, 'uncertain'), ' | uncertain only', '')), Figure_Window_Style, ...
                [0.01 0.03 0.98 0.90], Build_Figures_Invisibly);
            mL = 0.03; mR = 0.01; mB = 0.04; mT = 0.07; gx = 0.012; gy = 0.035;
            tw = (1 - mL - mR - (nTileCols-1)*gx) / nTileCols;
            th = (1 - mB - mT - (nR-1)*gy) / nR;
            for kk = 1:numel(chPg)
                ch = chPg(kk);  ci = find(chUse == ch, 1);
                col_ = mod(kk-1, nTileCols);  row_ = floor((kk-1)/nTileCols);
                ax = axes('Parent', fig, 'Position', [mL + col_*(tw+gx), 1 - mT - (row_+1)*th - row_*gy, tw, 0.86*th]);
                hold(ax, 'on');
                rateD = cell(1, nm);  predD = cell(1, nm);  S_ = cell(1, nm);  ymax = 1;
                for k = 1:nm
                    S_{k} = chanSpikes_(D{M(k).b}, ch);
                    rateD{k} = conv(cnt_(S_{k}, TT{k}, edgesP) / numel(TT{k}) / binMs * 1000, g, 'same');
                    if M(k).pred.ok
                        pr = predPSTH_(chanSpikes_(DS{M(k).b}, ch), M(k).pred.ttA, M(k).pred.ttB, uu.ptd, edgesP, binMs, baseline_win_ms);
                        predD{k} = conv(M(k).st(ci).muB + pr, g, 'same');
                    end
                    ymax = max([ymax; rateD{k}(:); predD{k}(:)]);
                    if strcmpi(YLim_Mode, 'all')
                        ymax = max(ymax, M(k).st(ci).thr);
                        if ~strcmp(Rule.test, 'window'), ymax = max(ymax, M(k).st(ci).thrBin); end
                    end
                end
                ymax = max(ymax * 1.15, YLim_Min_Hz);
                patch(ax, [resp_win_ms(1) resp_win_ms(2) resp_win_ms(2) resp_win_ms(1)], [0 0 ymax ymax], ...
                    [1 0.85 0.2], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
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
                for tp = pulses
                    plot(ax, [tp tp], [0 ymax], '-', 'Color', [0.85 0.3 0.3], 'LineWidth', 0.7);
                end
                tags = cell(1, nm);  anyRec = false;  allRec = true;  anyFrag = false;
                for k = 1:nm
                    x = M(k).st(ci);  cB = blkCol(M(k).b, :);
                    plot(ax, xRange_ms, x.muB*[1 1], ':', 'Color', cB, 'LineWidth', 0.8);
                    cT = 0.5*cB + [0.5 0 0];
                    if ~strcmp(Rule.test, 'bins')
                        yT = min(x.thr, 0.98*ymax);
                        plot(ax, xRange_ms, yT*[1 1], '--', 'Color', cT, 'LineWidth', 0.8);
                        if x.thr > ymax, plot(ax, xRange_ms(2), yT, '^', 'Color', cT, 'MarkerFaceColor', cT, 'MarkerSize', 4); end
                    end
                    if ~strcmp(Rule.test, 'window') && isfinite(x.thrBin)
                        yT = min(x.thrBin, 0.98*ymax);
                        plot(ax, resp_win_ms, yT*[1 1], '-.', 'Color', cT, 'LineWidth', 0.8);
                        if x.thrBin > ymax, plot(ax, resp_win_ms(2), yT, '^', 'Color', cT, 'MarkerFaceColor', cT, 'MarkerSize', 4); end
                    end
                    if ~isempty(predD{k}), plot(ax, ctr, predD{k}, '--', 'Color', [0.8 0 0.8], 'LineWidth', 1.1); end
                    plot(ax, ctr, rateD{k}, '-', 'Color', cB, 'LineWidth', 1.2);
                    anyRec = anyRec || x.rec;  allRec = allRec && x.rec;  anyFrag = anyFrag || x.fragile;
                    tags{k} = sprintf('B%d %s %+.0f', M(k).b, ternary_(x.rec, 'REC', ternary_(x.fragile, 'frag', '-')), x.netFR);
                end
                xlim(ax, xRange_ms);  ylim(ax, [0 ymax]);
                set(ax, 'FontSize', Tile_FontSize, 'Box', 'off', 'TickLength', [0.02 0.02]);
                if row_ < nR-1, set(ax, 'XTickLabel', []); end
                if allRec,                tc = [0 0.55 0.1];
                elseif anyRec || anyFrag, tc = [0.9 0.5 0];
                else,                     tc = [0.35 0.35 0.35];
                end
                title(ax, {sprintf('ch %d  %s', ch, grpLbl{idxPg(kk)}), strjoin(tags, ' | ')}, ...
                    'FontSize', Tile_FontSize, 'Color', tc, 'FontWeight', 'bold', 'Interpreter', 'none');
            end
            predTxt = '';
            if any(arrayfun(@(m) m.pred.ok, M)), predTxt = ' | magenta dashed = prediction (single A + single B shifted by PTD)'; end
            annotation(fig, 'textbox', [0 0.955 1 0.045], 'String', sprintf(['%s | page %d/%d | %s\n' ...
                'PSTH per block (B1 black, B2 blue; %g ms bins%s), raster behind (lighter) | dotted = baseline mean, dashed = window threshold, dash-dot = bin threshold, ' ...
                'yellow = response window, red = pulses%s | title per block: REC / frag / - and net FR (spikes/s) | ' ...
                'green = recommended in every block, orange = only some blocks or fragile'], ...
                sprintf('Set %d | %s', setOfU(Res(q).u), condLabel_(uu)), pg, nPq, blkTxt, binMs, ...
                ternary_(curveSmooth_ms > 0, sprintf(', smoothed %g ms', curveSmooth_ms), ''), predTxt), ...
                'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 9, 'Interpreter', 'none');
            if Build_Figures_Invisibly, fig.Visible = 'on'; end
            drawnow limitrate;
        end
    end
end

%% ===================== BLOCK-COMPARISON FIGURE (shared) =================

if Plot_BlockCompare
    qs = find(arrayfun(@(r) sum(~[r.m.skip]) >= 2, Res));
    if ~isempty(qs)
        stimKeys = arrayfun(@(q) mat2str(U(Res(q).u).stim), qs, 'UniformOutput', false);
        [sk, ~, so] = unique(stimKeys, 'stable');
        for gI = 1:numel(sk)
            qq = qs(so == gI);  nP = numel(qq);
            nc = min(nP, 4);  nr = ceil(nP / nc);
            fig = newFig_(sprintf('Block compare | %s', stimText_(U(Res(qq(1)).u))), Figure_Window_Style, ...
                [0.1 0.1 min(0.85, 0.22*nc + 0.05) min(0.85, 0.3*nr + 0.05)], Build_Figures_Invisibly);
            for j = 1:nP
                uu = U(Res(qq(j)).u);  M = Res(qq(j)).m(~[Res(qq(j)).m.skip]);
                M1 = M(1);  M2 = M(2);
                x1 = [M1.st.netFR];  x2 = [M2.st.netFR];  r1 = [M1.st.rec];  r2 = [M2.st.rec];
                ax = subplot(nr, nc, j, 'Parent', fig);  hold(ax, 'on');
                lim = [min([x1 x2 0]) max([x1 x2 1])];  lim = lim + [-0.05 0.05]*diff(lim);
                plot(ax, lim, lim, ':', 'Color', [0.5 0.5 0.5]);
                plot(ax, lim, [0 0], '-', 'Color', [0.85 0.85 0.85]);  plot(ax, [0 0], lim, '-', 'Color', [0.85 0.85 0.85]);
                grp = {~r1 & ~r2, r1 & r2, r1 & ~r2, ~r1 & r2};
                cols = {[0.7 0.7 0.7], [0 0.6 0.1], blkCol(M1.b,:), blkCol(M2.b,:)};
                nms = {'neither', 'both', sprintf('only B%d', M1.b), sprintf('only B%d', M2.b)};
                h = gobjects(1, 4);
                for g_ = 1:4
                    h(g_) = plot(ax, x1(grp{g_}), x2(grp{g_}), 'o', 'MarkerSize', 5, 'MarkerFaceColor', cols{g_}, 'MarkerEdgeColor', 'none');
                end
                xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
                xlabel(ax, sprintf('B%d net FR (spikes/s)', M1.b));  ylabel(ax, sprintf('B%d net FR (spikes/s)', M2.b));
                cr = corrcoef(x1, x2);  rr = NaN;  if numel(cr) == 4, rr = cr(1,2); end
                title(ax, sprintf('%g uA%s | r = %.2f | both %d, B%d only %d, B%d only %d', uu.amp, ...
                    ternary_(isPairedDS, sprintf(' | PTD %g', uu.ptd), ''), rr, sum(grp{2}), M1.b, sum(grp{3}), M2.b, sum(grp{4})), ...
                    'FontSize', 8, 'Interpreter', 'none');
                if j == 1, legend(ax, h, nms, 'Location', 'northwest', 'FontSize', 7, 'Box', 'off'); end
            end
            annotation(fig, 'textbox', [0 0.95 1 0.05], 'String', sprintf(['%s | one dot per channel | dotted = equal response in both blocks | ' ...
                'colour = recommended in which block'], stimText_(U(Res(qq(1)).u))), ...
                'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 9, 'Interpreter', 'none');
            if Build_Figures_Invisibly, fig.Visible = 'on'; end
            drawnow limitrate;
        end
    end
end

%% =============================== HELPERS ==============================

function fig = newFig_(name, style, posNorm, invisible)
vis = 'on';  if invisible, vis = 'off'; end
if strcmpi(style, 'docked')
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'docked', 'Visible', vis);
else
    fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'WindowStyle', 'normal', ...
        'Units', 'normalized', 'Position', posNorm, 'Visible', vis);
end
end

function a = autoRec_(cc, nGood, nMapPos, chUse, st, rec, fragile, Rule, badMode)
switch cc.type
    case 'single', ty = 'single';
    case 'sim',    ty = 'simultaneous';
    otherwise,     ty = 'sequential';
end
a = struct('set', cc.setIdx, 'stimChannels', cc.stim, 'stimType', ty, 'amp', cc.amp, 'ptd_ms', cc.ptd, ...
    'distance_um', cc.dist, 'n_trials', nGood, 'n_trials_total', numel(cc.trials), 'n_total_channels', nMapPos, ...
    'channels_checked', chUse, 'recommended', rec, 'fragile', fragile, 'uncertain', chUse([st.uncertain]), ...
    'netFR', [st.netFR], 'winPass', [st.winPass], 'binPass', [st.binPass], 'rule', Rule, 'badTrialMode', badMode, ...
    'checked_at', datestr(now, 'yyyy-mm-dd HH:MM:SS'), 'script', 'RespChn_Check_saveAuto_v3');
end

function m = newMem_()
m = struct('b', 0, 'c', 0, 'good', [], 'nBad', 0, 'skip', true, 'st', [], 'rec', [], 'fragile', [], ...
    'pred', struct('ok', false, 'note', ''));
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

function r = chanStats_(s, tt, R)
n = numel(tt);
bc = zeros(n, 1);  pc = zeros(n, 1);
eB = R.bw(1):R.binMs:R.bw(2);  eR = R.pw(1):R.binMs:R.pw(2);
Bb = zeros(n, max(numel(eB)-1, 0));  Rb = zeros(n, max(numel(eR)-1, 0));
for i = 1:n
    a1 = lb_(s, tt(i) + R.bw(1));  a2 = lb_(s, tt(i) + R.bw(2));
    p1 = lb_(s, tt(i) + R.pw(1));  p2 = lb_(s, tt(i) + R.pw(2));
    bc(i) = a2 - a1;  pc(i) = p2 - p1;
    if a2 > a1 && ~isempty(Bb), Bb(i, :) = histcounts(s(a1:a2-1) - tt(i), eB); end
    if p2 > p1 && ~isempty(Rb), Rb(i, :) = histcounts(s(p1:p2-1) - tt(i), eR); end
end
bDur = diff(R.bw) / 1000;  pDur = diff(R.pw) / 1000;
bFR = bc / bDur;  pFR = pc / pDur;
r.muB = mean(bFR);  r.sdB = std(bFR, 0);  r.sdUsed = max(r.sdB, R.sdFloor);
r.thr = r.muB + R.k_SD * r.sdUsed;
r.postFR = mean(pFR);  r.netFR = r.postFR - r.muB;
r.totalPost = sum(pc);
r.fracSpk = mean(pc > 0);
r.fracResp = mean(pc > r.muB * pDur);
% window test (all trials, and without the DropTopN strongest trials)
keep = 1:n;
if R.useDrop && n > R.dropN + 2
    [~, ord] = sort(pc, 'descend');  keep = sort(ord(R.dropN+1:end))';
end
r.winPass  = r.postFR >= r.thr && r.postFR > r.muB;   % the second part stops silent channels (0 >= 0) from passing
winDrop    = r.winPass && mean(pFR(keep)) >= r.thr;
% bin test
[r.binPass, r.thrBin, r.peakBin] = binTest_(Bb, Rb, 1:n, R);
binDrop = r.binPass && binTest_(Bb, Rb, keep, R);
switch R.test
    case 'window', r.passMean = r.winPass;                 r.passDrop = winDrop;
    case 'bins',   r.passMean = r.binPass;                 r.passDrop = binDrop;
    otherwise,     r.passMean = r.winPass || r.binPass;    r.passDrop = winDrop || binDrop;
end
if ~R.useDrop, r.passDrop = r.passMean; end
r.passFrac = ~R.useFrac || r.fracResp >= R.minFrac;
r.passSafe = ~R.useSafe || (r.totalPost >= R.minTot && r.fracSpk >= R.minFracSpk && r.postFR >= R.minFR);
r.rec = r.passMean && r.passDrop && r.passFrac && r.passSafe;
r.fragile = r.passMean && r.passSafe && ~r.rec;
mg = R.uncMargin;
nearWin = isfinite(r.thr) && r.thr > 0 && abs(r.postFR - r.thr) <= mg * r.thr;
nearBin = isfinite(r.thrBin) && r.thrBin > 0 && abs(r.peakBin - r.thrBin) <= mg * r.thrBin;
r.uncertain = r.fragile || (r.winPass ~= r.binPass) || nearWin || nearBin;
end

function [ok, thr, peak] = binTest_(Bb, Rb, rows, R)
ok = false;  thr = NaN;  peak = NaN;
if isempty(Bb) || isempty(Rb) || isempty(rows), return; end
nn = numel(rows);
bRate = sum(Bb(rows, :), 1) / nn / R.binMs * 1000;
rRate = sum(Rb(rows, :), 1) / nn / R.binMs * 1000;
thr = mean(bRate) + R.bin_kSD * max(std(bRate), R.bin_sdFloor);
peak = max(rRate);
above = rRate > thr;  cur = 0;  best = 0;
for i = 1:numel(above)
    if above(i), cur = cur + 1; else, cur = 0; end
    best = max(best, cur);
end
ok = best >= R.bin_minConsec;
end

function pr = predPSTH_(s, ttA, ttB, ptd, edges, binMs, bw)
% baseline-subtracted single A + single B shifted by ptd (spikes/s); the caller adds the paired baseline
rA = cnt_(s, ttA, edges) / numel(ttA) / binMs * 1000;
rB = cnt_(s, ttB - ptd, edges) / numel(ttB) / binMs * 1000;
pr = (rA - baseFR_(s, ttA, bw)) + (rB - baseFR_(s, ttB, bw));
end

function m = baseFR_(s, tt, bw)
c = 0;
for i = 1:numel(tt), c = c + lb_(s, tt(i) + bw(2)) - lb_(s, tt(i) + bw(1)); end
m = c / numel(tt) / (diff(bw) / 1000);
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

function s = yn_(tf)
if tf, s = 'Y'; else, s = '.'; end
end

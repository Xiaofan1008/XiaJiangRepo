%% ========================================================================
% RespChn_Override_v1.m
% RAT linearity data | RESPONDING-CHANNEL OVERRIDE -> FINAL LISTS | v1
%
% PURPOSE
%   Turns the automatic recommendation saved by RespChn_Check_saveAuto_v3
%   (<base>_RespChnAuto.mat, one per block) + YOUR CORRECTIONS into the final
%   responding-channel lists, saved in <base>_RespondingChannels.mat
%   (RespondingConfirmed, the same format the analysis scripts read).
%   Works on all blocks of one session at once, like the check script.
%
% ROWS  (paste the check script's "PASTE-READY ROWS", then edit Add / Remove)
%   SimSeq session:  rows = {
%       % StimCh   Amp(uA)  PTD(ms)  Add      Remove    Block
%         [1 3],    5,       5,       [],      [],       'B1';    % accept the auto list as it is
%         [1 3],    5,       0,       [42 44], [16],     'B1';    % auto list + 42 44, without 16
%   };
%   Single session:  rows = {
%       % StimCh  Amp(uA)  Add      Remove   Block
%         1,      5,       [],      [],      'B1';
%         1,      5,       [37],    [],      'B2';
%   };
%   - final list = (auto recommended  +  Add)  -  Remove
%   - EVERY ROW = A CONDITION YOU FINALIZE. Conditions without a row are not
%     touched (they stay unfinalized, or keep their earlier final list).
%   - Block: 'B1', 'B2', ... (or 1, 2, ...), or 'all' = every block whose auto
%     file holds the condition.
%   - A row whose condition is not in that block's auto file stops the script
%     (check it first with Save_Auto = true). Add and Remove sharing a channel,
%     channels outside the probe, or the same condition + block twice are errors.
%   - Notes are printed when Add holds channels that are already in the auto list,
%     or Remove holds channels that are not in it (harmless, but maybe a typo).
%
% OUTPUT (per block folder)
%   <base>_RespondingChannels.mat with RespondingConfirmed (set, stimChannels,
%   stimOrderLabel, stimType, amp, ptd_ms, distance_um, distance_note, n_trials,
%   n_total_channels, channels, n_responding, confirmed_at). A finalized
%   condition REPLACES an earlier entry of the same condition (stim channels +
%   amplitude + PTD); other entries are kept. A dated backup of the old file is
%   made before every save. do_save = false = dry run (print only).
%   At the end a CHECKLIST per block: conditions of the dataset with no final
%   list yet, and conditions that are in the auto file but not finalized.
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

% ---- the blocks of ONE session (the same folders as in the check script) ----
Blocks = struct('folder', {});
Blocks(1).folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_SimSeq1';
Blocks(2).folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_SimSeq1';

Electrode_Type = 3;           % 0 rigid | 1 flexible | 2 four-shank | 3 64chn+32chn hybrid
nPhysicalChannels_Fallback = 96;

% ---- the conditions you finalize (paste from the check script, edit Add / Remove) ----
rows = {
  % StimCh    Amp(uA)  PTD(ms)  Add   Remove   Block      (SimSeq: 6 columns)
  % StimCh  Amp(uA)  Add   Remove   Block                 (Single: 5 columns)

  [13 1],    3,       5,       [8 9 12 14 15 40 69 79 71],  [],  'B2';
  [13 1],    5,       5,       [67 70 71 72 73 77 81 82],  [],  'B2';
  [13 1],    10,      5,       [69:78 1],  [],  'B2';
  [1 15],    3,       0,       [6 13],  [],  'B2';
  [1 15],    3,       5,       [12],  [],  'B2';
  [1 15],    5,       0,       [72 40],  [61],  'B2';
  [1 15],    5,       5,       [16 40],  [],  'B2';
  [1 15],    10,      0,       [69 72 76 78 16 37 40 46],  [],  'B2';
  [1 15],    10,      5,       [65:82 37 40 42 46],  [],  'B2';
  [11 1],    3,       5,       [14 15 16],  [65 74 75 77],  'B2';
  [11 1],    5,       5,       [81 82 46],  [],  'B2';
  [11 1],    10,      5,       [65 66 67 68 69 70 71 72 73 74 75 76 77 78 81 82 16 40 44 46],  [],  'B2';
  [15 1],    3,       5,       [7 12 13 14 15 16 37],  [],  'B2';
  [15 1],    5,       5,       [65 67 70 71 72 ],  [],  'B2';
  [15 1],    10,      5,       [72 81 82 40 46 56],  [],  'B2';
};

do_save = false;              % false = dry run (print only); true = write the final files
Print_Checklist = true;
Condition_Tolerance = 1e-4;

%% =============================== LOAD =================================

assert(~isempty(Blocks), 'Blocks is empty.');
tol = Condition_Tolerance;
nB = numel(Blocks);
X = cell(1, nB);  A = cell(1, nB);
for b = 1:nB
    X{b} = decodeExp_(Blocks(b).folder, Electrode_Type, nPhysicalChannels_Fallback, tol);
    fA = fullfile(Blocks(b).folder, sprintf('%s_RespChnAuto.mat', X{b}.base_name));
    A{b} = [];
    if isfile(fA)
        L = load(fA, 'RespChnAuto');
        if isfield(L, 'RespChnAuto'), A{b} = L.RespChnAuto; end
    end
end
isPaired = X{1}.sim_stim >= 2;
assert(all(cellfun(@(x) (x.sim_stim >= 2) == isPaired, X)), 'All blocks must be the same type (all Single OR all SimSeq).');

fprintf('\n============================================================\n');
fprintf('RESPONDING-CHANNEL OVERRIDE (v1)  -  %s session, %d block(s)  -  %s\n', ...
    ternary_(isPaired, 'SIMSEQ', 'SINGLE'), nB, ternary_(do_save, 'SAVING', 'DRY RUN (do_save = false)'));
fprintf('============================================================\n');
for b = 1:nB
    fprintf('  B%d  %s\n      auto file: %d condition(s)\n', b, Blocks(b).folder, numel(A{b}));
end

nCol = ternary_(isPaired, 6, 5);
if isempty(rows)
    fprintf('\nrows is empty - nothing to finalize.\n');
    if Print_Checklist, printChecklist_(X, A, Blocks, isPaired, tol); end
    return;
end
assert(iscell(rows) && size(rows, 2) == nCol, 'rows must have %d columns for a %s session: %s.', nCol, ...
    ternary_(isPaired, 'SimSeq', 'Single'), ternary_(isPaired, 'StimCh, Amp, PTD, Add, Remove, Block', 'StimCh, Amp, Add, Remove, Block'));

%% ============================ RESOLVE ROWS ============================

F = struct('b', {}, 'ia', {}, 'final', {}, 'row', {});   % one per (row, block)
for r = 1:size(rows, 1)
    st = double(rows{r, 1});  st = st(:)';  amp = double(rows{r, 2});
    if isPaired, ptd = double(rows{r, 3}); add = rows{r, 4}; rem = rows{r, 5}; blkV = rows{r, 6};
    else,        ptd = 0;                  add = rows{r, 3}; rem = rows{r, 4}; blkV = rows{r, 5};
    end
    assert(numel(st) == ternary_(isPaired, 2, 1) && all(st == fix(st)), 'Row %d: StimCh must have %d channel(s).', r, ternary_(isPaired, 2, 1));
    assert(isscalar(amp) && isscalar(ptd), 'Row %d: Amp and PTD must be single numbers.', r);
    assert(isnumeric(add) && isnumeric(rem), 'Row %d: Add and Remove must be numeric lists ([] = none).', r);
    add = unique(double(add(:)'));  rem = unique(double(rem(:)'));
    assert(isempty(intersect(add, rem)), 'Row %d: channel(s) %s in both Add and Remove.', r, fmtList_(intersect(add, rem)));
    blk = parseBlk_(blkV, nB, r);
    lbl = sprintf('%s | %g uA%s', stimTxt_(st, ptd, isPaired, tol), amp, ternary_(isPaired, sprintf(' | PTD %g ms', ptd), ''));
    found = 0;
    for b = 1:nB
        if blk > 0 && b ~= blk, continue; end
        ia = findAuto_(A{b}, st, amp, ptd, tol);
        if isempty(ia)
            if blk > 0
                error(['Row %d (%s): not in the auto file of B%d.\nRun RespChn_Check_saveAuto_v3 on this condition ' ...
                    'with Save_Auto = true first.'], r, lbl, b);
            end
            continue;
        end
        bad = [add rem];  bad = bad(bad < 1 | bad > X{b}.nMapPos | bad ~= fix(bad));
        assert(isempty(bad), 'Row %d: channels outside 1-%d: %s', r, X{b}.nMapPos, fmtList_(bad));
        for q = 1:numel(F)
            if F(q).b == b && F(q).ia == ia
                error('Rows %d and %d finalize the same condition in B%d.', F(q).row, r, b);
            end
        end
        auto = double(A{b}(ia).recommended(:)');
        fin  = setdiff(union(auto, add), rem);
        F(end+1) = struct('b', b, 'ia', ia, 'final', fin, 'row', r); %#ok<SAGROW>
        found = found + 1;
        fprintf('\nRow %d  B%d  %s\n   auto  (%2d): %s\n', r, b, lbl, numel(auto), fmtList_(auto));
        if ~isempty(add) || ~isempty(rem)
            fprintf('   add       : %s\n   remove    : %s\n', fmtList_(add), fmtList_(rem));
        end
        fprintf('   FINAL (%2d): %s\n', numel(fin), fmtList_(fin));
        if ~isempty(intersect(add, auto)), fprintf('   note: Add %s already in the auto list\n', fmtList_(intersect(add, auto))); end
        if ~isempty(setdiff(rem, auto)),   fprintf('   note: Remove %s not in the auto list\n', fmtList_(setdiff(rem, auto))); end
    end
    if found == 0
        error('Row %d (%s): not in the auto file of any block. Run RespChn_Check_saveAuto_v3 with Save_Auto = true first.', r, lbl);
    end
end

%% ================================ SAVE ================================

for b = 1:nB
    fb = F([F.b] == b);
    if isempty(fb), continue; end
    outFile = fullfile(Blocks(b).folder, sprintf('%s_RespondingChannels.mat', X{b}.base_name));
    RespondingConfirmed = emptyConf_();
    if isfile(outFile)
        L = load(outFile, 'RespondingConfirmed');
        if isfield(L, 'RespondingConfirmed') && ~isempty(L.RespondingConfirmed), RespondingConfirmed = L.RespondingConfirmed; end
    end
    fprintf('\n--- B%d  %s ---\n', b, outFile);
    for j = 1:numel(fb)
        New = makeRecord_(A{b}(fb(j).ia), fb(j).final, Electrode_Type);
        k = findConf_(RespondingConfirmed, New.stimChannels, New.amp, New.ptd_ms, tol);
        if isempty(k)
            RespondingConfirmed(end+1) = New; %#ok<SAGROW>
            fprintf('  NEW      %-12s %6g uA | PTD %4g ms : %2d ch\n', New.stimOrderLabel, New.amp, New.ptd_ms, New.n_responding);
        else
            old = double(RespondingConfirmed(k).channels(:)');
            RespondingConfirmed(k) = New;
            fprintf('  REPLACED %-12s %6g uA | PTD %4g ms : %2d ch (was %d)%s\n', New.stimOrderLabel, New.amp, New.ptd_ms, ...
                New.n_responding, numel(old), ternary_(isequal(old, New.channels), '  [unchanged]', ...
                sprintf('  [+%s  -%s]', fmtList_(setdiff(New.channels, old)), fmtList_(setdiff(old, New.channels)))));
        end
    end
    if do_save
        if isfile(outFile)
            bak = fullfile(Blocks(b).folder, sprintf('%s_RespondingChannels_BACKUP_%s.mat', X{b}.base_name, datestr(now, 'yyyymmdd_HHMMSS')));
            copyfile(outFile, bak);
            fprintf('  old file backed up to %s\n', bak);
        end
        save(outFile, 'RespondingConfirmed', '-v7.3');
        fprintf('  SAVED (%d final conditions in this file now)\n', numel(RespondingConfirmed));
    else
        fprintf('  (dry run - nothing written; set do_save = true to save)\n');
    end
    X{b}.pending = RespondingConfirmed;
end

%% ============================== CHECKLIST =============================

if Print_Checklist, printChecklist_(X, A, Blocks, isPaired, tol); end

%% =============================== HELPERS ==============================

function X = decodeExp_(folder, Electrode_Type, nChFallback, tol)
assert(isfolder(folder), 'Folder not found: %s', folder);
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe), fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true)); end
assert(numel(fe) == 1, 'Expected one *_exp_datafile_*.mat in %s (found %d).', folder, numel(fe));
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
X.folder = folder;
X.base_name = regexprep(fe(1).name, '_exp_datafile_\d+\.mat$', '');
X.sim_stim = double(E.simultaneous_stim);  ns = X.sim_stim;
nT = double(E.n_Trials);
nCh = [];
for pat = {'*.sp_xia_stitched.mat', '*.sp_xia_filtered.mat', '*.sp_xia.mat'}
    d = dir(fullfile(folder, pat{1}));
    if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
    if isempty(d), continue; end
    w = whos('-file', fullfile(folder, d(1).name));
    w = w(ismember({w.name}, {'sp_clipped', 'sp_waveforms'}));
    if ~isempty(w), nCh = max(w(1).size); break; end
end
if isempty(nCh)
    warning('RCO:nch', 'No spike file in %s - using nPhysicalChannels_Fallback = %d.', folder, nChFallback);
    nCh = nChFallback;
end
X.nMapPos = numel(ChnMap(Electrode_Type, nCh));
SP = E.StimParams;
ampAll = double(cell2mat(SP(2:end, 16)));
trialAmp = ampAll(1:ns:end);  trialAmp = trialAmp(1:nT);  trialAmp(trialAmp == -1) = 0;
[Amps, ~, ampIdx] = unique(trialAmp(:));
if ns >= 2
    ptdAll = double(cell2mat(SP(2:end, 6)));
    tp = ptdAll(2:ns:end);  tp = tp(1:nT);
    [P_, ~, ptdIdx] = unique(tp(:));  PTDs = P_ / 1000;
else
    PTDs = 0;  ptdIdx = ones(nT, 1);
end
names = SP(2:end, 1);  names = names(1:nT*ns);
[isM, idx] = ismember(names, E.E_MAP(2:end));
assert(all(isM), '%d stimulation entries could not be mapped through E_MAP (%s).', sum(~isM), folder);
seq = zeros(nT, ns);
for t = 1:nT
    m = idx((t-1)*ns + (1:ns));  m = m(m > 0);
    seq(t, 1:numel(m)) = m(:)';
end
[uc, ~, cls] = unique(seq, 'rows', 'stable');
C = struct('stim', {}, 'amp', {}, 'ptd', {});
for si = 1:size(uc, 1)
    st = uc(si, uc(si, :) > 0);
    if isempty(st), continue; end
    for ai = 1:numel(Amps)
        for pj = 1:numel(PTDs)
            if ~any(cls == si & ampIdx == ai & ptdIdx == pj), continue; end
            C(end+1) = struct('stim', double(st(:)'), 'amp', Amps(ai), 'ptd', PTDs(pj)); %#ok<AGROW>
        end
    end
end
X.C = C;
X.pending = [];
end

function k = findAuto_(A, stim, amp, ptd, tol)
k = [];
for j = 1:numel(A)
    if isequal(double(A(j).stimChannels(:)'), stim) && abs(A(j).amp - amp) < tol && abs(A(j).ptd_ms - ptd) < tol
        k = j;  return;
    end
end
end

function k = findConf_(RC, stim, amp, ptd, tol)
k = [];
for j = 1:numel(RC)
    if isequal(double(RC(j).stimChannels(:)'), double(stim(:)')) && abs(RC(j).amp - amp) < tol && abs(RC(j).ptd_ms - ptd) < tol
        k = j;  return;
    end
end
end

function R = emptyConf_()
R = struct('set', {}, 'stimChannels', {}, 'stimOrderLabel', {}, 'stimType', {}, ...
    'amp', {}, 'ptd_ms', {}, 'distance_um', {}, 'distance_note', {}, 'n_trials', {}, ...
    'n_total_channels', {}, 'channels', {}, 'n_responding', {}, 'confirmed_at', {});
end

function R = makeRecord_(a, chans, Electrode_Type)
st = double(a.stimChannels(:)');
note = '';  dist = a.distance_um;
if numel(st) == 2, [dist, note] = ChnPairDistance(st(1), st(2), Electrode_Type); end
R = emptyConf_();
R(1).set = a.set;
R(1).stimChannels = st;
R(1).stimOrderLabel = strjoin(arrayfun(@(x) sprintf('Ch%d', x), st, 'UniformOutput', false), ' -> ');
R(1).stimType = a.stimType;
R(1).amp = a.amp;
R(1).ptd_ms = a.ptd_ms;
R(1).distance_um = dist;
R(1).distance_note = note;
R(1).n_trials = a.n_trials_total;
R(1).n_total_channels = a.n_total_channels;
R(1).channels = sort(chans(:)');
R(1).n_responding = numel(chans);
R(1).confirmed_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
end

function b = parseBlk_(v, nB, r)
if isempty(v), b = 0; return; end
if isnumeric(v)
    b = double(v);
else
    v = strtrim(char(v));
    if strcmpi(v, 'all'), b = 0; return; end
    tk = regexp(v, '^[Bb]?(\d+)$', 'tokens', 'once');
    assert(~isempty(tk), 'Row %d: block must be ''B1'', ''B2'', ... or ''all'' (got ''%s'').', r, v);
    b = str2double(tk{1});
end
assert(isscalar(b) && b >= 0 && b <= nB && b == fix(b), 'Row %d: block %g does not exist (1-%d).', r, b, nB);
end

function printChecklist_(X, A, Blocks, isPaired, tol)
fprintf('\n--- CHECKLIST ---\n');
for b = 1:numel(X)
    RC = X{b}.pending;
    if isempty(RC)
        f = fullfile(Blocks(b).folder, sprintf('%s_RespondingChannels.mat', X{b}.base_name));
        RC = emptyConf_();
        if isfile(f)
            L = load(f, 'RespondingConfirmed');
            if isfield(L, 'RespondingConfirmed') && ~isempty(L.RespondingConfirmed), RC = L.RespondingConfirmed; end
        end
    end
    noFinal = {};  autoOnly = {};
    for k = 1:numel(X{b}.C)
        cc = X{b}.C(k);
        lbl = sprintf('%s %g uA%s', stimTxt_(cc.stim, cc.ptd, isPaired, tol), cc.amp, ternary_(isPaired, sprintf(' PTD %g', cc.ptd), ''));
        if isempty(findConf_(RC, cc.stim, cc.amp, cc.ptd, tol))
            noFinal{end+1} = lbl; %#ok<AGROW>
            if ~isempty(findAuto_(A{b}, cc.stim, cc.amp, cc.ptd, tol)), autoOnly{end+1} = lbl; end %#ok<AGROW>
        end
    end
    fprintf('  B%d: %d of %d conditions have NO final list%s\n', b, numel(noFinal), numel(X{b}.C), ternary_(isempty(noFinal), ' - complete', ':'));
    for k = 1:numel(noFinal)
        fprintf('       %-30s %s\n', noFinal{k}, ternary_(any(strcmp(autoOnly, noFinal{k})), '(checked, in auto file - add a row)', '(not checked yet)'));
    end
end
end

function s = stimTxt_(st, ptd, isPaired, tol)
lab = arrayfun(@(x) sprintf('Ch%d', x), st, 'UniformOutput', false);
if ~isPaired || numel(st) == 1, s = strjoin(lab, '');
elseif abs(ptd) < tol,           s = strjoin(lab, '+');
else,                            s = strjoin(lab, '->');
end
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

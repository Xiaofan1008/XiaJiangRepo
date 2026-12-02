%% ========================================================================
% RespChn_Entry_v2.m
% RAT linearity data | RESPONDING-CHANNEL ENTRY | v2
%
% PURPOSE
%   Type the FINAL responding channels you decided with RespChn_Check_v2 (copy
%   its paste-ready block and edit it). Works on ALL BLOCKS OF ONE SESSION at
%   once, exactly like the check script. Each row can carry a BLOCK column: the
%   list is then saved only into that block, so a shared condition such as
%   single Ch1 can have a different list in each block (each block decided on
%   its own data). Block 'all' (or '', or no block column) = every block that
%   holds the condition. You can enter rows as you go: run it after checking
%   each set; rows of earlier sets do not need to stay in the table.
%
% ENTRY FORMAT  (one row per condition)
%   SimSeq session:  entries = {
%       % StimCh   Amp(uA)  PTD(ms)  Responding channels   Block
%         [1 3],    5,       0,       [2:9 12 14],          'B1';
%         [1 3],    5,       5,       [2:10 12:14],         'B1';
%         [3 1],    5,       5,       [],                   'B1';   % [] = reviewed, NO responding channel
%   };
%   Single session:  entries = {
%       % StimCh  Amp(uA)  Responding channels   Block
%         1,      5,       [2:9 12],             'B1';
%         1,      5,       [2:16 37 40],         'B2';    % shared Ch1: its own list per block
%         3,      5,       [4:8],                'B1';
%   };
%   Block: 'B1', 'B2', ... (or 1, 2, ...), or 'all' / '' = every block holding the condition.
%   A table WITHOUT the block column also works (then every row = 'all'),
%   but all rows of one table must have the same number of columns.
%   - StimCh = map-position stim channels in FIRING ORDER ([1 3] and [3 1] are
%     different conditions; for PTD 0 use the order shown by the check script).
%   - A row REPLACES whatever was saved for that condition (a final list, not a
%     patch). Conditions you do not list are left untouched.
%   - A row that matches no condition (in its block) stops the script and lists
%     the conditions that exist. The same condition + block twice is an error.
%
% OUTPUT (per block folder, same file and format as before)
%   <base_name>_RespondingChannels.mat with RespondingConfirmed (one element per
%   confirmed condition: set, stimChannels, stimOrderLabel, stimType, amp,
%   ptd_ms, distance_um, distance_note, n_trials, n_total_channels, channels,
%   n_responding, confirmed_at) - the format Linearity_Dist_FixAmp_v1 /
%   SimSeq_BadTrial_Check_Amp_v1 read. Existing entries are matched by stim
%   channels + amplitude + PTD. A dated backup of the old file is made before
%   every save. RespondingEntryLog (what was typed, when, by which script) is
%   saved in the same file.
%   After saving it prints, per block, a REVIEW CHECKLIST of conditions with no
%   saved list yet, so a forgotten condition is not mistaken for "no channels".
%
% OPTIONAL CROSS-CHECK (SimSeq sessions; information only, never changes anything)
%   If a block's single_folder is set and that Single folder already has its
%   lists, each paired row is compared with the union of single A + single B
%   (same amplitude): channels responding in the pair but in neither single,
%   and channels responding in a single but not in the pair.
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

% ---- the blocks of ONE session (the same list as in RespChn_Check_v2) ----
Blocks = struct('folder', {}, 'single_folder', {});

% Single Chn Response Check
% Blocks(1).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';
% Blocks(1).single_folder = '';
% Blocks(2).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';
% Blocks(2).single_folder = '';

% SimSeq Response Check:
Blocks(1).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_SimSeq1';
Blocks(1).single_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';   % cross-check only
Blocks(2).folder        = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_SimSeq1';
Blocks(2).single_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';

Electrode_Type = 3;           % 0 rigid | 1 flexible | 2 four-shank | 3 64chn+32chn hybrid
nPhysicalChannels_Fallback = 96;   % used only if the channel count cannot be read from the spike file

% ---- the FINAL lists (paste the check script's block here, then edit) ----
entries = {
  % StimCh  Amp(uA)  Responding channels  [Block]            (Single session: 3 or 4 columns)
  % StimCh  Amp(uA)  PTD(ms)  Responding channels  [Block]   (SimSeq session: 4 or 5 columns)

  % Single Chn Respond Chns
  % 1,      3,       [2:14 37 40 42 44 45 46], 'B1';   % 100_400um (shared)
  % 1,      3,       [2:16 35 37 40 44:46 48], 'B2';   % 500_700um (shared)
  % 1,      5,       [1:16 35 37 40 42 44 45 48 79 80],   'B1';   % 100_400um (shared)
  % 1,      5,       [1:16 34 35 37 40 42 44:47 48 79:81], 'B2';   % 500_700um (shared)
  % 1,      10,      [1:16 35 37 40 42 45 47 48 55 57],         'B1';   % 100_400um (shared)
  % 1,      10,      [1:16 34 35 37 39 40 42 44:48 57 79:82], 'B2';   % 500_700um (shared)
  % 
  % 3,      3,       [2 3 8:12 14 37 40 42 45 46],             'B1';   % 100_400um
  % 3,      5,       [1:16 37 40 45 46 79 80],   'B1';   % 100_400um
  % 3,      10,      [1:16 35 37 40 42 45 46 48 76 77 78], 'B1';   % 100_400um
  % 
  % 5,      3,       [1 2 4 6 7 9:15 37 40 42 45],        'B1';   % 100_400um
  % 5,      5,       [1:16 35:38 40 42 43 45:48],   'B1';   % 100_400um
  % 5,      10,      [1:16 34 35 37 40 43:48 57 80], 'B1';   % 100_400um
  % 
  % 7,      3,       [12 13 46],                         'B1';   % 100_400um
  % 7,      5,       [1:9 11:16 34 40 42 46 47],    'B1';   % 100_400um
  % 7,      10,      [1:16 34 35 37 39 40 42:47 52 55 80],   'B1';   % 100_400um
  % 
  % 9,      0,       [],                         'B1';   % 100_400um
  % 9,      3,       [13:15],                         'B1';   % 100_400um
  % 9,      5,       [2:16 34 35 38 41 43 46:48],              'B1';   % 100_400um
  % 9,      10,      [1:16 33 35 37:42 45:48 51 52 55 59], 'B1';   % 100_400um
  % 
  % 11,     3,       [13],                       'B2';   % 500_700um
  % 11,     5,       [12 13],                       'B2';   % 500_700um
  % 11,     10,      [5 6 9 11 12 13 35 44 45 46],                     'B2';   % 500_700um
  % 
  % 13,     3,       [],                         'B2';   % 500_700um
  % 13,     5,       [],                         'B2';   % 500_700um
  % 13,     10,      [4 5 9 13 15 37 39 43:45 58 60],                        'B2';   % 500_700um
  % 
  % 15,     0,       [],                         'B2';   % 500_700um
  % 15,     3,       [15],                         'B2';   % 500_700um
  % 15,     5,       [13 43],                         'B2';   % 500_700um
  % 15,     10,      [14 16 44:45 56 58 60],                         'B2';   % 500_700um

  % Sim/Seq Respond Chns
  [1 3],     3,       0,       [2:6 8],                    'B1';   % 100_400um
  [1 3],     3,       5,       [2:4 6 10 11 35 40 45 46],  'B1';   % 100_400um
  [1 3],     5,       0,       [1:15],                     'B1';   % 100_400um
  [1 3],     5,       5,       [2:4 6:15 35 37 45 48],     'B1';   % 100_400um
  [1 3],     10,      0,       [1:16 26 30 37 40 44:46 48], 'B1';   % 100_400um
  [1 3],     10,      5,       [1:16 35 77],               'B1';   % 100_400um

  [1 7],     3,       0,       [2:4 13],                   'B1';   % 100_400um
  [1 7],     3,       5,       [2 6 40 46],                'B1';   % 100_400um
  [1 7],     5,       0,       [1:4 6:9 11 13:15],         'B1';   % 100_400um
  [1 7],     5,       5,       [1:4 6:14 35 37 45 48 80],  'B1';   % 100_400um
  [1 7],     10,      0,       [1:16 26 48],               'B1';   % 100_400um
  [1 7],     10,      5,       [1:16 35],                  'B1';   % 100_400um

  [3 1],     3,       5,       [2 4 6 7 35 37 40 45 46],   'B1';   % 100_400um
  [3 1],     5,       5,       [1:15 37 45 75],            'B1';   % 100_400um
  [3 1],     10,      5,       [1:4 6:16 37 45 48 76 77],  'B1';   % 100_400um

  [1 9],     3,       0,       [2:5 8 15],                 'B1';   % 100_400um
  [1 9],     3,       5,       [2 4 6 35 40 46],           'B1';   % 100_400um
  [1 9],     5,       0,       [2:14],                     'B1';   % 100_400um
  [1 9],     5,       5,       [1:14 35 37 45 48 80],      'B1';   % 100_400um
  [1 9],     10,      0,       [1:16 35 40 42 48],         'B1';   % 100_400um
  [1 9],     10,      5,       [1:11 13 14 35 39],         'B1';   % 100_400um

  [1 5],     3,       0,       [],                         'B1';   % 100_400um
  [1 5],     3,       5,       [2 40 46],                  'B1';   % 100_400um
  [1 5],     5,       0,       [2:15 61],                  'B1';   % 100_400um
  [1 5],     5,       5,       [1:16 35 37 45 48 69 77 80], 'B1';   % 100_400um
  [1 5],     10,      0,       [1:16 26 33 35 37 40 42 45 46 48], 'B1';   % 100_400um
  [1 5],     10,      5,       [1:16 35 47 55],            'B1';   % 100_400um

  [7 1],     3,       5,       [2 3 5 6 8 40 45 46],       'B1';   % 100_400um
  [7 1],     5,       5,       [2:4 6:14 37],              'B1';   % 100_400um
  [7 1],     10,      5,       [1:16 34 39 42 43 46:48 71 79 80], 'B1';   % 100_400um

  [9 1],     3,       5,       [2:4 6 37 40 42 45 46],     'B1';   % 100_400um
  [9 1],     5,       5,       [1:4 6:14 35 37 45 46],     'B1';   % 100_400um
  [9 1],     10,      5,       [1:16 35 38:40 48],         'B1';   % 100_400um

  [5 1],     3,       5,       [1:3 6:8 10 37 40 42 45 46], 'B1';   % 100_400um
  [5 1],     5,       5,       [1:15 35 37 40 45 48],      'B1';   % 100_400um
  [5 1],     10,      5,       [1:16 34 43 46:48 71 76 77 79:81], 'B1';   % 100_400um

  [1 13],    3,       0,       [2:4 6 16],                 'B2';   % 500_700um
  [1 13],    3,       5,       [2:11 14 15 35 37 40 44:46 48 80], 'B2';   % 500_700um
  [1 13],    5,       0,       [1:15 35 61 62],            'B2';   % 500_700um
  [1 13],    5,       5,       [1:15 35 37 44 45 81],      'B2';   % 500_700um
  [1 13],    10,      0,       [1:15 26 27 46],            'B2';   % 500_700um
  [1 13],    10,      5,       [1:16 34 35 44 45 47 48 81], 'B2';   % 500_700um
  
  [1 11],    3,       0,       [2:8 14 15 44],             'B2';   % 500_700um
  [1 11],    3,       5,       [2:10 12:15 35 37 40 44:46 48 65 66 80], 'B2';   % 500_700um
  [1 11],    5,       0,       [1:16 35 61],               'B2';   % 500_700um
  [1 11],    5,       5,       [1:16 35 37 44 45 81],      'B2';   % 500_700um
  [1 11],    10,      0,       [1:16 25:27 42 61 94],      'B2';   % 500_700um
  [1 11],    10,      5,       [1:16 34 35 44 45 47 48 71 78 81 82], 'B2';   % 500_700um
  
  [13 1],    3,       5,       [2:7 10 13 37 46],          'B2';   % 500_700um
  [13 1],    5,       5,       [1:15 37 45 46 68],         'B2';   % 500_700um
  [13 1],    10,      5,       [2:16 35 40 42 46 72],      'B2';   % 500_700um
  
  [1 15],    3,       0,       [2:5 7 8 13 15],            'B2';   % 500_700um
  [1 15],    3,       5,       [2:10 14 15 35 37 40 44:46 48 80], 'B2';   % 500_700um
  [1 15],    5,       0,       [1:15 35 46 48 61],         'B2';   % 500_700um
  [1 15],    5,       5,       [1:15 35 37 44 45 81],      'B2';   % 500_700um
  [1 15],    10,      0,       [1:15 26 52 61],            'B2';   % 500_700um
  [1 15],    10,      5,       [1:16 34 35 44 45 47 48 71 78 80 81], 'B2';   % 500_700um
  
  [11 1],    3,       5,       [2:7 9 12 13 37 40 46 65 74 75 77], 'B2';   % 500_700um
  [11 1],    5,       5,       [1:16 35 37 45 72],         'B2';   % 500_700um
  [11 1],    10,      5,       [1:15 35 42 45 48],         'B2';   % 500_700um
  
  [15 1],    3,       5,       [2:6 40 46],                'B2';   % 500_700um
  [15 1],    5,       5,       [1:16 35 37 45 68],         'B2';   % 500_700um
  [15 1],    10,      5,       [1:16 42 45],               'B2';   % 500_700um

};

do_save = true;              % false = check and print only (dry run); true = write the files
Print_Checklist = true;       % list the conditions that still have no saved list
Condition_Tolerance = 1e-4;

%% =============================== LOAD =================================

assert(~isempty(Blocks), 'Blocks is empty.');
tol = Condition_Tolerance;
nB = numel(Blocks);
X = cell(1, nB);
for b = 1:nB
    X{b} = decodeExp_(Blocks(b).folder, Electrode_Type, nPhysicalChannels_Fallback, tol);
end
isPaired = X{1}.sim_stim >= 2;
assert(all(cellfun(@(x) (x.sim_stim >= 2) == isPaired, X)), 'All blocks must be the same type (all Single OR all SimSeq).');

fprintf('\n============================================================\n');
fprintf('RESPONDING-CHANNEL ENTRY (v2)  -  %s session, %d block(s)  -  %s\n', ...
    ternary_(isPaired, 'SIMSEQ', 'SINGLE'), nB, ternary_(do_save, 'SAVING', 'DRY RUN (do_save = false)'));
fprintf('============================================================\n');
for b = 1:nB
    fprintf('  B%d  %s  (%d conditions, %d channels)\n', b, Blocks(b).folder, numel(X{b}.C), X{b}.nMapPos);
end

%% ============================ CHECK ENTRIES ===========================

nCol = ternary_(isPaired, 4, 3);
if isempty(entries)
    fprintf('\nentries is empty - nothing to enter.\n');
    printConds_(X, Blocks, isPaired);
    if Print_Checklist, printChecklist_(X, Blocks, isPaired, tol); end
    return;
end
assert(iscell(entries) && any(size(entries, 2) == [nCol nCol+1]), ...
    'entries must have %d columns for a %s session: %s, Block (the Block column may be left out).', nCol+1, ...
    ternary_(isPaired, 'SimSeq', 'Single'), ternary_(isPaired, 'StimCh, Amp, PTD, channels', 'StimCh, Amp, channels'));
hasBlk = size(entries, 2) == nCol + 1;
nE = size(entries, 1);

rows = struct('stim', {}, 'amp', {}, 'ptd', {}, 'chans', {}, 'hits', {}, 'blk', {});
for r = 1:nE
    st = double(entries{r, 1});  amp = double(entries{r, 2});
    if isPaired, ptd = double(entries{r, 3}); ch = entries{r, 4}; else, ptd = 0; ch = entries{r, 3}; end
    assert(isnumeric(st) && ~isempty(st) && all(st == fix(st)), 'Row %d: StimCh must be channel number(s).', r);
    st = st(:)';
    assert(numel(st) == ternary_(isPaired, 2, 1), 'Row %d: StimCh must have %d channel(s) for this session.', r, ternary_(isPaired, 2, 1));
    assert(isscalar(amp) && isfinite(amp), 'Row %d: Amp must be one number.', r);
    assert(isscalar(ptd) && isfinite(ptd), 'Row %d: PTD must be one number.', r);
    assert(isnumeric(ch), 'Row %d: the channels must be a numeric list ([] = none).', r);
    ch = unique(double(ch(:)'));
    blk = 0;                               % 0 = every block holding the condition
    if hasBlk, blk = parseBlk_(entries{r, nCol+1}, nB, r); end
    hits = zeros(0, 2);                    % [block conditionIndex]
    for b = 1:nB
        if blk > 0 && b ~= blk, continue; end
        c = find(arrayfun(@(k) isequal(X{b}.C(k).stim, st) && abs(X{b}.C(k).amp - amp) < tol && ...
            abs(X{b}.C(k).ptd - ptd) < tol, 1:numel(X{b}.C)), 1);
        if ~isempty(c)
            bad = ch(ch < 1 | ch > X{b}.nMapPos | ch ~= fix(ch));
            assert(isempty(bad), 'Row %d: channels outside 1-%d: %s', r, X{b}.nMapPos, mat2str(bad));
            hits(end+1, :) = [b c]; %#ok<AGROW>
        end
    end
    if isempty(hits)
        printConds_(X, Blocks, isPaired);
        error('Row %d (%s | %g uA%s) matches no condition %s - see the list above.', r, ...
            stimTxt_(st, ptd, isPaired, tol), amp, ternary_(isPaired, sprintf(' | PTD %g ms', ptd), ''), ...
            ternary_(blk > 0, sprintf('in block B%d', blk), 'in any block'));
    end
    for q = 1:numel(rows)
        if isequal(rows(q).stim, st) && abs(rows(q).amp - amp) < tol && abs(rows(q).ptd - ptd) < tol && ...
                ~isempty(intersect(rows(q).hits(:,1), hits(:,1)))
            error('Rows %d and %d give the same condition for the same block.', q, r);
        end
    end
    rows(end+1) = struct('stim', st, 'amp', amp, 'ptd', ptd, 'chans', ch, 'hits', hits, 'blk', blk); %#ok<SAGROW>
end

%% ============================ PRINT ENTRIES ===========================

fprintf('\n--- ENTRIES (%d rows) ---\n', nE);
for r = 1:nE
    R = rows(r);
    fprintf('  %-12s %6g uA%s -> %2d ch %s   [written to %s]\n', stimTxt_(R.stim, R.ptd, isPaired, tol), R.amp, ...
        ternary_(isPaired, sprintf(' | PTD %4g ms', R.ptd), ''), numel(R.chans), fmtList_(R.chans), ...
        strjoin(arrayfun(@(b) sprintf('B%d', b), R.hits(:,1)', 'UniformOutput', false), ' + '));
end

%% ===================== OPTIONAL CROSS-CHECK WITH SINGLES ==============

if isPaired
    for b = 1:nB
        if isempty(Blocks(b).single_folder), continue; end
        XS = decodeExp_(Blocks(b).single_folder, Electrode_Type, nPhysicalChannels_Fallback, tol);
        fS = fullfile(Blocks(b).single_folder, sprintf('%s_RespondingChannels.mat', XS.base_name));
        if ~isfile(fS)
            fprintf('\nB%d cross-check: no single lists yet (%s).\n', b, fS);
            continue;
        end
        L = load(fS, 'RespondingConfirmed');
        if ~isfield(L, 'RespondingConfirmed') || isempty(L.RespondingConfirmed), continue; end
        RS = L.RespondingConfirmed;
        fprintf('\n--- B%d CROSS-CHECK with the single lists (information only) ---\n', b);
        for r = 1:nE
            R = rows(r);
            if ~any(R.hits(:,1) == b), continue; end
            iA = find(arrayfun(@(k) isequal(double(RS(k).stimChannels(:)'), R.stim(1)) && abs(RS(k).amp - R.amp) < tol, 1:numel(RS)), 1);
            iB = find(arrayfun(@(k) isequal(double(RS(k).stimChannels(:)'), R.stim(2)) && abs(RS(k).amp - R.amp) < tol, 1:numel(RS)), 1);
            lbl = sprintf('%s | %g uA | PTD %g ms', stimTxt_(R.stim, R.ptd, true, tol), R.amp, R.ptd);
            if isempty(iA) || isempty(iB)
                fprintf('  %-32s single Ch%d and/or Ch%d at %g uA not entered yet\n', lbl, R.stim(1), R.stim(2), R.amp);
                continue;
            end
            uni = union(double(RS(iA).channels(:)'), double(RS(iB).channels(:)'));
            fprintf('  %-32s paired only: %-22s single only: %s\n', lbl, fmtList_(setdiff(R.chans, uni)), fmtList_(setdiff(uni, R.chans)));
        end
    end
end

%% ================================ SAVE ================================

for b = 1:nB
    rIdx = find(arrayfun(@(R) any(R.hits(:,1) == b), rows));
    if isempty(rIdx), continue; end
    outFile = fullfile(Blocks(b).folder, sprintf('%s_RespondingChannels.mat', X{b}.base_name));
    RespondingConfirmed = emptyConf_();  RespondingEntryLog = {};
    if isfile(outFile)
        L = load(outFile);
        if isfield(L, 'RespondingConfirmed') && ~isempty(L.RespondingConfirmed), RespondingConfirmed = L.RespondingConfirmed; end
        if isfield(L, 'RespondingEntryLog'), RespondingEntryLog = L.RespondingEntryLog; end
    end
    fprintf('\n--- B%d  %s ---\n', b, outFile);
    for r = rIdx
        R = rows(r);  c = R.hits(R.hits(:,1) == b, 2);
        New = makeRecord_(X{b}, c, R.chans, Electrode_Type);
        k = findRec_(RespondingConfirmed, New.stimChannels, New.amp, New.ptd_ms, tol);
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
        RespondingEntryLog{end+1} = struct('date', datestr(now, 'yyyy-mm-dd HH:MM:SS'), 'script', 'RespChn_Entry_v2', ...
            'session_folders', {{Blocks.folder}}, 'entries', {entries(rIdx, :)}); %#ok<SAGROW>
        save(outFile, 'RespondingConfirmed', 'RespondingEntryLog', '-v7.3');
        fprintf('  SAVED (%d conditions in this file now)\n', numel(RespondingConfirmed));
    else
        fprintf('  (dry run - nothing written; set do_save = true to save)\n');
    end
    X{b}.pending = RespondingConfirmed;   % for the checklist below (includes unsaved rows in a dry run)
end

%% ============================== CHECKLIST =============================

if Print_Checklist, printChecklist_(X, Blocks, isPaired, tol); end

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
% channel count from the spike file header (no spike data loaded)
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
    warning('RCE2:nch', 'No spike file in %s - using nPhysicalChannels_Fallback = %d.', folder, nChFallback);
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
C = struct('setIdx', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'type', {}, 'nTrials', {}, 'dist', {}, 'distNote', {});
for si = 1:size(uc, 1)
    st = uc(si, uc(si, :) > 0);
    if isempty(st), continue; end
    dist = NaN;  note = '';
    if numel(st) == 2, [dist, note] = ChnPairDistance(st(1), st(2), Electrode_Type); end
    for ai = 1:numel(Amps)
        for pj = 1:numel(PTDs)
            n = sum(cls == si & ampIdx == ai & ptdIdx == pj);
            if n == 0, continue; end
            if ns == 1, ty = 'single'; elseif abs(PTDs(pj)) < tol, ty = 'simultaneous'; else, ty = 'sequential'; end
            C(end+1) = struct('setIdx', si, 'stim', double(st(:)'), 'amp', Amps(ai), 'ptd', PTDs(pj), ...
                'type', ty, 'nTrials', n, 'dist', dist, 'distNote', note); %#ok<AGROW>
        end
    end
end
X.C = C;
X.pending = [];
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

function R = emptyConf_()
R = struct('set', {}, 'stimChannels', {}, 'stimOrderLabel', {}, 'stimType', {}, ...
    'amp', {}, 'ptd_ms', {}, 'distance_um', {}, 'distance_note', {}, 'n_trials', {}, ...
    'n_total_channels', {}, 'channels', {}, 'n_responding', {}, 'confirmed_at', {});
end

function R = makeRecord_(X, c, chans, Electrode_Type) %#ok<INUSD>
cc = X.C(c);
R = emptyConf_();
R(1).set = cc.setIdx;
R(1).stimChannels = cc.stim;
R(1).stimOrderLabel = strjoin(arrayfun(@(x) sprintf('Ch%d', x), cc.stim, 'UniformOutput', false), ' -> ');
R(1).stimType = cc.type;
R(1).amp = cc.amp;
R(1).ptd_ms = cc.ptd;
R(1).distance_um = cc.dist;
R(1).distance_note = cc.distNote;
R(1).n_trials = cc.nTrials;
R(1).n_total_channels = X.nMapPos;
R(1).channels = sort(chans(:)');
R(1).n_responding = numel(chans);
R(1).confirmed_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
end

function k = findRec_(RC, stim, amp, ptd, tol)
k = [];
for j = 1:numel(RC)
    if isequal(double(RC(j).stimChannels(:)'), double(stim(:)')) && abs(RC(j).amp - amp) < tol && abs(RC(j).ptd_ms - ptd) < tol
        k = j;  return;
    end
end
end

function printConds_(X, Blocks, isPaired)
fprintf('\n--- CONDITIONS THAT EXIST ---\n');
for b = 1:numel(X)
    fprintf('  B%d %s\n', b, Blocks(b).folder);
    for k = 1:numel(X{b}.C)
        cc = X{b}.C(k);
        fprintf('     %-12s %6g uA%s\n', stimTxt_(cc.stim, cc.ptd, isPaired, 1e-4), cc.amp, ternary_(isPaired, sprintf(' | PTD %g ms', cc.ptd), ''));
    end
end
end

function printChecklist_(X, Blocks, isPaired, tol)
fprintf('\n--- REVIEW CHECKLIST: conditions with NO saved list yet ---\n');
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
    miss = {};
    for k = 1:numel(X{b}.C)
        cc = X{b}.C(k);
        if isempty(findRec_(RC, cc.stim, cc.amp, cc.ptd, tol))
            miss{end+1} = sprintf('%s %g uA%s', stimTxt_(cc.stim, cc.ptd, isPaired, tol), cc.amp, ternary_(isPaired, sprintf(' PTD %g', cc.ptd), '')); %#ok<AGROW>
        end
    end
    fprintf('  B%d: %d of %d conditions still to enter%s\n', b, numel(miss), numel(X{b}.C), ternary_(isempty(miss), ' - complete', ':'));
    for k = 1:numel(miss), fprintf('       %s\n', miss{k}); end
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

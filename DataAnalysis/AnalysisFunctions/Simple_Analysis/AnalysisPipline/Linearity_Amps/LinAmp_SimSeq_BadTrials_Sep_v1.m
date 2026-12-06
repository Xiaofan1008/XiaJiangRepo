%% ========================================================================
% LinAmp_SimSeq_BadTrials_Sep_v1.m
% RAT linearity vs AMPLITUDE | STEP 2b: ENTER THE PAIRED (Sim / Seq) BAD TRIALS | Sep v1
% Layout: SEPARATE folders (one Sim folder + one Seq folder).
%
% HOW TO FILL (paste the block printed by LinAmp_SimSeq_BadTrial_Check_Sep_v1.m)
%   sim_folder = '.../DX010/Xia_Exp1_Sim1';
%   seq_folder = '.../DX010/Xia_Exp1_Seq1';
%   pair_bad = {
%     % [A B]     Amp(uA)  PTD(ms)  trials
%       [27 31],   3,       0,       [4];
%       [27 31],   3,       5,       [11 20];
%       [31 27],   3,       5,       [];
%   };
%   - one row = one condition; PTD 0 -> written to sim_folder, PTD > 0 -> seq_folder
%   - Sim: [A B] in any order | Seq: [A B] in FIRING order (A first)
%   - trials = RELATIVE trial numbers (position within that condition, in
%     recording order), as on the check figures
%   - [] = you looked at it and it has NO bad trials
%   - a listed condition REPLACES what is saved for it (final list, not a patch)
%   - a condition you do not list is left UNTOUCHED
%
% OUTPUT (per folder)
%   <folder name>_BadTrials_<BadTrial_Tag>.mat (e.g. _BadTrials_Amps): BadConfirmed, AllBadAbsoluteTrialIDs,
%   SourceExpFile. Then a summary (bad/total per condition) and a REVIEW
%   CHECKLIST of conditions with no saved entry yet.
%   Do_Save = false: dry run (prints what would be saved, writes nothing).
% ========================================================================

clear; clc;

%% ============================ USER SETTINGS ===========================

sim_folder = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Sim3';
seq_folder = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Seq3';
pair_bad = {
  % [A B]     Amp(uA)  PTD(ms)  trials
    [20 24],   1,       0,       [1 2 4 14 7 8 10 14 15 20 26 29];
    [20 24],   2,       0,       [2 5 6 8 10 12 14 15 16 17 18 20 21 23 24 25 27 29 30];
    [20 24],   3,       0,       [1 2 5 6 7 8 10 11 14 19 21 23 29];
    [20 24],   4,       0,       [10 14 16 17 18 19 22 23 27 29 30];
    [20 24],   5,       0,       [6 8 15 18 23 29 30];
    [20 24],   6,       0,       [2 4 8 13 16 26 28 30];
    [20 24],   8,       0,       [5 6 11 12 14 15 17 19 20 21 22 23 24 25 28 29 30];
    [20 24],   10,      0,       [2 3 6 8 9 10 12 13 14 15 17 19 20 22 23 24 25 26 28 30];
    [20 24],   1,       5,       [2 4 5 11 14 15 17 19 20 29 30];
    [20 24],   2,       5,       [3 4 6 10 13 14 15 16 17 18 21 23 25 28 29 30];
    [20 24],   3,       5,       [1 2 4 5 6 7 9 12 13 14 15 18 20 21 23 24 25 26 27 28 30];
    [20 24],   4,       5,       [3 5 6 14 15 18 20 22 23 25 27 28];
    [20 24],   5,       5,       [2 3 8 9 11 12 13 14 15 16 17 20 21 22 23 25 24 26 27 28 30];
    [20 24],   6,       5,       [2 4 5 7 11 13 14 15 16 19 20 21 23 24 26 27 28 29 30];
    [20 24],   8,       5,       [1 2 3 4 7 8 10 12 15 18 20 21 25 27 28 29 30];
    [20 24],   10,      5,       [1 3 7 10 11 14 12 15 18 19 20 22 23 25 26 27];
};

BadTrial_Tag = 'Amps';     % bad-trial file = <folder name>_BadTrials_<Tag>.mat (e.g. 'Amps', later 'ISI')
Checklist_Amps = [];          % amplitudes the REVIEW CHECKLIST looks at ([] = all in the folder)
Do_Save        = true;
Create_Backup_If_Output_Exists = false;
Amp_Tol  = 1e-3;
PTD_Tol  = 1e-3;              % ms

%% ============================ CHECK ROWS ==============================

assert(iscell(pair_bad) && (isempty(pair_bad) || size(pair_bad, 2) == 4), ...
    'pair_bad must have 4 columns: [A B], Amp(uA), PTD(ms), [trials].');
fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - PAIRED BAD-TRIAL ENTRY (Sep v1)%s\n', ternary_(Do_Save, '', '  -  DRY RUN, nothing is saved'));
fprintf('============================================================\n');
if isempty(pair_bad), fprintf('pair_bad is empty - nothing to apply; the summaries below show what is saved.\n'); end
rowPTD = zeros(size(pair_bad, 1), 1);
for r = 1:size(pair_bad, 1)
    st = pair_bad{r, 1};  a = pair_bad{r, 2};  p = pair_bad{r, 3};
    assert(isnumeric(st) && numel(st) == 2, 'Row %d: [A B] must be two channel numbers.', r);
    assert(isnumeric(a) && isscalar(a), 'Row %d: Amp must be one number (uA).', r);
    assert(isnumeric(p) && isscalar(p) && p >= 0, 'Row %d: PTD must be one number >= 0 (ms).', r);
    assert(isnumeric(pair_bad{r, 4}), 'Row %d: trials must be numeric, e.g. [4 11] or [].', r);
    rowPTD(r) = p;
end
Folders = {sim_folder, seq_folder};  FolderName = {'Sim', 'Seq'};
rowsOf = {find(rowPTD < PTD_Tol)', find(rowPTD >= PTD_Tol)'};
for k = 1:2
    if ~isempty(rowsOf{k}) && isempty(Folders{k})
        error('%d row(s) with PTD %s need %s_folder, which is empty.', numel(rowsOf{k}), ternary_(k == 1, '0', '> 0'), lower(FolderName{k}));
    end
end

%% =========================== APPLY PER FOLDER =========================

for k = 1:2
    folder = Folders{k};
    if isempty(folder), continue; end
    assert(isfolder(folder), '%s folder not found: %s', FolderName{k}, folder);
    [X, base_name, exp_file] = decodeExp_(folder);
    assert(X.sim_stim >= 2, '%s folder is not a paired folder (simultaneous_stim = %d): %s', FolderName{k}, X.sim_stim, folder);
    output_path = fullfile(folder, sprintf('%s_BadTrials_%s.mat', base_name, BadTrial_Tag));
    fprintf('\n--- %s folder ---\n%s\nExp    : %s\nOutput : %s\n', FolderName{k}, folder, exp_file, output_path);

    BadConfirmed = emptyConfirmed_();
    if isfile(output_path)
        L = load(output_path);
        if isfield(L, 'BadConfirmed'), BadConfirmed = L.BadConfirmed; end
        fprintf('Existing file: %d condition(s) already saved.\n', numel(BadConfirmed));
    else
        fprintf('No existing file - this run creates it.\n');
    end

    seen = zeros(0, 4);
    for r = rowsOf{k}
        st = double(pair_bad{r, 1}(:)');  a = pair_bad{r, 2};  p = pair_bad{r, 3};  trials_in = pair_bad{r, 4};
        si = [];
        for q = 1:size(X.uniqueComb, 1)
            sq = X.uniqueComb(q, X.uniqueComb(q, :) > 0);
            if numel(sq) ~= 2, continue; end
            if (k == 1 && isequal(sort(sq), sort(st))) || (k == 2 && isequal(sq, st)), si = q; break; end
        end
        if isempty(si)
            error('Row %d: no %s condition %s in this folder (stim sets here: %s).', r, FolderName{k}, mat2str(st), setsTxt_(X));
        end
        ai = find(abs(X.Amps - a) < Amp_Tol, 1);
        if isempty(ai), error('Row %d: %g uA not in this folder (amplitudes: %s uA).', r, a, mat2str(X.Amps(X.Amps > 0)')); end
        pj = find(abs(X.PTDs_ms - p) < PTD_Tol, 1);
        if isempty(pj), error('Row %d: PTD %g ms not in this folder (PTDs: %s ms).', r, p, mat2str(X.PTDs_ms(:)')); end
        if any(seen(:, 1) == si & abs(seen(:, 2) - a) < Amp_Tol & abs(seen(:, 3) - p) < PTD_Tol)
            error('Row %d: %s at %g uA, PTD %g ms is listed more than once.', r, mat2str(st), a, p);
        end
        seen(end+1, :) = [si a p r]; %#ok<SAGROW>
        ids = find(X.combClass == si & X.ampIdx == ai & X.ptdIdx == pj);
        if isempty(ids), error('Row %d: %s at %g uA, PTD %g ms has no trials.', r, mat2str(st), a, p); end
        nT = numel(ids);
        rel = unique(double(trials_in(:)'));
        bad = ~isfinite(rel) | rel < 1 | rel > nT | fix(rel) ~= rel;
        if any(bad), error('Row %d (%s, %g uA, %g ms): trial numbers must be 1-%d, got %s.', r, mat2str(st), a, p, nT, mat2str(rel(bad))); end

        sq = X.uniqueComb(si, X.uniqueComb(si, :) > 0);
        R = emptyConfirmed_();
        R(1).set = si;  R(1).stimChannels = sq;
        R(1).stimOrderLabel = strjoin(arrayfun(@(c) sprintf('Ch%d', c), sq, 'UniformOutput', false), ternary_(k == 1, ' + ', ' -> '));
        R(1).stimType = lower(FolderName{k});
        R(1).amp = X.Amps(ai);  R(1).ptd_ms = X.PTDs_ms(pj);  R(1).distance_um = NaN;  R(1).distance_note = '';
        R(1).n_total_trials = nT;  R(1).condition_trial_indices = rel;
        R(1).absolute_trial_ids = sort(ids(rel))';
        R(1).good_condition_trial_indices = setdiff(1:nT, rel);
        R(1).n_bad = numel(rel);
        R(1).confirmed_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

        hit = [];
        for m = 1:numel(BadConfirmed)
            if BadConfirmed(m).set == si && abs(BadConfirmed(m).amp - X.Amps(ai)) < Amp_Tol && abs(BadConfirmed(m).ptd_ms - X.PTDs_ms(pj)) < PTD_Tol
                hit = m;  break;
            end
        end
        if isempty(hit)
            BadConfirmed(end+1) = R; %#ok<SAGROW>
            act = 'new';
        else
            act = sprintf('replaced %s', listTxt_(BadConfirmed(hit).condition_trial_indices));
            BadConfirmed(hit) = R;
        end
        fprintf('  %-16s %5g uA %5g ms : %-20s (%d/%d) | abs %s | %s\n', R.stimOrderLabel, a, p, listTxt_(rel), numel(rel), nT, ...
            listTxt_(R.absolute_trial_ids), act);
    end

    AllBadAbsoluteTrialIDs = [];
    for m = 1:numel(BadConfirmed)
        AllBadAbsoluteTrialIDs = union(AllBadAbsoluteTrialIDs, double(BadConfirmed(m).absolute_trial_ids(:)'));
    end
    AllBadAbsoluteTrialIDs = sort(unique(AllBadAbsoluteTrialIDs(:)'));

    if Do_Save && ~isempty(rowsOf{k})
        if isfile(output_path) && Create_Backup_If_Output_Exists
            bk = fullfile(folder, sprintf('%s_BadTrials_%s_BACKUP_%s.mat', base_name, BadTrial_Tag, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
            copyfile(output_path, bk);
            fprintf('Backup: %s\n', bk);
        end
        SourceExpFile = exp_file;
        save(output_path, 'BadConfirmed', 'AllBadAbsoluteTrialIDs', 'SourceExpFile', '-v7.3');
        fprintf('Saved: %s\n', output_path);
    elseif ~Do_Save && ~isempty(rowsOf{k})
        fprintf('DRY RUN - nothing saved for this folder.\n');
    end

    % ---- summary + checklist ----
    ampsAll = X.Amps(X.Amps > 0)';
    chkAmps = ampsAll;
    if ~isempty(Checklist_Amps), chkAmps = ampsAll(arrayfun(@(a) any(abs(Checklist_Amps - a) < Amp_Tol), ampsAll)); end
    fprintf('\nSummary (%s folder) - bad/total per condition ("-" = no saved entry)%s:\n', FolderName{k}, ternary_(Do_Save, '', ' [as it WOULD be saved]'));
    fprintf('%-18s %-8s', 'stim', 'PTD');
    for a = ampsAll, fprintf(' %9s', sprintf('%g uA', a)); end
    fprintf('\n');
    missing = {};
    for si = 1:size(X.uniqueComb, 1)
        sq = X.uniqueComb(si, X.uniqueComb(si, :) > 0);
        if numel(sq) ~= 2, continue; end
        lbl = strjoin(arrayfun(@(c) sprintf('Ch%d', c), sq, 'UniformOutput', false), ternary_(k == 1, '+', '->'));
        for pj = 1:numel(X.PTDs_ms)
            if ~any(X.combClass == si & X.ptdIdx == pj), continue; end
            fprintf('%-18s %-8s', lbl, sprintf('%g ms', X.PTDs_ms(pj)));
            for a = ampsAll
                ai = find(abs(X.Amps - a) < Amp_Tol, 1);
                if ~any(X.combClass == si & X.ampIdx == ai & X.ptdIdx == pj), fprintf(' %9s', 'n/a'); continue; end
                hit = find(arrayfun(@(b) b.set == si && abs(b.amp - a) < Amp_Tol && abs(b.ptd_ms - X.PTDs_ms(pj)) < PTD_Tol, BadConfirmed), 1);
                if isempty(hit)
                    fprintf(' %9s', '-');
                    if any(abs(chkAmps - a) < Amp_Tol), missing{end+1} = sprintf('%s %g uA %g ms', lbl, a, X.PTDs_ms(pj)); end %#ok<SAGROW>
                else
                    fprintf(' %9s', sprintf('%d/%d', BadConfirmed(hit).n_bad, BadConfirmed(hit).n_total_trials));
                end
            end
            fprintf('\n');
        end
    end
    fprintf('REVIEW CHECKLIST (%s folder, conditions with NO saved entry):\n', FolderName{k});
    if isempty(missing)
        fprintf('  none - every condition has been confirmed.\n');
    else
        fprintf('  %s\n', strjoin(missing, ' | '));
        fprintf('  (not reviewed yet - this is NOT the same as "no bad trials"; enter [] if it is clean)\n');
    end
    fprintf('Total bad trials in this file: %d\n', numel(AllBadAbsoluteTrialIDs));
end

%% =============================== HELPERS ==============================

function [X, base_name, exp_name] = decodeExp_(folder)
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe), fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true)); end
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s', folder);
assert(numel(fe) == 1, 'More than one *_exp_datafile_*.mat in %s', folder);
exp_name = fe(1).name;
[~, base_name] = fileparts(regexprep(folder, '[\\/]+$', ''));
E = load(fullfile(folder, exp_name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
SP = E.StimParams;  ns = double(E.simultaneous_stim);  nT = double(E.n_Trials);
X.sim_stim = ns;
ampAll = double(cell2mat(SP(2:end, 16)));
trialAmp = ampAll(1:ns:end);  trialAmp = trialAmp(1:nT);  trialAmp(trialAmp == -1) = 0;
[X.Amps, ~, X.ampIdx] = unique(trialAmp(:));
if ns >= 2
    ptdAll = double(cell2mat(SP(2:end, 6)));
    tp = ptdAll(2:ns:end);  tp = tp(1:nT);
    [P_, ~, X.ptdIdx] = unique(tp(:));
    X.PTDs_ms = P_ / 1000;
else
    X.PTDs_ms = 0;  X.ptdIdx = ones(nT, 1);
end
names = SP(2:end, 1);  names = names(1:nT*ns);
[isM, idx] = ismember(names, E.E_MAP(2:end));
assert(all(isM), '%d stimulation entries could not be mapped through E_MAP (%s).', sum(~isM), folder);
seq = zeros(nT, ns);
for t = 1:nT
    m = idx((t-1)*ns + (1:ns));  m = m(m > 0);
    seq(t, 1:numel(m)) = m(:)';
end
[X.uniqueComb, ~, X.combClass] = unique(seq, 'rows', 'stable');
end

function s = setsTxt_(X)
c = {};
for q = 1:size(X.uniqueComb, 1)
    sq = X.uniqueComb(q, X.uniqueComb(q, :) > 0);
    c{end+1} = mat2str(sq); %#ok<AGROW>
end
s = strjoin(c, ', ');
end

function R = emptyConfirmed_()
R = struct('set', {}, 'stimChannels', {}, 'stimOrderLabel', {}, 'stimType', {}, ...
    'amp', {}, 'ptd_ms', {}, 'distance_um', {}, 'distance_note', {}, 'n_total_trials', {}, ...
    'condition_trial_indices', {}, 'absolute_trial_ids', {}, 'good_condition_trial_indices', {}, ...
    'n_bad', {}, 'confirmed_at', {});
end

function s = listTxt_(v)
s = ['[' strjoin(arrayfun(@(x) sprintf('%d', x), v(:)', 'UniformOutput', false), ' ') ']'];
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

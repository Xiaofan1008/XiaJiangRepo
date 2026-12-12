%% ========================================================================
% LinAmp_SimSeq_BadTrials_Comb_v1.m
% RAT linearity vs AMPLITUDE | STEP 2b: ENTER THE PAIRED (Sim / Seq) BAD TRIALS | Comb v1
% Layout: COMBINED folder = one SimSeq folder (Sim and Seq trials in the same
% recording, e.g. DX013, DX019). Only PTD 0 (Sim) and PTD = Seq_PTD_ms (Seq)
% can be entered; other PTDs (ISI data) are not touched.
%
% HOW TO FILL (paste the block printed by LinAmp_SimSeq_BadTrial_Check_Comb_v1.m)
%   simseq_folder = '.../DX013/Xia_Exp1_Seq_Sim2';
%   pair_bad = {
%     % [A B]     Amp(uA)  PTD(ms)  trials
%       [18 19],   5,       0,       [4];
%       [18 19],   5,       5,       [11 20];
%       [19 18],   5,       5,       [];
%   };
%   - Sim (PTD 0): the two stimulation-row orders (A+B and B+A) are ONE
%     condition, [A B] in any order; trials are numbered over both orders
%     together, in recording order (as in the check)
%   - Seq: [A B] in FIRING order (A first); each order is its own condition
%   - trials = RELATIVE trial numbers, as on the check figures
%   - [] = you looked at it and it has NO bad trials
%   - a listed condition REPLACES what is saved for it; unlisted = untouched
%
% OUTPUT
%   <folder name>_BadTrials_<BadTrial_Tag>.mat in the SimSeq folder:
%   BadConfirmed, AllBadAbsoluteTrialIDs, SourceExpFile. Then a summary and a
%   REVIEW CHECKLIST (Sim and Seq-<Seq_PTD_ms> conditions with no saved entry).
%   Do_Save = false: dry run.
% ========================================================================

clear; clc;

%% ============================ USER SETTINGS ===========================

simseq_folder = '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim8';
pair_bad = {
  % [A B]     Amp(uA)  PTD(ms)  trials
    [25 30],   5,       0,       [29:40 41:45];
    [25 30],   6,       0,       [18:31];

    [25 30],   5,       5,       [2 3 5 6 8 7 12 14 17 18 20 21 22 25];
    [25 30],   6,       5,       [1 2 4 5 8 10 11 13 15 18 22 25];

    [30 25],   5,       5,       [2 6 7 8];
    [30 25],   6,       5,       [2 3 10 20 21 25];
};

Seq_PTD_ms     = 5;           % the Seq PTD of the amplitude analysis (only PTD 0 and this one can be entered)
BadTrial_Tag   = 'Amps';      % bad-trial file = <folder name>_BadTrials_<Tag>.mat
Checklist_Amps = [];          % amplitudes the REVIEW CHECKLIST looks at ([] = all in the folder)
Do_Save        = true;
Create_Backup_If_Output_Exists = false;
Amp_Tol  = 1e-3;
PTD_Tol  = 1e-3;              % ms

%% ============================ DECODE + CHECK ==========================

assert(isfolder(simseq_folder), 'SimSeq folder not found: %s', simseq_folder);
assert(iscell(pair_bad) && (isempty(pair_bad) || size(pair_bad, 2) == 4), ...
    'pair_bad must have 4 columns: [A B], Amp(uA), PTD(ms), [trials].');
[X, base_name, exp_file] = decodeExp_(simseq_folder);
assert(X.sim_stim >= 2, 'Not a paired folder (simultaneous_stim = %d): %s', X.sim_stim, simseq_folder);
output_path = fullfile(simseq_folder, sprintf('%s_BadTrials_%s.mat', base_name, BadTrial_Tag));
fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - PAIRED BAD-TRIAL ENTRY (Comb v1)%s\n', ternary_(Do_Save, '', '  -  DRY RUN, nothing is saved'));
fprintf('============================================================\n');
fprintf('Folder : %s\nExp    : %s\nOutput : %s\nPTDs in folder: %s ms | used: 0 (Sim) and %g (Seq)\n', simseq_folder, exp_file, output_path, ...
    mat2str(X.PTDs_ms(:)'), Seq_PTD_ms);

% conditions: Sim (both row orders merged) and Seq (each order) at PTD 0 / Seq_PTD_ms
pjSim = find(abs(X.PTDs_ms) < PTD_Tol, 1);  pjSeq = find(abs(X.PTDs_ms - Seq_PTD_ms) < PTD_Tol, 1);
Cnd = struct('type', {}, 'stim', {}, 'sets', {}, 'amp', {}, 'ptd', {}, 'ids', {});
for si = 1:size(X.uniqueComb, 1)
    sq = X.uniqueComb(si, X.uniqueComb(si, :) > 0);
    if numel(sq) ~= 2, continue; end
    for ai = find(X.Amps(:)' > 0)
        for pj = [pjSim pjSeq]
            ids = find(X.combClass == si & X.ampIdx == ai & X.ptdIdx == pj);
            if isempty(ids), continue; end
            if pj == pjSim
                k = find(strcmp({Cnd.type}, 'sim') & arrayfun(@(c) isequal(c.stim, sort(sq)) && abs(c.amp - X.Amps(ai)) < Amp_Tol, Cnd), 1);
                if isempty(k)
                    Cnd(end+1) = struct('type', 'sim', 'stim', sort(sq), 'sets', si, 'amp', X.Amps(ai), 'ptd', 0, 'ids', ids(:)'); %#ok<SAGROW>
                else
                    Cnd(k).sets = [Cnd(k).sets si];  Cnd(k).ids = sort([Cnd(k).ids ids(:)']);
                end
            else
                Cnd(end+1) = struct('type', 'seq', 'stim', sq, 'sets', si, 'amp', X.Amps(ai), 'ptd', X.PTDs_ms(pj), 'ids', ids(:)'); %#ok<SAGROW>
            end
        end
    end
end
assert(~isempty(Cnd), 'No Sim (PTD 0) or Seq (PTD %g ms) conditions in this folder.', Seq_PTD_ms);

BadConfirmed = emptyConfirmed_();
if isfile(output_path)
    L = load(output_path);
    if isfield(L, 'BadConfirmed'), BadConfirmed = L.BadConfirmed; end
    fprintf('Existing file: %d condition(s) already saved.\n', numel(BadConfirmed));
else
    fprintf('No existing file - this run creates it.\n');
end

%% ============================== APPLY ROWS ============================

if isempty(pair_bad), fprintf('\npair_bad is empty - nothing to apply; the summary below shows what is saved.\n'); end
seen = [];
for r = 1:size(pair_bad, 1)
    st = pair_bad{r, 1};  a = pair_bad{r, 2};  p = pair_bad{r, 3};  trials_in = pair_bad{r, 4};
    assert(isnumeric(st) && numel(st) == 2, 'Row %d: [A B] must be two channel numbers.', r);
    assert(isnumeric(a) && isscalar(a), 'Row %d: Amp must be one number (uA).', r);
    assert(isnumeric(p) && isscalar(p), 'Row %d: PTD must be one number (ms).', r);
    assert(isnumeric(trials_in), 'Row %d: trials must be numeric, e.g. [4 11] or [].', r);
    st = double(st(:)');
    if abs(p) < PTD_Tol
        k = find(strcmp({Cnd.type}, 'sim') & arrayfun(@(c) isequal(c.stim, sort(st)) && abs(c.amp - a) < Amp_Tol, Cnd), 1);
    elseif abs(p - Seq_PTD_ms) < PTD_Tol
        k = find(strcmp({Cnd.type}, 'seq') & arrayfun(@(c) isequal(c.stim, st) && abs(c.amp - a) < Amp_Tol, Cnd), 1);
    else
        error('Row %d: PTD %g ms is not used here (only 0 and Seq_PTD_ms = %g).', r, p, Seq_PTD_ms);
    end
    if isempty(k)
        error('Row %d: no condition %s, %g uA, PTD %g ms (Sim: any order; Seq: firing order).', r, mat2str(st), a, p);
    end
    if any(seen == k), error('Row %d: %s %g uA PTD %g ms is listed more than once.', r, mat2str(st), a, p); end
    seen(end+1) = k; %#ok<SAGROW>
    c = Cnd(k);  nT = numel(c.ids);
    rel = unique(double(trials_in(:)'));
    bad = ~isfinite(rel) | rel < 1 | rel > nT | fix(rel) ~= rel;
    if any(bad), error('Row %d (%s, %g uA, %g ms): trial numbers must be 1-%d, got %s.', r, mat2str(st), a, p, nT, mat2str(rel(bad))); end

    R = emptyConfirmed_();
    R(1).set = c.sets;  R(1).stimChannels = c.stim;
    R(1).stimOrderLabel = strjoin(arrayfun(@(x) sprintf('Ch%d', x), c.stim, 'UniformOutput', false), ternary_(strcmp(c.type, 'sim'), ' + ', ' -> '));
    R(1).stimType = c.type;  R(1).amp = c.amp;  R(1).ptd_ms = c.ptd;  R(1).distance_um = NaN;  R(1).distance_note = '';
    R(1).n_total_trials = nT;  R(1).condition_trial_indices = rel;
    R(1).absolute_trial_ids = sort(c.ids(rel));
    R(1).good_condition_trial_indices = setdiff(1:nT, rel);
    R(1).n_bad = numel(rel);
    R(1).confirmed_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

    hit = [];
    for m = 1:numel(BadConfirmed)
        b = BadConfirmed(m);
        if strcmp(b.stimType, c.type) && isequal(double(b.stimChannels(:)'), c.stim) && abs(b.amp - c.amp) < Amp_Tol && abs(b.ptd_ms - c.ptd) < PTD_Tol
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
    fprintf('  %-16s %5g uA %5g ms : %-20s (%d/%d) | abs %s | %s\n', R.stimOrderLabel, c.amp, c.ptd, listTxt_(rel), numel(rel), nT, ...
        listTxt_(R.absolute_trial_ids), act);
end

AllBadAbsoluteTrialIDs = [];
for m = 1:numel(BadConfirmed)
    AllBadAbsoluteTrialIDs = union(AllBadAbsoluteTrialIDs, double(BadConfirmed(m).absolute_trial_ids(:)'));
end
AllBadAbsoluteTrialIDs = sort(unique(AllBadAbsoluteTrialIDs(:)'));

%% ================================ SAVE ================================

if Do_Save && ~isempty(pair_bad)
    if isfile(output_path) && Create_Backup_If_Output_Exists
        bk = fullfile(simseq_folder, sprintf('%s_BadTrials_%s_BACKUP_%s.mat', base_name, BadTrial_Tag, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
        copyfile(output_path, bk);
        fprintf('Backup: %s\n', bk);
    end
    SourceExpFile = exp_file;
    save(output_path, 'BadConfirmed', 'AllBadAbsoluteTrialIDs', 'SourceExpFile', '-v7.3');
    fprintf('\nSaved: %s\n', output_path);
elseif ~Do_Save && ~isempty(pair_bad)
    fprintf('\nDRY RUN - nothing saved (set Do_Save = true).\n');
end

%% ============================ SUMMARY =================================

ampsAll = unique([Cnd.amp]);
chkAmps = ampsAll;
if ~isempty(Checklist_Amps), chkAmps = ampsAll(arrayfun(@(a) any(abs(Checklist_Amps - a) < Amp_Tol), ampsAll)); end
fprintf('\nSummary - bad/total per condition ("-" = no saved entry)%s:\n', ternary_(Do_Save, '', ' [as it WOULD be saved]'));
fprintf('%-18s %-8s', 'stim', 'PTD');
for a = ampsAll, fprintf(' %9s', sprintf('%g uA', a)); end
fprintf('\n');
keys = unique(arrayfun(@(c) sprintf('%s|%s', c.type, mat2str(c.stim)), Cnd, 'UniformOutput', false), 'stable');
missing = {};
for q = 1:numel(keys)
    c0 = Cnd(find(arrayfun(@(c) strcmp(sprintf('%s|%s', c.type, mat2str(c.stim)), keys{q}), Cnd), 1));
    lbl = strjoin(arrayfun(@(x) sprintf('Ch%d', x), c0.stim, 'UniformOutput', false), ternary_(strcmp(c0.type, 'sim'), '+', '->'));
    fprintf('%-18s %-8s', lbl, sprintf('%g ms', c0.ptd));
    for a = ampsAll
        if ~any(arrayfun(@(c) strcmp(c.type, c0.type) && isequal(c.stim, c0.stim) && abs(c.amp - a) < Amp_Tol, Cnd)), fprintf(' %9s', 'n/a'); continue; end
        hit = find(arrayfun(@(b) strcmp(b.stimType, c0.type) && isequal(double(b.stimChannels(:)'), c0.stim) && abs(b.amp - a) < Amp_Tol && abs(b.ptd_ms - c0.ptd) < PTD_Tol, BadConfirmed), 1);
        if isempty(hit)
            fprintf(' %9s', '-');
            if any(abs(chkAmps - a) < Amp_Tol), missing{end+1} = sprintf('%s %g uA %g ms', lbl, a, c0.ptd); end %#ok<SAGROW>
        else
            fprintf(' %9s', sprintf('%d/%d', BadConfirmed(hit).n_bad, BadConfirmed(hit).n_total_trials));
        end
    end
    fprintf('\n');
end
fprintf('REVIEW CHECKLIST (conditions with NO saved entry):\n');
if isempty(missing)
    fprintf('  none - every condition has been confirmed.\n');
else
    fprintf('  %s\n', strjoin(missing, ' | '));
    fprintf('  (not reviewed yet - this is NOT the same as "no bad trials"; enter [] if it is clean)\n');
end
fprintf('Total bad trials in this file: %d\n', numel(AllBadAbsoluteTrialIDs));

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

function s = setsTxt_unused_(X)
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

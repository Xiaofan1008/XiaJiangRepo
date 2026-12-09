%% ========================================================================
% LinAmp_Single_BadTrials_v1.m
% RAT linearity vs AMPLITUDE | STEP 2a: ENTER THE SINGLE-ELECTRODE BAD TRIALS | v1
% Works for both layouts (the Single folder is always on its own).
%
% HOW TO FILL (paste the block printed by LinAmp_Single_BadTrial_Check_v1.m)
%   single_folder = '.../DX010/Xia_Exp1_Single1';
%   single_bad = {
%     % StimCh  Amp(uA)  trials
%        27,     1,      [3 17];
%        27,     3,      [8];
%        31,     2,      [];
%   };
%   - one row = one stim channel at one amplitude
%   - trials = RELATIVE trial numbers (position within that stim channel x
%     amplitude, in recording order), as on the check figures
%   - [] = you looked at it and it has NO bad trials
%   - a listed condition REPLACES what is saved for it (final list, not a patch)
%   - a condition you do not list is left UNTOUCHED
%
% OUTPUT
%   <folder name>_BadTrials_<BadTrial_Tag>.mat in the Single folder (e.g. _BadTrials_Amps):
%   BadConfirmed (one entry per condition), AllBadAbsoluteTrialIDs, SourceExpFile.
%   Then a summary (bad/total per stim channel x amplitude) and a REVIEW
%   CHECKLIST of conditions with no saved entry yet.
%   Do_Save = false: dry run (prints what would be saved, writes nothing).
% ========================================================================

clear; clc;

%% ============================ USER SETTINGS ===========================

single_folder = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Single9';
single_bad = {
  % StimCh  Amp(uA)  trials
     16,      1,       [3 4 10 30];
     16,      2,       [1 5 11 21 28];
     16,      3,       [8 10 20];
     16,      4,       [1 6 11 14 28];
     16,      5,       [3 19 24 28];
     16,      6,       [15];
     16,      8,       [3 20 21 24 25 28];
     16,      10,      [7 14 17 21];
     20,      1,       [27];
     20,      2,       [5 6 19 21 24 28];
     20,      3,       [8 10 18 19 22 29];
     20,      4,       [13 29];
     20,      5,       [6 8 12];
     20,      6,       [2 14 21];
     20,      8,       [4 25];
     20,      10,      [3 5 10 17 20 23 29];
};

BadTrial_Tag = 'Amps';     % bad-trial file = <folder name>_BadTrials_<Tag>.mat (e.g. 'Amps', later 'ISI')
Checklist_Amps = [];   % amplitudes the REVIEW CHECKLIST looks at ([] = all in the folder)
Do_Save        = true;
Create_Backup_If_Output_Exists = false;
Condition_Tolerance = 1e-3;

%% ============================ DECODE + CHECK ==========================

assert(isfolder(single_folder), 'Folder not found: %s', single_folder);
assert(iscell(single_bad) && (isempty(single_bad) || size(single_bad, 2) == 3), ...
    'single_bad must have 3 columns: StimCh, Amp(uA), [trials].');
[X, base_name, exp_file] = decodeExp_(single_folder);
assert(X.sim_stim == 1, 'Not a single-pulse folder (simultaneous_stim = %d): %s', X.sim_stim, single_folder);
output_path = fullfile(single_folder, sprintf('%s_BadTrials_%s.mat', base_name, BadTrial_Tag));

fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - SINGLE BAD-TRIAL ENTRY (v1)%s\n', ternary_(Do_Save, '', '  -  DRY RUN, nothing is saved'));
fprintf('============================================================\n');
fprintf('Folder : %s\nExp    : %s\nOutput : %s\n', single_folder, exp_file, output_path);

setStim = nan(size(X.uniqueComb, 1), 1);
for si = 1:size(X.uniqueComb, 1)
    sc = X.uniqueComb(si, X.uniqueComb(si, :) > 0);
    if numel(sc) == 1, setStim(si) = sc; end
end
ampsAll = X.Amps(X.Amps > 0)';

BadConfirmed = emptyConfirmed_();
if isfile(output_path)
    L = load(output_path);
    if isfield(L, 'BadConfirmed'), BadConfirmed = L.BadConfirmed; end
    fprintf('Existing file: %d condition(s) already saved.\n', numel(BadConfirmed));
else
    fprintf('No existing file - this run creates it.\n');
end

%% ============================== APPLY ROWS ============================

if isempty(single_bad), fprintf('\nsingle_bad is empty - nothing to apply.\n'); end
seen = zeros(0, 2);
for r = 1:size(single_bad, 1)
    e = single_bad{r, 1};  a = single_bad{r, 2};  trials_in = single_bad{r, 3};
    assert(isnumeric(e) && isscalar(e), 'Row %d: StimCh must be one channel number.', r);
    assert(isnumeric(a) && isscalar(a), 'Row %d: Amp must be one number (uA).', r);
    assert(isnumeric(trials_in), 'Row %d (Ch%d, %g uA): trials must be numeric, e.g. [3 17] or [].', r, e, a);
    if any(seen(:, 1) == e & abs(seen(:, 2) - a) < Condition_Tolerance)
        error('Ch%d at %g uA is listed more than once.', e, a);
    end
    seen(end+1, :) = [e a]; %#ok<SAGROW>
    si = find(setStim == e, 1);
    if isempty(si)
        error('Row %d: no single-pulse condition for Ch%d (stim channels here: %s).', r, e, mat2str(setStim(~isnan(setStim))'));
    end
    ai = find(abs(X.Amps - a) < Condition_Tolerance, 1);
    if isempty(ai), error('Row %d: Ch%d has no %g uA (amplitudes here: %s uA).', r, e, a, mat2str(ampsAll)); end
    ids = find(X.combClass == si & X.ampIdx == ai);
    if isempty(ids), error('Row %d: Ch%d at %g uA has no trials.', r, e, a); end
    nT = numel(ids);
    rel = unique(double(trials_in(:)'));
    bad = ~isfinite(rel) | rel < 1 | rel > nT | fix(rel) ~= rel;
    if any(bad), error('Row %d (Ch%d, %g uA): trial numbers must be 1-%d, got %s.', r, e, a, nT, mat2str(rel(bad))); end

    R = emptyConfirmed_();
    R(1).set = si;  R(1).stimChannels = e;  R(1).stimOrderLabel = sprintf('Ch%d', e);  R(1).stimType = 'single';
    R(1).amp = X.Amps(ai);  R(1).ptd_ms = 0;  R(1).distance_um = NaN;  R(1).distance_note = '';
    R(1).n_total_trials = nT;  R(1).condition_trial_indices = rel;
    R(1).absolute_trial_ids = sort(ids(rel))';
    R(1).good_condition_trial_indices = setdiff(1:nT, rel);
    R(1).n_bad = numel(rel);
    R(1).confirmed_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

    hit = [];
    for m = 1:numel(BadConfirmed)
        if isequal(double(BadConfirmed(m).stimChannels(:)'), e) && abs(BadConfirmed(m).amp - X.Amps(ai)) < Condition_Tolerance
            hit = m;  break;
        end
    end
    if isempty(hit)
        BadConfirmed(end+1) = R; %#ok<SAGROW>
        act = 'new';
    else
        old = BadConfirmed(hit).condition_trial_indices;
        BadConfirmed(hit) = R;
        act = sprintf('replaced %s', listTxt_(old));
    end
    fprintf('  Ch%-3d %5g uA : %-22s (%d/%d) | abs %s | %s\n', e, a, listTxt_(rel), numel(rel), nT, listTxt_(R.absolute_trial_ids), act);
end

AllBadAbsoluteTrialIDs = [];
for m = 1:numel(BadConfirmed)
    AllBadAbsoluteTrialIDs = union(AllBadAbsoluteTrialIDs, double(BadConfirmed(m).absolute_trial_ids(:)'));
end
AllBadAbsoluteTrialIDs = sort(unique(AllBadAbsoluteTrialIDs(:)'));

%% ================================ SAVE ================================

if Do_Save && ~isempty(single_bad)
    if isfile(output_path) && Create_Backup_If_Output_Exists
        bk = fullfile(single_folder, sprintf('%s_BadTrials_%s_BACKUP_%s.mat', base_name, BadTrial_Tag, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
        copyfile(output_path, bk);
        fprintf('Backup: %s\n', bk);
    end
    SourceExpFile = exp_file;
    save(output_path, 'BadConfirmed', 'AllBadAbsoluteTrialIDs', 'SourceExpFile', '-v7.3');
    fprintf('\nSaved: %s\n', output_path);
elseif ~Do_Save
    fprintf('\nDRY RUN - nothing saved (set Do_Save = true).\n');
end

%% ============================ SUMMARY =================================

chkAmps = ampsAll;
if ~isempty(Checklist_Amps), chkAmps = ampsAll(arrayfun(@(a) any(abs(Checklist_Amps - a) < Condition_Tolerance), ampsAll)); end
fprintf('\nSummary - bad/total per stim channel x amplitude ("-" = no saved entry)%s:\n', ternary_(Do_Save, '', ' [as it WOULD be saved]'));
fprintf('%-7s', 'Stim');
for a = ampsAll, fprintf(' %9s', sprintf('%g uA', a)); end
fprintf('\n');
missing = {};
for si = find(~isnan(setStim))'
    e = setStim(si);
    fprintf('Ch%-5d', e);
    for a = ampsAll
        hit = find(arrayfun(@(b) isequal(double(b.stimChannels(:)'), e) && abs(b.amp - a) < Condition_Tolerance, BadConfirmed), 1);
        if isempty(hit)
            fprintf(' %9s', '-');
            if any(abs(chkAmps - a) < Condition_Tolerance), missing{end+1} = sprintf('Ch%d @ %g uA', e, a); end %#ok<SAGROW>
        else
            fprintf(' %9s', sprintf('%d/%d', BadConfirmed(hit).n_bad, BadConfirmed(hit).n_total_trials));
        end
    end
    fprintf('\n');
end
fprintf('\nREVIEW CHECKLIST (amplitudes %s uA, conditions with NO saved entry):\n', mat2str(chkAmps));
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

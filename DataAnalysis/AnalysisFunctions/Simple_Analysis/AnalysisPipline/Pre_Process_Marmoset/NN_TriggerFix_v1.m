%% NN_TriggerFix_v1  (script)  Truncate the exp file of an "ended early" recording.
%
% Run NN_TriggerCheck_v2 FIRST: this script uses its result T from the workspace.
% Only datasets with verdict 'ENDED_EARLY' are changed. 'OK', 'PROBLEM',
% 'MORE_TRIGGERS' and 'ERROR' are left alone (nothing is written).
%
% What it does for an ENDED_EARLY dataset (N valid trials of nExp planned):
%   1. Copies the ORIGINAL exp file into <dataset>/orig_exp/ (never overwrites a
%      file already there; stops with an error instead).
%   2. Writes a new exp file with the SAME name in the dataset folder, keeping only
%      the first N trials:
%        TrialParams, StimParams : header row + first N*rowsPerTrial rows
%        rand_order              : first N*rowsPerTrial entries
%        n_Trials                : N
%        TruncationInfo (new)    : planned / kept trial numbers, reason, date,
%                                  repetitions kept per condition
%      Everything else in the file is copied unchanged.
%   3. Reloads the new file and checks it.
% Raw Intan data (time.dat, digitalin.dat, amplifier.dat) is never touched.
%
% AFTER THIS: rerun the preprocessing for that dataset (cleanTrig_sabquick builds
% a new <name>.trig.dat; with trials == triggers it does no -500 guessing).
% If an old *.trig.dat is still in the folder, delete it or let it be rebuilt.

%% ===== SETTINGS =====
do_apply         = false;       % false = DRY RUN (print only). true = really write.
orig_folder_name = 'orig_exp';  % backup folder inside each dataset folder
only             = [];          % indices into T to process; [] = all

%% ===== RUN =====
if ~exist('T','var') || ~isstruct(T)
    error('Run NN_TriggerCheck_v2 first (it creates T).');
end
if isempty(only), only = 1:numel(T); end
if do_apply, fprintf('*** APPLY MODE: files will be written ***\n');
else,         fprintf('*** DRY RUN: nothing will be written (set do_apply = true) ***\n'); end

for ii = only
    t = T(ii);
    [~,nm] = fileparts(t.folder);
    fprintf('\n=== %s ===\n', nm);
    if ~strcmp(t.verdict,'ENDED_EARLY')
        fprintf('verdict %s -> nothing to do.\n', t.verdict);  continue
    end
    if t.alreadyTruncated
        fprintf('exp file already has TruncationInfo -> skipped (already fixed).\n');  continue
    end

    S = load(t.expFile);
    TP = S.TrialParams(2:end,:);
    numtrial = find(diff(cell2mat(TP(:,1))) ~= 0, 1, 'first');
    if isempty(numtrial), numtrial = size(TP,1); end
    nExp = size(TP,1) / numtrial;
    N = t.nKeep;
    nRowKeep = numtrial * N;

    % ---- consistency checks before anything is written ----------------
    assert(nExp == t.nTrials_exp, 'exp file trial count differs from the check result');
    assert(size(S.StimParams,1) - 1 == numtrial*nExp, 'StimParams rows do not match TrialParams');
    assert(numel(S.rand_order) == numtrial*nExp, 'rand_order length does not match');
    condAll = cell2mat(TP(1:numtrial:end,2));
    assert(isequal(condAll(:), t.condId(:)), 'condition ids differ from the check result');
    known = {'TrialParams','StimParams','rand_order','n_Trials','TruncationInfo'};
    for f = fieldnames(S)'
        v = S.(f{1});
        if ~any(strcmp(f{1},known)) && (isnumeric(v) || iscell(v)) && numel(v) > 1 ...
                && any(size(v) == nExp | size(v) == numtrial*nExp)
            warning('variable %s has a dimension equal to the trial count; it is NOT truncated - check it.', f{1});
        end
    end

    % ---- new content ----------------------------------------------------
    S2 = S;
    S2.TrialParams = S.TrialParams(1:1+nRowKeep,:);
    S2.StimParams  = S.StimParams(1:1+nRowKeep,:);
    S2.rand_order  = S.rand_order(1:nRowKeep);
    S2.n_Trials    = cast(N, class(S.n_Trials));
    TI = struct();
    TI.reason          = 'recording ended early; exp file truncated to the triggered trials (NN_TriggerFix_v1)';
    TI.nPlanned        = nExp;
    TI.nKept           = N;
    TI.rowsPerTrial    = numtrial;
    TI.nResets         = t.nResets;
    TI.nTrig           = t.nTrig;
    TI.condIds         = unique(condAll)';
    TI.repsPlanned     = t.repsPlanned;
    TI.repsKept        = t.repsKept;
    TI.originalFile    = fullfile(t.folder, orig_folder_name, ...
                                  [stripName(t.expFile)]);
    TI.date            = datestr(now,'yyyy-mm-dd HH:MM:SS');
    S2.TruncationInfo  = TI;

    origDir = fullfile(t.folder, orig_folder_name);
    target  = TI.originalFile;
    fprintf('exp file        : %s\n', t.expFile);
    fprintf('keep            : %d of %d trials (%d of %d rows per variable)\n', N, nExp, nRowKeep, numtrial*nExp);
    fprintf('backup copy to  : %s\n', target);
    if exist(target,'file')
        error('Backup target already exists, not overwriting: %s', target);
    end

    if ~do_apply
        fprintf('(dry run) would back up the original, write the truncated file, add TruncationInfo.\n');
    else
        if ~exist(origDir,'dir'), mkdir(origDir); end
        [ok,msg] = copyfile(t.expFile, target);
        if ~ok, error('Backup failed: %s', msg); end
        a = dir(t.expFile);  b = dir(target);
        if a.bytes ~= b.bytes, error('Backup size differs, stopping before any change.'); end
        save(t.expFile, '-struct', 'S2');
        Z = load(t.expFile, 'TrialParams','StimParams','rand_order','n_Trials','TruncationInfo');
        ZP = Z.TrialParams(2:end,:);
        nz = find(diff(cell2mat(ZP(:,1))) ~= 0, 1, 'first');
        fprintf('new exp file    : %d trials (rows per trial %d), n_Trials = %d, rand_order %d, StimParams rows %d\n', ...
            size(ZP,1)/nz, nz, Z.n_Trials, numel(Z.rand_order), size(Z.StimParams,1)-1);
        assert(size(ZP,1)/nz == N && isequal(cell2mat(ZP(1:nz:end,2)), condAll(1:N)), 'reloaded file does not match');
        fprintf('DONE. Original saved in %s\n', origDir);
    end

    tg = dir(fullfile(t.folder,'*.trig.dat'));
    tg = tg(~startsWith({tg.name},'.'));
    if ~isempty(tg)
        fprintf('NOTE: %s exists; delete it / rebuild it with cleanTrig_sabquick after the fix.\n', tg(1).name);
    end
end

%% ===== LOCAL FUNCTION =====
function n = stripName(f)
[~,a,b] = fileparts(f);
n = [a b];
end

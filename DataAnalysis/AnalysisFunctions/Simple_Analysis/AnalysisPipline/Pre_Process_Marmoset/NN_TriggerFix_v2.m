%% NN_TriggerFix_v2  (script)  Truncate the exp file of an "ended early" recording.
%
% STANDALONE: it runs the same trigger check itself (no need to run
% NN_TriggerCheck_v2 first, no workspace variables needed). Only datasets with verdict 'ENDED_EARLY' are changed. 'OK', 'PROBLEM',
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
clear; clc;
data_folders = { ...
    '/Volumes/MACData/Data/Data_Xia/CJ288/Xia_15Pulses3_100Hz_30uA_261118_070411', ...
    % add more dataset folders here, one per line
    };
o.FS         = 30000;   % sampling rate
o.trigBit    = 1;       % digital bit of the stim trigger line
o.minRepWarn = 5;       % conditions with fewer kept repetitions are listed
o.verbose    = true;    % print the full check for every dataset

do_apply         = true;       % false = DRY RUN (print only). true = really write.
orig_folder_name = 'orig_exp';  % backup folder inside each dataset folder


%% ===== RUN =====
T = [];
for i = 1:numel(data_folders)
    r = checkOne(data_folders{i}, o);
    if isempty(T), T = r; else, T(end+1) = r; end %#ok<SAGROW>
end
only = 1:numel(T);
fprintf('\n################ APPLY STEP ################\n');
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

%% ===== LOCAL FUNCTIONS (must stay at the end of the script; MATLAB R2016b or newer) =====
function n = stripName(f)
[~,a,b] = fileparts(f);
n = [a b];
end


% =========================================================================
function r = checkOne(folder, o)
r = struct('folder',folder,'verdict','ERROR','message','', ...
    'nTrials_exp',NaN,'nResets',NaN,'nTrig',NaN,'nGood',NaN,'nKeep',NaN, ...
    'keepTrials',[],'zeroSegs',[],'multiSegs',[],'nPreTrig',NaN, ...
    'delays_s',[],'maxDelay_s',NaN,'tailAfterLastReset_s',NaN, ...
    'condId',[],'repsKept',[],'repsPlanned',[],'lowRepConds',[], ...
    'expFile','','alreadyTruncated',false,'resetIdx',[],'trigIdx',[],'segTrig',[]);
FS = o.FS;
[~,nm] = fileparts(folder);
if o.verbose, fprintf('\n=== %s ===\n', nm); end

try
    fT = fullfile(folder,'time.dat');
    fD = fullfile(folder,'digitalin.dat');
    if ~exist(fT,'file'), error('time.dat not found'); end
    if ~exist(fD,'file'), error('digitalin.dat not found'); end

    fid = fopen(fT,'r');  tm = fread(fid,Inf,'int32=>int32');  fclose(fid);
    fid = fopen(fD,'r');  dg = fread(fid,Inf,'uint16=>uint16'); fclose(fid);
    nS = min(numel(tm), numel(dg));
    if numel(tm) ~= numel(dg)
        warning('time.dat (%d) and digitalin.dat (%d) have different lengths; using %d.', numel(tm), numel(dg), nS);
    end
    tm = tm(1:nS);  dg = dg(1:nS);

    % ---- resets and triggers (1-based sample numbers) ------------------
    rs  = find(diff(double(tm)) ~= 1) + 1;                    % counter restarts
    bit = bitand(dg, uint16(o.trigBit)) > 0;
    tr  = find(~bit(1:end-1) & bit(2:end)) + 1;                  % rising edges
    nR = numel(rs);  nT = numel(tr);
    r.nResets = nR;  r.nTrig = nT;  r.resetIdx = rs;  r.trigIdx = tr;
    if nR == 0, error('no counter resets found in time.dat'); end

    % ---- triggers per reset segment -----------------------------------
    [~,~,bin] = histcounts(tr, [rs(:); Inf]);                 % bin 0 = before first reset
    r.nPreTrig = sum(bin == 0);
    segTrig = accumarray(bin(bin>0), 1, [nR 1]);
    r.segTrig = segTrig;
    trB = tr(bin>0);  binB = bin(bin>0);
    [ub,ia] = unique(binB,'first');
    delay = nan(nR,1);
    one = segTrig(ub) == 1;
    delay(ub(one)) = (trB(ia(one)) - rs(ub(one))) / FS;
    r.delays_s = delay;
    r.maxDelay_s = max(delay);
    r.tailAfterLastReset_s = (nS - rs(end)) / FS;

    zeroSegs  = find(segTrig == 0);
    multiSegs = find(segTrig > 1);
    r.zeroSegs = zeroSegs;  r.multiSegs = multiSegs;
    nGood = sum(segTrig == 1);
    r.nGood = nGood;

    % ---- exp file -------------------------------------------------------
    d = dir(fullfile(folder,'*_exp_datafile_*.mat'));
    d = d(~startsWith({d.name},'.'));                         % skip AppleDouble ._ files
    if isempty(d), error('no *_exp_datafile_*.mat in the folder'); end
    if numel(d) > 1
        warning('more than one exp file; loadTrialParams uses the first: %s', d(1).name);
    end
    r.expFile = fullfile(folder, d(1).name);
    vars = whos('-file', r.expFile);
    S = load(r.expFile, 'TrialParams');
    TP = S.TrialParams(2:end,:);                              % same as loadTrialParams
    numtrial = find(diff(cell2mat(TP(:,1))) ~= 0, 1, 'first');
    if isempty(numtrial), numtrial = size(TP,1); end
    nExp = size(TP,1) / numtrial;
    r.nTrials_exp = nExp;
    r.condId = cell2mat(TP(1:numtrial:end,2));
    r.alreadyTruncated = any(strcmp({vars.name},'TruncationInfo'));

    % ---- verdict --------------------------------------------------------
    trailingZero = ~isempty(zeroSegs) && isequal(zeroSegs(:), (nR-numel(zeroSegs)+1:nR)');
    msg = '';
    if r.nPreTrig > 0
        v = 'PROBLEM';  msg = sprintf('%d trigger(s) before the first counter reset', r.nPreTrig);
    elseif ~isempty(multiSegs)
        v = 'PROBLEM';  msg = sprintf('%d trial(s) with 2 or more triggers (first: trial %d)', numel(multiSegs), multiSegs(1));
    elseif ~isempty(zeroSegs) && (~trailingZero || numel(zeroSegs) > 1)
        v = 'PROBLEM';  msg = sprintf('%d trial(s) with no trigger, not only the last reset (first: trial %d)', numel(zeroSegs), zeroSegs(1));
    elseif nGood > nExp
        v = 'MORE_TRIGGERS'; msg = sprintf('%d triggers but only %d planned trials', nGood, nExp);
    elseif nGood < nExp
        v = 'ENDED_EARLY';
        msg = sprintf('recording stopped after trial %d of %d planned', nGood, nExp);
    else
        v = 'OK';  msg = 'every planned trial has exactly one trigger';
    end
    if ~isempty(tr) && tr(1) < 30000
        msg = [msg ' | NOTE: first trigger < 1 s; cleanTrig_sabquick will drop it'];
    end
    r.verdict = v;  r.message = msg;
    if any(strcmp(v,{'OK','ENDED_EARLY'}))
        r.nKeep = nGood;  r.keepTrials = (1:nGood)';
    else
        r.nKeep = NaN;
    end

    % ---- repetitions per condition for the kept trials ----------------
    if ~isnan(r.nKeep)
        conds = unique(r.condId);
        r.repsPlanned = arrayfun(@(c) sum(r.condId == c), conds(:)');
        r.repsKept    = arrayfun(@(c) sum(r.condId(1:r.nKeep) == c), conds(:)');
        r.lowRepConds = conds(r.repsKept(:)' < o.minRepWarn);
    end

    % ---- print ----------------------------------------------------------
    if o.verbose
        fprintf('recording        : %.1f s (%d samples)\n', nS/FS, nS);
        fprintf('counter resets   : %d   (= trials started)\n', nR);
        fprintf('triggers         : %d   (before first reset: %d)\n', nT, r.nPreTrig);
        fprintf('planned trials   : %d   (%d rows per trial in the exp file)\n', nExp, numtrial);
        fprintf('trials with 1 trigger: %d   with 0: %d   with 2+: %d\n', nGood, numel(zeroSegs), numel(multiSegs));
        fprintf('reset -> trigger delay: min %.3f  median %.3f  max %.3f s\n', ...
            min(delay), median(delay,'omitnan'), r.maxDelay_s);
        if ~isempty(zeroSegs)
            fprintf('trials without trigger: %s\n', mat2str(zeroSegs(:)'));
            if trailingZero
                fprintf('last reset at %.2f s, recording ends %.2f s later (longest normal delay %.3f s)\n', ...
                    rs(end)/FS, r.tailAfterLastReset_s, r.maxDelay_s);
            end
        end
        if r.alreadyTruncated
            fprintf('NOTE: exp file already has TruncationInfo (was truncated before).\n');
        end
        fprintf('VERDICT: %s - %s\n', v, msg);
        if ~isnan(r.nKeep)
            fprintf('valid trials     : 1..%d\n', r.nKeep);
            fprintf('repetitions kept per condition (planned %s):\n', mat2str(unique(r.repsPlanned)));
            for a = 1:15:numel(conds)
                b = min(a+14, numel(conds));
                fprintf('  cond %2d-%2d: %s\n', conds(a), conds(b), sprintf('%3d', r.repsKept(a:b)));
            end
            fprintf('  min %d  median %g  max %d\n', min(r.repsKept), median(r.repsKept), max(r.repsKept));
            if ~isempty(r.lowRepConds)
                fprintf('  conditions with < %d repetitions: %s\n', o.minRepWarn, mat2str(r.lowRepConds(:)'));
            end
        end
    end

catch ME
    r.verdict = 'ERROR';
    r.message = ME.message;
    if o.verbose, fprintf('ERROR: %s\n', ME.message); end
end
end

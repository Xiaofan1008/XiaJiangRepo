function out = NN_TriggerCheck_v1(data_folder, varargin)
% NN_TriggerCheck_v1  Read-only trigger check for a marmoset NN recording folder.
%
% Decides from the RAW Intan files (time.dat and digitalin.dat) whether a
% dataset is complete, ended early (e.g. Intan crashed), or has a real
% trigger problem. Nothing is written or changed.
%
% USAGE
%   T = NN_TriggerCheck_v1('/Volumes/MACData/Data/Data_Xia/CJ288/Xia_15Pulses3_100Hz_30uA_261118_070411');
%   T = NN_TriggerCheck_v1({folder1, folder2, ...});   % several datasets, one summary table
%
% HOW IT DECIDES
%   * time.dat: the sample counter restarts at every trial (Intan restarts on
%     'SET'), so every counter reset = one trial that was started.
%   * digitalin.dat: every rising edge of the stim line (bit 1) = one trigger.
%   * Each trial (reset) should contain exactly ONE trigger, about 0.2-0.5 s
%     after the reset.
%   * The exp file (*_exp_datafile_*.mat) says how many trials were planned.
%
% VERDICTS (out.verdict)
%   'OK'                 every planned trial has exactly one trigger
%   'ENDED_EARLY'        every started trial has one trigger, except possibly the LAST
%                        reset (no trigger); fewer trials than planned. Valid trials
%                        are 1..out.nKeep.
%   'MORE_TRIGGERS'      more triggers than planned trials (report only)
%   'PROBLEM'            a trial in the middle without a trigger, a trial with two or
%                        more triggers, or a trigger before the first reset (report only)
%   'ERROR'              a file is missing or unreadable (see out.message)
%
% OPTIONS (name/value)
%   'FS'          30000   sampling rate
%   'trigBit'     1       digital bit of the stim trigger line
%   'minRepWarn'  5       conditions with fewer kept repetitions are listed
%   'verbose'     true
%
% OUTPUT FIELDS (per dataset): verdict, message, nTrials_exp, nResets, nTrig,
%   nGood, nKeep, keepTrials, zeroSegs, multiSegs, delays_s, maxDelay_s,
%   tailAfterLastReset_s, condId, repsKept, repsPlanned, lowRepConds, expFile,
%   alreadyTruncated, resetIdx, trigIdx, segTrig.

p = inputParser;
addParameter(p,'FS',30000);
addParameter(p,'trigBit',1);
addParameter(p,'minRepWarn',5);
addParameter(p,'verbose',true);
parse(p,varargin{:});
o = p.Results;

if ischar(data_folder) || isstring(data_folder)
    data_folder = {char(data_folder)};
end

out = [];
for i = 1:numel(data_folder)
    r = checkOne(data_folder{i}, o);
    if isempty(out), out = r; else, out(end+1) = r; end %#ok<AGROW>
end

if numel(out) > 1
    fprintf('\n================ SUMMARY ================\n');
    fprintf('%-14s %7s %7s %7s %7s  %s\n','verdict','planned','resets','trig','keep','folder');
    for i = 1:numel(out)
        [~,nm] = fileparts(out(i).folder);
        fprintf('%-14s %7g %7g %7g %7g  %s\n', out(i).verdict, out(i).nTrials_exp, ...
            out(i).nResets, out(i).nTrig, out(i).nKeep, nm);
    end
end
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

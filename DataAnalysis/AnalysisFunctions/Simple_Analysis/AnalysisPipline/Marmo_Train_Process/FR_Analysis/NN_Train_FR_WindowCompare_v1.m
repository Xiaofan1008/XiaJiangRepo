%% ============================================================
% NN_Train_FR_WindowCompare_v1.m
% NN probe | pulse TRAIN data | FIRING-RATE analysis A | TEST: own window vs COMMON window for sim and seq | v1
% (one dataset, nothing is saved, no existing file is touched)
%
% QUESTION
%   In NN_Train_FR_CountVsPulses_save_v2 every level has its OWN window: first pulse ... last pulse of that level + tail_ms.
%   In seq the B pulse comes after the A pulse, so the last pulse of [n n] is later than in sim and the seq window is longer
%   (by the A-B offset). The rate = count / window is then lower for seq than for sim at small n although the counts are alike.
%
% WHAT THIS SCRIPT DOES  (pair levels only: sim n, seq [n n])
%   OWN    window = first pulse (+trainStart_ms) ... last pulse of the level + tail_ms        (as in save_v2)
%   COMMON window (option A) = for each pulses-per-electrode value x, ALL patterns use the same window:
%                  start = earliest first pulse of the patterns, end = LATEST (last pulse of the level over the patterns) + tail_ms
%   Both are counted with the same spikes, baseline correction and trial / channel selection as save_v2
%   (recovery file, good trials from <folder>.FR_BadTrials.mat, channels = union of the responsive sets in <folder>.FR_RespChn.mat).
%   Output: a table (windows, count, rate for OWN and COMMON) and a figure.
% ============================================================
clear; clc;

%% ================= USER SETTINGS =================
data_folder = '/Volumes/MACData/Data/Data_Xia/CJ288/Xia_15Pulses5_100Hz_30uA';
rec_tag     = 'RandomEvent';   % '' = *.sp_xia_TrainRecovery.mat (unthinned); 'RandomEvent' etc. = the tagged file
rec_file    = '';              % full path (overrides rec_tag)
FS          = 30000;           % used only if the recovery file has no FS

chRange      = 1:32;           % channels used when there is no responsive-channel file / entry
useRespChn   = true;           % true = use <folder>.FR_RespChn.mat when it exists
resp_file    = '';             % '' = <data_folder>/<folder name>.FR_RespChn.mat
useBadTrials = true;           % true = use <folder>.FR_BadTrials.mat when it exists
bad_file     = '';             % '' = <data_folder>/<folder name>.FR_BadTrials.mat

tail_ms       = 15;            % window end = last pulse + tail_ms
trainStart_ms = 0;             % window start = first pulse + trainStart_ms
baseWin_ms    = [-50 -5];      % baseline window relative to the trigger (ms)

%% ================= LOAD (same as save_v2) =================
assert(isfolder(data_folder), 'Folder not found: %s', data_folder);
if isempty(rec_file)
    if isempty(rec_tag), pat_ = '*.sp_xia_TrainRecovery.mat'; else, pat_ = ['*.sp_xia_TrainRecovery_' rec_tag '.mat']; end
    d = dir(fullfile(data_folder, pat_));  d = d(~startsWith({d.name}, '.'));
    assert(~isempty(d), 'No %s in %s.', pat_, data_folder);
    assert(numel(d) == 1, 'More than one %s in %s - set rec_file.', pat_, data_folder);
    rec_file = fullfile(data_folder, d(1).name);
end
assert(isfile(rec_file), 'Cannot find %s', rec_file);
vn_ = who('-file', rec_file);
R = load(rec_file, vn_{ismember(vn_, {'sp_clipped','Recovery_params','FS','isRecovered'})});
assert(isfield(R, 'sp_clipped') && isfield(R, 'Recovery_params'), '%s is not a TrainRecovery file.', rec_file);
sp = R.sp_clipped;
if isfield(R, 'FS') && ~isempty(R.FS), FS = double(R.FS); end
trialCond = R.Recovery_params.trialCond(:);
condTable = R.Recovery_params.condTable;
nChn = numel(sp);  nTrialsAll = numel(trialCond);  nCond = numel(condTable);
if isfield(R, 'isRecovered') && numel(R.isRecovered) == nTrialsAll
    isRec = logical(R.isRecovered(:));
else
    isRec = true(nTrialsAll, 1);
end
clear R

ft = dir(fullfile(data_folder, '*.trig.dat'));  ft = ft(~startsWith({ft.name}, '.'));
assert(~isempty(ft), 'No *.trig.dat in %s.', data_folder);
fid = fopen(fullfile(data_folder, ft(1).name), 'r');  trig = fread(fid, [1 inf], 'double');  fclose(fid);
t0 = nan(nTrialsAll, 1);  nUse = min(numel(trig), nTrialsAll);  t0(1:nUse) = trig(1:nUse)/FS*1000;

fe = dir(fullfile(data_folder, '*_exp_datafile_*.mat'));  fe = fe(~startsWith({fe.name}, '.'));
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s.', data_folder);
E = load(fullfile(data_folder, fe(1).name), 'StimParams', 'simultaneous_stim');
nEl = double(E.simultaneous_stim);
peK = zeros(nCond, nEl);                              % pulses per electrode of every condition
for k = 1:nCond
    t1 = find(trialCond == k, 1);
    if isempty(t1), continue; end
    for e = 1:nEl
        row = 1 + (t1-1)*nEl + e;
        if double(E.StimParams{row,16}) > 0, peK(k,e) = double(E.StimParams{row,8}); end
    end
end
clear E

[~, folderName] = fileparts(regexprep(data_folder, '[\\/]+$', ''));
haveResp = false;  RespChn = [];
if useRespChn
    if isempty(resp_file), resp_file = fullfile(data_folder, [folderName '.FR_RespChn.mat']); end
    if isfile(resp_file)
        S_ = load(resp_file, 'RespChn');  RespChn = S_.RespChn;  haveResp = true;  clear S_
        assert(numel(RespChn.respChn) == nCond, 'The responsive-channel file has %d conditions, the recovery file %d.', numel(RespChn.respChn), nCond);
    end
end
haveBad = false;  BadTrials = [];
if useBadTrials
    if isempty(bad_file), bad_file = fullfile(data_folder, [folderName '.FR_BadTrials.mat']); end
    if isfile(bad_file)
        S_ = load(bad_file, 'BadTrials');  BadTrials = S_.BadTrials;  haveBad = true;  clear S_
        assert(isfield(BadTrials, 'badRel'), 'The bad-trial file must hold BadTrials.badRel{cond}.');
    end
end

%% ================= PATTERNS =================
kinds = arrayfun(@(c) char(c.kind), condTable, 'UniformOutput', false);
isFinal = arrayfun(@(c) isfield(c,'isFinal') && ~isempty(c.isFinal) && logical(c.isFinal), condTable);
patternConds = find(isFinal(:)' & ismember(kinds(:)', {'sim','AB','BA'}));
assert(~isempty(patternConds), 'No sim / AB / BA pattern found in the recovery file.');
nPat = numel(patternConds);
Pat = struct('name',{},'chain',{},'t',{},'pairIdx',{},'x',{},'tPair',{},'a',{},'chSet',{});
chResp = zeros(1, 0);
for p = 1:nPat
    c = patternConds(p);  cc = c;
    while isfinite(condTable(cc(1)).sourceCond), cc = [condTable(cc(1)).sourceCond, cc]; end %#ok<AGROW>
    switch kinds{c}
        case 'sim', nm = 'sim';
        case 'AB',  nm = 'seq A->B';
        case 'BA',  nm = 'seq B->A';
        otherwise,  nm = kinds{c};
    end
    t = arrayfun(@(k) double(condTable(k).lastPulse_ms), cc);
    isPair = arrayfun(@(k) all(peK(k,:) == peK(k,1)) && peK(k,1) > 0, cc);
    Pat(p).name = nm;  Pat(p).chain = cc;  Pat(p).t = t;
    Pat(p).pairIdx = find(isPair);
    Pat(p).x = mean(peK(cc(Pat(p).pairIdx), :), 2)';
    Pat(p).tPair = t(Pat(p).pairIdx);
    Pat(p).a = t(1) + trainStart_ms;
    for k = cc                                                  % channel set: union of the responsive sets over all levels
        if haveResp && RespChn.isSet(k)
            chResp = union(chResp, intersect(double(RespChn.respChn{k}(:)'), 1:nChn));
        else
            chResp = union(chResp, intersect(chRange(:)', 1:nChn));
        end
    end
end
chResp = chResp(:)';
assert(~isempty(chResp), 'No channels.');

% ---- the COMMON window: for every x the latest last-pulse over the patterns; start = earliest first pulse ----
xAll = unique(round([Pat.x], 6));
endMax = nan(1, numel(xAll));
for i = 1:numel(xAll)
    for p = 1:nPat
        j = find(abs(round(Pat(p).x, 6) - xAll(i)) < 1e-9, 1);
        if ~isempty(j), endMax(i) = max([endMax(i), Pat(p).tPair(j)]); end
    end
end
aCommon = min([Pat.a]);
if numel(unique([Pat.a])) > 1
    warning('The patterns have different first-pulse times (%s ms): the common window starts at the earliest one.', mat2str(unique([Pat.a])));
end

%% ================= COUNT WITH BOTH WINDOWS =================
baseLen = diff(baseWin_ms);
for p = 1:nPat
    nP = numel(Pat(p).pairIdx);
    Pat(p).winOwn = nan(1, nP);  Pat(p).winCom = nan(1, nP);
    Pat(p).cmOwn = nan(nP, nChn);  Pat(p).cmCom = nan(nP, nChn);
    Pat(p).rateOwn = nan(nP, nChn);  Pat(p).rateCom = nan(nP, nChn);
    Pat(p).nTr = zeros(1, nP);
    for q = 1:nP
        cond = Pat(p).chain(Pat(p).pairIdx(q));
        all_ = find(trialCond == cond);
        isL1 = ~isfinite(condTable(cond).sourceCond);
        ok = isfinite(t0(all_)) & (isRec(all_) | isL1);
        if haveBad && numel(BadTrials.badRel) >= cond && ~isempty(BadTrials.badRel{cond})
            br = BadTrials.badRel{cond}(:)';  br = br(br >= 1 & br <= numel(all_));
            ok(br) = false;
        end
        tt = t0(all_(ok));
        Pat(p).nTr(q) = numel(tt);
        aOwn = Pat(p).a;  bOwn = Pat(p).tPair(q) + tail_ms;
        i = find(abs(xAll - round(Pat(p).x(q), 6)) < 1e-9, 1);
        bCom = endMax(i) + tail_ms;
        Pat(p).winOwn(q) = bOwn - aOwn;  Pat(p).winCom(q) = bCom - aCommon;
        Pat(p).cmOwn(q, :) = winCount_(sp, tt, aOwn, bOwn, baseWin_ms, nChn);
        Pat(p).cmCom(q, :) = winCount_(sp, tt, aCommon, bCom, baseWin_ms, nChn);
        Pat(p).rateOwn(q, :) = Pat(p).cmOwn(q, :) / (Pat(p).winOwn(q)/1000);
        Pat(p).rateCom(q, :) = Pat(p).cmCom(q, :) / (Pat(p).winCom(q)/1000);
    end
end

%% ================= PRINT =================
fprintf('\n============================================================\n');
fprintf('NN TRAIN FR | WINDOW TEST: OWN vs COMMON window (pair levels)\n');
fprintf('============================================================\n');
fprintf('Folder   : %s\nRecovery : %s\n', data_folder, rec_file);
fprintf('Window   : first pulse%+g ms ... last pulse +%g ms | baseline [%g, %g] ms | %d channels (union of responsive sets)\n', ...
    trainStart_ms, tail_ms, baseWin_ms, numel(chResp));
fprintf('Common window: start %.1f ms, end = latest last pulse over the patterns + %g ms\n', aCommon, tail_ms);
for p = 1:nPat
    fprintf('\n--- %s ---\n', upper(Pat(p).name));
    fprintf('    x   trials | window(ms) own  common | count own  common | rate(Hz) own  common\n');
    for q = 1:numel(Pat(p).pairIdx)
        fprintf('  %3g   %4d   |   %6.1f %6.1f     | %7.2f %7.2f   | %8.1f %8.1f\n', Pat(p).x(q), Pat(p).nTr(q), Pat(p).winOwn(q), Pat(p).winCom(q), ...
            mean(Pat(p).cmOwn(q, chResp), 'omitnan'), mean(Pat(p).cmCom(q, chResp), 'omitnan'), ...
            mean(Pat(p).rateOwn(q, chResp), 'omitnan'), mean(Pat(p).rateCom(q, chResp), 'omitnan'));
    end
end
iSim = find(strcmp({Pat.name}, 'sim'), 1);
if ~isempty(iSim)
    fprintf('\nRATIO seq / sim of the mean rate (own window -> common window):\n');
    for p = 1:nPat
        if p == iSim, continue; end
        r1 = nan(1, numel(Pat(p).x));  r2 = r1;
        for q = 1:numel(Pat(p).x)
            j = find(abs(round(Pat(iSim).x, 6) - round(Pat(p).x(q), 6)) < 1e-9, 1);
            if isempty(j), continue; end
            r1(q) = mean(Pat(p).rateOwn(q, chResp), 'omitnan') / mean(Pat(iSim).rateOwn(j, chResp), 'omitnan');
            r2(q) = mean(Pat(p).rateCom(q, chResp), 'omitnan') / mean(Pat(iSim).rateCom(j, chResp), 'omitnan');
        end
        fprintf('  %-9s own   : %s\n  %-9s common: %s\n', Pat(p).name, sprintf('%5.2f', r1), '', sprintf('%5.2f', r2));
    end
end

%% ================= FIGURE =================
cols = [0.00 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188; 0.494 0.184 0.556];
mks = {'o','s','d','^'};
figure('Color','w','Position',[60 60 1500 800], 'Name', 'Window test: own vs common');
tit = {'rate, OWN window', 'rate, COMMON window', 'window length', 'count, OWN window', 'count, COMMON window', 'rate ratio seq / sim'};
for k_ = 1:6
    ax = subplot(2, 3, k_);  hold(ax, 'on');  hl = gobjects(1, 0);  nmL = {};
    for p = 1:nPat
        c = cols(mod(p-1, size(cols,1))+1, :);  mk = mks{mod(p-1, numel(mks))+1};
        x = Pat(p).x;
        switch k_
            case 1, Y = Pat(p).rateOwn(:, chResp);
            case 2, Y = Pat(p).rateCom(:, chResp);
            case 4, Y = Pat(p).cmOwn(:, chResp);
            case 5, Y = Pat(p).cmCom(:, chResp);
            otherwise, Y = [];
        end
        if k_ == 3
            h1 = plot(ax, x, Pat(p).winOwn, ['--' mk], 'Color', c, 'LineWidth', 1.2, 'MarkerSize', 5);
            h2 = plot(ax, x, Pat(p).winCom, ['-' mk],  'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.5, 'MarkerSize', 5);
            hl(end+1) = h1; nmL{end+1} = [Pat(p).name ' own']; %#ok<AGROW>
            hl(end+1) = h2; nmL{end+1} = [Pat(p).name ' common']; %#ok<AGROW>
        elseif k_ == 6
            if isempty(iSim) || p == iSim, continue; end
            rO = nan(1, numel(x));  rC = rO;
            for q = 1:numel(x)
                j = find(abs(round(Pat(iSim).x, 6) - round(x(q), 6)) < 1e-9, 1);
                if isempty(j), continue; end
                rO(q) = mean(Pat(p).rateOwn(q, chResp), 'omitnan') / mean(Pat(iSim).rateOwn(j, chResp), 'omitnan');
                rC(q) = mean(Pat(p).rateCom(q, chResp), 'omitnan') / mean(Pat(iSim).rateCom(j, chResp), 'omitnan');
            end
            h1 = plot(ax, x, rO, ['--' mk], 'Color', c, 'LineWidth', 1.2, 'MarkerSize', 5);
            h2 = plot(ax, x, rC, ['-' mk],  'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.5, 'MarkerSize', 5);
            hl(end+1) = h1; nmL{end+1} = [Pat(p).name ' own']; %#ok<AGROW>
            hl(end+1) = h2; nmL{end+1} = [Pat(p).name ' common']; %#ok<AGROW>
        else
            m = nan(1, size(Y,1));  se = m;
            for q = 1:size(Y,1), [m(q), se(q)] = ms_(Y(q,:)); end
            hl(end+1) = errorbar(ax, x, m, se, ['-' mk], 'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.5, 'CapSize', 4); %#ok<AGROW>
            nmL{end+1} = Pat(p).name; %#ok<AGROW>
        end
    end
    if k_ == 6, yline(ax, 1, ':', 'Color', [0.5 0.5 0.5]); end
    set(ax, 'XTick', 1:max(xAll));  xlim(ax, [0 max(xAll)+0.6]);  yl_ = ylim(ax);  ylim(ax, [0 yl_(2)]);
    xlabel(ax, 'pulses per electrode');  title(ax, tit{k_});  box(ax, 'off');
    ylabel(ax, ternary_(any(k_ == [1 2]), 'rate (spikes/s)', ternary_(any(k_ == [4 5]), 'count per trial (baseline subtracted)', ternary_(k_ == 3, 'window (ms)', 'ratio'))));
    if ~isempty(hl), legend(ax, hl, nmL, 'Box', 'off', 'Location', 'best'); end
end
sgtitle(sprintf('%s | mean +/- SEM over %d channels', strrep(folderName, '_', '\_'), numel(chResp)), 'FontSize', 10);

%% ================= HELPERS =================
function cm = winCount_(sp, tt, a, b, baseWin_ms, nChn)
% mean over the trials of CORR = count in [a,b] - baseline count * (window length / baseline length), per channel
scaleF = (b - a) / diff(baseWin_ms);
CORR = nan(numel(tt), nChn);
for ch = 1:nChn
    s = sp{ch}(:,1);
    for i = 1:numel(tt)
        CNT = lb_(s, tt(i)+b) - lb_(s, tt(i)+a);
        BAS = lb_(s, tt(i)+baseWin_ms(2)) - lb_(s, tt(i)+baseWin_ms(1));
        CORR(i, ch) = CNT - BAS*scaleF;
    end
end
if isempty(tt), cm = nan(1, nChn); else, cm = mean(CORR, 1); end
end

function [m, se, n] = ms_(v)
v = v(isfinite(v));  n = numel(v);
if n == 0, m = NaN;  se = NaN;  return; end
m = mean(v);
if n > 1, se = std(v)/sqrt(n); else, se = NaN; end
end

function i = lb_(s, x)
lo = 1;  hi = numel(s) + 1;
while lo < hi
    m = floor((lo + hi)/2);
    if s(m) < x, lo = m + 1; else, hi = m; end
end
i = lo;
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

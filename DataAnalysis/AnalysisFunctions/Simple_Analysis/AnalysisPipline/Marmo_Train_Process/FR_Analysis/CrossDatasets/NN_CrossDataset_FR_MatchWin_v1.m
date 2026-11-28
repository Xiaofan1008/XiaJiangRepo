%% ============================================================
% NN_CrossDataset_FR_MatchWin_v1.m
% NN probe | pulse TRAIN data | CROSS-DATASET average of the firing-rate analysis (look at the result; nothing is saved) | v1
%
% PURPOSE
%   Averages the results of several datasets (files written by NN_Train_FR_CountVsPulses_save_MatchWin_v1) and plots them.
%   Standalone: reads the FRRes files only, no workspace variables, writes nothing.
%
% WHAT IS A "MEMBER"
%   Every pattern of every file is one member: a sim pattern, and each sequential order (A->B, B->A) as its OWN member.
%   Members of the same group ('sim' or 'seq') are averaged; every member has the same weight.
%
% PER MEMBER (pair levels only: sim n, seq [n n])
%   normalised : FRRes.Pat(p).rateN_mean  (mean over the normalised responsive channels of rate / own peak of the channel)
%   raw        : mean over the same channels of the raw baseline-corrected rate (spikes/s)
%
% AVERAGE   at every x (pulse number): mean over the members, SEM = std / sqrt(n members) (needs n >= 2).
% PLOTS     figure 1 = normalised, figure 2 = raw (Hz): panel 1 sim, panel 2 seq, panel 3 mean +- SEM of sim and seq together.
%           Thin lines = single members, thick black = mean +- SEM over members.
%
% The table printed first lists every member and says whether it was used. Use the filter (freq / amp / pulses)
% to average only members that are comparable.
% ============================================================
clear; clc;

%% ================= USER SETTINGS =================
fr_files = { ...
    % full paths of FR save files (output of NN_Train_FR_CountVsPulses_save_MatchWin_v1), one per line, e.g.
    % '/Volumes/MACData/Data/Data_Xia/CJ288/Xia_15Pulses3_100Hz_30uA/Xia_15Pulses3_100Hz_30uA.FR_CountVsPulses_v2_RandomEvent.mat', ...
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_2_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_3_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_4_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_5_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_7_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_8_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ287_15Pulses_9_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ288_15Pulses_1_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ288_15Pulses_2_RandomEvent_MatchWin.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Marmo_Train/FR_RandomEvent_Analysis_MatchWin/CJ288_15Pulses_3_RandomEvent_MatchWin.mat';
    };

% ---- which members are comparable ([] = no filter on this item; values come from the stim details stored in the file) ----
filt.freq_Hz  = [];        % pulse train frequency, e.g. 100
filt.amp_uA   = [];        % amplitude, e.g. 30
filt.nPulses  = [];        % pulses per electrode of the final level, e.g. 15

requireSameWindow = true;   % true = stop if the files do not all use the same count window (meta.windowMode: 'matched' or 'own'); false = only warn
normRefLevels = 'pair';    % only for files WITHOUT a stored normalisation (older save_v1 files): 'pair' = sim n and seq [n n] levels | 'all'
minMembers   = 1;          % an x value is drawn only when at least this many members have it
excludeLabel = {};         % member labels (see the printed table) to leave out, e.g. {'CJ288 | sim'}
showRaw      = true;       % also draw the raw (Hz) figure

%% ================= LOAD ALL MEMBERS =================
assert(~isempty(fr_files), 'Put at least one FR save file into fr_files.');
members = struct('label',{},'file',{},'dataset',{},'group',{},'kind',{},'x',{},'rateN',{},'rateRaw',{}, ...
    'nCh',{},'minTr',{},'freq',{},'amp',{},'nPulses',{},'recTag',{},'winMode',{},'refLevels',{},'incl',{},'why',{});
for f = 1:numel(fr_files)
    assert(isfile(fr_files{f}), 'File not found: %s', fr_files{f});
    S = load(fr_files{f}, 'FRRes');
    R = S.FRRes;
    wm_ = 'own';                                               % files without meta.windowMode (older saves) used each pattern's own window
    if isfield(R, 'meta') && isfield(R.meta, 'windowMode'), wm_ = char(R.meta.windowMode); end
    if ~isfield(R, 'Norm') || ~isfield(R.Pat, 'rateN')
        % older save (v1): raw rates only -> normalise here, same rule as save_v2 / Norm_v3
        R = normHere_(R, normRefLevels);
        fprintf('normalised here (no Norm in file): %s\n', fr_files{f});
    end
    keepCh = logical(R.Norm.keep(:)');
    for p = 1:numel(R.Pat)
        P = R.Pat(p);  pi_ = P.pairIdx(:)';
        k = lower([char(P.kind) ' ' char(P.name)]);          % kind and name together (the kind text alone does not always say 'seq')
        if contains(k,'seq') || contains(k,'->'), grp = 'seq';
        elseif contains(k,'sim'), grp = 'sim';
        else, grp = 'other'; end
        m.label    = sprintf('%s | %s', char(R.meta.dataset), char(P.name));
        m.file     = fr_files{f};
        m.dataset  = char(R.meta.dataset);
        m.group    = grp;
        m.kind     = [char(P.kind) ' ' char(P.name)];
        m.x        = P.x_n(pi_);  m.x = m.x(:)';
        m.rateN    = P.rateN_mean(pi_);  m.rateN = m.rateN(:)';
        m.rateRaw  = mean(P.rate(pi_, keepCh), 2, 'omitnan');  m.rateRaw = m.rateRaw(:)';
        m.nCh      = sum(keepCh);
        m.minTr    = min(P.nTrialsUsed(pi_));
        m.freq     = stimVal_(P.stim, 'freq_Hz');
        m.amp      = stimVal_(P.stim, 'amp');
        m.nPulses  = stimVal_(P.stim, 'nPulses');
        m.recTag   = char(R.meta.rec_tag);
        m.winMode  = wm_;
        m.refLevels = char(R.Norm.refLevels);
        m.incl = true;  m.why = '';
        members(end+1) = m; %#ok<SAGROW>
    end
end

%% ================= SELECT =================
for i = 1:numel(members)
    m = members(i);  why = {};
    if strcmp(m.group,'other'), why{end+1} = 'not sim/seq'; end %#ok<SAGROW>
    if ~isempty(filt.freq_Hz)  && ~(abs(m.freq   - filt.freq_Hz)  < 1e-6), why{end+1} = 'freq'; end %#ok<SAGROW>
    if ~isempty(filt.amp_uA)   && ~(abs(m.amp    - filt.amp_uA)   < 1e-6), why{end+1} = 'amp'; end %#ok<SAGROW>
    if ~isempty(filt.nPulses)  && ~(abs(m.nPulses - filt.nPulses) < 1e-6), why{end+1} = 'nPulses'; end %#ok<SAGROW>
    if any(strcmp(excludeLabel, m.label)), why{end+1} = 'excluded by name'; end %#ok<SAGROW>
    members(i).incl = isempty(why);
    members(i).why  = strjoin(why, ', ');
end
refs = unique({members.refLevels});
if numel(refs) > 1, warning('Files use different Norm.refLevels (%s): normalised values are not comparable.', strjoin(refs,', ')); end

%% ---- count window must be the same in all averaged files ----
wms_ = unique({members([members.incl]).winMode});
fprintf('Window mode of the files used: %s\n', strjoin(wms_, ', '));
if numel(wms_) > 1
    msg_ = sprintf('The files use different count windows (%s): rerun the older ones with NN_Train_FR_CountVsPulses_save_MatchWin_v1 or remove them from fr_files.', strjoin(wms_, ', '));
    if requireSameWindow, error(msg_); else, warning(msg_); end
end

fprintf('%-3s %-5s %-44s %5s %6s %6s %6s %6s %-12s %-8s %s\n', '#','grp','member','nCh','minTr','Hz','uA','pulses','rec','window','used');
for i = 1:numel(members)
    m = members(i);
    fprintf('%-3d %-5s %-44s %5d %6d %6g %6g %6g %-12s %-8s %s\n', i, m.group, m.label, m.nCh, m.minTr, m.freq, m.amp, m.nPulses, ...
        m.recTag, m.winMode, ternary_(m.incl, 'yes', ['NO: ' m.why]));
end
% NaN in Hz / uA / pulses means the stim details could not be read as numbers; then check the file or leave that filter empty.

%% ================= AVERAGE OVER MEMBERS =================
grpNames = {'sim','seq'};
G = struct('name',{},'idx',{},'xs',{},'muN',{},'seN',{},'muR',{},'seR',{},'n',{});
for g = 1:2
    idx = find([members.incl] & strcmp({members.group}, grpNames{g}));
    G(g).name = grpNames{g};  G(g).idx = idx;
    if isempty(idx), G(g).xs = []; G(g).muN = []; G(g).seN = []; G(g).muR = []; G(g).seR = []; G(g).n = []; continue; end
    xs = unique(round([members(idx).x], 6));
    MN = nan(numel(idx), numel(xs));  MR = MN;
    for k = 1:numel(idx)
        [~, loc] = ismember(round(members(idx(k)).x, 6), xs);
        MN(k, loc) = members(idx(k)).rateN;
        MR(k, loc) = members(idx(k)).rateRaw;
    end
    n = sum(isfinite(MN), 1);
    G(g).xs = xs;  G(g).n = n;
    [G(g).muN, G(g).seN] = meanSem_(MN, n, minMembers);
    [G(g).muR, G(g).seR] = meanSem_(MR, sum(isfinite(MR),1), minMembers);
    fprintf('\nGROUP %s: %d members\n  x    : %s\n  n    : %s\n  meanN: %s\n  semN : %s\n', grpNames{g}, numel(idx), ...
        sprintf('%6g', xs), sprintf('%6d', n), sprintf('%6.2f', G(g).muN), sprintf('%6.2f', G(g).seN));
end

%% ================= PLOTS =================
plotFig_(1, members, G, 'rateN', 'muN', 'seN', 'normalised rate (rate / own peak of the channel)');
if showRaw
    plotFig_(2, members, G, 'rateRaw', 'muR', 'seR', 'rate (spikes/s, baseline corrected)');
end

%% ================= LOCAL FUNCTIONS (must stay at the end; MATLAB R2016b or newer) =================
function R = normHere_(R, refLevels)
% Same rule as NN_Train_FR_CountVsPulses_save_v2: reference of a channel = highest raw rate over the levels (refLevels) of ALL patterns;
% only channels in the responsive sets (union over all levels, Pat.chSet) are normalised.
nChn = R.nChn;
chResp = zeros(1, 0);
for p = 1:numel(R.Pat)
    for n = 1:numel(R.Pat(p).chSet), chResp = union(chResp, R.Pat(p).chSet{n}); end
end
chResp = chResp(:)';
refC = nan(1, nChn);
for p = 1:numel(R.Pat)
    P = R.Pat(p);
    if strcmp(refLevels, 'pair'), idx = P.pairIdx; else, idx = 1:numel(P.cond); end
    mx = max(P.rate(idx, :), [], 1, 'omitnan');
    upd = isfinite(mx) & (~isfinite(refC) | mx > refC);
    refC(upd) = mx(upd);
end
keep = ismember(1:nChn, chResp) & isfinite(refC) & refC > 0;
assert(any(keep), 'No responsive channel with a positive peak rate: cannot normalise.');
for p = 1:numel(R.Pat)
    rn = R.Pat(p).rate ./ refC;
    rn(:, ~keep) = NaN;
    R.Pat(p).rateN = rn;
    R.Pat(p).rateN_mean = mean(rn, 2, 'omitnan');
end
R.Norm = struct('keep', keep, 'refLevels', refLevels, 'refC', refC, 'chResp', chResp);
end

function v = stimVal_(st, fn)
v = NaN;
if ~isstruct(st) || ~isfield(st, fn), return; end
x = [st.(fn)];
if isnumeric(x) && ~isempty(x), v = double(x(1)); end
end

function out = ternary_(c, a, b)
if c, out = a; else, out = b; end
end

function [mu, se] = meanSem_(M, n, minMembers)
mu = mean(M, 1, 'omitnan');
se = std(M, 0, 1, 'omitnan') ./ sqrt(n);
se(n < 2) = NaN;
mu(n < minMembers) = NaN;  se(n < minMembers) = NaN;
end

function plotFig_(figNo, members, G, fieldM, fieldMu, fieldSe, ylab)
figure(figNo); clf; set(gcf, 'Color', 'w', 'Position', [60 80 1500 430], 'Name', ylab);
cols = lines(max(numel(members), 1));
for g = 1:2
    subplot(1,3,g); hold on; box off;
    for k = G(g).idx
        m = members(k);
        ls = '-';  if ~isempty(strfind(lower(m.kind), 'b->a')), ls = '--'; end %#ok<STREMP>
        plot(m.x, m.(fieldM), ls, 'Color', cols(k,:), 'LineWidth', 1, 'Marker', '.', 'MarkerSize', 10, ...
            'DisplayName', sprintf('%s (n=%d ch)', m.label, m.nCh));
    end
    if ~isempty(G(g).xs)
        errorbar(G(g).xs, G(g).(fieldMu), G(g).(fieldSe), 'k-o', 'LineWidth', 2.2, 'MarkerFaceColor', 'k', ...
            'DisplayName', sprintf('mean +- SEM over %d members', numel(G(g).idx)));
    end
    xlabel('pulse number'); ylabel(ylab);
    title(sprintf('%s (%d members)', G(g).name, numel(G(g).idx)), 'Interpreter', 'none');
    legend('show', 'Location', 'best', 'Interpreter', 'none', 'FontSize', 7);
end
subplot(1,3,3); hold on; box off;
c2 = [0 0.45 0.74; 0.85 0.33 0.10];
for g = 1:2
    if isempty(G(g).xs), continue; end
    errorbar(G(g).xs, G(g).(fieldMu), G(g).(fieldSe), '-o', 'Color', c2(g,:), 'LineWidth', 2, 'MarkerFaceColor', c2(g,:), ...
        'DisplayName', sprintf('%s (%d members)', G(g).name, numel(G(g).idx)));
end
xlabel('pulse number'); ylabel(ylab); title('mean +- SEM over members'); legend('show', 'Location', 'best');
end

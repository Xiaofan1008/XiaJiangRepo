%% ============================================================
% NN_CrossDataset_FR_bootstrap_MatchWin_v1.m
% NN probe | pulse TRAIN data | CROSS-DATASET average of the firing-rate analysis with a NESTED BOOTSTRAP error bar | v1
% (look at the result; nothing is saved. Standalone: reads the FR save files only. Same members / filters as NN_CrossDataset_FR_v1.)
%
% WHY
%   The SEM over datasets (NN_CrossDataset_FR_v1) leaves out how variable the single channels are and how noisy each channel's
%   reference peak is. Here the uncertainty of the average curve is estimated by a nested bootstrap:
%     1. draw the members (pattern of a dataset) of a group WITH replacement,
%     2. for every drawn member draw its normalised channels WITH replacement,
%     3. mean over the channels -> member curve; mean over the members -> group curve.
%   Repeated nBoot times. Shown: the mean of the original data, the bootstrap SE (= SD of the bootstrapped group curves,
%   comparable to an SEM, black bars) and the ciLevel % interval (percentile, shaded). The same draws are used for the
%   normalised and the raw (Hz) rate. The printout also gives the old SEM over members for comparison.
%
% MEMBERS = every pattern of every file (sim; each sequential order A->B / B->A is its own member), pair levels only
%   (sim n, seq [n n]); normalised channels = Norm.keep (older save_v1 files are normalised here, same rule as save_v2).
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

% ---- which members are comparable ([] = no filter on this item) ----
filt.freq_Hz  = [];        % pulse train frequency, e.g. 100
filt.amp_uA   = [];        % amplitude, e.g. 30
filt.nPulses  = [];        % pulses per electrode of the final level, e.g. 15

requireSameWindow = true;   % true = stop if the files do not all use the same count window (meta.windowMode: 'matched' or 'own'); false = only warn
normRefLevels = 'pair';    % only for files WITHOUT a stored normalisation (older save_v1 files): 'pair' | 'all'
excludeLabel  = {};        % member labels (see the printed table) to leave out
minMembers    = 1;         % an x value is drawn only when at least this many members have it
showRaw       = true;      % also draw the raw (Hz) figure

% ---- bootstrap ----
nBoot     = 2000;          % number of bootstrap repetitions
ciLevel   = 95;            % percentile interval (shaded), in %
boot_seed = 1;             % random seed (same result every run)

%% ================= LOAD ALL MEMBERS =================
assert(~isempty(fr_files), 'Put at least one FR save file into fr_files.');
members = struct('label',{},'file',{},'dataset',{},'group',{},'kind',{},'x',{},'MN',{},'MR',{}, ...
    'nCh',{},'minTr',{},'freq',{},'amp',{},'nPulses',{},'recTag',{},'winMode',{},'refLevels',{},'incl',{},'why',{});
for f = 1:numel(fr_files)
    assert(isfile(fr_files{f}), 'File not found: %s', fr_files{f});
    S = load(fr_files{f}, 'FRRes');
    R = S.FRRes;
    wm_ = 'own';                                               % files without meta.windowMode (older saves) used each pattern's own window
    if isfield(R, 'meta') && isfield(R.meta, 'windowMode'), wm_ = char(R.meta.windowMode); end
    if ~isfield(R, 'Norm') || ~isfield(R.Pat, 'rateN')
        R = normHere_(R, normRefLevels);                       % older save (v1): raw rates only
        fprintf('normalised here (no Norm in file): %s\n', fr_files{f});
    end
    keepCh = logical(R.Norm.keep(:)');
    for p = 1:numel(R.Pat)
        P = R.Pat(p);  pi_ = P.pairIdx(:)';
        k = lower([char(P.kind) ' ' char(P.name)]);
        if contains(k,'seq') || contains(k,'->'), grp = 'seq';
        elseif contains(k,'sim'), grp = 'sim';
        else, grp = 'other'; end
        m.label    = sprintf('%s | %s', char(R.meta.dataset), char(P.name));
        m.file     = fr_files{f};
        m.dataset  = char(R.meta.dataset);
        m.group    = grp;
        m.kind     = [char(P.kind) ' ' char(P.name)];
        m.x        = P.x_n(pi_);  m.x = m.x(:)';
        m.MN       = P.rateN(pi_, keepCh);                     % pair levels x normalised channels (rate / own peak)
        m.MR       = P.rate(pi_, keepCh);                      % same, raw rate (spikes/s)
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

%% ================= BOOTSTRAP PER GROUP =================
rng(boot_seed);
grpNames = {'sim','seq'};
G = struct('name',{},'idx',{},'xs',{},'B',{});
for g = 1:2
    idx = find([members.incl] & strcmp({members.group}, grpNames{g}));
    G(g).name = grpNames{g};  G(g).idx = idx;  G(g).xs = [];  G(g).B = [];
    if isempty(idx), continue; end
    xs = unique(round([members(idx).x], 6));
    B = bootGroup_(members, idx, xs, nBoot, ciLevel, minMembers);
    G(g).xs = xs;  G(g).B = B;
    fprintf('\nGROUP %s: %d members, %d bootstrap draws, %g%% interval\n', grpNames{g}, numel(idx), nBoot, ciLevel);
    fprintf('  NORMALISED  x : %s\n', sprintf('%6g', xs));
    fprintf('              n : %s\n', sprintf('%6d', B.n));
    fprintf('           mean : %s\n', sprintf('%6.2f', B.meanN));
    fprintf('  SEM members   : %s\n', sprintf('%6.3f', B.semN));
    fprintf('  bootstrap SE  : %s\n', sprintf('%6.3f', B.seBootN));
    fprintf('  CI low        : %s\n', sprintf('%6.2f', B.ciN(1,:)));
    fprintf('  CI high       : %s\n', sprintf('%6.2f', B.ciN(2,:)));
    fprintf('  RAW (Hz)   mean: %s\n', sprintf('%6.0f', B.meanR));
    fprintf('  SEM members   : %s\n', sprintf('%6.1f', B.semR));
    fprintf('  bootstrap SE  : %s\n', sprintf('%6.1f', B.seBootR));
    fprintf('  mean ratio bootstrap SE / SEM over members: normalised %.2f   raw %.2f\n', ...
        mean(B.seBootN ./ B.semN, 'omitnan'), mean(B.seBootR ./ B.semR, 'omitnan'));
end

%% ================= PLOTS =================
plotBoot_(1, members, G, 'N', 'normalised rate (rate / own peak of the channel)', ciLevel);
if showRaw
    plotBoot_(2, members, G, 'R', 'rate (spikes/s, baseline corrected)', ciLevel);
end

%% ================= LOCAL FUNCTIONS (must stay at the end; MATLAB R2016b or newer) =================
function B = bootGroup_(members, idx, xs, nBoot, ciLevel, minMembers)
nMem = numel(idx);  nX = numel(xs);
AN = cell(1, nMem);  AR = cell(1, nMem);
for k = 1:nMem                                        % align every member to the common x grid
    m = members(idx(k));
    [~, loc] = ismember(round(m.x, 6), xs);
    a = nan(nX, size(m.MN, 2));  a(loc, :) = m.MN;  AN{k} = a;
    b = nan(nX, size(m.MR, 2));  b(loc, :) = m.MR;  AR{k} = b;
end
memN = nan(nX, nMem);  memR = nan(nX, nMem);
for k = 1:nMem
    memN(:, k) = mean(AN{k}, 2, 'omitnan');
    memR(:, k) = mean(AR{k}, 2, 'omitnan');
end
n = sum(isfinite(memN), 2)';
B.n = n;
B.meanN = mean(memN, 2, 'omitnan')';
B.meanR = mean(memR, 2, 'omitnan')';
B.semN  = std(memN, 0, 2, 'omitnan')' ./ sqrt(n);   B.semN(n < 2) = NaN;
B.semR  = std(memR, 0, 2, 'omitnan')' ./ sqrt(n);   B.semR(n < 2) = NaN;
bN = nan(nBoot, nX);  bR = nan(nBoot, nX);
for it = 1:nBoot
    dm = randi(nMem, 1, nMem);                        % 1. members with replacement
    mn = nan(nX, nMem);  mr = nan(nX, nMem);
    for j = 1:nMem
        k  = dm(j);
        nc = size(AN{k}, 2);
        ci = randi(nc, 1, nc);                        % 2. channels of this member with replacement
        mn(:, j) = mean(AN{k}(:, ci), 2, 'omitnan');
        mr(:, j) = mean(AR{k}(:, ci), 2, 'omitnan');
    end
    bN(it, :) = mean(mn, 2, 'omitnan')';              % 3. group curve
    bR(it, :) = mean(mr, 2, 'omitnan')';
end
lo = (100 - ciLevel) / 2;
i1 = max(1, round(lo/100 * nBoot));  i2 = min(nBoot, round((100 - lo)/100 * nBoot));
sN = sort(bN, 1);  sR = sort(bR, 1);
B.seBootN = std(bN, 0, 1, 'omitnan');   B.seBootR = std(bR, 0, 1, 'omitnan');
B.ciN = [sN(i1, :); sN(i2, :)];         B.ciR = [sR(i1, :); sR(i2, :)];
bad = n < minMembers;
B.meanN(bad) = NaN;  B.meanR(bad) = NaN;  B.seBootN(bad) = NaN;  B.seBootR(bad) = NaN;
B.ciN(:, bad) = NaN;  B.ciR(:, bad) = NaN;
end

function plotBoot_(figNo, members, G, which, ylab, ciLevel)
figure(figNo); clf; set(gcf, 'Color', 'w', 'Position', [60 80 1500 430], 'Name', ylab);
cols = lines(max(numel(members), 1));
c2 = [0 0.45 0.74; 0.85 0.33 0.10];
for g = 1:2
    subplot(1,3,g); hold on; box off;
    for k = G(g).idx
        m = members(k);
        ls = '-';  if ~isempty(strfind(lower(m.kind), 'b->a')), ls = '--'; end %#ok<STREMP>
        Mk = m.(['M' which]);
        plot(m.x, mean(Mk, 2, 'omitnan')', ls, 'Color', cols(k,:), 'LineWidth', 0.8, 'Marker', '.', 'MarkerSize', 9, ...
            'DisplayName', sprintf('%s (n=%d ch)', m.label, m.nCh));
    end
    if ~isempty(G(g).xs), drawBoot_(G(g).xs, G(g).B, which, [0 0 0], ciLevel, sprintf('mean, bootstrap SE and %g%% interval', ciLevel)); end
    xlabel('pulse number'); ylabel(ylab);
    title(sprintf('%s (%d members)', G(g).name, numel(G(g).idx)), 'Interpreter', 'none');
    legend('show', 'Location', 'best', 'Interpreter', 'none', 'FontSize', 7);
end
subplot(1,3,3); hold on; box off;
for g = 1:2
    if isempty(G(g).xs), continue; end
    drawBoot_(G(g).xs, G(g).B, which, c2(g,:), ciLevel, sprintf('%s (%d members)', G(g).name, numel(G(g).idx)));
end
xlabel('pulse number'); ylabel(ylab); title(sprintf('mean, bootstrap SE and %g%% interval', ciLevel));
legend('show', 'Location', 'best');
end

function drawBoot_(xs, B, which, col, ciLevel, nm) %#ok<INUSL>
mu = B.(['mean' which]);  se = B.(['seBoot' which]);  ci = B.(['ci' which]);
ok = isfinite(ci(1,:)) & isfinite(ci(2,:));
if any(ok)
    fill([xs(ok) fliplr(xs(ok))], [ci(1,ok) fliplr(ci(2,ok))], col, 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
errorbar(xs, mu, se, '-o', 'Color', col, 'LineWidth', 2.2, 'MarkerFaceColor', col, 'DisplayName', nm);
end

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


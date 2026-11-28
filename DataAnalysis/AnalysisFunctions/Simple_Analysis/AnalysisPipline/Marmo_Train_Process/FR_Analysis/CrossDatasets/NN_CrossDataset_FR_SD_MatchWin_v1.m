%% ============================================================
% NN_CrossDataset_FR_SD_MatchWin_v1.m
% NN probe | pulse TRAIN data | CROSS-DATASET average of the firing-rate analysis with the SPREAD (SD) shown | v1
% (look at the result; nothing is saved. Standalone: reads the FR save files only. Same members / filters as NN_CrossDataset_FR_v1.)
%
% PURPOSE
%   The SEM / bootstrap bars of the earlier scripts say how well the MEAN curve is determined (they shrink with the number of
%   members and channels). This script shows how much the single members and single channels DIFFER:
%     thick bar   = mean +- SD over the members (member = pattern of a dataset; each member = mean over its channels)
%     thin light bar = mean +- SD over ALL channels pooled from all members of the group (each channel is one sample)
%     (the two bars sit slightly left / right of each point so that they do not overlap)
%     thin lines  = single members;  black line = mean over members
%   Figure 1 = normalised rate (rate / own peak of the channel), figure 2 = raw rate (spikes/s, baseline corrected).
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
minMembers    = 2;         % an x value is drawn only when at least this many members have it (SD needs 2)
showRaw       = true;      % also draw the raw (Hz) figure
showChannelSD = false;     % true = also draw the thin bar (SD over all channels pooled); false = only the thick bar (SD over members)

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

%% ================= MEAN AND SD PER GROUP =================
grpNames = {'sim','seq'};
G = struct('name',{},'idx',{},'xs',{},'S',{});
for g = 1:2
    idx = find([members.incl] & strcmp({members.group}, grpNames{g}));
    G(g).name = grpNames{g};  G(g).idx = idx;  G(g).xs = [];  G(g).S = [];
    if isempty(idx), continue; end
    xs = unique(round([members(idx).x], 6));
    Sg = sdGroup_(members, idx, xs, minMembers);
    G(g).xs = xs;  G(g).S = Sg;
    fprintf('\nGROUP %s: %d members, %d channels in total\n', [grpNames{g} ' (' ternary_(g==1,'Simultaneous','Sequential') ')'], numel(idx), sum([members(idx).nCh]));
    fprintf('  NORMALISED  x : %s\n', sprintf('%6g', xs));
    fprintf('        members n : %s\n', sprintf('%6d', Sg.nMem));
    fprintf('       channels n : %s\n', sprintf('%6d', Sg.nChan));
    fprintf('             mean : %s\n', sprintf('%6.2f', Sg.meanN));
    fprintf('    SD members    : %s\n', sprintf('%6.3f', Sg.sdMemN));
    fprintf('    SD channels   : %s\n', sprintf('%6.3f', Sg.sdChN));
    fprintf('    SEM members   : %s\n', sprintf('%6.3f', Sg.sdMemN ./ sqrt(Sg.nMem)));
    fprintf('  RAW (Hz)   mean : %s\n', sprintf('%6.0f', Sg.meanR));
    fprintf('    SD members    : %s\n', sprintf('%6.1f', Sg.sdMemR));
    fprintf('    SD channels   : %s\n', sprintf('%6.1f', Sg.sdChR));
    fprintf('  coefficient of variation (SD members / mean), mean over x: normalised %.2f   raw %.2f\n', ...
        mean(Sg.sdMemN ./ Sg.meanN, 'omitnan'), mean(Sg.sdMemR ./ Sg.meanR, 'omitnan'));
end

%% ================= PLOTS =================
% plotSD_(1, members, G, 'N', 'normalised rate (rate / own peak of the channel)', showChannelSD);
plotSD_(1, members, G, 'N', 'Normalised Rate', showChannelSD);
if showRaw
    plotSD_(2, members, G, 'R', 'rate (spikes/s, baseline corrected)', showChannelSD);
end

%% ================= LOCAL FUNCTIONS (must stay at the end; MATLAB R2016b or newer) =================
function Sg = sdGroup_(members, idx, xs, minMembers)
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
allN = cat(2, AN{:});  allR = cat(2, AR{:});          % all channels of all members: x by channels
Sg.nMem  = sum(isfinite(memN), 2)';
Sg.nChan = sum(isfinite(allN), 2)';
Sg.meanN = mean(memN, 2, 'omitnan')';   Sg.meanR = mean(memR, 2, 'omitnan')';
Sg.sdMemN = std(memN, 0, 2, 'omitnan')'; Sg.sdMemR = std(memR, 0, 2, 'omitnan')';
Sg.sdChN  = std(allN, 0, 2, 'omitnan')'; Sg.sdChR  = std(allR, 0, 2, 'omitnan')';
bad = Sg.nMem < minMembers;
for f = {'meanN','meanR','sdMemN','sdMemR','sdChN','sdChR'}
    Sg.(f{1})(bad) = NaN;
end
end

function plotSD_(figNo, members, G, which, ylab, showCh)
figure(figNo); clf; set(gcf, 'Color', 'w', 'Position', [60 80 1500 430], 'Name', ylab);
cols = lines(max(numel(members), 1));
c2 = [0 0.45 0.74; 0.85 0.33 0.10];
longName = {'Simultaneous', 'Sequential'};
% if showCh, barTxt = 'thick bar = SD over members, thin bar = SD over channels';
% else,      barTxt = 'bar = SD over members'; end
if showCh, barTxt = 'thick bar = SEM over datasets, thin bar = SEM over channels';
else,      barTxt = 'bar = SEM over datasets'; end
for g = 1:2
    subplot(1,3,g); hold on; box off;
    for k = G(g).idx
        m = members(k);
        ls = '-';  if ~isempty(strfind(lower(m.kind), 'b->a')), ls = '--'; end %#ok<STREMP>
        plot(m.x, mean(m.(['M' which]), 2, 'omitnan')', ls, 'Color', cols(k,:), 'LineWidth', 0.8, 'Marker', '.', 'MarkerSize', 9, ...
            'DisplayName', sprintf('%s (n=%d ch)', m.label, m.nCh));
    end
    if ~isempty(G(g).xs), drawSD_(G(g).xs, G(g).S, which, [0 0 0], 'mean over members', 0, showCh); end
    xlabel('Pulse Number'); ylabel(ylab);
    set(gca, 'XTick', 1:15);  xlim([0 15.6]);  yl_ = ylim;  ylim([0 yl_(2)]);   % axes start at 0
    title(sprintf('%s: %s', longName{g}, barTxt), 'Interpreter', 'none', 'FontSize', 8);
    legend('show', 'Location', 'best', 'Interpreter', 'none', 'FontSize', 7);
end
subplot(1,3,3); hold on; box off;
for g = 1:2
    if isempty(G(g).xs), continue; end
    drawSD_(G(g).xs, G(g).S, which, c2(g,:), longName{g}, 0, showCh);   % 0 = no sideways shift: both curves at their true pulse numbers
end
xlabel('Pulse Number'); ylabel(ylab); title(['mean; ' barTxt], 'FontSize', 8);
set(gca, 'XTick', 1:15);  xlim([0 15.6]);  yl_ = ylim;  ylim([0 yl_(2)]);   % axes start at 0
legend('show', 'Location', 'best');
end

function drawSD_(xs, S, which, col, nm, dx, showCh)
% bars (not shading): thick = SD over members (left of the point), thin light = SD over all channels (right of the point);
% dx shifts the whole group sideways so that sim and seq do not overlap in the combined panel
mu = S.(['mean' which]);  sdM = S.(['sdMem' which]);  sdC = S.(['sdCh' which]);
light = col + (1 - col) * 0.55;
if showCh
    errorbar(xs + dx, mu, sdC, 'LineStyle', 'none', 'Color', light, 'LineWidth', 1.0, 'CapSize', 4, 'HandleVisibility', 'off');
end
errorbar(xs + dx, mu, sdM, 'LineStyle', 'none', 'Color', col,   'LineWidth', 2.2, 'CapSize', 7, 'HandleVisibility', 'off');
plot(xs + dx, mu, '-o', 'Color', col, 'LineWidth', 1.6, 'MarkerFaceColor', col, 'MarkerSize', 5, 'DisplayName', nm);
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


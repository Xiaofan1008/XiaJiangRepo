%% ========================================================================
% LinAmp_Linearity_Save_Sep_PerChn_v2.m
% RAT linearity vs AMPLITUDE | STEP 4: LINEARITY (plot + SAVE) + PER-CHANNEL LI + PATTERN ERROR | Sep PerChn v2
% Layout: SEPARATE folders = one Single + one Sim + one Seq folder.
% Same analysis and figures as LinAmp_Linearity_Sep_PerChn_v2.m, then saves
%   <Save_Folder>/<Animal_ID>_LinAmp_<Seq (or Sim) folder name>_PerChn.mat
% v2: PerChn v1 + the spatial pattern error (PE) and its noise level.
%
% CONDITIONS
%   Sim : pair x amplitude (PTD 0)
%   Seq : stim ORDER x amplitude x PTD (both orders kept separate)
%   Bad trials: <folder name>_BadTrials_<BadTrial_Tag>.mat of the Single, Sim
%   and Seq folders are left out (missing file -> warning, all trials used).
%
% COUNTING (per trial, per channel, baseline-corrected = net count)
%   actual : analysis_win_ms from the FIRST pulse (Sim / Seq trials)
%   A      : analysis_win_ms after its own pulse (single trials of channel A)
%   B      : [max(0, start - PTD), end - PTD] after its own pulse, e.g. [0 15]
%            for PTD 5, [0 20] for Sim (single trials of channel B)
%   net = spikes in the window - baseline spikes scaled to the window length
%
% LINEARITY (over the channel range of that amplitude, Channel_Range_By_Amp)
%   ratio = sum of actual / sum of predicted (predicted = mean A + mean B)
%   LI    = (actual - predicted) / (actual + predicted)
%   95% CI by trial bootstrap (actual, A and B trials resampled), N_Boot.
%
% PER-CHANNEL LI (removes the weighting by each channel's response strength)
%   for every range channel with predicted net count >= Min_Pred_Per_Channel:
%     LI_ch = (max(actual,0) - pred) / (max(actual,0) + pred)    (-1 .. 1)
%   LIch_mean = mean over those channels (every channel counts once),
%   95% CI by the same trial bootstrap (channel set fixed); median also given.
%   The range-sum ratio / LI above are kept for comparison.
%
% PATTERN ERROR (is the SPATIAL pattern predictable, not only the total?)
%   PE = sum_ch |actual_ch - pred_ch| / sum_ch pred_ch   over ALL range channels
%   0 = every channel matches its prediction; supra- and sublinear channels
%   do not cancel. Weighted by response strength like the ratio.
%   Noise floor: even a perfectly linear response gives PE > 0 because the
%   channel means are noisy. Expected noise-only PE:
%     PE_noise = sum_ch sqrt(2/pi) * SE_ch / sum_ch pred_ch,
%     SE_ch = sqrt(var_act/nAct + var_A/nA + var_B/nB)   (per channel)
%   Read PE against PE_noise (PE_excess = PE - PE_noise). 95% CI by the
%   same trial bootstrap.
%
% FIGURES
%   1. actual vs predicted per channel (range channels), colour = amplitude,
%      one panel per condition group (Sim, Seq A->B, Seq B->A ...), unity line
%   2. linearity ratio vs amplitude (+ actual and predicted vs amplitude)
%   3. PSTH per amplitude: actual vs predicted (A + B shifted by PTD),
%      baseline-subtracted, mean per range channel; the Seq stitched part
%      (first pulse to PTD + Stitch_Blank_ms) is shaded - it is copied from
%      single A, so it is linear by construction there.
%
% SAVED FILE (struct LinAmp)
%   Meta    : animal, folders, spike files, exp files, Electrode_Type,
%             map position -> depth (um from tip), range table, windows,
%             BadTrial_Tag + bad trial IDs used, bootstrap, date, script
%   Single  : every single condition of the Single folder (stim ch x amp):
%             abs trial IDs, is_bad, SpikeTimes{trial, channel} (ms from the
%             trigger, Save_Window_ms, ALL channels)
%   Paired  : every Sim / Seq condition: the same raw spike times
%   Results : per condition with the current settings: per trial x channel
%             Net / Raw / Base counts (actual, A, B shifted), per-channel
%             means, range sums, ratio + 95% CI, LI + CI, PSTHs
%   Table   : one row per condition (animal, type, pair, amp, PTD, n, actual,
%             predicted, ratio, CI, LI, per-channel LI, pattern error + noise
%             level) for quick pooling
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

Animal_ID     = 'DX010';
Single_Folder = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Single1';
Sim_Folder    = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Sim1';
Seq_Folder    = '/Volumes/MACData/Data/Data_Xia/DX011/Xia_Exp1_Seq1_5ms';

Electrode_Type = 1;           % 0 single shank rigid | 1 single shank flex | 2 four-shank | 3 hybrid
FS_fallback    = 30000;
BadTrial_Tag   = 'Amps';      % bad-trial files <folder name>_BadTrials_<Tag>.mat

% ---- the channel range per amplitude (same table as the checks) ----
Channel_Range_By_Amp = {
  %  Amp(uA)   channels
     1,        [6,13:32];
     2,        [6,13:32];
     3,        [6,13:32];
     4,        [6,13:32];
     5,        [6,13:32];
};

Amps_To_Use = [];             % [] = every amplitude in the Sim / Seq folders
PTDs_To_Use = [];             % Seq PTDs (ms), [] = all

baseline_win_ms = [-50 -5];
analysis_win_ms = [0 20];

N_Boot    = 2000;             % trial bootstrap for the CI (0 = no bootstrap)
Min_Pred_Per_Channel = 0.1;   % per-channel LI only for channels with predicted net count >= this (spikes/trial)
Boot_Seed = 1;

% ---- PSTH ----
PSTH_Bin_ms     = 1;
PSTH_Range_ms   = [-20 60];
Stitch_Blank_ms = 1.5;        % Seq: shade first pulse .. PTD + this (stitched from single A)

% ---- saving ----
Save_Folder = '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Linearity_Amps';
Save_Name   = '';             % '' = <Animal_ID>_LinAmp_<Seq (or Sim) folder name>_PerChn.mat
Overwrite   = false;

% ---- figures ----
Plot_Scatter          = true;
Plot_Ratio            = true;
Plot_PSTH             = true;
Plot_LI_Channels      = true;
Plot_Pattern_Profiles = true;   % actual vs predicted per channel along the shank, one panel per amplitude   % per-channel LI vs channel (depth order), one panel per condition group
Max_Panels_Per_Figure = 6;
Figure_Window_Style   = 'docked';
Amp_Tol_uA            = 1e-3;

%% =========================== CHECK SETTINGS ===========================

assert(numel(baseline_win_ms) == 2 && diff(baseline_win_ms) > 0, 'baseline_win_ms must be [start end].');
assert(numel(analysis_win_ms) == 2 && diff(analysis_win_ms) > 0, 'analysis_win_ms must be [start end].');
assert(iscell(Channel_Range_By_Amp) && size(Channel_Range_By_Amp, 2) == 2, 'Channel_Range_By_Amp must be a cell with 2 columns: Amp, channels.');
assert(~isempty(Single_Folder), 'Single_Folder is needed for the prediction.');
assert(~isempty(Sim_Folder) || ~isempty(Seq_Folder), 'Set Sim_Folder and/or Seq_Folder.');
rangeAmps = cellfun(@double, Channel_Range_By_Amp(:, 1))';
tol = 1e-4;
Save_Window_ms = [min(-100, baseline_win_ms(1)), max(200, PSTH_Range_ms(2))];   % saved spike times per trial

%% =============================== LOAD =================================

DS = loadDataset_(Single_Folder, 'Single', Electrode_Type, FS_fallback);
assert(DS.sim_stim == 1, 'Single_Folder is not a single-pulse folder: %s', Single_Folder);
[DS.bad, DS.hasBadFile, DS.badFile] = savedBad_(DS, BadTrial_Tag);
PF = {};  PN = {};
if ~isempty(Sim_Folder), PF{end+1} = Sim_Folder; PN{end+1} = 'Sim'; end
if ~isempty(Seq_Folder), PF{end+1} = Seq_Folder; PN{end+1} = 'Seq'; end
DP = cell(1, numel(PF));
for s = 1:numel(PF)
    DP{s} = loadDataset_(PF{s}, PN{s}, Electrode_Type, FS_fallback);
    assert(DP{s}.sim_stim >= 2, '%s folder is not a paired folder (simultaneous_stim = %d).', PN{s}, DP{s}.sim_stim);
    [DP{s}.bad, DP{s}.hasBadFile, DP{s}.badFile] = savedBad_(DP{s}, BadTrial_Tag);
end
for D_ = [{DS}, DP]
    if ~D_{1}.hasBadFile
        warning('LAL:nobad', 'No %s_BadTrials_%s.mat in %s - all trials used.', D_{1}.base_name, BadTrial_Tag, D_{1}.folder);
    end
end
nMap = numel(DS.map);

%% ======================== CONDITIONS ==================================

P = struct('src', {}, 'type', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'trials', {});
for s = 1:numel(DP)
    d = DP{s};
    for si = 1:size(d.uniqueComb, 1)
        st = d.uniqueComb(si, d.uniqueComb(si, :) > 0);
        if numel(st) ~= 2, continue; end
        for ai = 1:numel(d.Amps)
            a = d.Amps(ai);
            if a == 0, continue; end
            if ~isempty(Amps_To_Use) && ~any(abs(Amps_To_Use - a) < Amp_Tol_uA), continue; end
            for pj = 1:numel(d.PTDs_ms)
                tr = find(d.combClass == si & d.ampIdx == ai & d.ptdIdx == pj);
                if isempty(tr), continue; end
                ptd = d.PTDs_ms(pj);
                if abs(ptd) < tol, ty = 'sim'; else, ty = 'seq'; end
                if strcmp(ty, 'seq') && ~isempty(PTDs_To_Use) && ~any(abs(PTDs_To_Use - ptd) < tol), continue; end
                P(end+1) = struct('src', s, 'type', ty, 'stim', double(st(:)'), 'amp', a, 'ptd', ptd, 'trials', tr(:)'); %#ok<SAGROW>
            end
        end
    end
end
assert(~isempty(P), 'No paired conditions left (check Amps_To_Use / PTDs_To_Use).');
missingRange = unique([P(~arrayfun(@(p) any(abs(rangeAmps - p.amp) < Amp_Tol_uA), P)).amp]);
if ~isempty(missingRange)
    error('No row in Channel_Range_By_Amp for %s uA. Add them, or leave them out with Amps_To_Use.', mat2str(missingRange));
end
[~, o] = sortrows([double(strcmp({P.type}, 'seq'))', arrayfun(@(p) p.stim(1), P)', [P.ptd]', [P.amp]']);
P = P(o);
nC = numel(P);
grpKey = arrayfun(@(p) sprintf('%d|%s|%g', p.src, mat2str(p.stim), p.ptd), P, 'UniformOutput', false);
[~, gFirst, gOf] = unique(grpKey, 'stable');  gOf = gOf(:)';

%% ======================== RAW TRIAL DATA ==============================
% every single condition of the Single folder + every paired condition:
% spike times per trial x channel (relative to the trigger) and counts

Single = struct('stim', {}, 'amp', {}, 'abs_trials', {}, 'is_bad', {}, 'SpikeTimes', {});
for si = 1:size(DS.uniqueComb, 1)
    st = DS.uniqueComb(si, DS.uniqueComb(si, :) > 0);
    if numel(st) ~= 1, continue; end
    for ai = 1:numel(DS.Amps)
        if DS.Amps(ai) == 0, continue; end
        ids = find(DS.combClass == si & DS.ampIdx == ai);
        if isempty(ids), continue; end
        Single(end+1) = struct('stim', st, 'amp', DS.Amps(ai), 'abs_trials', ids(:)', ...
            'is_bad', ismember(ids(:)', DS.bad), 'SpikeTimes', {spikeCell_(DS, ids, nMap, Save_Window_ms)}); %#ok<SAGROW>
    end
end
Paired = struct('type', {}, 'folder', {}, 'stim', {}, 'amp', {}, 'ptd', {}, 'abs_trials', {}, 'is_bad', {}, 'SpikeTimes', {});
for c = 1:nC
    d = DP{P(c).src};  ids = P(c).trials(:);
    Paired(c) = struct('type', P(c).type, 'folder', d.folder, 'stim', P(c).stim, 'amp', P(c).amp, 'ptd', P(c).ptd, ...
        'abs_trials', ids', 'is_bad', ismember(ids', d.bad), 'SpikeTimes', {spikeCell_(d, ids, nMap, Save_Window_ms)});
end

%% ======================== LINEARITY PER CONDITION =====================

rng(Boot_Seed);
edgesP = PSTH_Range_ms(1):PSTH_Bin_ms:PSTH_Range_ms(2);
ctrP = edgesP(1:end-1) + PSTH_Bin_ms/2;
R = struct([]);
for c = 1:nC
    d = DP{P(c).src};
    k = find(abs(rangeAmps - P(c).amp) < Amp_Tol_uA, 1);
    rg = unique(double(Channel_Range_By_Amp{k, 2}(:)'));  rg = rg(rg >= 1 & rg <= nMap);
    A = P(c).stim(1);  B = P(c).stim(end);
    winB = [max(0, analysis_win_ms(1) - P(c).ptd), analysis_win_ms(2) - P(c).ptd];
    idsAct = P(c).trials(~ismember(P(c).trials, d.bad));
    idsA = singleIds_(DS, A, P(c).amp, Amp_Tol_uA);
    idsB = singleIds_(DS, B, P(c).amp, Amp_Tol_uA);

    [netAct, rawAct, basAct] = netMat_(d,  idsAct, 1:nMap, baseline_win_ms, analysis_win_ms);
    [netA,   rawA,   basA]   = netMat_(DS, idsA,   1:nMap, baseline_win_ms, analysis_win_ms);
    [netB,   rawB,   basB]   = netMat_(DS, idsB,   1:nMap, baseline_win_ms, winB);

    r = struct();
    r.type = P(c).type;  r.stim = P(c).stim;  r.A = A;  r.B = B;  r.amp = P(c).amp;  r.ptd = P(c).ptd;
    r.range = rg;  r.win_actual = analysis_win_ms;  r.win_A = analysis_win_ms;  r.win_B = winB;  r.baseline_win = baseline_win_ms;
    r.trials_actual = idsAct(:)';  r.trials_A = idsA(:)';  r.trials_B = idsB(:)';
    r.nAct = numel(idsAct);  r.nA = numel(idsA);  r.nB = numel(idsB);
    r.NetAct = netAct;  r.RawAct = rawAct;  r.BaseAct = basAct;
    r.NetA = netA;      r.RawA = rawA;      r.BaseA = basA;
    r.NetB = netB;      r.RawB = rawB;      r.BaseB = basB;
    r.act_ch  = mean(netAct, 1);  r.predA_ch = mean(netA, 1);  r.predB_ch = mean(netB, 1);
    r.pred_ch = r.predA_ch + r.predB_ch;
    tA = sum(netAct(:, rg), 2);  tPa = sum(netA(:, rg), 2);  tPb = sum(netB(:, rg), 2);
    r.act_sum = mean(tA);  r.predA_sum = mean(tPa);  r.predB_sum = mean(tPb);  r.pred_sum = r.predA_sum + r.predB_sum;
    r.act_mean = r.act_sum / numel(rg);  r.pred_mean = r.pred_sum / numel(rg);
    r.ratio = r.act_sum / r.pred_sum;
    r.LI = (r.act_sum - r.pred_sum) / (r.act_sum + r.pred_sum);
    r.act_se = std(tA) / sqrt(max(1, numel(tA)));
    r.pred_se = sqrt(var(tPa) / max(1, numel(tPa)) + var(tPb) / max(1, numel(tPb)));
    r.ratio_CI = [NaN NaN];  r.act_CI = [NaN NaN];  r.pred_CI = [NaN NaN];  r.LI_CI = [NaN NaN];
    if N_Boot > 0 && ~isempty(tA) && ~isempty(tPa) && ~isempty(tPb)
        bA  = mean(tA(randi(numel(tA), numel(tA), N_Boot)), 1);
        bPa = mean(tPa(randi(numel(tPa), numel(tPa), N_Boot)), 1);
        bPb = mean(tPb(randi(numel(tPb), numel(tPb), N_Boot)), 1);
        bP = bPa + bPb;
        r.ratio_CI = prc_(bA ./ bP, [2.5 97.5]);
        r.LI_CI    = prc_((bA - bP) ./ (bA + bP), [2.5 97.5]);
        r.act_CI   = prc_(bA, [2.5 97.5]);
        r.pred_CI  = prc_(bP, [2.5 97.5]);
    end
    % PSTH (spikes/s per channel, mean over the range; B shifted by PTD)
    r.psth_edges = edgesP;
    r.psth_act = psth_(d,  idsAct, rg, edgesP, 0);
    r.psth_A   = psth_(DS, idsA,   rg, edgesP, 0);
    r.psth_B   = psth_(DS, idsB,   rg, edgesP, P(c).ptd);
    r.base_rate_act = mean(basAct(:, rg), 'all') / diff(baseline_win_ms) * 1000;
    r.base_rate_A   = mean(basA(:, rg), 'all') / diff(baseline_win_ms) * 1000;
    r.base_rate_B   = mean(basB(:, rg), 'all') / diff(baseline_win_ms) * 1000;
    r.psth_act_bs  = r.psth_act - r.base_rate_act;
    r.psth_pred_bs = (r.psth_A - r.base_rate_A) + (r.psth_B - r.base_rate_B);
    r.stitched_ms = [];
    if strcmp(P(c).type, 'seq'), r.stitched_ms = [0, P(c).ptd + Stitch_Blank_ms]; end
    % ---- per-channel LI ----
    useCh = rg(r.pred_ch(rg) >= Min_Pred_Per_Channel);
    r.LI_channels = useCh;  r.nChLI = numel(useCh);
    r.LI_ch = nan(1, nMap);
    if ~isempty(useCh)
        aC = max(r.act_ch(useCh), 0);  pC = r.pred_ch(useCh);
        r.LI_ch(useCh) = (aC - pC) ./ (aC + pC);
    end
    r.LIch_mean = mean(r.LI_ch(useCh), 'omitnan');
    r.LIch_median = median(r.LI_ch(useCh), 'omitnan');
    if isempty(useCh), r.LIch_mean = NaN; r.LIch_median = NaN; end
    r.LIch_CI = [NaN NaN];
    if N_Boot > 0 && ~isempty(useCh) && ~isempty(tA) && ~isempty(tPa) && ~isempty(tPb)
        bL = nan(1, N_Boot);
        nAt = size(netAct, 1);  nAa = size(netA, 1);  nBb = size(netB, 1);
        XA = netAct(:, useCh);  XPa = netA(:, useCh);  XPb = netB(:, useCh);
        for bb = 1:N_Boot
            aC = max(mean(XA(randi(nAt, nAt, 1), :), 1), 0);
            pC = mean(XPa(randi(nAa, nAa, 1), :), 1) + mean(XPb(randi(nBb, nBb, 1), :), 1);
            L = (aC - pC) ./ (aC + pC);  L(~isfinite(L)) = NaN;
            bL(bb) = mean(L, 'omitnan');
        end
        r.LIch_CI = prc_(bL, [2.5 97.5]);
    end
    % ---- pattern error ----
    dch = r.act_ch(rg) - r.pred_ch(rg);
    r.PE = sum(abs(dch)) / r.pred_sum;
    seCh = sqrt(var(netAct(:, rg), 0, 1) / max(1, size(netAct, 1)) + var(netA(:, rg), 0, 1) / max(1, size(netA, 1)) + ...
        var(netB(:, rg), 0, 1) / max(1, size(netB, 1)));
    r.PE_noise = sum(sqrt(2/pi) * seCh) / r.pred_sum;
    r.PE_excess = r.PE - r.PE_noise;
    r.PE_CI = [NaN NaN];
    if N_Boot > 0 && ~isempty(tA) && ~isempty(tPa) && ~isempty(tPb)
        bE = nan(1, N_Boot);
        nAt = size(netAct, 1);  nAa = size(netA, 1);  nBb = size(netB, 1);
        XA = netAct(:, rg);  XPa = netA(:, rg);  XPb = netB(:, rg);
        for bb = 1:N_Boot
            aC = mean(XA(randi(nAt, nAt, 1), :), 1);
            pC = mean(XPa(randi(nAa, nAa, 1), :), 1) + mean(XPb(randi(nBb, nBb, 1), :), 1);
            bE(bb) = sum(abs(aC - pC)) / sum(pC);
        end
        r.PE_CI = prc_(bE, [2.5 97.5]);
    end
    if isempty(R), R = r; else, R(c) = r; end %#ok<SAGROW>
end

%% =============================== PRINT ================================

fprintf('\n============================================================\n');
fprintf('LINEARITY vs AMPLITUDE - SAVE (Sep PerChn v2) | %s\n', Animal_ID);
fprintf('============================================================\n');
fprintf('Single : %s | bad trials: %s\n', DS.folder, ternary_(DS.hasBadFile, sprintf('%d', numel(DS.bad)), 'NO FILE'));
for s = 1:numel(DP)
    fprintf('%-6s : %s | bad trials: %s\n', PN{s}, DP{s}.folder, ternary_(DP{s}.hasBadFile, sprintf('%d', numel(DP{s}.bad)), 'NO FILE'));
end
fprintf('Actual and A: %s ms | B: [max(0, start - PTD), end - PTD] | baseline %s ms | bootstrap %d\n', ...
    mat2str(analysis_win_ms), mat2str(baseline_win_ms), N_Boot);
fprintf('\n%-24s %5s %4s %4s | %8s %8s %8s | %6s %-15s | %6s || %4s %7s %-17s %7s\n', 'condition', 'range', 'nAct', 'nA', 'actual', 'pred A', 'pred B', ...
    'ratio', '95% CI', 'LI', 'nCh', 'LIch', '95% CI', 'median');
for c = 1:nC
    r = R(c);
    fprintf('%-24s %5d %4d %2d/%-2d| %8.3f %8.3f %8.3f | %6.2f %-15s | %6.2f || %4d %7.3f %-17s %7.3f\n', condLbl_(P(c)), numel(r.range), r.nAct, r.nA, r.nB, ...
        r.act_sum, r.predA_sum, r.predB_sum, r.ratio, sprintf('[%.2f %.2f]', r.ratio_CI), r.LI, ...
        r.nChLI, r.LIch_mean, sprintf('[%.3f %.3f]', r.LIch_CI), r.LIch_median);
end
fprintf('(actual / pred = net spikes per trial summed over the range channels; ratio = actual / (pred A + pred B))\n');
fprintf('(LIch = mean per-channel LI over the nCh range channels with predicted >= %g spikes/trial; every channel counts once)\n', Min_Pred_Per_Channel);
fprintf('\nPATTERN ERROR  PE = sum|actual - pred| / sum pred over the range channels (0 = every channel predicted)\n');
fprintf('%-24s | %6s %-15s | %8s | %9s\n', 'condition', 'PE', '95% CI', 'noise PE', 'PE excess');
for c = 1:nC
    r = R(c);
    fprintf('%-24s | %6.2f %-15s | %8.2f | %9.2f\n', condLbl_(P(c)), r.PE, sprintf('[%.2f %.2f]', r.PE_CI), r.PE_noise, r.PE_excess);
end
fprintf('(noise PE = PE expected from trial noise alone if the response were exactly linear; PE excess = PE - noise PE)\n');

%% ============================== FIGURES ===============================

set(0, 'DefaultFigureWindowStyle', Figure_Window_Style);
allAmps = unique([P.amp]);
ampCol = parula(max(numel(allAmps), 2) + 1);  ampCol = ampCol(1:numel(allAmps), :);
grpCol = [0.85 0.2 0.2; 0.45 0.2 0.75; 0.9 0.5 0.0; 0 0.55 0.55; 0.4 0.4 0.4];
nG = numel(gFirst);
gName = cell(1, nG);
for gi = 1:nG
    p0 = P(gFirst(gi));
    gName{gi} = sprintf('%s %s%s', ternary_(strcmp(p0.type, 'sim'), 'Sim', 'Seq'), stimTxt_(p0), ternary_(strcmp(p0.type, 'seq'), sprintf(' PTD %g', p0.ptd), ''));
end

if Plot_Scatter
    fig = figure('Color', 'w', 'Name', 'Actual vs predicted', 'NumberTitle', 'off');
    nCol = min(nG, 3);  tl = tiledlayout(fig, ceil(nG / nCol), nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
    for gi = 1:nG
        ax = nexttile(tl);  hold(ax, 'on');
        cs = find(gOf == gi);  h = gobjects(0);  lb = {};  allv = 0;
        for c = cs
            ia = find(abs(allAmps - P(c).amp) < Amp_Tol_uA, 1);
            x = R(c).pred_ch(R(c).range);  y = R(c).act_ch(R(c).range);
            inU = ismember(R(c).range, R(c).LI_channels);
            h(end+1) = scatter(ax, x(inU), y(inU), 36, ampCol(ia, :), 'filled', 'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.8); %#ok<SAGROW>
            if any(~inU), scatter(ax, x(~inU), y(~inU), 30, ampCol(ia, :), 'LineWidth', 1); end
            lb{end+1} = sprintf('%g uA (ratio %.2f, LIch %.2f)', P(c).amp, R(c).ratio, R(c).LIch_mean); %#ok<SAGROW>
            allv = [allv, x, y]; %#ok<AGROW>
        end
        lim = [min(allv) max(allv)];  lim = lim + [-0.05 0.05] * max(diff(lim), eps);
        plot(ax, lim, lim, 'k--', 'LineWidth', 1);
        xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
        xlabel(ax, 'predicted net count per channel (A + B)');  ylabel(ax, 'actual net count per channel');
        title(ax, gName{gi}, 'Interpreter', 'none');
        legend(ax, h, lb, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
        grid(ax, 'on');  ax.GridAlpha = 0.12;
    end
    title(tl, sprintf('%s | actual vs predicted per channel in the range | window %s ms | dashed = linear | open = predicted < %g (not in LIch)', Animal_ID, mat2str(analysis_win_ms), Min_Pred_Per_Channel), ...
        'Interpreter', 'none', 'FontSize', 9);
end

if Plot_Ratio
    fig = figure('Color', 'w', 'Name', 'Linearity vs amplitude', 'NumberTitle', 'off');
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax1 = nexttile(tl);  hold(ax1, 'on');  ax4 = nexttile(tl);  hold(ax4, 'on');
    ax3 = nexttile(tl);  hold(ax3, 'on');  ax2 = nexttile(tl);  hold(ax2, 'on');
    h1 = gobjects(0);  l1 = {};  h2 = gobjects(0);  l2 = {};  h3 = gobjects(0);  l3 = {};  h4 = gobjects(0);  l4 = {};
    for gi = 1:nG
        cs = find(gOf == gi);  [~, o2] = sort([P(cs).amp]);  cs = cs(o2);
        col = grpCol(mod(gi-1, size(grpCol, 1)) + 1, :);
        xa = [P(cs).amp];  rr = [R(cs).ratio];  ci = reshape([R(cs).ratio_CI], 2, []);
        h1(end+1) = errorbar(ax1, xa, rr, rr - ci(1, :), ci(2, :) - rr, '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.8, 'CapSize', 5); %#ok<SAGROW>
        l1{end+1} = gName{gi}; %#ok<SAGROW>
        aa = [R(cs).act_sum];  ac = reshape([R(cs).act_CI], 2, []);
        pp = [R(cs).pred_sum]; pc = reshape([R(cs).pred_CI], 2, []);
        h2(end+1) = errorbar(ax2, xa, aa, aa - ac(1, :), ac(2, :) - aa, '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.8, 'CapSize', 5); %#ok<SAGROW>
        h2(end+1) = errorbar(ax2, xa, pp, pp - pc(1, :), pc(2, :) - pp, ':s', 'Color', 0.55 * col, 'MarkerFaceColor', 0.55 * col, 'LineWidth', 1.6, 'CapSize', 5); %#ok<SAGROW>
        l2 = [l2, {[gName{gi} ' actual'], [gName{gi} ' predicted']}]; %#ok<AGROW>
        lm = [R(cs).LIch_mean];  lc = reshape([R(cs).LIch_CI], 2, []);
        h3(end+1) = errorbar(ax3, xa, lm, lm - lc(1, :), lc(2, :) - lm, '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.8, 'CapSize', 5); %#ok<SAGROW>
        h3(end+1) = plot(ax3, xa, [R(cs).LI], ':s', 'Color', 0.55 * col, 'LineWidth', 1.3); %#ok<SAGROW>
        l3 = [l3, {[gName{gi} ' per-channel LI (mean)'], [gName{gi} ' range-sum LI']}]; %#ok<AGROW>
        for q = 1:numel(cs)
            text(ax3, xa(q), lm(q), sprintf('  %d ch', R(cs(q)).nChLI), 'FontSize', 7, 'Color', col, 'VerticalAlignment', 'bottom');
        end
        pe = [R(cs).PE];  pci = reshape([R(cs).PE_CI], 2, []);
        h4(end+1) = errorbar(ax4, xa, pe, pe - pci(1, :), pci(2, :) - pe, '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.8, 'CapSize', 5); %#ok<SAGROW>
        h4(end+1) = plot(ax4, xa, [R(cs).PE_noise], '--', 'Color', 0.55 * col, 'LineWidth', 1.3); %#ok<SAGROW>
        l4 = [l4, {[gName{gi} ' pattern error'], [gName{gi} ' noise level']}]; %#ok<AGROW>
    end
    yline(ax4, 0, '-', 'Color', [0.3 0.3 0.3]);
    set(ax4, 'XTick', allAmps);  xlim(ax4, [min(allAmps) - 0.5, max(allAmps) + 0.5]);
    xlabel(ax4, 'amplitude (uA)');  ylabel(ax4, 'pattern error  \Sigma|actual - pred| / \Sigma pred');
    title(ax4, 'Pattern error vs amplitude (0 = every channel predicted; dashed = noise level)', 'FontSize', 9);
    legend(ax4, h4, l4, 'Location', 'best', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'none');
    grid(ax4, 'on');  ax4.GridAlpha = 0.12;
    yline(ax3, 0, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
    set(ax3, 'XTick', allAmps);  xlim(ax3, [min(allAmps) - 0.5, max(allAmps) + 0.5]);
    xlabel(ax3, 'amplitude (uA)');  ylabel(ax3, 'linearity index LI ( >0 supra, <0 sub )');
    title(ax3, sprintf('Per-channel LI, mean over channels with pred >= %g (95%% CI)', Min_Pred_Per_Channel), 'FontSize', 9);
    legend(ax3, h3, l3, 'Location', 'best', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'none');
    grid(ax3, 'on');  ax3.GridAlpha = 0.12;
    yline(ax1, 1, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
    set(ax1, 'XTick', allAmps);  xlim(ax1, [min(allAmps) - 0.5, max(allAmps) + 0.5]);
    xlabel(ax1, 'amplitude (uA)');  ylabel(ax1, 'linearity ratio (actual / predicted)');
    title(ax1, 'Linearity ratio vs amplitude (95% bootstrap CI; 1 = linear)', 'FontSize', 9);
    legend(ax1, h1, l1, 'Location', 'best', 'Box', 'off', 'FontSize', 8, 'Interpreter', 'none');
    grid(ax1, 'on');  ax1.GridAlpha = 0.12;
    yline(ax2, 0, ':', 'Color', [0.5 0.5 0.5]);
    set(ax2, 'XTick', allAmps);  xlim(ax2, [min(allAmps) - 0.5, max(allAmps) + 0.5]);
    xlabel(ax2, 'amplitude (uA)');  ylabel(ax2, 'net spikes / trial (sum over the range)');
    title(ax2, 'Actual (solid) and predicted A + B (dotted) vs amplitude', 'FontSize', 9);
    legend(ax2, h2, l2, 'Location', 'northwest', 'Box', 'off', 'FontSize', 8, 'Interpreter', 'none');
    grid(ax2, 'on');  ax2.GridAlpha = 0.12;
    title(tl, sprintf('%s | window %s ms from the first pulse | bad trials: _BadTrials_%s', Animal_ID, mat2str(analysis_win_ms), BadTrial_Tag), ...
        'Interpreter', 'none', 'FontSize', 9);
end

if Plot_LI_Channels
    fig = figure('Color', 'w', 'Name', 'Per-channel LI', 'NumberTitle', 'off');
    nCol = min(nG, 3);  tl = tiledlayout(fig, ceil(nG / nCol), nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
    for gi = 1:nG
        ax = nexttile(tl);  hold(ax, 'on');
        cs = find(gOf == gi);  [~, o2] = sort([P(cs).amp]);  cs = cs(o2);
        chAll = unique([R(cs).range]);
        if Electrode_Type == 0 || Electrode_Type == 1, chOrd = sort(chAll, 'descend'); else, chOrd = sort(chAll); end
        h = gobjects(0);  lb = {};
        for c = cs
            ia = find(abs(allAmps - P(c).amp) < Amp_Tol_uA, 1);
            y = R(c).LI_ch(chOrd);
            h(end+1) = plot(ax, 1:numel(chOrd), y, '-o', 'Color', ampCol(ia, :), 'MarkerFaceColor', ampCol(ia, :), 'LineWidth', 1.2, 'MarkerSize', 5); %#ok<SAGROW>
            lb{end+1} = sprintf('%g uA (mean %.2f, %d ch)', P(c).amp, R(c).LIch_mean, R(c).nChLI); %#ok<SAGROW>
        end
        yline(ax, 0, '-', 'Color', [0.3 0.3 0.3]);
        set(ax, 'XTick', 1:numel(chOrd), 'XTickLabel', arrayfun(@num2str, chOrd, 'UniformOutput', false), 'FontSize', 7);
        xlim(ax, [0.5 numel(chOrd) + 0.5]);  ylim(ax, [-1.05 1.05]);
        xlabel(ax, ternary_(Electrode_Type <= 1, 'channel (superficial -> deep)', 'channel'));  ylabel(ax, 'LI per channel');
        title(ax, gName{gi}, 'Interpreter', 'none');
        legend(ax, h, lb, 'Location', 'best', 'Box', 'off', 'FontSize', 7);
        grid(ax, 'on');  ax.GridAlpha = 0.12;
    end
    title(tl, sprintf('%s | per-channel LI (gaps = predicted < %g, not used)', Animal_ID, Min_Pred_Per_Channel), 'Interpreter', 'none', 'FontSize', 9);
end

if Plot_Pattern_Profiles
    for gi = 1:nG
        cs = find(gOf == gi);  [~, o2] = sort([P(cs).amp]);  cs = cs(o2);
        col = grpCol(mod(gi-1, size(grpCol, 1)) + 1, :);
        nPages = ceil(numel(cs) / Max_Panels_Per_Figure);
        for pg = 1:nPages
            cIdx = cs((pg-1)*Max_Panels_Per_Figure + 1 : min(pg*Max_Panels_Per_Figure, numel(cs)));
            pgTxt = '';  if nPages > 1, pgTxt = sprintf(' (%d/%d)', pg, nPages); end
            fig = figure('Color', 'w', 'Name', ['Pattern | ' gName{gi} pgTxt], 'NumberTitle', 'off');
            nCol = ceil(sqrt(numel(cIdx)));
            tl = tiledlayout(fig, ceil(numel(cIdx) / nCol), nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
            for c = cIdx
                ax = nexttile(tl);  hold(ax, 'on');
                r = R(c);
                if Electrode_Type == 0 || Electrode_Type == 1, chOrd = sort(r.range, 'descend'); else, chOrd = sort(r.range); end
                xx = 1:numel(chOrd);
                ha = plot(ax, xx, r.act_ch(chOrd), '-o', 'Color', col, 'MarkerFaceColor', col, 'LineWidth', 1.6, 'MarkerSize', 5);
                hp = plot(ax, xx, r.pred_ch(chOrd), '--s', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.3, 'MarkerSize', 5);
                hA = plot(ax, xx, r.predA_ch(chOrd), ':', 'Color', [0 0.45 0.85], 'LineWidth', 1);
                hB = plot(ax, xx, r.predB_ch(chOrd), ':', 'Color', [0 0.6 0.3], 'LineWidth', 1);
                yline(ax, 0, '-', 'Color', [0.6 0.6 0.6]);
                for sc = [r.A r.B]
                    k2 = find(chOrd == sc, 1);
                    if ~isempty(k2), xline(ax, k2, '-', 'Color', [0.85 0.3 0.3], 'LineWidth', 1); end
                end
                set(ax, 'XTick', xx, 'XTickLabel', arrayfun(@num2str, chOrd, 'UniformOutput', false), 'FontSize', 7);
                xlim(ax, [0.5 numel(chOrd) + 0.5]);
                title(ax, sprintf('%g uA | PE %.2f (noise %.2f) | ratio %.2f', r.amp, r.PE, r.PE_noise, r.ratio), 'FontSize', 9);
                xlabel(ax, ternary_(Electrode_Type <= 1, 'channel (superficial -> deep)', 'channel'));
                ylabel(ax, 'net spikes / trial per channel');
                if c == cIdx(1)
                    legend(ax, [ha hp hA hB], {'actual', 'predicted A + B', sprintf('A = Ch%d', r.A), sprintf('B = Ch%d', r.B)}, ...
                        'Location', 'best', 'Box', 'off', 'FontSize', 7);
                end
                grid(ax, 'on');  ax.GridAlpha = 0.12;
            end
            title(tl, sprintf('%s | %s | actual vs predicted along the shank (red lines = stim channels)', Animal_ID, gName{gi}), ...
                'Interpreter', 'none', 'FontSize', 9);
        end
    end
end

if Plot_PSTH
    for gi = 1:nG
        cs = find(gOf == gi);  [~, o2] = sort([P(cs).amp]);  cs = cs(o2);
        col = grpCol(mod(gi-1, size(grpCol, 1)) + 1, :);
        nPages = ceil(numel(cs) / Max_Panels_Per_Figure);
        for pg = 1:nPages
            cIdx = cs((pg-1)*Max_Panels_Per_Figure + 1 : min(pg*Max_Panels_Per_Figure, numel(cs)));
            pgTxt = '';  if nPages > 1, pgTxt = sprintf(' (%d/%d)', pg, nPages); end
            fig = figure('Color', 'w', 'Name', ['PSTH | ' gName{gi} pgTxt], 'NumberTitle', 'off');
            nCol = ceil(sqrt(numel(cIdx)));
            tl = tiledlayout(fig, ceil(numel(cIdx) / nCol), nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
            for c = cIdx
                ax = nexttile(tl);  hold(ax, 'on');
                r = R(c);
                yy = [r.psth_act_bs(:); r.psth_pred_bs(:)];  yl = [min([yy; 0]) max([yy; 1])];  yl = yl + [-0.05 0.08] * diff(yl);
                if ~isempty(r.stitched_ms)
                    patch(ax, r.stitched_ms([1 2 2 1]), yl([1 1 2 2]), [0.85 0.85 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
                end
                patch(ax, analysis_win_ms([1 2 2 1]), yl([1 1 2 2]), [1 0.9 0.4], 'EdgeColor', 'none', 'FaceAlpha', 0.18);
                for tp = unique([0 r.ptd]), plot(ax, [tp tp], yl, '-', 'Color', [0.85 0.3 0.3]); end
                hA = plot(ax, ctrP, r.psth_act_bs, '-', 'Color', col, 'LineWidth', 1.8);
                hP = plot(ax, ctrP, r.psth_pred_bs, '--', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.4);
                ha = plot(ax, ctrP, r.psth_A - r.base_rate_A, ':', 'Color', [0 0.45 0.85], 'LineWidth', 1);
                hb = plot(ax, ctrP, r.psth_B - r.base_rate_B, ':', 'Color', [0 0.6 0.3], 'LineWidth', 1);
                xlim(ax, PSTH_Range_ms);  ylim(ax, yl);
                title(ax, sprintf('%g uA | ratio %.2f [%.2f %.2f] | n %d / %d / %d', r.amp, r.ratio, r.ratio_CI, r.nAct, r.nA, r.nB), 'FontSize', 9);
                xlabel(ax, 'ms from the first pulse');  ylabel(ax, 'spikes/s per channel (baseline-subtracted)');
                if c == cIdx(1)
                    legend(ax, [hA hP ha hb], {'actual', 'predicted A + B', sprintf('A = Ch%d', r.A), sprintf('B = Ch%d (shifted %g ms)', r.B, r.ptd)}, ...
                        'Location', 'northeast', 'Box', 'off', 'FontSize', 7);
                end
                grid(ax, 'on');  ax.GridAlpha = 0.12;
            end
            title(tl, sprintf('%s | %s | PSTH %g ms bins, mean over the range channels | yellow = analysis window%s', Animal_ID, gName{gi}, PSTH_Bin_ms, ...
                ternary_(strcmp(P(cIdx(1)).type, 'seq'), ', grey = stitched from single A (linear by construction)', '')), 'Interpreter', 'none', 'FontSize', 9);
        end
    end
end
%% ================================ SAVE ================================

if isempty(Save_Name)
    refFolder = ternary_(~isempty(Seq_Folder), Seq_Folder, Sim_Folder);
    [~, refName] = fileparts(regexprep(refFolder, '[\\/]+$', ''));
    Save_Name = sprintf('%s_LinAmp_%s_PerChn.mat', Animal_ID, refName);
end
if ~isfolder(Save_Folder), mkdir(Save_Folder); end
save_path = fullfile(Save_Folder, Save_Name);
if isfile(save_path) && ~Overwrite
    error('%s already exists. Set Overwrite = true to replace it, or change Save_Name.', save_path);
end

Meta = struct();
Meta.animal = Animal_ID;
Meta.single_folder = Single_Folder;  Meta.sim_folder = Sim_Folder;  Meta.seq_folder = Seq_Folder;
Meta.spike_files = [{DS.spike_file}, cellfun(@(d) d.spike_file, DP, 'UniformOutput', false)];
Meta.spike_var = cellfun(@spikeVar_, Meta.spike_files, 'UniformOutput', false);
Meta.exp_files = [{DS.exp_file}, cellfun(@(d) d.exp_file, DP, 'UniformOutput', false)];
Meta.folder_types = [{'Single'}, PN];
Meta.Electrode_Type = Electrode_Type;
Meta.n_map_channels = nMap;
Meta.map_depth_um = nan(1, nMap);
for c = 1:nMap
    try, [~, Meta.map_depth_um(c)] = ChnMap2Coord(c, Electrode_Type); catch, end
end
Meta.channel_range_by_amp = Channel_Range_By_Amp;
Meta.baseline_win_ms = baseline_win_ms;
Meta.analysis_win_ms = analysis_win_ms;
Meta.B_window_rule = '[max(0, start - PTD), end - PTD] after the B pulse';
Meta.save_window_ms = Save_Window_ms;
Meta.psth_bin_ms = PSTH_Bin_ms;  Meta.psth_range_ms = PSTH_Range_ms;  Meta.stitch_blank_ms = Stitch_Blank_ms;
Meta.badtrial_tag = BadTrial_Tag;
Meta.bad_files = [{DS.badFile}, cellfun(@(d) d.badFile, DP, 'UniformOutput', false)];
Meta.bad_file_found = [DS.hasBadFile, cellfun(@(d) d.hasBadFile, DP)];
Meta.bad_trials = [{DS.bad(:)'}, cellfun(@(d) d.bad(:)', DP, 'UniformOutput', false)];
Meta.n_boot = N_Boot;  Meta.boot_seed = Boot_Seed;
Meta.script = 'LinAmp_Linearity_Save_Sep_PerChn_v2';
Meta.PE_rule = 'PE = sum|act_ch - pred_ch| / sum pred_ch over range channels; PE_noise = sum sqrt(2/pi)*SE_ch / sum pred_ch, SE_ch = sqrt(var_act/nAct + var_A/nA + var_B/nB)';
Meta.min_pred_per_channel = Min_Pred_Per_Channel;
Meta.LI_channel_rule = 'per channel LI = (max(act,0) - pred) / (max(act,0) + pred) over range channels with pred >= Min_Pred_Per_Channel; mean over those channels';
Meta.saved_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

Table = table(repmat({Animal_ID}, nC, 1), {P.type}', arrayfun(@(p) p.stim(1), P)', arrayfun(@(p) p.stim(end), P)', ...
    [P.amp]', [P.ptd]', [R.nAct]', [R.nA]', [R.nB]', arrayfun(@(r) numel(r.range), R)', ...
    [R.act_sum]', [R.predA_sum]', [R.predB_sum]', [R.pred_sum]', [R.ratio]', ...
    reshape([R.ratio_CI], 2, [])', [R.LI]', reshape([R.LI_CI], 2, [])', ...
    [R.nChLI]', [R.LIch_mean]', reshape([R.LIch_CI], 2, [])', [R.LIch_median]', ...
    [R.PE]', reshape([R.PE_CI], 2, [])', [R.PE_noise]', [R.PE_excess]', ...
    'VariableNames', {'Animal', 'Type', 'ChA', 'ChB', 'Amp_uA', 'PTD_ms', 'nAct', 'nA', 'nB', 'nRangeCh', ...
    'Actual', 'PredA', 'PredB', 'Pred', 'Ratio', 'Ratio_CI', 'LI', 'LI_CI', 'nChLI', 'LIch_mean', 'LIch_CI', 'LIch_median', 'PE', 'PE_CI', 'PE_noise', 'PE_excess'});

LinAmp = struct('Meta', Meta, 'Single', Single, 'Paired', Paired, 'Results', R, 'Table', Table); %#ok<NASGU>
LinAmp.Single = Single;  LinAmp.Paired = Paired;  LinAmp.Results = R;
save(save_path, 'LinAmp', '-v7.3');
fprintf('\nSaved: %s\n', save_path);
disp(Table(:, {'Type', 'ChA', 'ChB', 'Amp_uA', 'PTD_ms', 'nAct', 'Actual', 'Pred', 'Ratio', 'LI', 'LIch_mean', 'PE', 'PE_noise'}));


%% =============================== HELPERS ==============================

function D = loadDataset_(folder, srcName, Electrode_Type, FS_fallback)
assert(isfolder(folder), 'Folder not found: %s', folder);
fe = dir(fullfile(folder, '*_exp_datafile_*.mat'));
if ~isempty(fe), fe = fe(~startsWith({fe.name}, '.') & ~contains({fe.name}, 'BACKUP', 'IgnoreCase', true)); end
assert(~isempty(fe), 'No *_exp_datafile_*.mat in %s', folder);
assert(numel(fe) == 1, 'More than one *_exp_datafile_*.mat in %s', folder);
E = load(fullfile(folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
[~, fname] = fileparts(regexprep(folder, '[\\/]+$', ''));
D.folder = folder;  D.base_name = fname;  D.exp_file = fe(1).name;
D.sim_stim = double(E.simultaneous_stim);  D.n_Trials = double(E.n_Trials);
if strcmp(srcName, 'Seq'), pats = {'*.sp_xia_stitched.mat', '*.sp_xia_filtered.mat'};
else, pats = {'*.sp_xia_filtered.mat', '*.sp_xia_stitched.mat'};
end
sf = '';
for k = 1:numel(pats)
    d = dir(fullfile(folder, pats{k}));
    if ~isempty(d), d = d(~startsWith({d.name}, '.')); end
    if ~isempty(d), sf = fullfile(folder, d(1).name); break; end
end
assert(~isempty(sf), 'No spike file (%s) in %s', strjoin(pats, ' / '), folder);
if strcmp(srcName, 'Seq') && contains(sf, 'filtered')
    warning('LAS:nostitch', 'No stitched file in %s: using the FILTERED file (not stitched).', folder);
end
D.spike_file = sf;
vn = who('-file', sf);
if ismember('sp_clipped', vn), L = load(sf, 'sp_clipped'); raw = L.sp_clipped;
elseif ismember('sp_waveforms', vn), L = load(sf, 'sp_waveforms'); raw = L.sp_waveforms;
else, error('%s holds neither sp_clipped nor sp_waveforms.', sf);
end
D.nCh = numel(raw);  D.sp = cell(D.nCh, 1);
for ch = 1:D.nCh
    if isempty(raw{ch}), D.sp{ch} = zeros(0, 1); continue; end
    t = double(raw{ch}(:, 1));  D.sp{ch} = sort(t(isfinite(t)));
end
if ismember('fs', vn), L = load(sf, 'fs'); D.FS = double(L.fs);
elseif ismember('FS', vn), L = load(sf, 'FS'); D.FS = double(L.FS);
else, D.FS = FS_fallback;
end
D.map = double(ChnMap(Electrode_Type, D.nCh));  D.map = D.map(:)';
ft = dir(fullfile(folder, '*.trig.dat'));
if ~isempty(ft), ft = ft(~startsWith({ft.name}, '.')); end
assert(~isempty(ft), 'No *.trig.dat in %s', folder);
fid = fopen(fullfile(folder, ft(1).name), 'r');  trig = fread(fid, [1 inf], 'double');  fclose(fid);
assert(numel(trig) >= D.n_Trials, '%d triggers for %d trials in %s', numel(trig), D.n_Trials, folder);
D.trig_ms = trig(1:D.n_Trials) / D.FS * 1000;
SP = E.StimParams;  ns = D.sim_stim;  nT = D.n_Trials;
ampAll = double(cell2mat(SP(2:end, 16)));
trialAmp = ampAll(1:ns:end);  trialAmp = trialAmp(1:nT);  trialAmp(trialAmp == -1) = 0;
[D.Amps, ~, D.ampIdx] = unique(trialAmp(:));
if ns >= 2
    ptdAll = double(cell2mat(SP(2:end, 6)));
    tp = ptdAll(2:ns:end);  tp = tp(1:nT);
    [P_, ~, D.ptdIdx] = unique(tp(:));
    D.PTDs_ms = P_ / 1000;
else
    D.PTDs_ms = 0;  D.ptdIdx = ones(nT, 1);
end
names = SP(2:end, 1);  names = names(1:nT*ns);
[isM, idx] = ismember(names, E.E_MAP(2:end));
assert(all(isM), '%d stimulation entries could not be mapped through E_MAP (%s).', sum(~isM), folder);
seq = zeros(nT, ns);
for t = 1:nT
    m = idx((t-1)*ns + (1:ns));  m = m(m > 0);
    seq(t, 1:numel(m)) = m(:)';
end
[D.uniqueComb, ~, D.combClass] = unique(seq, 'rows', 'stable');
end

function ids = singleIds_(DS, ch, amp, atol)
ids = zeros(0, 1);
si = find(DS.uniqueComb(:, 1) == ch & sum(DS.uniqueComb > 0, 2) == 1, 1);
ai = find(abs(DS.Amps - amp) < atol, 1);
if isempty(si) || isempty(ai), return; end
ids = find(DS.combClass == si & DS.ampIdx == ai);
ids = ids(~ismember(ids, DS.bad));
end

function s = chanSpikes_(D, ch)
s = zeros(0, 1);
if ch < 1 || ch > numel(D.map), return; end
ph = D.map(ch);
if ~isfinite(ph) || ph < 1 || ph > D.nCh, return; end
s = D.sp{ph};
end

function n = count_less_than(st, t)
n_st = numel(st);
lo = zeros(size(t));  hi = repmat(n_st, size(t));
while any(lo(:) < hi(:))
    active = lo < hi;
    mid = floor((lo + hi) / 2);
    idx = min(max(mid + 1, 1), n_st);
    val = st(idx);
    go_right = active & (val < t);
    go_left  = active & ~(val < t);
    lo(go_right) = mid(go_right) + 1;
    hi(go_left)  = mid(go_left);
end
n = lo;
end

function s = stimTxt_(p)
if strcmp(p.type, 'sim'), sep = '+'; else, sep = '->'; end
s = strjoin(arrayfun(@(x) sprintf('Ch%d', x), p.stim, 'UniformOutput', false), sep);
end

function s = condLbl_(p)
if strcmp(p.type, 'sim')
    s = sprintf('Sim %s %guA', stimTxt_(p), p.amp);
else
    s = sprintf('Seq %s %guA %gms', stimTxt_(p), p.amp, p.ptd);
end
end

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

function [bad, has, f] = savedBad_(D, tag)
bad = zeros(0, 1);
f = fullfile(D.folder, sprintf('%s_BadTrials_%s.mat', D.base_name, tag));
has = isfile(f);
if ~has, return; end
L = load(f);
if isfield(L, 'AllBadAbsoluteTrialIDs'), bad = double(L.AllBadAbsoluteTrialIDs(:)); end
end

function [net, raw, bas] = netMat_(D, ids, chans, bw, aw)
% per trial x channel: net = raw - bas * |aw| / |bw|
ids = ids(:);  t0 = D.trig_ms(ids);  t0 = t0(:);
nT = numel(ids);  sc = diff(aw) / diff(bw);
raw = zeros(nT, numel(chans));  bas = zeros(nT, numel(chans));
for c = 1:numel(chans)
    st = chanSpikes_(D, chans(c));
    if isempty(st) || nT == 0, continue; end
    bas(:, c) = count_less_than(st, t0 + bw(2)) - count_less_than(st, t0 + bw(1));
    raw(:, c) = count_less_than(st, t0 + aw(2)) - count_less_than(st, t0 + aw(1));
end
net = raw - bas * sc;
end

function S = spikeCell_(D, ids, nMap, win)
% spike times (ms, relative to the trigger) per trial x map channel within win
ids = ids(:);  S = cell(numel(ids), nMap);
for c = 1:nMap
    st = chanSpikes_(D, c);
    for i = 1:numel(ids)
        t0 = D.trig_ms(ids(i));
        if isempty(st), S{i, c} = zeros(0, 1); continue; end
        a = count_less_than(st, t0 + win(1)) + 1;  b = count_less_than(st, t0 + win(2));
        S{i, c} = st(a:b) - t0;
    end
end
end

function rate = psth_(D, ids, chans, edges, shift)
% mean rate (spikes/s per channel) over trials and channels; times shifted by +shift ms
rate = zeros(1, numel(edges) - 1);
if isempty(ids) || isempty(chans), return; end
binw = diff(edges(1:2));
for c = 1:numel(chans)
    st = chanSpikes_(D, chans(c));
    if isempty(st), continue; end
    for i = 1:numel(ids)
        t0 = D.trig_ms(ids(i));
        a = count_less_than(st, t0 + edges(1) - shift) + 1;  b = count_less_than(st, t0 + edges(end) - shift);
        if b >= a, rate = rate + histcounts(st(a:b) - t0 + shift, edges); end
    end
end
rate = rate / (numel(ids) * numel(chans)) / binw * 1000;
end

function v = spikeVar_(f)
v = '';
try
    w = who('-file', f);
    if ismember('Source_Var', w), L = load(f, 'Source_Var'); v = L.Source_Var; else, v = 'sp_clipped'; end
catch
end
end

function q = prc_(x, p)
% percentiles without the Statistics toolbox (linear interpolation)
x = sort(x(isfinite(x)));  x = x(:)';
if isempty(x), q = nan(size(p)); return; end
n = numel(x);  pos = 1 + (n - 1) * p / 100;
lo = floor(pos);  hi = ceil(pos);  w = pos - lo;
q = x(lo) .* (1 - w) + x(hi) .* w;
q = reshape(q, size(p));
end

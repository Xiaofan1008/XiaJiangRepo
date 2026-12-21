%% ========================================================================
% LinAmp_StimArtifact_Check_v1.m
% Did each stim channel deliver its current? Compare the stimulation
% ARTEFACT of single pulses on stim channel A vs stim channel B, from the
% raw recording of a SINGLE-pulse folder. NOTHING IS SAVED.
%
% WHY
%   The artefact is the voltage the pulse current produces in the tissue.
%   Same current at the same distance -> similar artefact. If one channel's
%   artefact is clearly smaller at the same set amplitude, that channel
%   probably delivered less current (high impedance / poor contact /
%   stimulator compliance limit), rather than the tissue needing more current.
%
% MEASURE (per trial and recording channel, raw amplifier.dat, uV)
%   tail = |mean(signal - pre-pulse mean)| in Tail_Win_ms (after the pulse,
%          while electrode + amplifier recover). MAIN measure: the peak
%          usually sits at the amplifier limit (~ +-6 mV), the tail does not,
%          and it grows with the delivered charge.
%   peak = max |signal - pre-pulse mean| within Peak_Win_ms (often saturated)
%   saturated = |signal| > Sat_uV anywhere in Peak_Win_ms
%   pre-pulse mean over Baseline_Win_ms
%
% COMPARISONS (median over trials; printed for the TAIL and for the PEAK)
%   own   : A pulse recorded on A's electrode vs B pulse on B's electrode
%   cross : A pulse recorded on B's electrode vs B pulse on A's electrode
%           (same distance, same two electrodes -> the fairest comparison;
%            ratio ~1 = same current)
%   near  : median over channels Near_Dist_um away from each stim electrode
%   ALL   : median over ALL channels (MAIN): the most stable measure; in pairs
%           where both channels work it grows ~3-5x from 5 to 10 uA for both
%   scaling with amplitude: the tail should grow clearly with the set current
%           (e.g. 5 -> 10 uA) for both channels. A channel whose tail stays
%           the same at all amplitudes is probably current-limited (the
%           stimulator hits its voltage limit on a high-impedance electrode).
%
% FIGURES
%   1. artefact peak vs distance from the stimulating electrode, one panel
%      per amplitude (A pulses vs B pulses, log scale)
%   2. mean artefact waveform: own and cross, per amplitude
%
% FILES (all found in Single_Folder): amplifier.dat, time.dat, *.trig.dat,
% *_exp_datafile_*.mat
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ============================ USER SETTINGS ===========================

Single_Folder  = '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single2';
Electrode_Type = 2;            % 0 single shank rigid | 1 single shank flex | 2 four-shank | 3 hybrid
Amps_To_Use    = [];           % [] = all amplitudes > 0

Baseline_Win_ms = [-2 -0.5];   % pre-pulse window for the baseline
Peak_Win_ms     = [0 1];       % artefact peak searched here (after the trigger)
Tail_Win_ms     = [1 2];       % MAIN measure: recovery part after the pulse (not saturated)
Sat_uV          = 6000;        % |signal| above this = amplifier at its limit (saturated)
Near_Dist_um    = [40 160];    % "near" channels: this distance range from each stim electrode
Wave_Win_ms     = [-0.5 3];    % figure 2 waveform window
FS              = 30000;
uV_per_bit      = 0.195;
Max_Trials      = 50;          % per channel x amplitude (all if fewer)

%% =============================== LOAD =================================

Single_Folder = regexprep(Single_Folder, '[\\/]+$', '');
fA = fullfile(Single_Folder, 'amplifier.dat');  fT = fullfile(Single_Folder, 'time.dat');
assert(isfile(fA), 'No amplifier.dat in %s', Single_Folder);
assert(isfile(fT), 'No time.dat in %s (needed to get the channel count)', Single_Folder);
dA = dir(fA);  dT = dir(fT);
nSamp = dT.bytes / 4;
nChn  = dA.bytes / (2 * nSamp);
assert(abs(nChn - round(nChn)) < 1e-9, 'Channel count is not an integer - check amplifier.dat / time.dat.');
nChn = round(nChn);

ft = dir(fullfile(Single_Folder, '*.trig.dat'));  ft = ft(~startsWith({ft.name}, '.'));
assert(~isempty(ft), 'No *.trig.dat in %s', Single_Folder);
fid = fopen(fullfile(Single_Folder, ft(1).name), 'r');  trig = fread(fid, [1 inf], 'double');  fclose(fid);

fe = dir(fullfile(Single_Folder, '*_exp_datafile_*.mat'));  fe = fe(~startsWith({fe.name}, '.'));
assert(numel(fe) == 1, 'Need exactly one *_exp_datafile_*.mat in %s', Single_Folder);
E = load(fullfile(Single_Folder, fe(1).name), 'StimParams', 'simultaneous_stim', 'E_MAP', 'n_Trials');
assert(double(E.simultaneous_stim) == 1, 'This is not a single-pulse folder (simultaneous_stim = %d).', E.simultaneous_stim);
nT = double(E.n_Trials);
trig = round(trig(1:nT));
names = E.StimParams(2:nT+1, 1);
amps  = double(cell2mat(E.StimParams(2:nT+1, 16)));
[isM, mapPos] = ismember(names, E.E_MAP(2:end));
assert(all(isM), 'Some stim channels could not be found in E_MAP.');

map  = double(ChnMap(Electrode_Type, nChn));  map = map(:)';   % physical channel per map position
nMap = numel(map);
xy = nan(nMap, 2);
for m = 1:nMap, [xy(m, 1), xy(m, 2)] = ChnMap2Coord(m, Electrode_Type); end

stimMaps = unique(mapPos(amps > 0))';
assert(numel(stimMaps) == 2, 'Expected 2 stim channels in %s, found %d.', Single_Folder, numel(stimMaps));
uA = unique(amps(amps > 0))';
if ~isempty(Amps_To_Use), uA = uA(ismember(round(uA * 1000), round(Amps_To_Use * 1000))); end
nameOf = @(m) E.E_MAP{m + 1};
dAB = hypot(diff(xy(stimMaps, 1)), diff(xy(stimMaps, 2)));

%% ============================== MEASURE ===============================

b0 = round(Baseline_Win_ms * FS / 1000);  p0 = round(Peak_Win_ms * FS / 1000);  w0 = round(Wave_Win_ms * FS / 1000);
t0 = round(Tail_Win_ms * FS / 1000);
rd0 = min([b0(1) p0(1) w0(1) t0(1)]);  rd1 = max([b0(2) p0(2) w0(2) t0(2)]);
nRd = rd1 - rd0 + 1;
tRd = (rd0:rd1) / FS * 1000;
iB = tRd >= Baseline_Win_ms(1) & tRd <= Baseline_Win_ms(2);
iP = tRd >= Peak_Win_ms(1) & tRd <= Peak_Win_ms(2);
iW = tRd >= Wave_Win_ms(1) & tRd <= Wave_Win_ms(2);
iT = tRd >= Tail_Win_ms(1) & tRd <= Tail_Win_ms(2);

fid = fopen(fA, 'r');
R = struct();   % R(s, a): peak (trial x map), sat (trial x map), wave (time x map, mean)
for s = 1:2
    for a = 1:numel(uA)
        tr = find(mapPos(:)' == stimMaps(s) & abs(amps(:)' - uA(a)) < 1e-6);
        tr = tr(1:min(Max_Trials, numel(tr)));
        pk = nan(numel(tr), nMap);  tl = nan(numel(tr), nMap);  st = false(numel(tr), nMap);  wv = zeros(sum(iW), nMap);
        for q = 1:numel(tr)
            s0 = trig(tr(q)) + rd0;
            if s0 < 0 || s0 + nRd > nSamp, continue; end
            fseek(fid, s0 * nChn * 2, 'bof');
            raw = fread(fid, [nChn, nRd], 'int16=>double');
            raw = raw(map, :)';                               % time x map position
            x = raw * uV_per_bit;
            satq = any(abs(x(iP, :)) > Sat_uV, 1);
            x = x - mean(x(iB, :), 1);
            pk(q, :) = max(abs(x(iP, :)), [], 1);
            tl(q, :) = abs(mean(x(iT, :), 1));
            st(q, :) = satq;
            wv = wv + x(iW, :);
        end
        R(s, a).trials = tr;  R(s, a).peak = pk;  R(s, a).tail = tl;  R(s, a).sat = st;  R(s, a).wave = wv / max(1, numel(tr));
    end
end
fclose(fid);

%% =============================== PRINT ================================

A = stimMaps(1);  B = stimMaps(2);
dist = @(m) hypot(xy(:, 1) - xy(m, 1), xy(:, 2) - xy(m, 2))';
dA_ = dist(A);  dB_ = dist(B);
nearA = find(dA_ >= Near_Dist_um(1) & dA_ <= Near_Dist_um(2) & (1:nMap) ~= B);
nearB = find(dB_ >= Near_Dist_um(1) & dB_ <= Near_Dist_um(2) & (1:nMap) ~= A);

fprintf('\nSTIM ARTEFACT CHECK  -  nothing is saved\n%s\n', Single_Folder);
fprintf('channels %d | trials %d | A = %s (map %d) | B = %s (map %d) | A-B distance %.0f um\n', nChn, nT, nameOf(A), A, nameOf(B), B, dAB);
fprintf('TAIL = |mean signal| in %s ms after the pulse (main measure) | PEAK = max in %s ms (saturated above %g uV)\n', mat2str(Tail_Win_ms), mat2str(Peak_Win_ms), Sat_uV);
fprintf('uV, median over trials | near = channels %g-%g um from each stim electrode\n', Near_Dist_um);
for mm = 1:2
    fld = ternary_(mm == 1, 'tail', 'peak');
    fprintf('\n%s\n %5s | %-27s | %-27s | %-27s | %-27s%s\n', upper(fld), 'amp', 'ALL channels A, B (B/A)', 'OWN  A on A, B on B (B/A)', 'CROSS A on B, B on A (B/A)', 'NEAR A, B (B/A)', ternary_(mm == 2, ' | saturated trials A / B', ''));
    for a = 1:numel(uA)
        pA = R(1, a).(fld);  pB = R(2, a).(fld);
        ownA = median(pA(:, A), 'omitnan');  ownB = median(pB(:, B), 'omitnan');
        crA  = median(pA(:, B), 'omitnan');  crB  = median(pB(:, A), 'omitnan');
        nrA  = median(median(pA(:, nearA), 1, 'omitnan'), 'omitnan');  nrB = median(median(pB(:, nearB), 1, 'omitnan'), 'omitnan');
        alA  = median(median(pA, 1, 'omitnan'), 'omitnan');  alB = median(median(pB, 1, 'omitnan'), 'omitnan');
        extra = '';
        if mm == 2
            extra = sprintf(' | %3.0f%% / %3.0f%%', 100 * mean(any(R(1, a).sat(:, [A B]), 2)), 100 * mean(any(R(2, a).sat(:, [A B]), 2)));
        end
        fprintf(' %4g  | %7.0f %7.0f (%5.2f) | %7.0f %7.0f (%5.2f) | %7.0f %7.0f (%5.2f) | %7.0f %7.0f (%5.2f)%s\n', uA(a), alA, alB, alB / alA, ownA, ownB, ownB / ownA, crA, crB, crB / crA, nrA, nrB, nrB / nrA, extra);
    end
end
if numel(uA) >= 2
    fprintf('\nTAIL SCALING %g -> %g uA (set current ratio %.2f; a channel that delivers its current should grow clearly):\n', uA(1), uA(end), uA(end) / uA(1));
    for s = 1:2
        m = stimMaps(s);  mo = stimMaps(3 - s);  nr = ternary_(s == 1, nearA, nearB);
        o1 = median(R(s, 1).tail(:, m), 'omitnan');   o2 = median(R(s, end).tail(:, m), 'omitnan');
        c1 = median(R(s, 1).tail(:, mo), 'omitnan');  c2 = median(R(s, end).tail(:, mo), 'omitnan');
        n1 = median(median(R(s, 1).tail(:, nr), 1, 'omitnan'), 'omitnan');  n2 = median(median(R(s, end).tail(:, nr), 1, 'omitnan'), 'omitnan');
        l1 = median(median(R(s, 1).tail, 1, 'omitnan'), 'omitnan');  l2 = median(median(R(s, end).tail, 1, 'omitnan'), 'omitnan');
        fprintf('  %s pulses: ALL channels %.2fx  (own %.2fx | cross %.2fx | near %.2fx)\n', nameOf(m), l2 / l1, o2 / o1, c2 / c1, n2 / n1);
    end
end
fprintf('\nHOW TO READ (use the ALL-channel TAIL first): both channels growing clearly with amplitude (in working pairs ~3-5x from\n');
fprintf('5 to 10 uA) -> both delivered their current; a weak response of one channel is then the tissue. One channel growing\n');
fprintf('much less (e.g. ~1-1.5x) -> that channel probably delivered less / capped current (high impedance, compliance limit).\n');
fprintf('OWN / CROSS / NEAR can change sign inside the tail window and are less reliable; shown for reference.\n');
fprintf('The PEAK is shown for completeness; it is usually saturated and then cannot show the current.\n');

%% ============================== FIGURES ===============================

nA_ = numel(uA);
figure('Color', 'w', 'Name', 'Artefact vs distance');
tl = tiledlayout(1, nA_, 'TileSpacing', 'compact', 'Padding', 'compact');
cols = [0 0.45 0.74; 0.85 0.2 0.1];
for a = 1:nA_
    ax = nexttile(tl);  hold(ax, 'on');
    for s = 1:2
        m = stimMaps(s);  dd = dist(m);  pk = median(R(s, a).tail, 1, 'omitnan');
        ok = isfinite(dd) & (1:nMap) ~= m;
        scatter(ax, dd(ok), pk(ok), 22, cols(s, :), 'filled', 'MarkerFaceAlpha', 0.6, 'DisplayName', sprintf('%s pulse (map %d)', nameOf(m), m));
        ed = 0:100:max(dd(ok)) + 100;  mb = nan(1, numel(ed) - 1);
        for k = 1:numel(ed) - 1, v = pk(ok & dd >= ed(k) & dd < ed(k+1)); if ~isempty(v), mb(k) = median(v); end; end
        plot(ax, ed(1:end-1) + 50, mb, '-', 'Color', cols(s, :), 'LineWidth', 2, 'HandleVisibility', 'off');
    end
    set(ax, 'YScale', 'log');  grid(ax, 'on');
    xlabel(ax, 'distance from the stimulating electrode (um)');  ylabel(ax, sprintf('artefact tail |mean| %s ms (uV, median over trials)', mat2str(Tail_Win_ms)));
    title(ax, sprintf('%g uA', uA(a)), 'FontWeight', 'normal');
    if a == 1, legend(ax, 'Location', 'northeast', 'Box', 'off'); end
end
title(tl, sprintf('%s | artefact TAIL vs distance (dots = channels, lines = 100 um bin medians)', Single_Folder), 'Interpreter', 'none', 'FontSize', 9);

figure('Color', 'w', 'Name', 'Artefact waveforms');
tl = tiledlayout(2, nA_, 'TileSpacing', 'compact', 'Padding', 'compact');
tw = tRd(iW);
for row = 1:2
    for a = 1:nA_
        ax = nexttile(tl);  hold(ax, 'on');
        if row == 1
            plot(ax, tw, R(1, a).wave(:, A), 'Color', cols(1, :), 'LineWidth', 1.5, 'DisplayName', sprintf('%s pulse on %s', nameOf(A), nameOf(A)));
            plot(ax, tw, R(2, a).wave(:, B), 'Color', cols(2, :), 'LineWidth', 1.5, 'DisplayName', sprintf('%s pulse on %s', nameOf(B), nameOf(B)));
            title(ax, sprintf('OWN electrode | %g uA', uA(a)), 'FontWeight', 'normal');
        else
            plot(ax, tw, R(1, a).wave(:, B), 'Color', cols(1, :), 'LineWidth', 1.5, 'DisplayName', sprintf('%s pulse on %s', nameOf(A), nameOf(B)));
            plot(ax, tw, R(2, a).wave(:, A), 'Color', cols(2, :), 'LineWidth', 1.5, 'DisplayName', sprintf('%s pulse on %s', nameOf(B), nameOf(A)));
            title(ax, sprintf('CROSS (same distance) | %g uA', uA(a)), 'FontWeight', 'normal');
        end
        xline(ax, 0, 'k:', 'HandleVisibility', 'off');  grid(ax, 'on');
        xlabel(ax, 'ms');  ylabel(ax, 'uV (baseline removed, mean over trials)');
        legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 7);
    end
end
title(tl, 'Mean stimulation artefact (row 1: each pulse on its own electrode, row 2: each pulse on the other stim electrode)', 'FontSize', 9);
fprintf('\nDone. Nothing was saved.\n');

%% =========================== LOCAL FUNCTIONS ==========================

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

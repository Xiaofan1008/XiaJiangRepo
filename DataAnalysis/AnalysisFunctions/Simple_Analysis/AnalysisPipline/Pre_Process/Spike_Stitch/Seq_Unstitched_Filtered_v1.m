%% ========================================================================
% Seq_Unstitched_Filtered_v1.m
% OLD Seq / SimSeq datasets: rebuild the FILTERED, UNSTITCHED spike files
% (input for FirstSpikeTime_v1 -> SpikeRecovery_v1), without the raw data.
%
% WHY
%   Old datasets (DX010, DX011, DX013, ...) only have filtered Seq data in
%   the STITCHED form (old FirstPulse stitching, which copied only part of
%   the single-pulse spikes). FirstSpikeTime_v1 / SpikeRecovery_v1 need the
%   filtered data BEFORE stitching.
%
% HOW (per channel)
%   <base>.sp_xia.mat      sp_clipped  = unstitched spikes (time + waveform, N x 50)
%   <base>.sp_xia_SSD.mat  sp_zcross   = zero-crossing-filtered spikes of the
%                                        old STITCHED data (sp_in = unstitched + copies)
%   kept = rows of sp_zcross whose spike time is also in sp_xia
%        = zero-crossing-filtered spikes WITHOUT the old copies
%   (the same zero-crossing filter as the single files, which were split
%   from sp_zcross by SSD_Split_Rename_v1)
%
% INPUT (entered directly, one row per dataset)
%   {<base>.sp_xia.mat, <base>.sp_xia_SSD.mat}
%
% OUTPUT (next to the sp_xia file; names derived from it; existing files
% are not touched unless Overwrite)
%   <base>.sp_xia_filtered.mat            sp_clipped   (times, N x 1 per channel)
%   <base>.sp_xia_waveforms_filtered.mat  sp_waveforms (time + waveform, N x 50)
%   both with fs, QC_params, Source_File, Source_Var, Convert_Script, Convert_Date
%
% CHECKS (printed per folder)
%   every sp_xia spike should be in sp_in (sp_in = sp_xia + old copies);
%   copies removed = sp_zcross spikes not in sp_xia.
%
% NEXT: FirstSpikeTime_v1 (times_file = <base>.sp_xia_filtered.mat)
%       -> SpikeRecovery_v1 (seq_wf_file = <base>.sp_xia_waveforms_filtered.mat)
%       -> new <base>.sp_xia_stitched.mat + _waveforms_stitched.mat
% ========================================================================

clear; clc;

%% ============================ USER SETTINGS ===========================

% one row per dataset: {unstitched spike file (.sp_xia.mat), SSD file (.sp_xia_SSD.mat)}
Seq_Files = {
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim5/Xia_Exp1_Seq_Sim5.sp_xia.mat', ...
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim5/Xia_Exp1_Seq_Sim5.sp_xia_SSD.mat';
};

Do_Save         = true;     % false = dry run (checks only)
Overwrite       = false;    % true = replace existing *_filtered files in these folders
Check_sp_in     = true;     % also load sp_in (large) to check that sp_in = sp_xia + copies
Time_Tol_ms     = 1e-6;     % spike times are copied exactly; this only absorbs rounding
FS_fallback     = 30000;

%% =============================== RUN ==================================

assert(iscell(Seq_Files) && size(Seq_Files, 2) == 2, 'Seq_Files needs 2 columns: {sp_xia file, SSD file}.');
nF = size(Seq_Files, 1);
fprintf('SEQ UNSTITCHED + FILTERED (from sp_xia and SSD sp_zcross) | %d dataset(s) | save: %s\n', nF, string(Do_Save));
for k = 1:nF
    fX = Seq_Files{k, 1};  fS = Seq_Files{k, 2};
    fprintf('\n=================================================================\n');
    fprintf('sp_xia : %s\nSSD    : %s\n', fX, fS);
    if ~isfile(fX), warning('SUF:nox', 'Missing %s - skipped.', fX); continue; end
    if ~isfile(fS), warning('SUF:nos', 'Missing %s - skipped.', fS); continue; end
    assert(endsWith(fX, '.sp_xia.mat'), 'Column 1 must be the unstitched .sp_xia.mat file: %s', fX);
    assert(endsWith(fS, '.sp_xia_SSD.mat'), 'Column 2 must be the .sp_xia_SSD.mat file: %s', fS);
    if ~strcmp(erase(fX, '.sp_xia.mat'), erase(fS, '.sp_xia_SSD.mat'))
        warning('SUF:pair', 'The two files do not share the same base name - check that they belong to the same dataset.');
    end
    tOut = strrep(fX, '.sp_xia.mat', '.sp_xia_filtered.mat');
    wOut = strrep(fX, '.sp_xia.mat', '.sp_xia_waveforms_filtered.mat');
    [~, bx, ex] = fileparts(fX);  [~, bs, es] = fileparts(fS);
    if Do_Save && ~Overwrite && (isfile(tOut) || isfile(wOut))
        warning('SUF:exists', 'Output already exists (%s) - set Overwrite = true to replace. Skipped.', tOut);
        continue;
    end
    vS = who('-file', fS);
    assert(ismember('sp_zcross', vS), '%s has no sp_zcross.', fS);

    fprintf('Loading %s ...\n', [bx ex]);
    X = load(fX, 'sp_clipped');  X = X.sp_clipped;
    fprintf('Loading sp_zcross%s from %s ...\n', ternary_(Check_sp_in && ismember('sp_in', vS), ' + sp_in', ''), [bs es]);
    if Check_sp_in && ismember('sp_in', vS)
        L = load(fS, 'sp_zcross', 'sp_in');  IN = L.sp_in;
    else
        L = load(fS, 'sp_zcross');  IN = [];
    end
    Z = L.sp_zcross;
    QC_params = struct();
    if ismember('QC_params', vS), q = load(fS, 'QC_params'); QC_params = q.QC_params; end
    fs = FS_fallback;
    if isstruct(QC_params) && isfield(QC_params, 'FS'), fs = double(QC_params.FS); end

    nCh = numel(X);
    assert(numel(Z) == nCh, 'Channel count differs: sp_xia %d, sp_zcross %d.', nCh, numel(Z));
    sp_clipped = cell(nCh, 1);  sp_waveforms = cell(nCh, 1);
    nX = zeros(nCh, 1);  nZ = nX;  nKeep = nX;  nIn = nX;  nXnotIn = nX;
    for ch = 1:nCh
        rx = X{ch};  rz = Z{ch};
        if isempty(rx), tx = zeros(0, 1); else, tx = double(rx(:, 1)); end
        nX(ch) = numel(tx);
        if isempty(rz)
            sp_waveforms{ch} = zeros(0, 50);  sp_clipped{ch} = zeros(0, 1);  continue;
        end
        tz = double(rz(:, 1));  nZ(ch) = numel(tz);
        if isempty(tx)
            keep = false(size(tz));
        else
            keep = ismembertol(tz, tx, Time_Tol_ms, 'DataScale', 1);
        end
        w = double(rz(keep, :));
        [~, o] = sort(w(:, 1));  w = w(o, :);
        sp_waveforms{ch} = w;  sp_clipped{ch} = w(:, 1);
        nKeep(ch) = size(w, 1);
        if ~isempty(IN) && ~isempty(IN{ch}) && ~isempty(tx)
            ti = double(IN{ch}(:, 1));  nIn(ch) = numel(ti);
            nXnotIn(ch) = sum(~ismembertol(tx, ti, Time_Tol_ms, 'DataScale', 1));
        end
    end

    % ---- checks ----
    fprintf('channels %d | sp_xia spikes %d | sp_zcross spikes %d | kept %d | old copies removed %d\n', ...
        nCh, sum(nX), sum(nZ), sum(nKeep), sum(nZ) - sum(nKeep));
    fprintf('zero-crossing kept %.1f%% of the unstitched spikes\n', 100 * sum(nKeep) / max(1, sum(nX)));
    if ~isempty(IN)
        fprintf('sp_in spikes %d = sp_xia %d + %d copies | sp_xia spikes NOT in sp_in: %d %s\n', sum(nIn), sum(nX), ...
            sum(nIn) - sum(nX), sum(nXnotIn), ternary_(sum(nXnotIn) == 0, '(OK)', '<- CHECK: sp_in is not sp_xia + copies'));
    end
    if any(nKeep > nX)
        warning('SUF:more', 'Kept more spikes than sp_xia has on %d channel(s) - check the files.', sum(nKeep > nX));
    end

    % ---- save ----
    if Do_Save
        Source_File    = {fX; fS};
        Source_Var     = 'sp_zcross rows whose time is in the unstitched sp_xia.sp_clipped';
        Convert_Script = 'Seq_Unstitched_Filtered_v1';
        Convert_Date   = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
        save(tOut, 'sp_clipped', 'fs', 'QC_params', 'Source_File', 'Source_Var', 'Convert_Script', 'Convert_Date', '-v7.3');
        save(wOut, 'sp_waveforms', 'fs', 'QC_params', 'Source_File', 'Source_Var', 'Convert_Script', 'Convert_Date', '-v7.3');
        fprintf('Saved:\n  %s\n  %s\n', tOut, wOut);
    else
        fprintf('Dry run - nothing saved.\n');
    end
    clear X Z IN L
end
fprintf('\nDone. Next: FirstSpikeTime_v1 -> SpikeRecovery_v1 for each dataset.\n');

%% =========================== LOCAL FUNCTIONS ==========================

function o = ternary_(c, a, b)
if c, o = a; else, o = b; end
end

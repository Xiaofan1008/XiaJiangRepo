%% ========================================================================
% SpXia_Split_TimesWaveforms_v1.m
% OLD datasets: split the combined <base>.sp_xia.mat (sp_clipped = N x 50,
% spike time + waveform, UNFILTERED and UNSTITCHED) into the two files the
% current pipeline uses:
%   <base>.sp_xia.mat            sp_clipped   (times only, N x 1 per channel)
%   <base>.sp_xia_waveforms.mat  sp_waveforms (time + waveform, N x 50 - the old rows unchanged)
% The old combined file is kept, renamed to <base>.sp_xia_combined_old.mat
% (delete it yourself once everything is checked).
%
% Run it on BOTH folders of a dataset (Single / Sim and Seq / SimSeq), then:
%   all folders : SpikeFiltering_PCA_ReasonSave_v3  -> <base>.sp_xia_filtered.mat + _waveforms_filtered.mat
%   Seq / SimSeq: FirstSpikeTime_v1 -> SpikeRecovery_v1 -> <base>.sp_xia_stitched.mat + _waveforms_stitched.mat
% (the filter and the recovery overwrite the current _filtered / _stitched files
% made by SSD_Split_Rename_v1)
%
% SAFETY (per file)
%   1. writes the waveform file and reloads it: must equal the old rows exactly
%   2. only then renames the old file to the backup name
%   3. writes the times file and reloads it: must equal column 1 of the old rows
%   A file that is already times-only (N x 1) is reported and left alone.
% ========================================================================

clear; clc;

%% ============================ USER SETTINGS ===========================

SpXia_Files = {
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single1/Xia_Exp1_Single1.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim1/Xia_Exp1_Seq_Sim1.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single2/Xia_Exp1_Single2.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim2/Xia_Exp1_Seq_Sim2.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single3/Xia_Exp1_Single3.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim3/Xia_Exp1_Seq_Sim3.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single4/Xia_Exp1_Single4.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim4/Xia_Exp1_Seq_Sim4.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single6/Xia_Exp1_Single6.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim6/Xia_Exp1_Seq_Sim6.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single7/Xia_Exp1_Single7.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim7/Xia_Exp1_Seq_Sim7.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single8/Xia_Exp1_Single8.sp_xia.mat';
    '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim8/Xia_Exp1_Seq_Sim8.sp_xia.mat';
};

Do_Save   = true;     % false = dry run (checks and counts only, nothing written or renamed)
Overwrite = false;    % true = replace an existing <base>.sp_xia_waveforms.mat
FS        = 30000;    % the old files carry no fs

%% =============================== RUN ==================================

SpXia_Files = SpXia_Files(:);
nF = numel(SpXia_Files);
fprintf('SP_XIA SPLIT (times + waveforms) | %d file(s) | save: %s\n', nF, string(Do_Save));
done = {};  skipped = {};
for k = 1:nF
    f = SpXia_Files{k};
    fprintf('\n=================================================================\n%s\n', f);
    if ~isfile(f), warning('SXS:nofile', 'Not found - skipped.'); skipped{end+1} = f; continue; end %#ok<SAGROW>
    assert(endsWith(f, '.sp_xia.mat'), 'Not a .sp_xia.mat file: %s', f);
    wOut = strrep(f, '.sp_xia.mat', '.sp_xia_waveforms.mat');
    bOut = strrep(f, '.sp_xia.mat', '.sp_xia_combined_old.mat');

    vars = who('-file', f);
    assert(ismember('sp_clipped', vars), 'No sp_clipped in %s', f);
    fprintf('Loading ...\n');
    L = load(f, 'sp_clipped');  raw = L.sp_clipped;  clear L
    nCh = numel(raw);
    nc = cellfun(@(x) size(x, 2), raw(~cellfun(@isempty, raw)));
    if isempty(nc), warning('SXS:empty', 'All channels empty - skipped.'); skipped{end+1} = f; continue; end %#ok<SAGROW>
    if all(nc == 1)
        fprintf('Already times-only (N x 1) - nothing to do.\n');  skipped{end+1} = f; continue; %#ok<SAGROW>
    end
    assert(numel(unique(nc)) == 1, 'Channels have different column counts (%s) - check the file.', mat2str(unique(nc)));
    nCol = nc(1);
    nSp = sum(cellfun(@(x) size(x, 1), raw));
    fprintf('channels %d | spikes %d | columns %d (1 time + %d waveform samples)\n', nCh, nSp, nCol, nCol - 1);

    if isfile(wOut) && ~Overwrite
        warning('SXS:wexists', '%s exists (set Overwrite = true) - skipped.', wOut);  skipped{end+1} = f;  continue; %#ok<SAGROW>
    end
    if isfile(bOut)
        warning('SXS:bexists', 'Backup %s already exists - skipped so it is never overwritten.', bOut);  skipped{end+1} = f;  continue; %#ok<SAGROW>
    end

    % ---- build the two outputs ----
    sp_waveforms = cell(size(raw));  sp_clipped = cell(size(raw));
    for ch = 1:nCh
        r = raw{ch};
        if isempty(r)
            sp_waveforms{ch} = zeros(0, nCol);  sp_clipped{ch} = zeros(0, 1);
        else
            sp_waveforms{ch} = r;  sp_clipped{ch} = r(:, 1);
        end
    end
    fs = FS;
    Source_File    = bOut;
    Convert_Script = 'SpXia_Split_TimesWaveforms_v1';
    Convert_Date   = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

    if ~Do_Save
        fprintf('Dry run - would write %s, rename the old file to %s, and write the times-only %s\n', wOut, bOut, f);
        continue;
    end

    % ---- 1. waveform file + verify ----
    save(wOut, 'sp_waveforms', 'fs', 'Source_File', 'Convert_Script', 'Convert_Date', '-v7.3');
    C = load(wOut, 'sp_waveforms');
    ok = numel(C.sp_waveforms) == nCh;
    for ch = 1:nCh
        if ~ok, break; end
        a = raw{ch};  b = C.sp_waveforms{ch};
        ok = (isempty(a) && isempty(b)) || isequal(a, b);
    end
    clear C
    assert(ok, 'Waveform file check FAILED for %s - old file NOT renamed.', wOut);
    fprintf('Waveform file written and checked: %s\n', wOut);

    % ---- 2. keep the old file as backup ----
    [st, msg] = movefile(f, bOut);
    assert(st, 'Could not rename %s -> %s (%s). The waveform file is written; nothing else changed.', f, bOut, msg);
    fprintf('Old combined file kept as: %s\n', bOut);

    % ---- 3. times file + verify ----
    save(f, 'sp_clipped', 'fs', 'Source_File', 'Convert_Script', 'Convert_Date', '-v7.3');
    C = load(f, 'sp_clipped');
    ok = numel(C.sp_clipped) == nCh;
    for ch = 1:nCh
        if ~ok, break; end
        a = raw{ch};  b = C.sp_clipped{ch};
        ok = (isempty(a) && isempty(b)) || isequal(a(:, 1), b(:));
    end
    clear C
    assert(ok, 'Times file check FAILED for %s - the old data is safe in %s.', f, bOut);
    fprintf('Times file written and checked: %s\n', f);
    done{end+1} = f; %#ok<SAGROW>
    clear raw sp_waveforms sp_clipped
end

fprintf('\n=================================================================\n');
fprintf('Split: %d | skipped: %d\n', numel(done), numel(skipped));
for k = 1:numel(skipped), fprintf('  skipped: %s\n', skipped{k}); end
fprintf('Next: SpikeFiltering_PCA_ReasonSave_v3 on each folder (times_file = <base>.sp_xia.mat, wf_file = <base>.sp_xia_waveforms.mat).\n');

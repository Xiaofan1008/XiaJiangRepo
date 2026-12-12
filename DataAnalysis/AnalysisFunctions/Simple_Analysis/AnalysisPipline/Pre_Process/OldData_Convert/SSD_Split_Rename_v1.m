%% ============================================================
% SSD_Split_Rename_v1.m
% Split old *.sp_xia_SSD.mat files into one spike-time file and one
% waveform file, named like the current pipeline.
%
%   Variable used : sp_zcross (fallback sp_SSD if missing). The old
%   correlation step (sp_corr) is NOT used: it removed 30-40% of the real
%   evoked spikes in 0-20 ms (only post-stim), see QC_OldFilter_Corr_Check.png (DX010 Single1).
%   Stitched folders (a *.sp_xia_FirstPulse.mat or
%   *.sp_xia_FirstSpikeTimes.mat is in the folder):
%       <base>.sp_xia_stitched.mat
%       <base>.sp_xia_waveforms_stitched.mat
%   Other folders (Sim / Single):
%       <base>.sp_xia_filtered.mat
%       <base>.sp_xia_waveforms_filtered.mat
%
%   Spike-time file : sp_clipped{ch} = Nx1 spike times (ms),
%                     fs, QC_params, Source_File, Source_Var
%   Waveform file   : sp_waveforms{ch} = [time_ms, 49 samples],
%                     same spikes and order as sp_clipped
%
% Nothing is deleted. Each new file is reloaded and compared with
% the source. At the end the script lists the SSD files that were
% converted and verified, so they can be deleted by hand.
% Do_Save = false is a dry run (prints what would be written).
%
% Root_Folder     : the Data_Xia folder (not a dataset folder)
% Dataset_Folders : full paths of dataset folders to convert only those
%                   (e.g. one folder to test first); {} = scan all Animals
%% ============================================================
clear; clc;

%% ================= USER SETTINGS =================
Root_Folder     = '/Volumes/MACData/Data/Data_Xia';
Dataset_Folders = {
                % '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim5'
                   '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single5' 
};
Animals         = arrayfun(@(k) sprintf('DX%03d', k), 5:25, 'UniformOutput', false);
Folder_Pattern  = '*';
Final_Var_Order = {'sp_zcross', 'sp_SSD'};
Save_Waveforms  = true;
Overwrite       = false;
Do_Save         = true;
FS_Default      = 30000;

%% ================= FIND SSD FILES =================
L = struct('folder', {}, 'file', {});
if ~isempty(Dataset_Folders)
    Search_Folders = Dataset_Folders;
else
    Search_Folders = {};
    for a = 1:numel(Animals)
        an = fullfile(Root_Folder, Animals{a});
        if ~isfolder(an), continue; end
        D = dir(fullfile(an, Folder_Pattern));
        D = D([D.isdir] & ~startsWith({D.name}, '.'));
        for k = 1:numel(D)
            Search_Folders{end+1} = fullfile(an, D(k).name); %#ok<SAGROW>
        end
    end
end
for k = 1:numel(Search_Folders)
    if ~isfolder(Search_Folders{k})
        fprintf('Folder not found: %s\n', Search_Folders{k});
        continue;
    end
    F = dir(fullfile(Search_Folders{k}, '*.sp_xia_SSD.mat'));
    for j = 1:numel(F)
        L(end+1).folder = F(j).folder; %#ok<SAGROW>
        L(end).file     = F(j).name;
    end
end
nF = numel(L);
fprintf('Found %d SSD files | Do_Save = %d | Save_Waveforms = %d | Overwrite = %d\n\n', nF, Do_Save, Save_Waveforms, Overwrite);

%% ================= CONVERT =================
Res = struct('rel', {}, 'src', {}, 'tag', {}, 'var', {}, 'nch', {}, 'nsp', {}, ...
    'ssd_mb', {}, 't_out', {}, 'w_out', {}, 't_mb', {}, 'w_mb', {}, 'status', {}, 'verified', {});
for i = 1:nF
    src  = fullfile(L(i).folder, L(i).file);
    base = erase(L(i).file, '.sp_xia_SSD.mat');
    rel  = erase(L(i).folder, [Root_Folder filesep]);
    isStitched = ~isempty(dir(fullfile(L(i).folder, '*.sp_xia_FirstPulse.mat'))) || ...
                 ~isempty(dir(fullfile(L(i).folder, '*.sp_xia_FirstSpikeTimes.mat')));
    if isStitched, tag = 'stitched'; else, tag = 'filtered'; end
    t_out = fullfile(L(i).folder, [base '.sp_xia_' tag '.mat']);
    w_out = fullfile(L(i).folder, [base '.sp_xia_waveforms_' tag '.mat']);
    info  = dir(src);

    r = struct('rel', rel, 'src', src, 'tag', tag, 'var', '', 'nch', NaN, 'nsp', NaN, ...
        'ssd_mb', info.bytes/1e6, 't_out', t_out, 'w_out', w_out, 't_mb', NaN, 'w_mb', NaN, ...
        'status', '', 'verified', false);

    W = whos('-file', src);
    vars = {W.name};
    v = Final_Var_Order(ismember(Final_Var_Order, vars));
    if isempty(v)
        r.status = 'no sp_zcross / sp_SSD, skipped';
        Res(end+1) = r; print_row_(i, nF, r); %#ok<SAGROW>
        continue;
    end
    v = v{1};
    r.var = v;

    S = load(src, v);
    X = S.(v);
    clear S;
    if ismember('QC_params', vars)
        q = load(src, 'QC_params');
        QC_params = q.QC_params;
    else
        QC_params = struct();
    end
    fs = FS_Default;
    if isstruct(QC_params) && isfield(QC_params, 'FS'), fs = QC_params.FS; end

    r.nch = numel(X);
    r.nsp = sum(cellfun(@(x) size(x, 1), X(:)));

    t_exists = isfile(t_out);
    w_exists = isfile(w_out);
    if ~Overwrite && t_exists && (w_exists || ~Save_Waveforms)
        r.verified = verify_(t_out, w_out, X, Save_Waveforms && w_exists);
        r.status   = 'outputs exist, skipped';
        r = sizes_(r);
        Res(end+1) = r; print_row_(i, nF, r); %#ok<SAGROW>
        continue;
    end
    if ~Overwrite && (t_exists || w_exists)
        r.status = 'one output exists, skipped (set Overwrite = true)';
        Res(end+1) = r; print_row_(i, nF, r); %#ok<SAGROW>
        continue;
    end

    if ~Do_Save
        r.status = 'dry run';
        Res(end+1) = r; print_row_(i, nF, r); %#ok<SAGROW>
        continue;
    end

    sp_clipped = cell(size(X));
    for ch = 1:numel(X)
        if isempty(X{ch})
            sp_clipped{ch} = zeros(0, 1);
        else
            sp_clipped{ch} = X{ch}(:, 1);
        end
    end
    Source_File    = src;
    Source_Var     = v;
    Convert_Script = 'SSD_Split_Rename_v1';
    Convert_Date   = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    save(t_out, 'sp_clipped', 'fs', 'QC_params', 'Source_File', 'Source_Var', ...
        'Convert_Script', 'Convert_Date', '-v7.3');
    if Save_Waveforms
        sp_waveforms = X;
        save(w_out, 'sp_waveforms', 'fs', 'QC_params', 'Source_File', 'Source_Var', ...
            'Convert_Script', 'Convert_Date', '-v7.3');
        clear sp_waveforms;
    end
    clear sp_clipped;

    r.verified = verify_(t_out, w_out, X, Save_Waveforms);
    if r.verified
        r.status = 'written';
    else
        r.status = 'written, VERIFY FAILED';
    end
    r = sizes_(r);
    Res(end+1) = r; print_row_(i, nF, r); %#ok<SAGROW>
    clear X;
end

%% ================= SUMMARY =================
fprintf('\n================ SUMMARY ================\n');
if isempty(Res)
    fprintf('No SSD files found.\n');
    return;
end
ok = [Res.verified];
fprintf('SSD files found        : %d\n', numel(Res));
fprintf('Converted and verified : %d\n', sum(ok));
fprintf('Not verified / skipped : %d\n', sum(~ok));
fprintf('SSD total size         : %.1f MB\n', sum([Res.ssd_mb]));
fprintf('SSD size verified      : %.1f MB (can be deleted)\n', sum([Res(ok).ssd_mb]));
fprintf('New spike-time files   : %.1f MB\n', sum([Res(ok).t_mb], 'omitnan'));
fprintf('New waveform files     : %.1f MB\n', sum([Res(ok).w_mb], 'omitnan'));

bad = find(~ok);
if ~isempty(bad)
    fprintf('\n---- NOT VERIFIED (keep the SSD file) ----\n');
    for k = bad
        fprintf('%s | %s\n', Res(k).rel, Res(k).status);
    end
end

if any(ok)
    fprintf('\n---- SSD FILES THAT CAN BE DELETED ----\n');
    for k = find(ok)
        fprintf('%s\n', Res(k).src);
    end
    fprintf('\n---- WAVEFORM FILES (delete only if waveforms are not needed) ----\n');
    for k = find(ok)
        if isfile(Res(k).w_out), fprintf('%s\n', Res(k).w_out); end
    end
end

%% ================= LOCAL FUNCTIONS =================
function ok = verify_(t_out, w_out, X, check_w)
ok = false;
if ~isfile(t_out), return; end
T = load(t_out, 'sp_clipped');
if numel(T.sp_clipped) ~= numel(X), return; end
for ch = 1:numel(X)
    a = T.sp_clipped{ch};
    if isempty(X{ch})
        if ~isempty(a), return; end
    elseif ~isequal(a(:), X{ch}(:, 1))
        return;
    end
end
if check_w
    if ~isfile(w_out), return; end
    Wv = load(w_out, 'sp_waveforms');
    if numel(Wv.sp_waveforms) ~= numel(X), return; end
    for ch = 1:numel(X)
        if ~isequal(size(Wv.sp_waveforms{ch}), size(X{ch})), return; end
    end
end
ok = true;
end

function r = sizes_(r)
if isfile(r.t_out), d = dir(r.t_out); r.t_mb = d.bytes/1e6; end
if isfile(r.w_out), d = dir(r.w_out); r.w_mb = d.bytes/1e6; end
end

function print_row_(i, n, r)
fprintf('[%3d/%3d] %-50s | %-8s | %-7s | %3g ch | %8g spikes | SSD %7.1f MB | %s\n', ...
    i, n, r.rel, r.tag, r.var, r.nch, r.nsp, r.ssd_mb, r.status);
end

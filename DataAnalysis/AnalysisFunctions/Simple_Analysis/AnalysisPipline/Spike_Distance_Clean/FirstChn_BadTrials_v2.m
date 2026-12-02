%% ========================================================================
% BAD-TRIAL ENTRY FOR Ch1 SINGLE DATASETS ONLY - v2  (FirstChn_BadTrials_v2.m)
%
% PURPOSE
%   Record the final bad trials of the Ch1 single-pulse condition(s) for all
%   single datasets of one animal in ONE place (distance_bad_trials below),
%   using the relative trial numbers printed / plotted by
%   FirstChn_check_v1.m. Only the Ch1 set is touched; every other set /
%   condition already saved in a dataset's _BadTrials_Response.mat is left alone.
%
% HOW TO FILL distance_bad_trials
%   One entry per single dataset (one per distance block, e.g. 100-400 um,
%   500-700 um). For each entry:
%     dataset_folder : the Single dataset folder
%     bad         : one row per amplitude, {Amp_uA, [relative bad trial numbers]}
%   Example:
%     distance_bad_trials(1).dataset_folder = '.../Xia_Linearity_S1_100_400um_Single1';
%     distance_bad_trials(1).bad = {
%         3,  [2 9];
%         5,  [4 11 12];
%         10, [];          % [] = Ch1 at 10 uA has NO bad trials
%     };
%   Each listed amplitude REPLACES whatever was saved before for Ch1 at that
%   amplitude (it is the final list, not a patch). Amplitudes you do not list
%   are left untouched.
%
% OUTPUT
%   <base_name>_BadTrials_Response.mat in each dataset folder, same format as
%   BadTrial_ManualConfirm_v1 (BadConfirmed, AllBadAbsoluteTrialIDs,
%   SourceTrialCountFile), so SpikeTRatio and the other scripts read it as
%   before. A timestamped backup of the previous file is kept.
% ------------------------------------------------------------------------
% v2: NO _TrialSpikeCounts.mat NEEDED. Each entry gives its dataset_folder;
%   the condition list and the relative -> absolute trial numbers are decoded
%   from the dataset's own *_exp_datafile_*.mat (same numbering as
%   Trial_Info_v1.m: relative trial = position within the condition in
%   recording order), so Trial_Info_v1.m no longer has to be run first.
%   Output file and format are unchanged (BadConfirmed, AllBadAbsoluteTrialIDs);
%   SourceTrialCountFile is replaced by SourceExpFile.
%   An entry whose bad table is empty ({}) is skipped (nothing written).
% ========================================================================

clear; clc;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));   % ChnPairDistance

%% ============================ USER SETTINGS ===========================

Electrode_Type = 3;              % 0 rigid | 1 flexible | 2 four-shank | 3 64chn+32chn hybrid (for the pair distance)

Target_Channel = 1;              % this script is meant for Ch1 only
Condition_Tolerance = 1e-4;
Create_Backup_If_Output_Exists = false;

distance_bad_trials = struct('dataset_folder',{},'bad',{});

distance_bad_trials(1).dataset_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';
distance_bad_trials(1).bad = {
  % Amp(uA)  relative bad trials      ({} = nothing entered yet -> dataset skipped)
  3        [14 16];
  5        [17];
  10       [3,9,15];
};

distance_bad_trials(2).dataset_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';
distance_bad_trials(2).bad = {
  % Amp(uA)  relative bad trials
  3        [11 17];
  5        [2 5 8 13 21];
  10       [7 14];
};

%% =========================== APPLY EACH DATASET ========================

if isempty(distance_bad_trials)
    error('distance_bad_trials is empty.');
end

fprintf('\n============================================================\n');
fprintf('Ch%d SINGLE BAD TRIALS (v2) - %d dataset(s)\n',Target_Channel,numel(distance_bad_trials));
fprintf('============================================================\n');

for d = 1:numel(distance_bad_trials)

    dataset_folder = distance_bad_trials(d).dataset_folder;
    bad_rows    = distance_bad_trials(d).bad;

    fprintf('\n--- Dataset %d ---\n%s\n',d,dataset_folder);
    if isempty(bad_rows)
        fprintf('Nothing entered for this dataset - skipped (no file written).\n');
        continue;
    end

    if ~isfolder(dataset_folder)
        error('Dataset %d: folder does not exist:\n%s',d,dataset_folder);
    end
    if isempty(bad_rows) || size(bad_rows,2) ~= 2
        error('Dataset %d: bad must have 2 columns {Amp_uA, [trials]} and at least one row.',d);
    end

    [SpikeCounts,TrialSummary,sim_stim,base_name,exp_file] = trialTableFromExp_(dataset_folder,Electrode_Type);
    fprintf('Decoded from: %s\n',exp_file);

    if sim_stim ~= 1
        error('Dataset %d is not a single-pulse dataset (simultaneous_stim = %d).',d,sim_stim);
    end

    % ---- find the Ch1 set ----
    si = [];
    for ss = 1:numel(SpikeCounts.set)
        sc = SpikeCounts.set(ss).stim_channels;
        sc = sc(sc > 0);
        if numel(sc) == 1 && sc(1) == Target_Channel
            si = ss;
            break;
        end
    end
    if isempty(si)
        error('Dataset %d has no single-pulse set for Ch%d.',d,Target_Channel);
    end

    % ---- existing saved file ----
    output_path = fullfile(dataset_folder,sprintf('%s_BadTrials_Response.mat',base_name));

    BadConfirmed = empty_confirmed_struct();
    if isfile(output_path)
        ExistingLoad = load(output_path,'BadConfirmed');
        if isfield(ExistingLoad,'BadConfirmed')
            BadConfirmed = ExistingLoad.BadConfirmed;
            fprintf('Existing saved file found (%d condition(s) already confirmed).\n',numel(BadConfirmed));
        else
            warning('Existing output file has no BadConfirmed - starting fresh.');
        end
    else
        fprintf('No existing saved file - this run creates it.\n');
    end

    % ---- apply each amplitude row ----
    amp_values = [SpikeCounts.set(si).amp.amp_value];

    for r = 1:size(bad_rows,1)

        amp_value = bad_rows{r,1};
        ai = find(abs(amp_values-amp_value) < Condition_Tolerance,1);
        if isempty(ai)
            error('Dataset %d, row %d: amp %g uA not found for Ch%d (available: %s).', ...
                d,r,amp_value,Target_Channel,num2str(amp_values));
        end
        pi = 1;     % single-pulse dataset: one PTD
        cond = SpikeCounts.set(si).amp(ai).ptd(pi);
        total_trials = cond.total_trials;

        final_trials = validate_trial_list(bad_rows{r,2},total_trials,d,r);

        condition_mask = TrialSummary.SetIndex == si & ...
            TrialSummary.AmplitudeIndex == ai & ...
            TrialSummary.PTDIndex == pi;

        absolute_trial_ids = zeros(size(final_trials));
        for k = 1:numel(final_trials)
            trial_mask = condition_mask & TrialSummary.ConditionTrialIndex == final_trials(k);
            if sum(trial_mask) ~= 1
                error('Dataset %d, row %d: condition trial %d could not be uniquely matched.',d,r,final_trials(k));
            end
            absolute_trial_ids(k) = TrialSummary.AbsoluteTrialID(trial_mask);
        end
        absolute_trial_ids = sort(unique(absolute_trial_ids));

        R = empty_confirmed_struct();
        R(1).set = si;
        R(1).stimChannels = SpikeCounts.set(si).stim_channels;
        R(1).stimOrderLabel = SpikeCounts.set(si).set_name;
        R(1).stimType = 'single';
        R(1).amp = amp_values(ai);
        R(1).ptd_ms = cond.PTD_ms;
        R(1).distance_um = SpikeCounts.set(si).distance_um;
        R(1).distance_note = SpikeCounts.set(si).distance_note;
        R(1).n_total_trials = total_trials;
        R(1).condition_trial_indices = final_trials;
        R(1).absolute_trial_ids = absolute_trial_ids;
        R(1).good_condition_trial_indices = setdiff(1:total_trials,final_trials);
        R(1).n_bad = numel(final_trials);
        R(1).confirmed_at = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));

        match_idx = [];
        for k = 1:numel(BadConfirmed)
            if BadConfirmed(k).set == si && ...
                    abs(BadConfirmed(k).amp-amp_values(ai)) < Condition_Tolerance && ...
                    abs(BadConfirmed(k).ptd_ms-cond.PTD_ms) < Condition_Tolerance
                match_idx = k;
                break;
            end
        end
        if isempty(match_idx)
            BadConfirmed(end+1) = R; %#ok<SAGROW>
        else
            BadConfirmed(match_idx) = R;
        end

        fprintf('  Ch%d | Amp %g uA | bad %d/%d, relative: %s\n', ...
            Target_Channel,amp_values(ai),numel(final_trials),total_trials,number_list(final_trials));
    end

    % ---- all-bad list + save ----
    AllBadAbsoluteTrialIDs = [];
    for k = 1:numel(BadConfirmed)
        AllBadAbsoluteTrialIDs = union(AllBadAbsoluteTrialIDs,BadConfirmed(k).absolute_trial_ids(:).');
    end
    AllBadAbsoluteTrialIDs = sort(unique(AllBadAbsoluteTrialIDs(:).'));

    if isfile(output_path) && Create_Backup_If_Output_Exists
        backup_path = fullfile(dataset_folder,sprintf('%s_BadTrials_Response_BACKUP_%s.mat', ...
            base_name,datestr(now,'yyyymmdd_HHMMSS')));
        copyfile(output_path,backup_path);
        fprintf('Backup of previous file: %s\n',backup_path);
    end

    SourceExpFile = exp_file;
    save(output_path,'BadConfirmed','AllBadAbsoluteTrialIDs','SourceExpFile','-v7.3');

    fprintf('Saved: %s\n',output_path);
    fprintf('Conditions confirmed in this file: %d | total bad trials (all sets): %d\n', ...
        numel(BadConfirmed),numel(AllBadAbsoluteTrialIDs));
end

fprintf('\nDone. Re-run FirstChn_check_v1 to check what is left.\n');

%% =========================== LOCAL FUNCTIONS ==========================

function trials = validate_trial_list(trials,total_trials,dataset_index,row_index)
if isempty(trials)
    trials = [];
    return;
end
trials = unique(double(trials(:).'));
invalid = ~isfinite(trials) | trials < 1 | trials > total_trials | fix(trials) ~= trials;
if any(invalid)
    error('Dataset %d, row %d: invalid relative trial numbers (must be 1-%d): %s', ...
        dataset_index,row_index,total_trials,num2str(trials(invalid)));
end
end

function R = empty_confirmed_struct()
R = struct('set',{},'stimChannels',{},'stimOrderLabel',{},'stimType',{}, ...
    'amp',{},'ptd_ms',{},'distance_um',{},'distance_note',{},'n_total_trials',{}, ...
    'condition_trial_indices',{},'absolute_trial_ids',{},'good_condition_trial_indices',{}, ...
    'n_bad',{},'confirmed_at',{});
end

function output = number_list(values)
if isempty(values)
    output = '(none)';
else
    output = strtrim(sprintf('%g ',values));
end
end

function [SpikeCounts,TrialSummary,sim_stim,base_name,exp_file] = trialTableFromExp_(dataset_folder,Electrode_Type)
% Builds the condition list (SpikeCounts.set/amp/ptd) and the trial table
% (TrialSummary) directly from the dataset's own *_exp_datafile_*.mat, with
% exactly the decoding and numbering of Trial_Info_v1.m (no spike data needed):
%   set   = unique stimulation-channel order (unique rows, 'stable')
%   ConditionTrialIndex = position of the trial within its condition, in recording order
%   AbsoluteTrialID     = trial number in the session (1..n_Trials)
files = dir(fullfile(dataset_folder,'*_exp_datafile_*.mat'));
if ~isempty(files)
    files = files(~startsWith({files.name},'._') & ~contains({files.name},'BACKUP','IgnoreCase',true));
end
if isempty(files), error('No *_exp_datafile_*.mat in:\n%s',dataset_folder); end
if numel(files) > 1, error('More than one *_exp_datafile_*.mat in:\n%s',dataset_folder); end
exp_file = fullfile(dataset_folder,files(1).name);
base_name = regexprep(files(1).name,'_exp_datafile_.*$','');

E = load(exp_file,'StimParams','simultaneous_stim','E_MAP','n_Trials');
for v = {'StimParams','simultaneous_stim','E_MAP','n_Trials'}
    if ~isfield(E,v{1}), error('Experiment file is missing variable %s:\n%s',v{1},exp_file); end
end
StimParams = E.StimParams;  sim_stim = double(E.simultaneous_stim);  n_Trials = double(E.n_Trials);

amplitudes_all = double(cell2mat(StimParams(2:end,16)));
trialAmps = amplitudes_all(1:sim_stim:end);  trialAmps = trialAmps(1:n_Trials);  trialAmps(trialAmps == -1) = 0;
[Amps,~,ampIdx] = unique(trialAmps(:));
if sim_stim >= 2
    PTD_all_us = double(cell2mat(StimParams(2:end,6)));
    trialPTD_us = PTD_all_us(2:sim_stim:end);  trialPTD_us = trialPTD_us(1:n_Trials);
    [PTDs,~,ptdIdx] = unique(trialPTD_us(:));
else
    PTDs = 0;  ptdIdx = ones(n_Trials,1);
end
PTDs_ms = PTDs/1000;

stimNames = StimParams(2:end,1);  stimNames = stimNames(1:n_Trials*sim_stim);
[isMapped,idx_all] = ismember(stimNames,E.E_MAP(2:end));
if any(~isMapped), error('%d stimulation entries could not be mapped through E_MAP (%s).',sum(~isMapped),exp_file); end
stimSeq = zeros(n_Trials,sim_stim);
for t = 1:n_Trials
    m = idx_all((t-1)*sim_stim+(1:sim_stim));  m = m(m > 0);
    stimSeq(t,1:numel(m)) = m(:).';
end
[uniqueComb,~,combClass] = unique(stimSeq,'rows','stable');

SpikeCounts = struct();
for si = 1:size(uniqueComb,1)
    sc = uniqueComb(si,uniqueComb(si,:) > 0);
    SpikeCounts.set(si).set_index = si;
    if numel(sc) == 1
        SpikeCounts.set(si).set_name = sprintf('Ch%d',sc(1));
    else
        SpikeCounts.set(si).set_name = strjoin(arrayfun(@(c) sprintf('Ch%d',c),sc,'UniformOutput',false),' -> ');
    end
    SpikeCounts.set(si).stim_channels = sc;
    dist_um = NaN;  dist_note = '';
    if numel(sc) == 2, [dist_um,dist_note] = ChnPairDistance(sc(1),sc(2),Electrode_Type); end
    SpikeCounts.set(si).distance_um = dist_um;
    SpikeCounts.set(si).distance_note = dist_note;
    for ai = 1:numel(Amps)
        SpikeCounts.set(si).amp(ai).amp_index = ai;
        SpikeCounts.set(si).amp(ai).amp_value = Amps(ai);
        for pj = 1:numel(PTDs)
            tr = find(combClass == si & ampIdx == ai & ptdIdx == pj);
            SpikeCounts.set(si).amp(ai).ptd(pj).ptd_index = pj;
            SpikeCounts.set(si).amp(ai).ptd(pj).PTD_ms = PTDs_ms(pj);
            SpikeCounts.set(si).amp(ai).ptd(pj).trial_ids = tr(:).';
            SpikeCounts.set(si).amp(ai).ptd(pj).total_trials = numel(tr);
        end
    end
end

ConditionTrialIndex = zeros(n_Trials,1);
counters = zeros(size(uniqueComb,1),numel(Amps),numel(PTDs));
for t = 1:n_Trials
    counters(combClass(t),ampIdx(t),ptdIdx(t)) = counters(combClass(t),ampIdx(t),ptdIdx(t))+1;
    ConditionTrialIndex(t) = counters(combClass(t),ampIdx(t),ptdIdx(t));
end
TrialSummary = struct('AbsoluteTrialID',(1:n_Trials).','SetIndex',combClass(:), ...
    'AmplitudeIndex',ampIdx(:),'PTDIndex',ptdIdx(:),'ConditionTrialIndex',ConditionTrialIndex);
end

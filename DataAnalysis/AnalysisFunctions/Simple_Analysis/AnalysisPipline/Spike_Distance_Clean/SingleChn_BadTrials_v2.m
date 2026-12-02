%% ========================================================================
% BAD-TRIAL ENTRY FOR THE OTHER (ChB) SINGLE ELECTRODES - v2  (SingleChn_BadTrials_v2.m)
%
% PURPOSE
%   Record the final bad trials of every single-pulse electrode EXCEPT the
%   anchor (Ch1, done with BadTrial_Ch1_Single_v1) for all single datasets of
%   one animal, using the relative trial numbers shown on the figures of
%   Clean_ChB_Single_v1.m. One row per electrode, one column per amplitude.
%
% HOW TO FILL distance_bad_trials
%   Amps = [3 5 10];                       % the amplitude columns, in this order
%   distance_bad_trials(1).dataset_folder = '.../Xia_Linearity_S1_100_400um_Single1';
%   distance_bad_trials(1).bad = {
%     % StimCh   3 uA        5 uA        10 uA
%        3,      [2 9],      [],         [4];
%        5,      [],         [7],        [];
%   };
%   - a row = one electrode; its columns follow Amps
%   - [] = you looked at that condition and it has NO bad trials
%   - a (electrode, amplitude) you do not list is left UNTOUCHED (not reviewed)
%   - a listed condition REPLACES whatever was saved for it (final list, not a patch)
%   - only the electrodes / amplitudes you list are changed; everything else in the
%     dataset's _BadTrials_Response.mat (including Ch1) stays as it is
%
% OUTPUT
%   <base_name>_BadTrials_Response.mat in each dataset folder, same format as
%   BadTrial_ManualConfirm_v1 (BadConfirmed, AllBadAbsoluteTrialIDs,
%   SourceTrialCountFile). A timestamped backup of the previous file is kept.
%   After saving, per dataset it prints
%     - a summary of the bad trials per electrode and amplitude
%     - a REVIEW CHECKLIST: single-pulse conditions with no saved entry at all,
%       so a forgotten condition cannot be mistaken for "no bad trials"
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

Anchor_Channel = 1;              % handled by BadTrial_Ch1_Single_v1 (not allowed here)
Condition_Tolerance = 1e-4;
Create_Backup_If_Output_Exists = false;

Amps = [10];                 % amplitude columns of every bad-trial table below (uA)

distance_bad_trials = struct('dataset_folder',{},'bad',{});

distance_bad_trials(1).dataset_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_Single1';
distance_bad_trials(1).bad = {
  % StimCh   3 uA     5 uA     10 uA     ({} = nothing entered yet -> dataset skipped)
    3,       [19 22];  
    5,       [14 15 16];
    7,       [1 4 11 18 20 21];
    9,       [1 10 12 16 18];
};

distance_bad_trials(2).dataset_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_Single1';
distance_bad_trials(2).bad = {
  % StimCh   3 uA     5 uA     10 uA
  11,      [3 4 5 18];
  13,      [15 22 28 29];
  15,      [4 12 13 25];
};

%% =========================== APPLY EACH DATASET ========================

if isempty(distance_bad_trials), error('distance_bad_trials is empty.'); end
Amps = double(Amps(:).');
if isempty(Amps), error('Amps is empty.'); end

fprintf('\n============================================================\n');
fprintf('ChB SINGLE BAD TRIALS (v2) - %d dataset(s) | amplitude columns: %s uA\n', ...
    numel(distance_bad_trials),num2str(Amps));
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
    if isempty(bad_rows) || size(bad_rows,2) ~= 1+numel(Amps)
        error('Dataset %d: bad needs %d columns (StimCh + one per amplitude in Amps = [%s]) and at least one row.', ...
            d,1+numel(Amps),num2str(Amps));
    end

    [SpikeCounts,TrialSummary,sim_stim,base_name,exp_file] = trialTableFromExp_(dataset_folder,Electrode_Type);
    fprintf('Decoded from: %s\n',exp_file);

    if sim_stim ~= 1
        error('Dataset %d is not a single-pulse dataset (simultaneous_stim = %d).',d,sim_stim);
    end

    % ---- single-pulse set of every electrode ----
    nSets = numel(SpikeCounts.set);
    set_stim = nan(nSets,1);
    for ss = 1:nSets
        sc = SpikeCounts.set(ss).stim_channels;
        sc = sc(sc > 0);
        if numel(sc) == 1, set_stim(ss) = sc(1); end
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

    % ---- apply each electrode row, each amplitude column ----
    listed_stims = [];
    for r = 1:size(bad_rows,1)

        stim_ch = bad_rows{r,1};
        if ~isnumeric(stim_ch) || ~isscalar(stim_ch)
            error('Dataset %d, row %d: first column must be a single stim channel number.',d,r);
        end
        if stim_ch == Anchor_Channel
            error('Dataset %d, row %d: Ch%d is the anchor - enter it with BadTrial_Ch1_Single_v1.',d,r,Anchor_Channel);
        end
        if any(listed_stims == stim_ch)
            error('Dataset %d: Ch%d appears in more than one row.',d,stim_ch);
        end
        listed_stims(end+1) = stim_ch; %#ok<SAGROW>

        si = find(set_stim == stim_ch,1);
        if isempty(si)
            error('Dataset %d, row %d: no single-pulse set for Ch%d (available: %s).', ...
                d,r,stim_ch,num2str(set_stim(~isnan(set_stim)).'));
        end

        amp_values = [SpikeCounts.set(si).amp.amp_value];

        for k = 1:numel(Amps)

            trials_in = bad_rows{r,1+k};
            if ~isnumeric(trials_in)
                error('Dataset %d, Ch%d, %g uA: the trial list must be numeric, e.g. [2 9] or [].',d,stim_ch,Amps(k));
            end

            ai = find(abs(amp_values-Amps(k)) < Condition_Tolerance,1);
            if isempty(ai)
                error('Dataset %d, Ch%d: amp %g uA not found (available: %s).',d,stim_ch,Amps(k),num2str(amp_values));
            end
            pi = 1;     % single-pulse dataset: one PTD
            cond = SpikeCounts.set(si).amp(ai).ptd(pi);
            total_trials = cond.total_trials;

            final_trials = validate_trial_list(trials_in,total_trials,d,stim_ch,Amps(k));

            condition_mask = TrialSummary.SetIndex == si & ...
                TrialSummary.AmplitudeIndex == ai & ...
                TrialSummary.PTDIndex == pi;

            absolute_trial_ids = zeros(size(final_trials));
            for t = 1:numel(final_trials)
                trial_mask = condition_mask & TrialSummary.ConditionTrialIndex == final_trials(t);
                if sum(trial_mask) ~= 1
                    error('Dataset %d, Ch%d, %g uA: condition trial %d could not be uniquely matched.', ...
                        d,stim_ch,Amps(k),final_trials(t));
                end
                absolute_trial_ids(t) = TrialSummary.AbsoluteTrialID(trial_mask);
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
            for m = 1:numel(BadConfirmed)
                if BadConfirmed(m).set == si && ...
                        abs(BadConfirmed(m).amp-amp_values(ai)) < Condition_Tolerance && ...
                        abs(BadConfirmed(m).ptd_ms-cond.PTD_ms) < Condition_Tolerance
                    match_idx = m;
                    break;
                end
            end
            if isempty(match_idx)
                BadConfirmed(end+1) = R; %#ok<SAGROW>
            else
                BadConfirmed(match_idx) = R;
            end
        end
    end

    % ---- all-bad list + save ----
    AllBadAbsoluteTrialIDs = [];
    for m = 1:numel(BadConfirmed)
        AllBadAbsoluteTrialIDs = union(AllBadAbsoluteTrialIDs,BadConfirmed(m).absolute_trial_ids(:).');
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

    % ---- summary: bad trials per electrode x amplitude (all single-pulse sets) ----
    fprintf('\nSummary - bad trials per electrode and amplitude (bad/total; "-" = no saved entry):\n');
    fprintf('%-6s %-9s', 'Stim','Dist(um)');
    for k = 1:numel(Amps), fprintf(' %12s',sprintf('%g uA',Amps(k))); end
    fprintf('\n');
    missing = {};
    for ss = 1:nSets
        if isnan(set_stim(ss)), continue; end
        d_um = SpikeCounts.set(ss).distance_um;
        if isnan(d_um), dtxt = 'n/a'; else, dtxt = sprintf('%g',d_um); end
        fprintf('Ch%-4d %-9s',set_stim(ss),dtxt);
        for k = 1:numel(Amps)
            hit = find([BadConfirmed.set] == ss & abs([BadConfirmed.amp]-Amps(k)) < Condition_Tolerance,1);
            if isempty(hit)
                fprintf(' %12s','-');
                missing{end+1} = sprintf('Ch%d @ %g uA',set_stim(ss),Amps(k)); %#ok<SAGROW>
            else
                fprintf(' %12s',sprintf('%d/%d',BadConfirmed(hit).n_bad,BadConfirmed(hit).n_total_trials));
            end
        end
        fprintf('\n');
    end

    fprintf('\nREVIEW CHECKLIST (single-pulse conditions with NO saved entry):\n');
    if isempty(missing)
        fprintf('  none - every electrode and amplitude has been confirmed.\n');
    else
        fprintf('  %s\n',strjoin(missing,' | '));
        fprintf('  (these are NOT "no bad trials" - they have simply not been reviewed yet)\n');
    end
    fprintf('Total bad trials in this file (all sets): %d\n',numel(AllBadAbsoluteTrialIDs));
end

fprintf('\nDone. Re-run SingleChn_Check_v1 to check what is left.\n');

%% =========================== LOCAL FUNCTIONS ==========================

function trials = validate_trial_list(trials,total_trials,dataset_index,stim_ch,amp_value)
if isempty(trials)
    trials = [];
    return;
end
trials = unique(double(trials(:).'));
invalid = ~isfinite(trials) | trials < 1 | trials > total_trials | fix(trials) ~= trials;
if any(invalid)
    error('Dataset %d, Ch%d, %g uA: invalid relative trial numbers (must be 1-%d): %s', ...
        dataset_index,stim_ch,amp_value,total_trials,num2str(trials(invalid)));
end
end

function R = empty_confirmed_struct()
R = struct('set',{},'stimChannels',{},'stimOrderLabel',{},'stimType',{}, ...
    'amp',{},'ptd_ms',{},'distance_um',{},'distance_note',{},'n_total_trials',{}, ...
    'condition_trial_indices',{},'absolute_trial_ids',{},'good_condition_trial_indices',{}, ...
    'n_bad',{},'confirmed_at',{});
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

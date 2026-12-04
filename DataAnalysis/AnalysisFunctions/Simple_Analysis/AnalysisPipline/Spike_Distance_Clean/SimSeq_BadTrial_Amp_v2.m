%% ========================================================================
% BAD-TRIAL ENTRY FOR THE SIM / SEQ (PAIRED) DATASETS - ONE AMPLITUDE  (SimSeq_BadTrial_Amp_v2.m)
%   replaces SimSeq_BadTrial_Amp10uA_v1 / SimSeq_BadTrial_Amp5uA_v1: set Amp for each amplitude
%
% PURPOSE
%   Record the final bad trials of ONE amplitude of the paired datasets, from the
%   template printed by Clean_Paired_v2.m (section 5). The result goes to its own
%   file, tagged with the amplitude, e.g.  <base_name>_10uA_BadTrials_Response.mat
%   Singles are NOT touched (they keep the untagged _BadTrials_Response.mat).
%   Run it once per amplitude (change Amp only), always with the same rules.
%
% HOW A ROW READS  (paste the block printed by SimSeq_BadTrial_Check_Amp_v2, section 5b)
%   Amp = 10;                                  % the amplitude of this run (uA)
%   distance_bad_trials(1).dataset_folder = '.../Xia_Linearity_S1_100_400um_SimSeq1';
%   distance_bad_trials(1).bad = {
%     % StimCh    PTD(ms)  trials
%       [1 3],    0,       [4];
%       [1 3],    5,       [];
%       [3 1],    5,       [1 5];
%   };
%   StimCh = the two stim channels in FIRING ORDER ([1 3] = Ch1 first, [3 1] = Ch3 first;
%            for PTD 0 use the order the check script prints)
%   PTD    = 0 for simultaneous, otherwise the PTD in ms (e.g. 5)
%   A row whose StimCh / PTD does not exist in the dataset stops with an error.
%
%   [] = you looked at that condition and it has NO bad trials
%   a condition you do not list is left UNTOUCHED (not reviewed)
%   a listed condition REPLACES whatever was saved for it (final list, not a patch)
%
% TAG
%   Tag = 'auto' -> '<Amp>uA' (10 -> '10uA', 2.5 -> '2.5uA'). Use the same tag in
%   Clean_Paired_v2 (BadTrial_Tag) so the check reads this file. A trial of one
%   amplitude can never affect another amplitude, so the files stay independent.
%
% OUTPUT
%   <base_name>_<tag>_BadTrials_Response.mat in each dataset folder, same format as
%   BadTrial_ManualConfirm_v1 (BadConfirmed, AllBadAbsoluteTrialIDs,
%   SourceTrialCountFile). A timestamped backup of the previous file is kept.
%   The bad trials of a paired file only change the ACTUAL; the prediction is
%   unaffected. After saving, per dataset it prints
%     - bad / total trials of every condition at this amplitude, with exclusion rate
%     - the exclusion rate per distance and PTD (does one distance lose far
%       more than the others?) and a warning above Warn_Exclusion_Fraction
%     - a REVIEW CHECKLIST of conditions at this amplitude with no saved entry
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

Condition_Tolerance = 1e-4;
Distance_Tol_um = 1;
Create_Backup_If_Output_Exists = false;
Warn_Exclusion_Fraction = 0.30;   % warn when a condition loses more than this share of its trials

Amp = 10;                         % the ONE amplitude of this run (uA)
Tag = 'auto';                     % 'auto' -> '<Amp>uA'; or type your own, e.g. '10uA'

distance_bad_trials = struct('dataset_folder',{},'bad',{});

distance_bad_trials(1).dataset_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_100_400um_SimSeq1';
distance_bad_trials(1).bad = {
  % StimCh    PTD(ms)  trials       ({} = nothing entered yet -> dataset skipped)
  % 100um
  [1 3],     0,       [21 24 25];
  [1 3],     5,       [19 21 22 23 26];
  [3 1],     5,       [1 16 17 20 21 23];

  % 200um
  [1 5],     0,       [5 8 6 17 20 22 23 24 25 27 30];
  [1 5],     5,       [1 7 11 17 18 19 20 21 22 23];
  [5 1],     5,       [1 3 10 15 16 18 19 25];

  % 300um
  [1 7],     0,       [18 20 21 22 23 24 25 27 28];
  [1 7],     5,       [17 20 21 22 23 24 25];
  [7 1],     5,       [2 5 6 12 21 23 26 27];

  % 400um 
  [1 9],     0,       [2 3 8 10 11 14 23 24 25 26 27 28 ];
  [1 9],     5,       [11 13 15 17 18 21 24 26 29];
  [9 1],     5,       [2 19 21 22 23 24 25 26 28];

};

distance_bad_trials(2).dataset_folder = '/Volumes/MACData/Data/Data_Xia/DX042/Xia_Linearity_S1_500_700um_SimSeq1';
distance_bad_trials(2).bad = {
  % StimCh    PTD(ms)  trials
  % 500um 
  [1 11],    0,       [2 3 4 7 8 11 13 16 17 18 19 21 25 26 28];
  [1 11],    5,       [3 7 20 22 23 27];
  [11 1],    5,       [3 5 6 11 27 29];

  % 600um 
  [1 13],    0,       [2 3 5 6 16 21 22 30];
  [1 13],    5,       [7 10 16 18 20 23 29];
  [13 1],    5,       [3 4 6 10 11 16 19 20 26 29];

  % 700um 
  [1 15],    0,       [4 7 8 12 20 23 29];
  [1 15],    5,       [6 7 8 9 14 16 17 19 21 25 29];
  [15 1],    5,       [15 16 28];
};

%% =========================== APPLY EACH DATASET ========================

if isempty(distance_bad_trials), error('distance_bad_trials is empty.'); end
if ~(isnumeric(Amp) && isscalar(Amp) && Amp > 0), error('Amp must be one positive number (uA).'); end
Amp = double(Amp);
if ischar(Tag) && strcmpi(Tag,'auto'), Tag = sprintf('%guA',Amp); end
if ~(ischar(Tag) && ~isempty(Tag)), error('Tag must be a non-empty text (or ''auto'').'); end

fprintf('\n============================================================\n');
fprintf('PAIRED BAD TRIALS (one amplitude, v2) - %d dataset(s) | %g uA | tag ''%s''\n', ...
    numel(distance_bad_trials),Amp,Tag);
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
    if size(bad_rows,2) ~= 3
        error('Dataset %d: bad needs 3 columns {StimCh, PTD, [trials]} (this script handles one amplitude: Amp = %g).', ...
            d,Amp);
    end

    [SpikeCounts,TrialSummary,sim_stim,base_name,exp_file] = trialTableFromExp_(dataset_folder,Electrode_Type);
    fprintf('Decoded from: %s\n',exp_file);

    if sim_stim < 2
        error('Dataset %d is not a paired dataset (simultaneous_stim = %d).',d,sim_stim);
    end

    % ---- describe every two-channel set: distance and order (1 = lower channel first) ----
    nSets = numel(SpikeCounts.set);
    set_dist = nan(nSets,1);
    set_ord  = nan(nSets,1);
    for ss = 1:nSets
        sc = SpikeCounts.set(ss).stim_channels;
        sc = sc(sc > 0);
        if numel(sc) ~= 2, continue; end
        set_dist(ss) = SpikeCounts.set(ss).distance_um;
        if sc(1) < sc(2), set_ord(ss) = 1; else, set_ord(ss) = 2; end
    end

    % ---- existing saved file ----
    output_path = fullfile(dataset_folder,sprintf('%s_%s_BadTrials_Response.mat',base_name,Tag));

    BadConfirmed = empty_confirmed_struct();
    if isfile(output_path)
        ExistingLoad = load(output_path,'BadConfirmed');
        if isfield(ExistingLoad,'BadConfirmed')
            BadConfirmed = ExistingLoad.BadConfirmed;
            fprintf('Existing %s file found (%d condition(s) already confirmed).\n',Tag,numel(BadConfirmed));
        else
            warning('Existing output file has no BadConfirmed - starting fresh.');
        end
    else
        fprintf('No existing %s file - this run creates it.\n',Tag);
    end

    % ---- apply each row (stim channels in firing order, PTD) ----
    set_stims = cell(nSets,1);
    for ss = 1:nSets
        sc = SpikeCounts.set(ss).stim_channels;  set_stims{ss} = double(sc(sc > 0));
    end
    used_keys = zeros(0,3);
    for r = 1:size(bad_rows,1)

        st_v = double(bad_rows{r,1}); ptd_v = bad_rows{r,2};
        if ~(isnumeric(st_v) && numel(st_v) == 2 && all(st_v == fix(st_v)) && isnumeric(ptd_v) && isscalar(ptd_v))
            error('Dataset %d, row %d: StimCh must be two channel numbers, e.g. [1 3], and PTD one number.',d,r);
        end
        st_v = st_v(:).';
        if any(all(abs(used_keys-[st_v ptd_v]) < 1e-9,2))
            error('Dataset %d, row %d: the same StimCh / PTD appears in more than one row.',d,r);
        end
        used_keys(end+1,:) = [st_v ptd_v]; %#ok<SAGROW>

        si = find(cellfun(@(x) isequal(x,st_v),set_stims),1);
        if isempty(si)
            avail = strjoin(cellfun(@(x) mat2str(x),set_stims(cellfun(@numel,set_stims) == 2),'UniformOutput',false),' ');
            error('Dataset %d, row %d: no stim set %s (firing order matters). Sets in this dataset: %s',d,r,mat2str(st_v),avail);
        end
        dist_v = set_dist(si);  ord_v = set_ord(si);
        amp_values = [SpikeCounts.set(si).amp.amp_value];

        for k = 1   % single amplitude (loop kept so the block below is unchanged)

            trials_in = bad_rows{r,3};
            if ~isnumeric(trials_in)
                error('Dataset %d, row %d, %g uA: the trial list must be numeric, e.g. [2 9] or [].',d,r,Amp);
            end

            ai = find(abs(amp_values-Amp) < Condition_Tolerance,1);
            if isempty(ai)
                error('Dataset %d, row %d: amp %g uA not found (available: %s).',d,r,Amp,num2str(amp_values));
            end
            ptd_values = [SpikeCounts.set(si).amp(ai).ptd.PTD_ms];
            pi = find(abs(ptd_values-ptd_v) < Condition_Tolerance,1);
            if isempty(pi)
                error('Dataset %d, row %d (%g um, Order %d, %g uA): PTD %g ms does not exist here (available: %s).', ...
                    d,r,dist_v,ord_v,Amp,ptd_v,num2str(ptd_values));
            end
            cond = SpikeCounts.set(si).amp(ai).ptd(pi);
            total_trials = cond.total_trials;

            final_trials = validate_trial_list(trials_in,total_trials,d,r,Amp);

            condition_mask = TrialSummary.SetIndex == si & ...
                TrialSummary.AmplitudeIndex == ai & ...
                TrialSummary.PTDIndex == pi;

            absolute_trial_ids = zeros(size(final_trials));
            for t = 1:numel(final_trials)
                trial_mask = condition_mask & TrialSummary.ConditionTrialIndex == final_trials(t);
                if sum(trial_mask) ~= 1
                    error('Dataset %d, row %d, %g uA: condition trial %d could not be uniquely matched.', ...
                        d,r,Amp,final_trials(t));
                end
                absolute_trial_ids(t) = TrialSummary.AbsoluteTrialID(trial_mask);
            end
            absolute_trial_ids = sort(unique(absolute_trial_ids));

            if abs(cond.PTD_ms) < Condition_Tolerance, stim_type = 'simultaneous'; else, stim_type = 'sequential'; end

            R = empty_confirmed_struct();
            R(1).set = si;
            R(1).stimChannels = SpikeCounts.set(si).stim_channels;
            R(1).stimOrderLabel = SpikeCounts.set(si).set_name;
            R(1).stimType = stim_type;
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
        backup_path = fullfile(dataset_folder,sprintf('%s_%s_BadTrials_Response_BACKUP_%s.mat', ...
            base_name,Tag,datestr(now,'yyyymmdd_HHMMSS')));
        copyfile(output_path,backup_path);
        fprintf('Backup of previous file: %s\n',backup_path);
    end

    SourceExpFile = exp_file;
    save(output_path,'BadConfirmed','AllBadAbsoluteTrialIDs','SourceExpFile','-v7.3');
    fprintf('Saved: %s\n',output_path);

    % ---- summary per condition ----
    fprintf('\nSummary at %g uA - bad/total trials per condition ("-" = no saved entry):\n',Amp);
    fprintf('%-9s %-6s %-14s %-9s %-4s %14s\n','Dist(um)','Order','Stim order','PTD(ms)','Set',sprintf('%g uA',Amp));

    [~,set_order_print] = sortrows([set_dist,set_ord]);
    missing = {};
    warn_list = {};
    dist_tot = containers.Map('KeyType','char','ValueType','any');   % key 'dist|ptd' -> [bad total]

    for q = 1:numel(set_order_print)
        ss = set_order_print(q);
        if isnan(set_dist(ss)), continue; end
        ptd_all = unique(cell2mat(arrayfun(@(a) [a.ptd.PTD_ms],SpikeCounts.set(ss).amp,'UniformOutput',false)));
        for pt = ptd_all(:).'
            fprintf('%-9g %-6d %-14s %-9g %-4d',set_dist(ss),set_ord(ss),SpikeCounts.set(ss).set_name,pt,ss);
            row_bad = 0; row_tot = 0;
            for k = 1
                hit = find([BadConfirmed.set] == ss & abs([BadConfirmed.amp]-Amp) < Condition_Tolerance & ...
                    abs([BadConfirmed.ptd_ms]-pt) < Condition_Tolerance,1);
                if isempty(hit)
                    fprintf(' %14s','-');
                    ai_chk = find(abs([SpikeCounts.set(ss).amp.amp_value]-Amp) < Condition_Tolerance,1);
                    if ~isempty(ai_chk)
                        pv = [SpikeCounts.set(ss).amp(ai_chk).ptd.PTD_ms];
                        if any(abs(pv-pt) < Condition_Tolerance)
                            missing{end+1} = sprintf('%s (%g um), PTD %g, %g uA',SpikeCounts.set(ss).set_name,set_dist(ss),pt,Amp); %#ok<SAGROW>
                        end
                    end
                else
                    nb = BadConfirmed(hit).n_bad; nt = BadConfirmed(hit).n_total_trials;
                    fprintf(' %14s',sprintf('%d/%d (%.0f%%)',nb,nt,100*nb/nt));
                    row_bad = row_bad+nb; row_tot = row_tot+nt;
                    if nt > 0 && nb/nt > Warn_Exclusion_Fraction
                        warn_list{end+1} = sprintf('%g um, Order %d, PTD %g, %g uA: %d/%d (%.0f%%)', ...
                            set_dist(ss),set_ord(ss),pt,Amp,nb,nt,100*nb/nt); %#ok<SAGROW>
                    end
                end
            end
            fprintf('\n');
            key = sprintf('%g|%g',set_dist(ss),pt);
            if isKey(dist_tot,key), v = dist_tot(key); else, v = [0 0]; end
            dist_tot(key) = v+[row_bad row_tot];
        end
    end

    % ---- exclusion rate per distance and PTD ----
    fprintf('\nExclusion rate per distance and PTD (all stim orders, %g uA, conditions with a saved entry):\n',Amp);
    keys_all = keys(dist_tot);
    parsed = nan(numel(keys_all),2);
    for q = 1:numel(keys_all)
        tk = sscanf(keys_all{q},'%f|%f');
        parsed(q,:) = tk(:).';
    end
    [~,oo] = sortrows(parsed);
    fprintf('%-9s %-9s %12s\n','Dist(um)','PTD(ms)','excluded');
    for q = oo(:).'
        v = dist_tot(keys_all{q});
        if v(2) > 0
            fprintf('%-9g %-9g %12s\n',parsed(q,1),parsed(q,2),sprintf('%d/%d (%.0f%%)',v(1),v(2),100*v(1)/v(2)));
        end
    end

    if ~isempty(warn_list)
        fprintf('\nWARNING - conditions that lost more than %.0f%% of their trials:\n',100*Warn_Exclusion_Fraction);
        fprintf('  %s\n',strjoin(warn_list,'\n  '));
    end

    fprintf('\nREVIEW CHECKLIST (paired conditions at %g uA with NO saved entry):\n',Amp);
    if isempty(missing)
        fprintf('  none - every condition has been confirmed.\n');
    else
        fprintf('  %s\n',strjoin(missing,'\n  '));
        fprintf('  (these are NOT "no bad trials" - they have simply not been reviewed yet)\n');
    end
    fprintf('Total bad trials in this file: %d\n',numel(AllBadAbsoluteTrialIDs));
end

fprintf('\nDone. Re-run SimSeq_BadTrial_Check_Amp_v1 (Amp_To_Clean = %g) to check what is left.\n',Amp);

%% =========================== LOCAL FUNCTIONS ==========================

function trials = validate_trial_list(trials,total_trials,dataset_index,row_index,amp_value)
if isempty(trials)
    trials = [];
    return;
end
trials = unique(double(trials(:).'));
invalid = ~isfinite(trials) | trials < 1 | trials > total_trials | fix(trials) ~= trials;
if any(invalid)
    error('Dataset %d, row %d, %g uA: invalid relative trial numbers (must be 1-%d): %s', ...
        dataset_index,row_index,amp_value,total_trials,num2str(trials(invalid)));
end
end

function txt = list_sets(SpikeCounts,set_dist,set_ord)
parts = {};
for ss = 1:numel(SpikeCounts.set)
    if isnan(set_dist(ss)), continue; end
    parts{end+1} = sprintf('%g um / Order %d (%s)',set_dist(ss),set_ord(ss),SpikeCounts.set(ss).set_name); %#ok<AGROW>
end
txt = strjoin(parts,'; ');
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

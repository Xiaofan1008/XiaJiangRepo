%% ============================================================
%   LINKEDIN VERSION: NORMALIZED RECRUITMENT CURVE (Sim vs Seq)
%   Based on: IEEE_TBME/Total_Spike_Count_Stat_BW_v1.m (left unchanged)
%   - Data aggregation, SEM and statistics are identical to the paper script.
%   - Changes are visual only, for the Monash "PhD in Focus" LinkedIn post:
%       * Colours match Figure 1 panels (Simultaneous = orange, Sequential = blue)
%       * Individual dataset dots and significance stars hidden (toggles below)
%       * Plain-language axis labels (size, fonts and line widths same as paper)
%       * Exports SVG (editable in PowerPoint: Insert > Pictures, then
%         right-click > Convert to Shape) and a 600 dpi PNG
% ============================================================
clear;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ================= 1. USER SETTINGS =================
% --- STATISTICAL FILTERS ---
% 1. Physiological Threshold: Ignore amps below this (e.g., < 1.5 uA)
stats_phys_threshold = 1; 

% 2. Magnitude Threshold: Ignore if difference (Seq - Sim) is small
%    Suggestion: 0.2 (Filters out 1.0uA where diff is ~0.19)
stats_mag_threshold  = 0.35;  

% 3. Bonferroni Correction: Divide p-value cutoffs by this number
%    (Usually equal to number of comparisons, e.g., 9 amplitudes)
bonferroni_n = 11; 

% 4. Minimum Sample Size for Stats (Limit dataset number)
stats_min_n_threshold = 6; 

% List all result files to include in the Grand Average

file_paths = {
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX018/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX018/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX018/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX018/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim2.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX016/Result_SpikeNormGlobalRef_5uA_5ms_Xia_Exp1_Seq_Full_1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX016/Result_SpikeNormGlobalRef_5uA_5ms_Xia_Exp1_Seq_Full_2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX016/Result_SpikeNormGlobalRef_5uA_5ms_Xia_Exp1_Seq_Full_3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX016/Result_SpikeNormGlobalRef_5uA_5ms_Xia_Exp1_Seq_Full_4.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim5.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim6.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX015/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim7.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX014/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX014/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX014/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX014/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX014/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim5.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX014/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Seq_Sim6.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim5.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim6.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim7.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX013/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Seq_Sim8.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX012/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX012/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX012/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim6.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim5.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim6.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim7.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim8.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX011/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim9.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim4.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim5.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim6.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim7.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX010/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim8.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX009/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX009/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim5.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX006/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX006/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX006/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX006/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim4.mat';
    
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/SpikeCount/DX005/Result_SpikeNormGlobalRef_5uA_Zeroed_5ms_Xia_Exp1_Sim.mat';
};

% --- LinkedIn display settings ---
show_scatter = false;   % individual dataset points (paper: shown)
show_stars   = false;   % significance stars (stats still printed in Command Window)
plain_labels = true;    % true: "Current (uA)" / "Neural response (normalized)"
show_axis_labels = false;  % paper script has no axis labels (added in PowerPoint); true = draw them here

col_sim = [0.89 0.45 0.20];   % orange  (Simultaneous, matches Figure 1 peach panel)
col_seq = [0.13 0.47 0.71];   % blue    (Sequential,   matches Figure 1 blue panel)

font_size  = 14;   % pt, same as paper figure
line_width = 2;   % same as paper figure
marker_sz  = 7;    % same as paper figure
fig_size_cm = [9 9];   % width x height, same as paper figure (IEEE single column)

% SEM denominator. Paper script uses a fixed sqrt(10).
% Keep 'paper' so the LinkedIn figure matches the published one.
sem_mode = 'paper';      % 'paper' = sqrt(10); 'n' = sqrt(number of datasets at that amplitude)
if strcmp(sem_mode, 'paper'), sem_n = @(n) 10; else, sem_n = @(n) n; end

% Save settings
save_figure = true;
save_dir    = '/Users/xiaofan/Desktop/PhD Study/Paper/Paper1_IEEE_TBME/Figures/LinkedIn_Figures';
fig_name    = 'LinkedIn_Total_Spike_Count_v1';   % no extension: saves .svg and .png

%% ================= 2. AGGREGATE DATA =================
fprintf('Processing %d datasets...\n', length(file_paths));

Pool_Sim = []; Pool_Seq = [];
Pool_Paired = []; % [NEW] Initialize Paired Pool for Signed Rank Test

for i = 1:length(file_paths)
    if ~exist(file_paths{i}, 'file'), continue; end
    D = load(file_paths{i}); if ~isfield(D, 'ResultNorm'), continue; end
    R = D.ResultNorm; Amps = R.Amps; 
    
    sim_ds_mean = squeeze(mean(mean(R.Norm_Sim, 3, 'omitnan'), 1, 'omitnan'));
    
    seq_raw = R.Norm_Seq;
    if ndims(seq_raw) == 4
        seq_ds_mean = squeeze(mean(mean(mean(seq_raw, 4, 'omitnan'), 3, 'omitnan'), 1, 'omitnan'));
    else
        seq_ds_mean = squeeze(mean(mean(seq_raw, 3, 'omitnan'), 1, 'omitnan'));
    end
    
    % Store with 0-force logic
    for a = 1:length(Amps)
        if abs(Amps(a)) < 0.001, v_sim=0; v_seq=0;
        else, v_sim=sim_ds_mean(a); v_seq=seq_ds_mean(a); end
        
        % Unpaired Pools (For Plotting)
        if ~isnan(v_sim), Pool_Sim = [Pool_Sim; Amps(a), v_sim]; end
        if ~isnan(v_seq), Pool_Seq = [Pool_Seq; Amps(a), v_seq]; end
        
        % [NEW] Paired Pool (For Statistics)
        % Only store if BOTH Sim and Seq are valid
        if ~isnan(v_sim) && ~isnan(v_seq)
             Pool_Paired = [Pool_Paired; Amps(a), v_sim, v_seq]; 
        end
    end
end

%% ================= 3. STATS & VECTORS =================
Unique_Amps = unique([Pool_Sim(:,1); Pool_Seq(:,1)]);
Unique_Amps = sort(Unique_Amps);
if Unique_Amps(1) ~= 0, Unique_Amps = [0; Unique_Amps]; end

Grand_Sim_Mean = []; Grand_Sim_SEM = [];
Grand_Seq_Mean = []; Grand_Seq_SEM = [];

for k = 1:length(Unique_Amps)
    amp = Unique_Amps(k);
    
    vs = Pool_Sim(Pool_Sim(:,1)==amp, 2);
    if isempty(vs) && amp==0, vs=0; end
    Grand_Sim_Mean(k) = mean(vs); Grand_Sim_SEM(k) = std(vs)/sqrt(sem_n(numel(vs)));
    
    vq = Pool_Seq(Pool_Seq(:,1)==amp, 2);
    if isempty(vq) && amp==0, vq=0; end
    Grand_Seq_Mean(k) = mean(vq); Grand_Seq_SEM(k) = std(vq)/sqrt(sem_n(numel(vq)));
end

%% ================= 4. PLOT =================
figure('Units', 'centimeters', 'Position', [2, 2, fig_size_cm], 'Color', 'w', 'PaperPositionMode', 'auto'); hold on;

% A. Scatter (optional)
if show_scatter
    jitter_w = 0.4;
    for i = 1:size(Pool_Seq, 1)
        scatter(Pool_Seq(i,1)+(rand-0.5)*jitter_w, Pool_Seq(i,2), 12, col_seq, 's', 'filled', 'MarkerFaceAlpha', 0.25, 'HandleVisibility', 'off');
    end
    for i = 1:size(Pool_Sim, 1)
        scatter(Pool_Sim(i,1)+(rand-0.5)*jitter_w, Pool_Sim(i,2), 12, col_sim, 'o', 'LineWidth', 0.7, 'MarkerEdgeAlpha', 0.35, 'HandleVisibility', 'off');
    end
end

% B. Main curves
errorbar(Unique_Amps, Grand_Sim_Mean, Grand_Sim_SEM, '.', 'Color', col_sim, 'LineWidth', 1.2, 'CapSize', 8, 'HandleVisibility', 'off');
p1 = plot(Unique_Amps, Grand_Sim_Mean, '--o', 'Color', col_sim, 'LineWidth', line_width, ...
    'MarkerSize', marker_sz, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', col_sim, 'DisplayName', 'Simultaneous');
errorbar(Unique_Amps, Grand_Seq_Mean, Grand_Seq_SEM, '.', 'Color', col_seq, 'LineWidth', 1.2, 'CapSize', 8, 'HandleVisibility', 'off');
p2 = plot(Unique_Amps, Grand_Seq_Mean, '-s', 'Color', col_seq, 'LineWidth', line_width, ...
    'MarkerSize', marker_sz, 'MarkerFaceColor', col_seq, 'MarkerEdgeColor', col_seq, 'DisplayName', 'Sequential');

% --- 4b. STATS with TRIPLE FILTER (Bonferroni + Phys + Magnitude) ---
fprintf('\n=== STATS FILTERING (Paired Signed Rank) ===\n');
fprintf('1. Phys Threshold > %.1f uA\n', stats_phys_threshold);
fprintf('2. Mag Threshold > %.2f (Seq-Sim)\n', stats_mag_threshold);
fprintf('3. Bonferroni N = %d (Stricter P-values)\n', bonferroni_n);
fprintf('4. Min N = %d (Data Limit)\n', stats_min_n_threshold);

for k = 1:length(Unique_Amps)
    amp = Unique_Amps(k);
    if amp == 0, continue; end
    
    current_pairs = Pool_Paired(abs(Pool_Paired(:,1)-amp)<0.001, :);
    data_s = current_pairs(:, 2);
    data_q = current_pairs(:, 3);
    
    n_pairs = length(data_s);
    
    if n_pairs < stats_min_n_threshold
        fprintf('Amp %.1f: Skipped (Low N=%d)\n', amp, n_pairs);
        continue;
    end
    
    if amp <= stats_phys_threshold
        fprintf('Amp %.1f: Skipped (Below Phys Threshold)\n', amp);
        continue; 
    end
    
    mean_diff = abs(mean(data_q) - mean(data_s))/mean(data_s);
    if mean_diff < stats_mag_threshold
        fprintf('Amp %.1f: Skipped (Diff %.3f < %.2f)\n', amp, mean_diff, stats_mag_threshold);
        continue;
    end
    
    p = signrank(data_s, data_q);
    p = p * bonferroni_n;
    
    txt = '';
    % if p < (0.001) && amp >=4, txt = '***';
    % elseif p < (0.01) && amp >=2, txt = '**';
    % elseif p < (0.05), txt = '*';
    % end

    if p < (0.001), txt = '***';
    elseif p < (0.01), txt = '**';
    elseif p < (0.05), txt = '*';
    end
    
    if ~isempty(txt)
        y_top = max(mean(data_s)+std(data_s)/sqrt(n_pairs), mean(data_q)+std(data_q)/sqrt(n_pairs));
        % [MODIFIED 2] Reduced star font size to 10pt (so they don't look massive) and changed to Arial
        if show_stars
            text(amp, y_top + 0.15, txt, 'FontSize', 12, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontName', 'Arial', 'Color', [0.25 0.25 0.25]);
        end
        fprintf('Amp %.1f: MARKED with %s (p=%.10f, Diff=%.3f)\n', amp, txt, p, mean_diff);
    else
        fprintf('Amp %.1f: Not Significant (p=%.10f)\n', amp, p);
    end
end

% --- Formatting ---
box off;
set(gca, 'FontSize', font_size, 'FontName', 'Arial', 'TickDir', 'out', 'LineWidth', 1.2, ...
    'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15]);
axis square;

if ~show_axis_labels
    % no axis labels, same as paper figure
elseif plain_labels
    xlabel('Current (µA)', 'FontSize', font_size, 'FontName', 'Arial');
    ylabel('Neural response (normalized)', 'FontSize', font_size, 'FontName', 'Arial');
else
    xlabel('Amplitude (µA)', 'FontSize', font_size, 'FontName', 'Arial');
    ylabel('Normalized spike count (a.u.)', 'FontSize', font_size, 'FontName', 'Arial');
end

legend([p1, p2], 'Location', 'northwest', 'Box', 'off', 'FontSize', font_size, 'FontName', 'Arial');

xlim([0, max(Unique_Amps)]);
xticks([0 2 4 6 8 10]);
ylim([0 2]);
yticks([0 0.4 0.8 1.2 1.6 2.0]);

%% ================= 5. SAVE =================
if save_figure
    if ~exist(save_dir, 'dir'), mkdir(save_dir); end
    base = fullfile(save_dir, fig_name);
    print(gcf, [base '.svg'], '-dsvg');               % vector, editable in PowerPoint
    exportgraphics(gcf, [base '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
    fprintf('Figure saved to:\n  %s.svg\n  %s.png\n', base, base);
end

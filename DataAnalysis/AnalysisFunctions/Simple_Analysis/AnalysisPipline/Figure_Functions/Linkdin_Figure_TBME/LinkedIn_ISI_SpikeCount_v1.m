%% ============================================================
%   LINKEDIN VERSION: Spike Count vs ISI (Within-Set Max Normalized)
%   Based on: IEEE_TBME/ISI_spikecout/SpikeCount_MaxRepsNorm_v1.m (left unchanged)
%   - Data, normalization, SEM and statistics are identical to the paper script.
%   - Figure size, fonts and line widths are identical to the paper script.
%   - Changes are visual only, for the Monash "PhD in Focus" LinkedIn post:
%       * Both curves are sequential stimulation -> both drawn in blue
%         (light blue = 5 uA, dark blue = 10 uA), solid lines, filled markers.
%         This avoids clashing with the spike count figure, where
%         open/dashed = Simultaneous and filled/solid = Sequential.
%       * Optional: ISI = 0 ms points (simultaneous) in orange (off by default)
%       * 0 ms markers drawn unclipped on the y-axis (optional x-axis gap via x_pad)
%       * Exports SVG (editable in PowerPoint) and a 600 dpi PNG
% ============================================================
clear;
addpath(genpath('/Volumes/MACData/Data/Data_Xia/AnalysisFunctions'));

%% ================= USER SETTINGS ============================
% 1. Define your datasets here. 
dataset_files = {
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX014/Result_SpikeCount_FixWin_DX014_5_10uA_Xia_Seq_Sim1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX014/Result_SpikeCount_FixWin_DX014_5_10uA_Xia_Seq_Sim3.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX016/Result_SpikeCount_FixWin_DX016_10uA_Xia_Exp1_Seq_Full_3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX016/Result_SpikeCount_FixWin_DX016_10uA_Xia_Exp1_Seq_Full_4.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX018/Result_SpikeCount_FixWin_DX018_5_10uA_Xia_ISI_SimSeq2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX018/Result_SpikeCount_FixWin_DX018_10uA_Xia_ISI_SimSeq1.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX019/Result_SpikeCount_FixWin_DX019_5_10uA_Xia_ISI_SimSeq1.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_5_10uA_Xia_ISI_SimSeq1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_5_10uA_Xia_ISI_SimSeq2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_5_10uA_Xia_ISI_SimSeq3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_10uA_Xia_ISI_10uA_SimSeq1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_10uA_Xia_ISI_10uA_SimSeq2.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_10uA_Xia_ISI_10uA_SimSeq3.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX020/Result_SpikeCount_FixWin_DX020_5_10uA_Xia_ISI_SimSeq2.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX021/Result_SpikeCount_FixWin_DX021_5_10uA_Xia_ISI_SimSeq1.mat';
    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX021/Result_SpikeCount_FixWin_DX021_5_10uA_Xia_ISI_SimSeq2.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX022/Result_SpikeCount_FixWin_DX022_10uA_Xia_ISI_10uA_SimSeq1.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX023/Result_SpikeCount_FixWin_DX023_10uA_Xia_ISI_10uA_SinSeq1.mat';

    '/Volumes/MACData/Data/Data_Xia/Analyzed_Results/Multi_ISIs_SpikeCount/DX024/Result_SpikeCount_FixWin_DX024_10uA_Xia_ISI_10uA_SimSeq1.mat';
};


% 2. Plotting Aesthetics
line_width = 2;
marker_size = 7;
cap_size = 8;

% --- Paper Figure Settings ---
fig_width_cm  = 9;     % IEEE single-column width
fig_height_cm = 9;     % slightly shorter than square
axis_fontsize = 14;
label_fontsize = 16;
title_fontsize = 10;
legend_fontsize = 14;
axis_linewidth = 1.2;
font_name = 'Arial';

% 3. Statistical Settings
stats_target_Amp = 10; 
friedman_target_ISIs = [0 5 9 10 12 15];

% 4. Normalization Settings
% Each set will be divided by its own maximum response across all
% available amplitudes and ISIs (including ISI = 0 sim condition).
min_valid_denominator = 0;

% 5. LinkedIn colours (match Figure 1 panels and the spike count figure)
col_5uA  = [0.42 0.68 0.90];   % light blue  (Sequential, 5 uA)
col_10uA = [0.13 0.47 0.71];   % dark blue   (Sequential, 10 uA; same blue as spike count figure)
col_sim  = [0.89 0.45 0.20];   % orange      (ISI = 0 ms = Simultaneous)
mark_isi0_as_sim = false;      % true = colour the 0 ms points orange (looked cluttered, off by default)
x_pad = 0;                     % 0 = axis starts at 0 like the paper; e.g. 0.8 adds a small gap
show_axis_labels = false;      % paper script has no axis labels (added in PowerPoint)

% 6. Figure Saving
save_figures = true;
save_dir  = '/Users/xiaofan/Desktop/PhD Study/Paper/Paper1_IEEE_TBME/Figures/LinkedIn_Figures';
save_name = 'LinkedIn_ISI_SpikeCount';   % saves .svg and .png
save_dpi  = 600;

%% =================== 1. SCOUT LOOP (Build Master Union) ====================
fprintf('Scanning datasets to build Union Map...\n');
Union_Amps = [];
Union_ISIs = [];
max_Sets   = 0;
nFiles     = length(dataset_files);

for k = 1:nFiles
    load(dataset_files{k}, 'ResultFR');
    
    Union_Amps = union(Union_Amps, ResultFR.Metadata.TargetAmps);
    Union_ISIs = union(Union_ISIs, ResultFR.Metadata.TargetISIs);
    
    if isfield(ResultFR.Metadata, 'Stimulation_Sets')
        max_Sets = max(max_Sets, size(ResultFR.Metadata.Stimulation_Sets, 1));
    else
        max_Sets = max(max_Sets, size(ResultFR.SpikeCounts.Sim, 3));
    end
end

fprintf('Union Amplitudes found: %s uA\n', num2str(Union_Amps));
fprintf('Union ISIs found: %s ms\n', num2str(Union_ISIs));

Pop_Data = nan(length(Union_Amps), length(Union_ISIs), max_Sets, nFiles);

%% ================= 2. GATHER & NORMALIZE (The Core Engine) =============
fprintf('\nExtracting and Normalizing Data...\n');
for k = 1:nFiles
    fprintf('  Processing File %d/%d...\n', k, nFiles);
    
    load(dataset_files{k}, 'ResultFR');
    sim_data = ResultFR.SpikeCounts.Sim;
    seq_data = ResultFR.SpikeCounts.Seq;
    nSets_this = size(sim_data, 3);
    
    this_Amps = ResultFR.Metadata.TargetAmps;
    this_ISIs = ResultFR.Metadata.TargetISIs;
    
    animal_means = nan(length(Union_Amps), length(Union_ISIs), nSets_this);
    
    for ss = 1:nSets_this
        for a = 1:length(Union_Amps)
            amp_val = Union_Amps(a);
            
            ai_local = find(abs(this_Amps - amp_val) < 0.001);
            if isempty(ai_local), continue; end
            
            for p = 1:length(Union_ISIs)
                isi_val = Union_ISIs(p);
                
                if isi_val == 0
                    ch_data = sim_data(:, ai_local, ss);
                else
                    pi_local = find(abs(this_ISIs - isi_val) < 0.001);
                    if isempty(pi_local), continue; end
                    ch_data = seq_data(:, ai_local, ss, pi_local);
                end
                
                animal_means(a, p, ss) = nanmean(ch_data);
            end
        end
    end
    
    % ========================================================
    % MODIFIED: Within-set max normalization
    % Each set is divided by its own maximum response across
    % all amplitudes and all ISIs available in that set.
    % ========================================================
    for ss = 1:nSets_this
        this_set_matrix = animal_means(:, :, ss);
        this_set_max = max(this_set_matrix(:), [], 'omitnan');
        
        if ~isnan(this_set_max) && this_set_max > min_valid_denominator
            Pop_Data(:, :, ss, k) = this_set_matrix / this_set_max;
        else
            fprintf('    -> Warning: Set %d has invalid or 0 maximum response. Skipping normalization for this set.\n', ss);
        end
    end
end

%% =================== 3. POPULATION STATISTICS =================
fprintf('\nCalculating Population Mean and SEM...\n');

% First average across sets within each file
Pop_Data_Pooled = nanmean(Pop_Data, 3);

% Then average across files
Pop_Mean = nanmean(Pop_Data_Pooled, 4);
Pop_N    = sum(~isnan(Pop_Data_Pooled), 4);
Pop_Std  = nanstd(Pop_Data_Pooled, 0, 4);
% Pop_SEM  = Pop_Std ./ sqrt(Pop_N);
Pop_SEM  = Pop_Std ./ sqrt(3); 
% Pop_SEM  = Pop_Std./sqrt(1);

%% =================== 3.5 STATISTICAL TEST (REDUCED FRIEDMAN) =================
target_a_idx = find(abs(Union_Amps - stats_target_Amp) < 0.001);

if ~isempty(target_a_idx)
    fprintf('\n--------------------------------------------------\n');
    fprintf('Running Reduced Friedman Test for %.1f uA\n', stats_target_Amp);
    fprintf('Matched unit: File x Set\n');
    fprintf('Requested ISIs: %s ms\n', num2str(friedman_target_ISIs));
    fprintf('--------------------------------------------------\n');
    
    % --------------------------------------------------
    % Map requested ISIs onto the Union_ISIs index
    % --------------------------------------------------
    friedman_idx = [];
    friedman_ISIs_found = [];
    
    for ii = 1:length(friedman_target_ISIs)
        idx = find(abs(Union_ISIs - friedman_target_ISIs(ii)) < 0.001);
        if ~isempty(idx)
            friedman_idx(end+1) = idx; %#ok<SAGROW>
            friedman_ISIs_found(end+1) = Union_ISIs(idx); %#ok<SAGROW>
        else
            fprintf('  Warning: ISI %.1f ms not found in Union_ISIs. Skipped.\n', friedman_target_ISIs(ii));
        end
    end
    
    if length(friedman_idx) < 2
        fprintf('Not enough ISIs found for Friedman test.\n');
    else
        fprintf('Using reduced ISIs: %s ms\n', num2str(friedman_ISIs_found));
        
        % ========================================================
        % Build matched matrix:
        %   rows    = File x Set
        %   columns = reduced ISIs only
        % ========================================================
        Friedman_Matrix = [];
        Friedman_FileID = [];
        Friedman_SetID  = [];
        
        for k = 1:nFiles
            this_file_data = Pop_Data(target_a_idx, :, :, k);   % [1 x ISI x Set]
            this_file_data = squeeze(this_file_data);           % [ISI x Set] or [ISI x 1]
            
            if isempty(this_file_data)
                continue;
            end
            
            if isvector(this_file_data)
                this_file_data = this_file_data(:);
            end
            
            nSets_this = size(this_file_data, 2);
            
            for ss = 1:nSets_this
                this_row_full = this_file_data(:, ss)';                  % [1 x all ISIs]
                this_row_red  = this_row_full(friedman_idx);             % [1 x reduced ISIs]
                
                % Keep only complete matched rows for reduced ISI set
                if all(~isnan(this_row_red))
                    Friedman_Matrix = [Friedman_Matrix; this_row_red]; %#ok<SAGROW>
                    Friedman_FileID = [Friedman_FileID; k]; %#ok<SAGROW>
                    Friedman_SetID  = [Friedman_SetID; ss]; %#ok<SAGROW>
                end
            end
        end
        
        fprintf('Total matched File x Set units included: %d\n', size(Friedman_Matrix, 1));
        fprintf('Number of reduced ISIs compared: %d\n', size(Friedman_Matrix, 2));
        
        if size(Friedman_Matrix, 1) >= 2 && size(Friedman_Matrix, 2) >= 2
            % --------------------------------------------------
            % Overall Friedman test
            % --------------------------------------------------
            [p_friedman, tbl_friedman, stats_friedman] = friedman(Friedman_Matrix, 1, 'off');
            
            chi2_stat = tbl_friedman{2, 5};
            df_friedman = tbl_friedman{2, 3};
            
            fprintf('\nFriedman Test Result:\n');
            fprintf('  chi-square(%d) = %.4f, p = %s\n', ...
                df_friedman, chi2_stat, format_p(p_friedman));
            
            if p_friedman < 0.05
                fprintf('  -> Significant overall ISI effect at %.1f uA.\n', stats_target_Amp);
            else
                fprintf('  -> No significant overall ISI effect at %.1f uA.\n', stats_target_Amp);
            end
            
            % --------------------------------------------------
            % Post hoc Wilcoxon signed-rank tests vs ISI = 0 ms
            % --------------------------------------------------
            idx_isi0_local = find(abs(friedman_ISIs_found - 0) < 0.001);
            
            if ~isempty(idx_isi0_local)
                fprintf('\nPost hoc Wilcoxon signed-rank tests (each reduced ISI vs 0 ms):\n');
                fprintf('%-10s | %-10s | %-10s | %-10s\n', 'ISI (ms)', 'N', 'p-value', 'Sig');
                fprintf('----------------------------------------------------------\n');
                
                base_vals = Friedman_Matrix(:, idx_isi0_local);
                
                for p = 1:length(friedman_ISIs_found)
                    if p == idx_isi0_local
                        continue;
                    end
                    
                    compare_vals = Friedman_Matrix(:, p);
                    valid_pair = ~isnan(base_vals) & ~isnan(compare_vals);
                    
                    if sum(valid_pair) < 2
                        fprintf('%-10.1f | %-10d | %-10s | %-10s\n', ...
                            friedman_ISIs_found(p), sum(valid_pair), 'NaN', 'Skipped');
                        continue;
                    end
                    
                    try
                        p_pair = signrank(base_vals(valid_pair), compare_vals(valid_pair));
                    catch
                        p_pair = NaN;
                    end
                    
                    sig_str = '';
                    if ~isnan(p_pair)
                        if p_pair < 0.001
                            sig_str = '***';
                        elseif p_pair < 0.01
                            sig_str = '**';
                        elseif p_pair < 0.05
                            sig_str = '*';
                        else
                            sig_str = 'n.s.';
                        end
                    else
                        sig_str = 'NaN';
                    end
                    
                    fprintf('%-10.1f | %-10d | %-10s | %-10s\n', ...
                        friedman_ISIs_found(p), sum(valid_pair), format_p(p_pair), sig_str);
                end
            else
                fprintf('\nWarning: ISI = 0 ms not included in reduced ISI set, so post hoc comparisons vs 0 ms were skipped.\n');
            end
        else
            fprintf('Not enough matched data for reduced Friedman test.\n');
        end
    end
else
    fprintf('\nWarning: Target amplitude for stats (%.1f uA) not found in datasets.\n', stats_target_Amp);
end

% --------------------------------------------------
% Additional planned pairwise Wilcoxon signed-rank tests
% Focus on peak-region comparisons
% --------------------------------------------------
fprintf('\nPlanned pairwise Wilcoxon signed-rank tests:\n');
fprintf('%-12s | %-12s | %-10s | %-10s | %-10s\n', 'ISI 1 (ms)', 'ISI 2 (ms)', 'N', 'p-value', 'Sig');
fprintf('--------------------------------------------------------------------------\n');

planned_pairs = [
    9   5;
    10  5;
    9   12;
    10  12;
    9   15;
    10  15;
    9   10;
];

for ii = 1:size(planned_pairs, 1)
    isi_1 = planned_pairs(ii, 1);
    isi_2 = planned_pairs(ii, 2);
    
    idx1 = find(abs(friedman_ISIs_found - isi_1) < 0.001);
    idx2 = find(abs(friedman_ISIs_found - isi_2) < 0.001);
    
    if isempty(idx1) || isempty(idx2)
        fprintf('%-12.1f | %-12.1f | %-10s | %-10s | %-10s\n', ...
            isi_1, isi_2, 'NaN', 'NaN', 'Skipped');
        continue;
    end
    
    vals1 = Friedman_Matrix(:, idx1);
    vals2 = Friedman_Matrix(:, idx2);
    valid_pair = ~isnan(vals1) & ~isnan(vals2);
    
    if sum(valid_pair) < 2
        fprintf('%-12.1f | %-12.1f | %-10d | %-10s | %-10s\n', ...
            isi_1, isi_2, sum(valid_pair), 'NaN', 'Skipped');
        continue;
    end
    
    try
        p_pair = signrank(vals1(valid_pair), vals2(valid_pair));
    catch
        p_pair = NaN;
    end
    
    sig_str = '';
    if ~isnan(p_pair)
        if p_pair < 0.001
            sig_str = '***';
        elseif p_pair < 0.01
            sig_str = '**';
        elseif p_pair < 0.05
            sig_str = '*';
        else
            sig_str = 'n.s.';
        end
    else
        sig_str = 'NaN';
    end
    
    fprintf('%-12.1f | %-12.1f | %-10d | %-10s | %-10s\n', ...
        isi_1, isi_2, sum(valid_pair), format_p(p_pair), sig_str);
end

%% ===================== 4. PLOT (LinkedIn colours) ======================
figure('Color','w', 'Units','centimeters', ...
    'Position',[5 5 fig_width_cm fig_height_cm]);
hold on;

h_lines = gobjects(0);
for a = 1:length(Union_Amps)
    current_amp = Union_Amps(a);
    y_mean = squeeze(Pop_Mean(a, :));
    y_sem  = squeeze(Pop_SEM(a, :));
    n_vals = squeeze(Pop_N(a, :));

    valid_idx = (n_vals > 0) & ~isnan(y_mean);
    if ~any(valid_idx), continue; end

    if abs(current_amp - 5) < 0.001
        col = col_5uA;
    else
        col = col_10uA;
    end
    lbl = sprintf('%.0f µA', current_amp);

    plot_x   = Union_ISIs(valid_idx);
    plot_y   = y_mean(valid_idx);
    plot_err = y_sem(valid_idx);

    % Same error bar call as paper, with blue colour, solid line, filled marker
    h = errorbar(plot_x, plot_y, plot_err, 'LineStyle', '-', 'Marker', 'o', 'Color', col, ...
        'LineWidth', 1.5, 'MarkerFaceColor', col, 'MarkerEdgeColor', col, 'MarkerSize', 5, ...
        'CapSize', 6, 'DisplayName', lbl);
    % Redraw ONLY the 0 ms point unclipped, so it is not cut in half by the y-axis.
    % (The curve itself stays clipped, so ISIs beyond the x-limit stay hidden, as in the paper.)
    k0 = find(abs(plot_x) < 0.001);
    if ~isempty(k0)
        h0 = errorbar(plot_x(k0), plot_y(k0), plot_err(k0), 'LineStyle', 'none', 'Marker', 'o', ...
            'Color', col, 'LineWidth', 1.5, 'MarkerFaceColor', col, 'MarkerEdgeColor', col, ...
            'MarkerSize', 5, 'CapSize', 6, 'HandleVisibility', 'off');
        set(h0, 'Clipping', 'off');
    end
    h_lines(end+1) = h; %#ok<SAGROW>

    % ISI = 0 ms is simultaneous stimulation: redraw that point in orange
    if mark_isi0_as_sim
        k0 = find(abs(plot_x) < 0.001);
        if ~isempty(k0)
            errorbar(plot_x(k0), plot_y(k0), plot_err(k0), 'LineStyle', 'none', 'Marker', 'o', ...
                'Color', col_sim, 'LineWidth', 1.5, 'MarkerFaceColor', col_sim, ...
                'MarkerEdgeColor', col_sim, 'MarkerSize', 5, 'CapSize', 6, 'HandleVisibility', 'off');
        end
    end
end

% Legend entry for the orange 0 ms points
if mark_isi0_as_sim
    h_sim = plot(nan, nan, 'o', 'Color', col_sim, 'MarkerFaceColor', col_sim, ...
        'MarkerSize', 5, 'LineWidth', 1.5, 'DisplayName', '0 ms (Sim)');
    h_lines(end+1) = h_sim;
end

xticks([0 3 5 8 10 12 15 20]);
xlim([-x_pad 20]);
ylim([0.1 1.1]);
yticks(0.1:0.2:1.1);
axis square;

set(gca, 'FontSize', axis_fontsize,'FontName', font_name, 'LineWidth', axis_linewidth, ...
         'TickDir', 'out','XTickLabelRotation', 0);
box off;

lgd = legend(h_lines, 'Location','southeast', 'Box','off', 'FontSize', legend_fontsize, 'FontName', font_name);

if show_axis_labels
    xlabel('Delay between pulses (ms)', 'FontSize', label_fontsize, 'FontName', font_name);
    ylabel('Neural response (normalized)', 'FontSize', label_fontsize, 'FontName', font_name);
end

fprintf('Figure generated.\n');

if save_figures
    if ~exist(save_dir, 'dir'), mkdir(save_dir); end
    base = fullfile(save_dir, save_name);
    print(gcf, [base '.svg'], '-dsvg');                                % vector, editable in PowerPoint
    exportgraphics(gcf, [base '.png'], 'Resolution', save_dpi, 'BackgroundColor', 'white');
    fprintf('Figure saved to:\n  %s.svg\n  %s.png\n', base, base);
end

%% =================== Functions =================
function p_str = format_p(p)
    if isnan(p)
        p_str = 'NaN';
    else
        p_str = sprintf('%.25f', p);
    end
end

function plot_shaded_error(x, y, se, col)
    if numel(x) < 2
        return;
    end
    
    x  = x(:)';
    y  = y(:)';
    se = se(:)';
    
    valid = ~isnan(x) & ~isnan(y) & ~isnan(se);
    x = x(valid);
    y = y(valid);
    se = se(valid);
    
    if isempty(x)
        return;
    end
    
    fill([x fliplr(x)], [y+se fliplr(y-se)], col, ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
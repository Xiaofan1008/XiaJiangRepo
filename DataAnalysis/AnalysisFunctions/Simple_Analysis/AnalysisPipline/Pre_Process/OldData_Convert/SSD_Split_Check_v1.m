%% ============================================================
% SSD_Split_Check_v1.m
% Plot-only check of SSD_Split_Rename_v1 output (nothing is saved).
% For each dataset folder it compares the source SSD file
% (sp_zcross, fallback sp_SSD) with the new files:
%   <base>.sp_xia_stitched.mat / .sp_xia_filtered.mat        (sp_clipped)
%   <base>.sp_xia_waveforms_stitched.mat / _filtered.mat     (sp_waveforms)
% One figure per dataset:
%   1. Trigger-aligned spike histogram (all channels): SSD bars vs new line
%   2. Spikes per channel: SSD vs new times vs new waveforms
%   3. Mean waveform of the 4 busiest channels: SSD vs new
%   4. Raster of the busiest channel (first 40 trials): SSD vs new
% A PASS/FAIL table is printed at the end.
%% ============================================================
clear; clc;

%% ================= USER SETTINGS =================
Root_Folder     = '/Volumes/MACData/Data/Data_Xia';
Dataset_Folders = {'/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Seq_Sim5'
                   % '/Volumes/MACData/Data/Data_Xia/DX013/Xia_Exp1_Single1' 
                   };
Animals         = arrayfun(@(k) sprintf('DX%03d', k), 5:25, 'UniformOutput', false);
Final_Var_Order = {'sp_zcross', 'sp_SSD'};
FS_Default      = 30000;
Hist_Edges_ms   = -10:0.25:30;
Raster_Trials   = 40;
Max_Figures     = 10;

%% ================= FIND FOLDERS =================
if isempty(Dataset_Folders)
    Dataset_Folders = {};
    for a = 1:numel(Animals)
        an = fullfile(Root_Folder, Animals{a});
        if ~isfolder(an), continue; end
        D = dir(fullfile(an, '*'));
        D = D([D.isdir] & ~startsWith({D.name}, '.'));
        for k = 1:numel(D)
            if ~isempty(dir(fullfile(an, D(k).name, '*.sp_xia_SSD.mat')))
                Dataset_Folders{end+1} = fullfile(an, D(k).name); %#ok<SAGROW>
            end
        end
    end
end
fprintf('Checking %d folders\n\n', numel(Dataset_Folders));
set(0, 'DefaultFigureWindowStyle', 'docked');

%% ================= CHECK EACH FOLDER =================
Out = struct('rel', {}, 'n_src', {}, 'n_t', {}, 'n_w', {}, 'times_ok', {}, 'wf_ok', {}, 'result', {});
nFig = 0;
for i = 1:numel(Dataset_Folders)
    fd = Dataset_Folders{i};
    rel = erase(fd, [Root_Folder filesep]);
    F = dir(fullfile(fd, '*.sp_xia_SSD.mat'));
    if isempty(F)
        fprintf('%s | no SSD file\n', rel);
        continue;
    end
    for j = 1:numel(F)
        base = erase(F(j).name, '.sp_xia_SSD.mat');
        src  = fullfile(fd, F(j).name);
        t_file = ''; w_file = '';
        for tag = {'stitched', 'filtered'}
            if isfile(fullfile(fd, [base '.sp_xia_' tag{1} '.mat'])) && isempty(t_file)
                t_file = fullfile(fd, [base '.sp_xia_' tag{1} '.mat']);
                w_file = fullfile(fd, [base '.sp_xia_waveforms_' tag{1} '.mat']);
            end
        end
        o = struct('rel', rel, 'n_src', NaN, 'n_t', NaN, 'n_w', NaN, 'times_ok', false, 'wf_ok', false, 'result', '');
        if isempty(t_file)
            o.result = 'FAIL: no new spike-time file';
            Out(end+1) = o; %#ok<SAGROW>
            continue;
        end

        W = whos('-file', src);
        v = Final_Var_Order(ismember(Final_Var_Order, {W.name}));
        if isempty(v)
            o.result = 'FAIL: no sp_zcross / sp_SSD in SSD file';
            Out(end+1) = o; %#ok<SAGROW>
            continue;
        end
        S = load(src, v{1});  X = S.(v{1});  clear S;
        T = load(t_file, 'sp_clipped');  Tt = T.sp_clipped;  clear T;
        hasW = isfile(w_file);
        if hasW
            Wv = load(w_file, 'sp_waveforms');  Ww = Wv.sp_waveforms;  clear Wv;
        else
            Ww = {};
        end

        nCh = numel(X);
        cS = cellfun(@(x) size(x, 1), X(:));
        cT = cellfun(@numel, Tt(:));
        if hasW, cW = cellfun(@(x) size(x, 1), Ww(:)); else, cW = nan(nCh, 1); end
        o.n_src = sum(cS); o.n_t = sum(cT); o.n_w = sum(cW);

        o.times_ok = numel(Tt) == nCh;
        if o.times_ok
            for ch = 1:nCh
                if isempty(X{ch})
                    if ~isempty(Tt{ch}), o.times_ok = false; break; end
                elseif ~isequal(Tt{ch}(:), X{ch}(:, 1))
                    o.times_ok = false; break;
                end
            end
        end
        if hasW
            o.wf_ok = numel(Ww) == nCh;
            if o.wf_ok
                for ch = 1:nCh
                    if ~isequal(Ww{ch}, X{ch}) && ~(isempty(Ww{ch}) && isempty(X{ch}))
                        o.wf_ok = false; break;
                    end
                end
            end
        end
        if o.times_ok && (o.wf_ok || ~hasW)
            o.result = 'PASS';
            if ~hasW, o.result = 'PASS (no waveform file)'; end
        else
            o.result = 'FAIL';
        end
        Out(end+1) = o; %#ok<SAGROW>

        if nFig >= Max_Figures, continue; end
        nFig = nFig + 1;

        tf = dir(fullfile(fd, '*.trig.dat'));
        trig_ms = [];
        if ~isempty(tf)
            fid = fopen(fullfile(fd, tf(1).name), 'r');
            trig_ms = fread(fid, inf, 'double') / FS_Default * 1000;
            fclose(fid);
        end

        figure('Name', sprintf('%s | %s', rel, o.result), 'NumberTitle', 'off');
        tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        title(tl, sprintf('%s   |   %s   |   source %s', rel, o.result, v{1}), 'Interpreter', 'none', 'FontWeight', 'bold');

        nexttile;
        if ~isempty(trig_ms)
            ctr = Hist_Edges_ms(1:end-1) + diff(Hist_Edges_ms)/2;
            HS = zeros(1, numel(ctr)); HT = HS;
            for ch = 1:nCh
                if ~isempty(X{ch}), HS = HS + trig_hist_(X{ch}(:, 1), trig_ms, Hist_Edges_ms); end
                if ~isempty(Tt{ch}), HT = HT + trig_hist_(Tt{ch}(:), trig_ms, Hist_Edges_ms); end
            end
            bar(ctr, HS, 1, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none'); hold on;
            plot(ctr, HT, 'r-', 'LineWidth', 1.2);
            xline(0, 'k:');
            legend({['SSD ' v{1}], 'new spike-time file'}, 'Location', 'northeast', 'Interpreter', 'none');
            xlabel('time from trigger (ms)'); ylabel('spikes (all ch, all trials)');
            title(sprintf('Trigger-aligned (%d trials)', numel(trig_ms)));
        else
            text(0.5, 0.5, 'no *.trig.dat in folder', 'HorizontalAlignment', 'center'); axis off;
        end

        nexttile;
        bar(1:nCh, cS, 1, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none'); hold on;
        plot(1:nCh, cT, 'ro', 'MarkerSize', 5, 'LineWidth', 1);
        if hasW, plot(1:nCh, cW, 'b+', 'MarkerSize', 6); end
        xlabel('channel'); ylabel('spikes'); xlim([0 nCh+1]);
        if hasW
            legend({'SSD', 'new times', 'new waveforms'}, 'Location', 'best');
        else
            legend({'SSD', 'new times'}, 'Location', 'best');
        end
        title(sprintf('Spikes per channel | SSD %d, times %d, waveforms %g', o.n_src, o.n_t, o.n_w));

        nexttile;
        [~, ord] = sort(cS, 'descend');
        top = ord(1:min(4, nCh));
        cols = lines(numel(top));
        hold on;
        for q = 1:numel(top)
            ch = top(q);
            if isempty(X{ch}), continue; end
            mS = mean(X{ch}(:, 2:end), 1);
            plot(mS, '-', 'Color', cols(q, :), 'LineWidth', 3);
            if hasW && ~isempty(Ww{ch})
                plot(mean(Ww{ch}(:, 2:end), 1), 'k--', 'LineWidth', 1);
            end
        end
        xlabel('sample'); ylabel('\muV');
        title(sprintf('Mean waveform, ch %s (thick = SSD, dashed = new)', mat2str(top(:)')));

        nexttile;
        ch = ord(1);
        hold on;
        if ~isempty(trig_ms)
            nTr = min(Raster_Trials, numel(trig_ms));
            for tr = 1:nTr
                rs = X{ch}(:, 1) - trig_ms(tr);
                rs = rs(rs >= Hist_Edges_ms(1) & rs <= Hist_Edges_ms(end));
                plot(rs, tr*ones(size(rs)) - 0.15, '.', 'Color', [0.5 0.5 0.5], 'MarkerSize', 8);
                rt = Tt{ch}(:) - trig_ms(tr);
                rt = rt(rt >= Hist_Edges_ms(1) & rt <= Hist_Edges_ms(end));
                plot(rt, tr*ones(size(rt)) + 0.15, 'r.', 'MarkerSize', 6);
            end
            xline(0, 'k:');
            xlim(Hist_Edges_ms([1 end])); ylim([0 nTr+1]);
            xlabel('time from trigger (ms)'); ylabel('trial');
            title(sprintf('Raster ch %d (grey = SSD, red = new)', ch));
        else
            axis off;
        end
        drawnow;
    end
end

%% ================= SUMMARY =================
fprintf('\n================ CHECK SUMMARY ================\n');
fprintf('%-50s %10s %10s %10s  %s\n', 'Folder', 'SSD', 'times', 'waveforms', 'Result');
for k = 1:numel(Out)
    fprintf('%-50s %10g %10g %10g  %s\n', Out(k).rel, Out(k).n_src, Out(k).n_t, Out(k).n_w, Out(k).result);
end
fprintf('\nPASS %d / %d\n', sum(startsWith({Out.result}, 'PASS')), numel(Out));
if numel(Out) > Max_Figures
    fprintf('Figures were drawn for the first %d datasets only (Max_Figures).\n', Max_Figures);
end

%% ================= LOCAL FUNCTIONS =================
function H = trig_hist_(t, trig_ms, edges)
H = zeros(1, numel(edges) - 1);
for tr = 1:numel(trig_ms)
    r = t - trig_ms(tr);
    r = r(r >= edges(1) & r < edges(end));
    if ~isempty(r), H = H + histcounts(r, edges); end
end
end

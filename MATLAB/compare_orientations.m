% =====================================================================
%  COMPARE_ORIENTATIONS  Comparison of the sensor orientations N, E, S, W
%
%  Collects the results of analyze_single_measurement.m of all
%  participants in baseDir (results_summary.csv and _contractions.csv in
%  baseDir\<participant>) and compares the orientations: data quality, key
%  values, boxplots, change vs. the reference deltaRef. 
%  The EMG serves as control: a change only in the MMG points to the orientation.  
%
%  Measurement names "<participant>/<direction>" must match configOrder.
%  NoiseDb / PlAmpDb split a change in SNR into noise and signal; both
%  panels share the y axis.
% =====================================================================
clear; clc; close all;

%% ============================ SETTINGS ============================
baseDir      = "<path to OMGdata>\03_orientations";
configOrder  = ["N", "E", "S", "W"];                  % order of the configurations (as in the measurement names); strings(0) = sorted names
configLabel  = ["North", "East", "South", "West"];    % labels for the plots; strings(0) = names
xName        = "Cardinal direction";                  % x-axis label
deltaRef     = "N";                                   % reference configuration (name as in configOrder); "" = participant mean
deltaMetrics = ["SNR", "dprime", "NoiseDb", "PlAmpDb"];   % shown as difference to the reference
signals      = ["MMG_removed", "EMG"];          
% Panels with a common y axis in the boxplot figures (noise floor and plateau
% amplitude split the SNR change, so they are compared on the same scale).
% sharedYLim: one entry per signal; [] = common axis chosen automatically.
sharedYMetrics = ["NoiseDb", "PlAmpDb"];
sharedYLim     = {[-4 1], []};                  % MMG removed: -4 to 1 dB; EMG: automatic
sigTitle     = ["MMG, transients removed", "EMG (control)"];
showBox      = true;             % grey box over all contractions of a configuration
connectMeans = true;             % connect the measurement means of each participant
saveAppendix = true;             % write baseDir\appendix_key_values.xlsx
syncWarnMs   = 300;              % warn above this sync lag 
% Figures
figW        = 21;
figFontPt   = 10;
figLegendPt = 9;

% Key values per contraction.
% minDelta: smallest difference regarded as relevant in the change table.
% Needed where the within-measurement SD is 0 or tiny: the noise floor is
% one value per measurement (1 dB: about twice the spread of the MMG noise
% floor between recordings of the same session), AUC is near its ceiling.
% The labels are kept short so they fit next to the narrow panels; the part
% before the unit in brackets is used as panel title and in the tables.
metrics = {   % column stem, label, higher is better, number format (appendix), in the boxplots, minDelta
    'SNR',     'SNR (dB)',                 true,  '%.1f', true,  0
    'AUC',     'AUC (-)',                  true,  '%.2f', true,  0.02
    'dprime',  'd'' (-)',                  true,  '%.2f', true,  0
    'NoiseDb', 'Noise floor (dB)',         false, '%.1f', true,  1
    'PlAmpDb', 'Plateau ampl. (dB)',       true,  '%.1f', true,  0
    'Noise',   'Noise floor (µV | nT/cm)', false, '%.3g', false, 0
    'PlAmp',   'Plateau ampl. (µV | nT/cm)', true, '%.3g', false, 0
    };
dispName = @(lbl) string(regexprep(lbl, '\s*\([^)]*\)$', ''));   % label without unit: "d'", "SNR", ...
allSig   = ["EMG", "MMG_kept", "MMG_removed"];       % overview per participant and appendix
allTitle = ["EMG", "MMG, transients kept", "MMG, transients removed"];
allCol   = [0.2 0.2 0.2; 0.95 0.6 0.6; 0.85 0.2 0.2];

set(groot, 'defaultAxesFontSize', figFontPt, 'defaultTextFontSize', figFontPt, ...
           'defaultAxesTitleFontSizeMultiplier', 1, 'defaultAxesLabelFontSizeMultiplier', 1, ...
           'defaultLegendFontSize', figLegendPt);

%% ============================ 1) LOAD ============================
% Participant and configuration are taken from the measurement name
TM = loadAll(baseDir, "results_summary.csv", {'Measurement'});
TC = loadAll(baseDir, "results_summary_contractions.csv", {'Measurement', 'Contraction'});
TM = addDerived(TM, allSig);
TC = addDerived(TC, allSig);

if isempty(configOrder), configOrder = unique(TC.Config)'; end
if isempty(configLabel), configLabel = configOrder; end
TM = TM(ismember(TM.Config, configOrder), :);
TC = TC(ismember(TC.Config, configOrder), :);
TM = sortrows(TM, {'Participant', 'Config'});
parts = unique(TC.Participant)';
nP = numel(parts);  nCfg = numel(configOrder);  nMet = size(metrics, 1);
boxM = find([metrics{:, 5}]);  nBox = numel(boxM);
pCol = lines(nP);
cIdx = @(T) arrayfun(@(s) find(configOrder == s), T.Config);   % configuration -> 1..nCfg
xC = cIdx(TC);  xM = cIdx(TM);
if deltaRef == ""
    refIdx = 0;  refTxt = "participant mean";
else
    refIdx = find(configOrder == deltaRef);
    assert(~isempty(refIdx), 'deltaRef "%s" is not a configuration.', deltaRef);
    refTxt = configLabel(refIdx);
end
fprintf('%d measurements, %d contractions (%d participants, %d configurations: %s)\n', ...
    height(TM), height(TC), nP, nCfg, strjoin(configLabel, ', '));
[G, gm] = findgroups(TC.Measurement);
nPer = splitapply(@numel, TC.Contraction, G);
fprintf('Contractions per measurement: %s\n\n', strjoin(compose('%s %d', gm, nPer), ', '));

%% ============================ 2) DATA QUALITY ============================
fprintf('=================== DATA QUALITY PER MEASUREMENT ===================\n');
qc = {'Participant', 'Config', 'Track_RMSE', 'Track_CV_pct', 'Removed_rest_pct', 'Removed_plateau_pct', ...
      'Transients_n', 'Transient_interval_median_s', 'Transient_peak_x_restRMS', 'Sync_lag_ms', ...
      'Noise_EMG', 'Noise_MMG_removed'};
disp(TM(:, qc));
fprintf('Summary over all measurements (median, range):\n');
for q = qc(3:end)
    v = TM.(q{1});
    fprintf('   %-28s %9.3g   (%.3g to %.3g)\n', q{1}, median(v, 'omitnan'), min(v), max(v));
end
if any(abs(TM.Sync_lag_ms) > syncWarnMs)
    warning('Sync lag above %d ms in: %s', syncWarnMs, strjoin(TM.Measurement(abs(TM.Sync_lag_ms) > syncWarnMs), ', '));
end
odd = TM.Noise_EMG > 3 * median(TM.Noise_EMG);
if any(odd)
    warning('EMG noise floor more than 3x the median in: %s (subject not relaxed in the rest period?)', ...
        strjoin(TM.Measurement(odd), ', '));
end
fprintf('\n');

%% ============================ 3) KEY VALUES PER MEASUREMENT ============================
fprintf('=================== KEY VALUES PER MEASUREMENT (MMG, transients removed | EMG) ===================\n');
kv   = [metrics(boxM, 1); {'R2cv'; 'RMSE'}];
cols = [{'Participant', 'Config'}, reshape([strcat(kv, '_MMG_removed'), strcat(kv, '_EMG')]', 1, []), {'RMSE_Baseline'}];
disp(TM(:, cols));

%% ============================ 4) OVERVIEW PER PARTICIPANT ============================
% Key values per configuration (one value per measurement), bars for EMG
% and MMG with transients kept and removed. The RMSE panel shows the
% baseline (mean torque) of each measurement as a black line. 3 panels per
% row, legend in the tile after the last key value; the last row is centred.
ovKeys = [metrics(boxM, 1:2); {'R2cv', 'R^2_{cv} (-)'; 'RMSE', 'RMSE torque (% MVC)'}];
nOv = size(ovKeys, 1);  nColOv = 3;  nRowOv = ceil((nOv + 1) / nColOv);
for a = 1:nP
    Ta = TM(TM.Participant == parts(a), :);
    xa = cIdx(Ta);
    fig = newFig("Overview: " + parts(a), figW, 5.5*nRowOv);
    tlo = tiledlayout(fig, nRowOv, 2*nColOv, 'TileSpacing', 'compact', 'Padding', 'compact');
    hBl = [];
    for m = 1:nOv
        nexttile(tlo, boxSlot(m, nOv + 1, nColOv), [1 2]); hold on;
        Y = nan(nCfg, 3);
        for s = 1:3, Y(xa, s) = Ta.(string(ovKeys{m, 1}) + "_" + allSig(s)); end
        b = bar(1:nCfg, Y, 'grouped');
        for s = 1:3, b(s).FaceColor = allCol(s, :); end
        if any(strcmp(ovKeys{m, 1}, {'SNR', 'R2cv'})), yline(0, 'k-', 'HandleVisibility', 'off'); end
        if strcmp(ovKeys{m, 1}, 'AUC')
            yline(0.9, 'k--', 'HandleVisibility', 'off');  yline(0.5, 'k:', 'HandleVisibility', 'off');  ylim([0 1.05]);
        end
        if strcmp(ovKeys{m, 1}, 'RMSE')          % baseline of each measurement
            for j = 1:numel(xa)
                hBl = plot(xa(j) + [-0.4 0.4], Ta.RMSE_Baseline(j)*[1 1], 'k-', 'LineWidth', 1.5);
            end
        end
        xticks(1:nCfg); xticklabels(configLabel); xlim([0.5 nCfg + 0.5]);
        xlabel(xName); ylabel(ovKeys{m, 2}); grid on; box on;
    end
    sp = nexttile(tlo, boxSlot(nOv + 1, nOv + 1, nColOv), [1 2]);  axis(sp, 'off');
    if isempty(hBl)
        legend(sp, b, cellstr(allTitle), 'Location', 'west');
    else
        legend(sp, [b, hBl], [cellstr(allTitle), {'Baseline (mean torque)'}], 'Location', 'west');
    end
end

%% ============================ 5) BOXPLOTS AND DESCRIPTIVE SUMMARY ============================
nColB = 3;  nRowB = ceil(nBox / nColB);
for g = 1:numel(signals)
    fig = newFig("Configurations: " + sigTitle(g), figW, 6*nRowB);
    % Tiled layout: the space for axis labels is reserved automatically, so
    % labels do not run into the neighbouring panel. Each panel spans two
    % half-columns, so an incomplete last row can be centred.
    tl = tiledlayout(fig, nRowB, 2*nColB, 'TileSpacing', 'compact', 'Padding', 'compact');
    S = table();
    axShared = gobjects(0);  yShared = [];      % panels with a common y axis
    for k = 1:nBox
        m = boxM(k);
        y = TC.(string(metrics{m, 1}) + "_" + signals(g));
        nexttile(tl, boxSlot(k, nBox, nColB), [1 2]);   % last row centred
        isDelta = ismember(string(metrics{m, 1}), deltaMetrics);
        yPlot = y;  lbl = string(metrics{m, 2});  ttl = dispName(metrics{m, 2});
        if isDelta
            yPlot = deltaY(TC, y, xC, refIdx);
            lbl = "\Delta " + lbl;  ttl = ttl + " vs. " + refTxt;
        end
        configPanel(TC, yPlot, xC, parts, pCol, nCfg, configLabel, showBox, true, connectMeans);
        xlabel(xName);
        if isDelta, yline(0, 'k:', 'HandleVisibility', 'off'); end
        if strcmp(metrics{m, 1}, 'AUC') && ~isDelta, yline(0.5, 'k:', 'HandleVisibility', 'off'); end
        ylabel(lbl); title(ttl);
        if ismember(string(metrics{m, 1}), sharedYMetrics)
            axShared(end+1) = gca;  yShared = [yShared; yPlot(:)]; %#ok<AGROW>
        end
        [medC, iqrC, bestP] = describeConfig(TC, y, xC, parts, nCfg, metrics{m, 3});
        S = [S; table(dispName(metrics{m, 2}), medC, iqrC, strjoin(parts + ":" + configLabel(bestP), "  "), ...
            'VariableNames', {'Metric', 'Median_per_config', 'IQR_per_config', 'Best_per_participant'})]; %#ok<AGROW>
    end
    legend(cellstr(parts), 'Location', 'best');
    title(tl, sigTitle(g), 'FontSize', figFontPt);
    % common y axis for noise floor and plateau amplitude
    if numel(axShared) > 1
        yl = [];
        if g <= numel(sharedYLim), yl = sharedYLim{g}; end
        if isempty(yl)                          % automatic: range of both panels
            yl = [min(yShared), max(yShared)];
            yl = yl + [-0.1 0.1] * max(diff(yl), 1);
        elseif min(yShared) < yl(1) || max(yShared) > yl(2)
            warning('%s: values from %.2f to %.2f lie partly outside the common y axis [%g %g].', ...
                sigTitle(g), min(yShared), max(yShared), yl);
        end
        linkaxes(axShared, 'y');
        ylim(axShared(1), yl);
    end
    fprintf('=================== %s: SUMMARY PER KEY VALUE ===================\n', upper(sigTitle(g)));
    fprintf('Configurations: %s; absolute values; best = highest (lowest for noise) measurement mean\n', ...
        strjoin(configLabel, ', '));
    disp(S);
end

% --- R2cv: one value per measurement (no boxes, no single contractions) ---
fig = newFig('Configurations: R2cv', figW, 7);
tlr = tiledlayout(fig, 1, numel(signals), 'TileSpacing', 'compact', 'Padding', 'compact');
for g = 1:numel(signals)
    nexttile(tlr);
    configPanel(TM, TM.("R2cv_" + signals(g)), xM, parts, pCol, nCfg, configLabel, false, false, connectMeans);
    xlabel(xName);
    yline(0, 'k:', 'HandleVisibility', 'off');
    ylabel('R^2_{cv} (-)'); title(sigTitle(g));
    if g == 1, legend(cellstr(parts), 'Location', 'best'); end
end

%% ============================ 6) CHANGE VS. REFERENCE ============================
% Per participant: difference of the measurement means (configuration -
% reference). Verdict "consistently better/worse": same direction in all
% participants and |difference| larger than the mean within-measurement SD
% (spread over the contractions) in all participants. Compare MMG with EMG:
% a change only in the MMG points to the sensor configuration.
if refIdx > 0
    for g = 1:numel(signals)
        D = table();
        for k = 1:nBox
            m = boxM(k);
            y = TC.(string(metrics{m, 1}) + "_" + signals(g));
            [M, SDw] = deal(nan(nP, nCfg));
            for a = 1:nP
                for c = 1:nCfg
                    r = TC.Participant == parts(a) & xC == c;
                    M(a, c) = mean(y(r), 'omitnan');  SDw(a, c) = std(y(r), 'omitnan');
                end
            end
            for c = setdiff(1:nCfg, refIdx)
                d   = M(:, c) - M(:, refIdx);
                sdw = max(mean(SDw(:, [c refIdx]), 2, 'omitnan'), metrics{m, 6});   % per participant, at least minDelta
                dir = sign(d) * (2*metrics{m, 3} - 1);                   % +1 better, -1 worse
                if any(isnan(d)) || ~all(dir == dir(1)) || ~all(abs(d) > sdw) || dir(1) == 0
                    verdict = "not consistent";
                elseif dir(1) > 0
                    verdict = "consistently better";
                else
                    verdict = "consistently worse";
                end
                D = [D; table(dispName(metrics{m, 2}), configLabel(c), ...
                    string(strjoin(compose('%+.2f', d'), "  ")), string(strjoin(compose('%.2f', sdw'), "  ")), verdict, ...
                    'VariableNames', {'Metric', 'Config', 'Delta_per_participant', 'SD_within', 'Verdict'})]; %#ok<AGROW>
            end
        end
        fprintf('=================== %s: CHANGE VS. %s ===================\n', upper(sigTitle(g)), refTxt);
        fprintf('Participants: %s. Delta = configuration - reference (measurement means); SD_within = mean SD over contractions, at least minDelta\n', ...
            strjoin(parts, ", "));
        disp(D);
    end
end

%% ============================ 7) APPENDIX TABLE ============================
% One row per signal x participant x configuration: mean +/- SD over the
% contractions of the measurement; R2cv, RMSE and baseline are one value
% per measurement (as in the performance table of the thesis).
P = strings(0, 1);  C = P;  Sg = P;  nC = zeros(0, 1);  R2 = nC;  Rm = nC;  Bl = nC;
MU = zeros(0, nMet);  SD = MU;  F = strings(0, nMet);
for s = 1:numel(allSig)
    for a = 1:nP
        for c = 1:nCfg
            r  = TC.Participant == parts(a) & xC == c;
            rm = find(TM.Participant == parts(a) & xM == c, 1);
            if ~any(r) && isempty(rm), continue; end
            mu = nan(1, nMet);  sd = mu;  f = strings(1, nMet);
            for m = 1:nMet
                v = TC.(string(metrics{m, 1}) + "_" + allSig(s))(r);
                mu(m) = mean(v, 'omitnan');  sd(m) = std(v, 'omitnan');
                f(m)  = sprintf([metrics{m, 4} ' ± ' metrics{m, 4}], mu(m), sd(m));
            end
            [r2, rmse, bl] = deal(NaN);
            if ~isempty(rm)
                r2   = TM.("R2cv_" + allSig(s))(rm);
                rmse = TM.("RMSE_" + allSig(s))(rm);
                bl   = TM.RMSE_Baseline(rm);
            end
            P(end+1, 1) = parts(a);  C(end+1, 1) = configLabel(c);  Sg(end+1, 1) = allTitle(s); %#ok<AGROW>
            nC(end+1, 1) = nnz(r);   R2(end+1, 1) = r2;  Rm(end+1, 1) = rmse;  Bl(end+1, 1) = bl; %#ok<AGROW>
            MU(end+1, :) = mu;  SD(end+1, :) = sd;  F(end+1, :) = f;                             %#ok<AGROW>
        end
    end
end
colStem = strrep(metrics(:, 1)', 'dprime', "d'");     % column names for the appendix
V = zeros(size(MU, 1), 2*nMet);  V(:, 1:2:end) = MU;  V(:, 2:2:end) = SD;
idCols = table(Sg, P, C, nC, 'VariableNames', {'Signal', 'Participant', 'Configuration', 'n_contractions'});
perMeas = table(R2, Rm, Bl, 'VariableNames', {'R2cv', 'RMSE', 'RMSE_Baseline'});
Tnum = [idCols, array2table(V, 'VariableNames', cellstr(reshape([colStem + "_mean"; colStem + "_SD"], 1, []))), perMeas];
Tfmt = [idCols, array2table(F, 'VariableNames', cellstr(colStem)), ...
        table(compose('%.2f', R2), compose('%.1f', Rm), compose('%.1f', Bl), ...
        'VariableNames', {'R2cv', 'RMSE', 'RMSE_Baseline'})];
fprintf('=================== APPENDIX: KEY VALUES PER MEASUREMENT ===================\n');
fprintf('Mean ± SD over the contractions; R2cv, RMSE and baseline one value per measurement.\n');
disp(Tfmt);
if saveAppendix
    appFile = fullfile(baseDir, "appendix_key_values.xlsx");
    writetable(Tfmt, appFile, 'Sheet', 'mean_SD');
    writetable(Tnum, appFile, 'Sheet', 'numeric');
    fprintf('Appendix table written to %s\n\n', appFile);
end

fprintf(['Note: %d participant(s) - descriptive comparison. A configuration effect in the MMG that is\n' ...
         'absent in the EMG (control) points to the sensor configuration.\n'], nP);


%% ============================ LOCAL FUNCTIONS ============================

function f = newFig(name, wCm, hCm)
% Figure in its final size in the document, so the fonts are not scaled when exported.
    f = figure('Name', name, 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 wCm hCm]);
end

function start = boxSlot(k, n, nCol)
% First tile of panel k of n in a layout with 2*nCol half-columns; each
% panel spans two half-columns, so an incomplete last row can be centred.
    r = floor((k - 1) / nCol);                 % row (0-based)
    c = mod(k - 1, nCol);                      % column within the row (0-based)
    nInRow = min(nCol, n - r*nCol);            % panels in this row
    offset = nCol - nInRow;                    % half-columns left empty on each side
    start  = r*2*nCol + offset + 2*c + 1;
end

function T = addDerived(T, sig)
% Noise floor and plateau amplitude in dB for each signal.
    for s = sig
        T.("NoiseDb_" + s) = dB20(T.("Noise_" + s));
        T.("PlAmpDb_" + s) = dB20(T.("PlAmp_" + s));
    end
end

function v = dB20(x)
    v = 20*log10(x);  v(~isfinite(v)) = NaN;
end

function T = loadAll(baseDir, fileName, keyCols)
% Reads fileName from all subfolders of baseDir. Rows with the same key
% (measurement, contraction) found in more than one file are kept once
% (the most recently modified file wins), with a warning naming the files.
    f = dir(fullfile(baseDir, "*", fileName));
    assert(~isempty(f), 'No %s found in the subfolders of %s.', fileName, baseDir);
    [~, ord] = sort([f.datenum]);  f = f(ord);   % oldest first
    T = table();
    for i = 1:numel(f)
        Ti = readtable(fullfile(f(i).folder, f(i).name), 'TextType', 'string');
        Ti.SourceFile = repmat(string(fullfile(f(i).folder, f(i).name)), height(Ti), 1);
        T = [T; Ti]; %#ok<AGROW>
    end
    key = string(T.(keyCols{1}));
    for k = 2:numel(keyCols), key = key + "|" + string(T.(keyCols{k})); end
    [~, iLast] = unique(key, 'last');
    dup = setdiff((1:height(T))', iLast);
    if ~isempty(dup)
        warning(['%d rows of %s occur more than once and are counted once:\n%s\n' ...
                 'Check resultsCsv in the main script - it probably pointed to the folder of another participant.'], ...
                 numel(dup), fileName, strjoin(unique(T.Measurement(dup) + "  (" + T.SourceFile(dup) + ")"), newline));
    end
    T = T(sort(iLast), :);
    T.Participant = extractBefore(T.Measurement, "/");
    T.Config      = extractAfter(T.Measurement, "/");
end

function configPanel(T, y, x, parts, pCol, nCfg, lbl, showBox, showDots, connect)
% Box over all values of a configuration (optional), small dots per value
% coloured by participant (optional), large dots = mean of each
% measurement, connected per participant (optional).
    hold on;
    if showBox
        boxchart(x, y, 'BoxFaceColor', [0.75 0.75 0.75], 'MarkerStyle', 'none', 'HandleVisibility', 'off');
    end
    if connect, ls = '-o'; else, ls = 'o'; end
    nP = numel(parts);
    for a = 1:nP
        r  = T.Participant == parts(a);
        dx = 0.12*(a - (nP+1)/2);
        if showDots
            scatter(x(r) + dx + 0.03*randn(nnz(r), 1), y(r), 8, pCol(a, :), ...
                'filled', 'MarkerFaceAlpha', 0.5, 'HandleVisibility', 'off');
        end
        mu = arrayfun(@(c) mean(y(r & x == c), 'omitnan'), 1:nCfg);
        plot((1:nCfg) + dx, mu, ls, 'Color', pCol(a, :), 'MarkerFaceColor', pCol(a, :), ...
            'MarkerEdgeColor', 'k', 'MarkerSize', 5, 'LineWidth', 1);
    end
    xticks(1:nCfg); xticklabels(lbl); xlim([0.5 nCfg + 0.5]);
    grid on; box on;
end

function y = deltaY(T, y, x, refIdx)
% Difference to a reference per participant: refIdx = 0 -> mean of the
% participant over all configurations, otherwise the mean of the
% participant's measurement in configuration refIdx.
    for p = unique(T.Participant)'
        r = T.Participant == p;
        if refIdx == 0, base = mean(y(r), 'omitnan');
        else,           base = mean(y(r & x == refIdx), 'omitnan');
        end
        y(r) = y(r) - base;
    end
end

function [medC, iqrC, bestP] = describeConfig(T, y, x, parts, nCfg, higherBetter)
% Median and IQR over all contractions per configuration, and the best
% configuration of each participant (by the measurement means).
    medC = arrayfun(@(c) median(y(x == c), 'omitnan'), 1:nCfg);
    iqrC = arrayfun(@(c) iqr(y(x == c & ~isnan(y))), 1:nCfg);
    M = nan(numel(parts), nCfg);
    for a = 1:numel(parts)
        for c = 1:nCfg, M(a, c) = mean(y(T.Participant == parts(a) & x == c), 'omitnan'); end
    end
    if higherBetter, [~, bestP] = max(M, [], 2); else, [~, bestP] = min(M, [], 2); end
    bestP = bestP';
end
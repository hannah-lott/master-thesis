% =====================================================================
%  COMPARE_FORCE_LEVELS  Comparison of 30, 50 and 70 % MVC
%
%  Collects the results of analyze_single_measurement.m for all levels
%  (folder and its subfolders 30%, 50%, 70%) of one participant, so the 
%  values per level are identical to the main analysis. Shows detection 
%  and signal quality per level, the plateau amplitude per level and, with 
%  the rise and fall windows of all levels pooled, amplitude vs. torque 
%  over 0-70 % MVC (R2cv, torque RMSE, leave one contraction out). 
%  EMG as reference, MMG with transients removed. 
%
%  The level is read from the measurement name; one
%  measurement per level.
% =====================================================================
clear; clc; close all;

%% ============================ SETTINGS ============================
folder = "<path to OMGdata>\02_force_levels\P1";   % searched incl. subfolders 30%, 50%, 70%
levels = [30 50 70];

colEmg  = [0.2 0.2 0.2];  colMmg = [0.85 0.2 0.2];
levCol  = [0.55 0.70 0.95; 0.20 0.45 0.85; 0.05 0.15 0.50];   % 30, 50, 70 %
sigCol  = ["EMG", "MMG_removed"];      % column suffix in the summary files
sigName = ["EMG", "MMG"];              % column suffix in the window files, labels
sigClr  = {colEmg, colMmg};

% Figures: width = \textwidth of the thesis (cm), font sizes in pt as they appear in the thesis
figW        = 21;
figFontPt   = 10;
figLegendPt = 9;

set(groot, 'defaultAxesFontSize', figFontPt, 'defaultTextFontSize', figFontPt, ...
           'defaultAxesTitleFontSizeMultiplier', 1, 'defaultAxesLabelFontSizeMultiplier', 1, ...
           'defaultLegendFontSize', figLegendPt);

%% ============================ 1) LOAD ============================
% Files are read from folder and all its subfolders (e.g. 30%, 50%, 70%);
TM = readAll(folder, "results_summary.csv", {'Measurement'});
TC = readAll(folder, "results_summary_contractions.csv", {'Measurement', 'Contraction'});
% Level = the number in the measurement name ("30%/1")
levelOf  = @(m) str2double(regexp(m, '\d+(?=%)|(?<=/)\d+$', 'match', 'once'));
TM.Level = arrayfun(levelOf, TM.Measurement);
TC.Level = arrayfun(levelOf, TC.Measurement);
TM = sortrows(TM(ismember(TM.Level, levels), :), 'Level');
TC = TC(ismember(TC.Level, levels), :);
assert(isequal(TM.Level', levels), 'Levels found in results_summary.csv: %s', mat2str(TM.Level'));

f = dir(fullfile(folder, "**", "results_summary_windows_*.csv"));
assert(~isempty(f), 'No results_summary_windows_*.csv found in %s or its subfolders.', folder);
[~, ord] = sort([f.datenum]);  f = f(ord);      % oldest first: newer windows of a measurement win
W = table();  seen = strings(0, 1);
for i = numel(f):-1:1
    Wi = readtable(fullfile(f(i).folder, f(i).name), 'TextType', 'string');
    Wi = Wi(~ismember(Wi.Measurement, seen), :);
    seen = [seen; unique(Wi.Measurement)]; %#ok<AGROW>
    W = [W; Wi]; %#ok<AGROW>
end
W = W(ismember(W.Measurement, TM.Measurement), :);
W.Level = W.Target;
assert(isequal(unique(W.Level)', levels), 'Window files found for levels: %s', mat2str(unique(W.Level)'));
W.Group = W.Level * 100 + W.Contraction;       % unique id per contraction (left out together in the cross-validation)
[~, iRef] = max(levels);  Lref = levels(iRef);   % reference level for the amplitude scaling (highest level)

%% ============================ 2) DETECTION PER LEVEL ============================
% Values per level as computed by analyze_single_measurement.m.
fprintf('=================== DETECTION AND SIGNAL QUALITY PER FORCE LEVEL ===================\n');
cols = {'Level', 'Track_RMSE', 'Removed_pct', 'SNR_EMG', 'SNR_MMG_removed', 'AUC_EMG', 'AUC_MMG_removed', ...
        'dprime_EMG', 'dprime_MMG_removed', 'LowBand_MMG_removed', 'HighBand_MMG_removed'};
disp(TM(:, cols));
nPer = arrayfun(@(L) nnz(TC.Level == L), levels);
fprintf('Contractions per level: %s\n\n', strjoin(compose('%d %%: %d', levels', nPer'), ', '));

%% ============================ 3) PLATEAU AMPLITUDE PER LEVEL ============================
% Mean over the contractions of each level, scaled so that the highest level is 1.
plAmp = nan(numel(levels), 2);  plAmpK = cell(1, 2);
for s = 1:2
    v   = TC.("PlAmp_" + sigCol(s));
    ref = mean(v(TC.Level == Lref));
    plAmpK{s}   = v / ref;
    plAmp(:, s) = arrayfun(@(L) mean(v(TC.Level == L)), levels)' / ref;
end
fprintf('=================== PLATEAU AMPLITUDE (noise removed, %g %% MVC = 1) ===================\n', Lref);
disp(table(levels', plAmp(:, 1), plAmp(:, 2), levels' / Lref, ...
    'VariableNames', {'Level', 'EMG', 'MMG', 'Proportional'}));

%% ============================ 4) AMPLITUDE VS. TORQUE, 0-70 % MVC ============================
% Rise and fall windows of all levels (plateau windows excluded, as in the
% main analysis); amplitude scaled to the mean plateau window of the
% highest level. Each contraction (Group) is left out once in the
% cross-validation; baseline = mean torque.
isRF = W.Phase ~= 3;
WR   = W(isRF, :);
rmseBase = cvTorque(zeros(height(WR), 0), WR.Torque, WR.Group);
[A, pLin, pQuad, yhat] = deal(cell(1, 2));
[R2lin, R2quad, RMSE]  = deal(nan(2, 1));
for s = 1:2
    a = W.("AmpAbs_" + sigName(s));
    a = a / mean(a(W.Level == Lref & W.Phase == 3));
    A{s} = a;
    ar = a(isRF);
    pLin{s}   = polyfit(WR.Torque, ar, 1);
    pQuad{s}  = polyfit(WR.Torque, ar, 2);
    R2lin(s)  = cvPoly(WR.Torque, ar, WR.Group, 1);
    R2quad(s) = cvPoly(WR.Torque, ar, WR.Group, 2);
    [RMSE(s), yhat{s}] = cvTorque([ar, ar.^2], WR.Torque, WR.Group);
end
fprintf('=================== AMPLITUDE VS. TORQUE, ALL LEVELS (%d rise/fall windows, %d contractions) ===================\n', ...
    height(WR), numel(unique(WR.Group)));
disp(table(sigName', R2lin, R2quad, RMSE, repmat(rmseBase, 2, 1), 1 - RMSE / rmseBase, ...
    'VariableNames', {'Signal', 'R2cv_linear', 'R2cv_quadratic', 'RMSE_pctMVC', 'RMSE_baseline', 'Skill'}));

%% ============================ 5a) FIGURE: DETECTION VS. LEVEL ============================
% SNR, d' and plateau/rest power (1-20 Hz and 20 Hz to filter limit) per level.
fig = newFig('Detection vs. force level', figW, 6.5);
yv = {[TM.SNR_EMG, TM.SNR_MMG_removed], [TM.dprime_EMG, TM.dprime_MMG_removed], ...
      [TM.HighBand_EMG, TM.HighBand_MMG_removed, TM.LowBand_EMG, TM.LowBand_MMG_removed]};
tt = {'SNR (dB)', 'd'' (-)', 'Plateau/rest power (dB)'};
for p = 1:3
    subplot(1, 3, p); hold on;
    for s = 1:2
        plot(levels, yv{p}(:, s), '-o', 'Color', sigClr{s}, 'MarkerFaceColor', sigClr{s}, 'MarkerSize', 4);
    end
    if p == 3
        for s = 1:2, plot(levels, yv{p}(:, 2 + s), '--o', 'Color', sigClr{s}, 'MarkerSize', 4); end
        yline(0, 'k-', 'HandleVisibility', 'off');
        legend('EMG >20 Hz', 'MMG >20 Hz', 'EMG 1-20 Hz', 'MMG 1-20 Hz', 'Location', 'best');
    elseif p == 1
        legend(sigName, 'Location', 'best');
    end
    xticks(levels); xlim([levels(1) - 5, levels(end) + 5]);
    xlabel('Force level (% MVC)'); ylabel(tt{p}); grid on;
end

%% ============================ 5b) FIGURE: AMPLITUDE VS. FORCE ============================
% Left: plateau amplitude per level (dots = contractions, dotted = proportional).
% Middle/right: rise and fall windows of all levels with the pooled fits.
fig = newFig('Amplitude vs. force', figW, 7);
subplot(1, 3, 1); hold on;
for s = 1:2
    plot([0, levels], [0; plAmp(:, s)], '-o', 'Color', sigClr{s}, 'MarkerFaceColor', sigClr{s}, 'MarkerSize', 4);
end
for s = 1:2
    scatter(TC.Level, plAmpK{s}, 10, sigClr{s}, 'HandleVisibility', 'off');
end
plot([0 Lref], [0 1], 'k:', 'HandleVisibility', 'off');
xlabel('Force level (% MVC)'); ylabel(sprintf('Amplitude (-, %g %% = 1)', Lref));
title('Plateau amplitude');
legend(sigName, 'Location', 'northwest'); grid on;

xx = linspace(0, max(WR.Torque), 200)';
for s = 1:2
    subplot(1, 3, 1 + s); hold on;
    for i = 1:numel(levels)
        m = isRF & W.Level == levels(i);
        scatter(W.Torque(m), A{s}(m), 6, levCol(i, :), 'filled', 'MarkerFaceAlpha', 0.5);
    end
    plot(xx, polyval(pLin{s},  xx), 'k--', 'LineWidth', 1.2);
    plot(xx, polyval(pQuad{s}, xx), 'k-',  'LineWidth', 1.5);
    xlabel('Torque (% MVC)');
    if s == 1, ylabel(sprintf('Amplitude (-, %g %% plateau = 1)', Lref)); end
    title({sigName(s), sprintf('R^2_{cv} lin. %.2f, quad. %.2f', R2lin(s), R2quad(s))});
    if s == 1
        legend([cellstr(compose("%g %%", levels')); {'Linear'; 'Quadratic'}], 'Location', 'northwest');
    end
    grid on;
end

%% ============================ 5c) FIGURE: TORQUE ESTIMATION ============================
% Estimated vs. measured torque (leave one contraction out) and RMSE vs. baseline.
fig = newFig('Torque estimation, all levels', figW, 7.5);
subplot(1, 2, 1); hold on;
for s = 1:2
    scatter(WR.Torque, yhat{s}, 6, sigClr{s}, 'filled', 'MarkerFaceAlpha', 0.4);
end
lim = [0, 1.1 * Lref];
plot(lim, lim, 'k-'); axis square; xlim(lim); ylim(lim);
xlabel('Measured torque (% MVC)'); ylabel('Estimated torque (% MVC)');
legend([sigName, "Perfect"], 'Location', 'southeast'); title('Rise and fall windows'); grid on;
subplot(1, 2, 2);
bn = ["Baseline", sigName];
b  = bar(categorical(bn, bn), [rmseBase; RMSE]);
b.FaceColor = 'flat';  b.CData = [0.7 0.7 0.7; colEmg; colMmg];
ylabel('RMSE rise/fall (% MVC)'); title('Estimation error'); grid on;


%% ============================ LOCAL FUNCTIONS ============================
% newFig, cvPoly and cvTorque are the same as in analyze_single_measurement.m.

function f = newFig(name, wCm, hCm)
% Figure in its final size in the document, so the fonts are not scaled when exported.
    f = figure('Name', name, 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 wCm hCm]);
end

function T = readAll(folder, fileName, keyCols)
% Reads fileName from folder and all its subfolders. Rows with the same key
% (measurement, contraction) found in more than one file are kept once:
% the most recently modified file wins.
    f = dir(fullfile(folder, "**", fileName));
    assert(~isempty(f), 'No %s found in %s or its subfolders.', fileName, folder);
    [~, ord] = sort([f.datenum]);  f = f(ord);   % oldest first
    T = table();
    for i = 1:numel(f)
        T = [T; readtable(fullfile(f(i).folder, f(i).name), 'TextType', 'string')]; %#ok<AGROW>
    end
    key = string(T.(keyCols{1}));
    for k = 2:numel(keyCols), key = key + "|" + string(T.(keyCols{k})); end
    [~, iLast] = unique(key, 'last');
    if numel(iLast) < height(T)
        warning('%s: %d duplicate rows found in several files; the newest were kept.', fileName, height(T) - numel(iLast));
    end
    T = T(sort(iLast), :);
end

function r2cv = cvPoly(x, y, grp, deg)
% R^2 of a polynomial fit, each contraction predicted from the others.
    yhat = nan(size(y));
    for g = unique(grp)'
        te = grp == g;
        yhat(te) = polyval(polyfit(x(~te), y(~te), deg), x(te));
    end
    r2cv = 1 - sum((y - yhat).^2) / sum((y - mean(y)).^2);
end

function [rmse, yhat] = cvTorque(X, y, grp)
% Torque from the columns of X (plus intercept), leaving out one contraction
% at a time; inputs standardized with the training data. Empty X = baseline.
    yhat = nan(size(y));
    for g = unique(grp)'
        te = grp == g;  tr = ~te;
        mu = mean(X(tr, :), 1);  sd = std(X(tr, :), 0, 1);  sd(sd == 0) = 1;
        b  = [ones(nnz(tr), 1), (X(tr, :) - mu) ./ sd] \ y(tr);
        yhat(te) = [ones(nnz(te), 1), (X(te, :) - mu) ./ sd] * b;
    end
    rmse = sqrt(mean((y - yhat).^2));
end
% =====================================================================
%  ANALYZE_SINGLE_MEASUREMENT  OPM-MMG vs. EMG, one measurement
%
%  Analyses one recording with ramp contractions (rise - plateau - fall):
%  A can the MMG detect muscle activity, B how well does its amplitude
%  follow the torque. The same analysis (steps 10-15) is applied to the
%  EMG, the MMG with transients kept and the MMG with transients removed.
%
%  Manual: set the files, target and contractions under SETTINGS; the
%  figures are shown. Batch: run_all.m sets BATCH, which overwrites these
%  settings.
%  Writes results_summary.csv (per measurement), _contractions.csv and
%  _windows_<measurement>.csv (rows of the same measurement are replaced).
%  Needs at least 2 s of rest and 2 contractions with a plateau (3 for
%  R2cv and RMSE).
% =====================================================================
clearvars -except BATCH; clc; close all;

%% ============================ SETTINGS ============================
mmgShiftSec = 0;          % sensitivity analysis only: shift of the MMG time axis (s), + = MMG later
emgMatFile = "<path to OMGdata>\01_positions\P1\2.mat";
mmgCsvFile = "<path to OMGdata>\01_positions\P1\2.csv";
resultsCsv = "<path to OMGdata>\manual_runs.csv";   % manual mode; batch: results_summary.csv in the recording folder

keepContr = [];           % contractions to use, e.g. [1 2]; [] = all
targetPlateauValue = 30;  % plateau target (% MVC)

fs_emg = 2048;            % EMG sampling rate (Hz)
fs_mmg = 500;             % MMG sampling rate (Hz)

bandEmgHz = [20 500];     % EMG band-pass (Hz)
bandMmgHz = [20 240];     % MMG band-pass (Hz), just below Nyquist (250 Hz)
notchHzMMG   = [50 100 150 200];   % power line + harmonics
notchHzEMG   = [50 100 150 200 250 300 350 400 450];

emgChan = 1;  ppsChan = 2;  performedPathChan = 5;  requestedPathChan = 6;
ppsThreshold       = 3;
plateauTolPct      = 1;   % plateau = requested path within 1 % of the target

edgeTrimSec   = 1;        % s discarded at both ends after filtering
noiseGuardSec = 3;        % rest ends this long before the first contraction

transientK      = 6.5;    % transient: |MMG - moving median| > transientK x local robust SD
transientWinSec = 2;      % window of the moving median and MAD (s)
transientPadSec = 0.025;  % removed around each sample above the threshold: +- this (s)

aucWinSec     = [0.1 0.25 0.5 1 2];   % window lengths for the detection analysis (s)
aucMainWinSec = 0.5;                  % window length for the key values
aucTarget     = 0.9;                  % AUC regarded as reliable detection
winOverlap    = 0.5;                  % overlap of neighbouring windows
perfWinSec    = 0.5;                  % window length for the performance analysis (s)

specWinSec  = 1;          % Welch segment length (s) -> 1 Hz resolution
lfBand      = [1 20];     % low-frequency band (Hz); high-frequency band = filter band of each signal
exclHz      = 50:50:500;  % power line and harmonics; bins within +-notchExclHz are excluded
notchExclHz = 2;

% Figures: width = \textwidth of the thesis (cm), font sizes in pt as they appear in the thesis
figW        = 21;
figFontPt   = 10;
figLegendPt = 9;

names = ["EMG", "MMG, transients kept", "MMG, transients removed"];
namesShort = ["EMG", "MMG kept", "MMG removed"];   % for narrow panels and bar labels
cols  = {[0.2 0.2 0.2], [0.95 0.6 0.6], [0.85 0.2 0.2]};
lsty  = {'-', '--', '-'};

% Batch mode (run_all.m): files, target and contractions come from the job
% table and overwrite the settings above
if exist('BATCH', 'var')
    emgMatFile = BATCH.emg;  mmgCsvFile = BATCH.mmg;  resultsCsv = BATCH.results;
    targetPlateauValue = BATCH.target;  keepContr = BATCH.keep;
end

%% ============================ 1-2) LOAD ============================
S = load(emgMatFile, 'Data');
emgData = S.Data{1};
t_emg         = (0:size(emgData, 1)-1)' / fs_emg;
emg_raw       = emgData(:, emgChan);
pps           = emgData(:, ppsChan);
force         = emgData(:, performedPathChan);
requestedPath = emgData(:, requestedPathChan);

mmgData = readtable(mmgCsvFile);
t_mmg   = mmgData{:, 1};
mmg_raw = mmgData{:, 2};

%% ============================ 3) FILTER ============================
% Analysis signals: band-pass + notch. Spectral signals: 1 Hz high-pass +
% notch only, so that low-frequency content stays visible.
emg_filt = applyFilter(emg_raw, fs_emg, bandEmgHz, notchHzEMG);
mmg_filt = applyFilter(mmg_raw, fs_mmg, bandMmgHz, notchHzMMG);
emg_spec = applyFilter(emg_raw, fs_emg, 1, notchHzEMG);
mmg_spec = applyFilter(mmg_raw, fs_mmg, 1, notchHzMMG);

%% ============================ 4) SYNCHRONIZE AND TRIM ============================
% EMG: t = 0 at the first PPS pulse. MMG: t = 0 at the first whole second.
idxPps = find(pps > ppsThreshold, 1, 'first');
assert(~isempty(idxPps), 'No PPS pulse found in the EMG file.');
t_emg = t_emg - t_emg(idxPps);
t_mmg = t_mmg - t_mmg(find(t_mmg >= ceil(t_mmg(1)), 1, 'first'));
% sensitivity analysis only (mmgShiftSec = 0 in all results)
t_mmg = t_mmg + mmgShiftSec;

keepE = (round(edgeTrimSec*fs_emg) + 1) : (numel(t_emg) - round(edgeTrimSec*fs_emg));
keepM = (round(edgeTrimSec*fs_mmg) + 1) : (numel(t_mmg) - round(edgeTrimSec*fs_mmg));
t_emg = t_emg(keepE);  emg_filt = emg_filt(keepE);  emg_spec = emg_spec(keepE);
force = force(keepE);  requestedPath = requestedPath(keepE);
t_mmg = t_mmg(keepM);  mmg_filt = mmg_filt(keepM);  mmg_spec = mmg_spec(keepM);

% Contractions from the requested path
tr = diff([false; requestedPath(:) > 0; false]);
rampStart = find(tr == 1);
rampEnd   = find(tr == -1) - 1;
nRamps    = numel(rampStart);
assert(nRamps >= 1, 'No contraction found in the requested path.');

rampFirst = rampStart(1);    % rest always ends before the first contraction of the file
if ~isempty(keepContr)
    assert(max(keepContr) <= nRamps, 'Only %d contractions found, keepContr = %s.', nRamps, mat2str(keepContr));
    rampStart = rampStart(keepContr);  rampEnd = rampEnd(keepContr);  nRamps = numel(rampStart);
end

%% ============================ 5) TRANSIENTS (MMG) ============================
% Local threshold: samples whose deviation from the moving median exceeds
% transientK times the local robust spread (moving MAD x 1.4826, window
% transientWinSec), widened by +-transientPadSec. 
winTr   = round(transientWinSec * fs_mmg);
devM    = abs(mmg_filt - movmedian(mmg_filt, winTr));
thrTr   = transientK * 1.4826 * movmad(mmg_filt, winTr);   % threshold per sample (nT/cm)
hit     = devM > thrTr;
maskM   = movmax(double(hit), 2*round(transientPadSec*fs_mmg) + 1) > 0;
evStart = find(diff([false; maskM]) == 1);
evEnd   = find(diff([maskM; false]) == -1);
nEv     = numel(evStart);
mmgClean     = mmg_filt;  mmgClean(maskM)     = NaN;
mmgSpecClean = mmg_spec;  mmgSpecClean(maskM) = NaN;

%% ============================ 6) PHASES ============================
% 1 = rest before the first contraction (ends noiseGuardSec before it),
% 2 = rise, 3 = plateau, 4 = fall, 0 = everything else.
tRest0 = max(t_emg(1), t_mmg(1));
tRest1 = t_emg(rampFirst) - noiseGuardSec;
assert(tRest1 - tRest0 >= 2, 'Less than 2 s of rest before the first contraction.');

phase   = zeros(size(t_emg));
phase(t_emg >= tRest0 & t_emg < tRest1) = 1;
plFirst = nan(nRamps, 1);  plLast = nan(nRamps, 1);
tolPlt  = plateauTolPct / 100 * targetPlateauValue;
for k = 1:nRamps
    idx  = rampStart(k):rampEnd(k);
    isPl = abs(requestedPath(idx) - targetPlateauValue) < tolPlt;
    if ~any(isPl)
        warning('Contraction %d has no plateau at %g %% MVC and is skipped.', k, targetPlateauValue);
        continue;
    end
    plFirst(k) = idx(find(isPl, 1, 'first'));
    plLast(k)  = idx(find(isPl, 1, 'last'));
    phase(rampStart(k):plFirst(k)-1) = 2;
    phase(plFirst(k):plLast(k))      = 3;
    phase(plLast(k)+1:rampEnd(k))    = 4;
end
k_ok    = find(~isnan(plFirst))';
phaseM  = interp1(t_emg, phase, t_mmg, 'nearest');
restInt = [tRest0, tRest1];
platInt = [t_emg(plFirst(k_ok)), t_emg(plLast(k_ok))];

% Check: a clearly higher share in the plateaus than in rest would mean that
% muscle activity crosses the threshold
remRest = 100*mean(maskM(phaseM == 1));
remPlat = 100*mean(maskM(phaseM == 3));

% Torque tracking per contraction: plateau RMSE (performed vs. requested
% path) and plateau CV of the performed path
nC      = numel(k_ok);                        % contractions with a plateau (rows of platInt)
trkRmse = nan(nC, 1);  trkCv = nan(nC, 1);
for j = 1:nC
    idx = plFirst(k_ok(j)):plLast(k_ok(j));
    trkRmse(j) = sqrt(mean((force(idx) - requestedPath(idx)).^2));
    trkCv(j)   = 100 * std(force(idx)) / mean(force(idx));
end

%% ============================ 7) TRANSIENTS: INTERVAL AND PEAK HEIGHT ============================
restSig   = mmgClean(phaseM == 1);
restLevel = median(restSig, 'omitnan');
restRms   = rmsNan(restSig - restLevel);
tPk = nan(nEv, 1);  pkH = nan(nEv, 1);
for j = 1:nEv
    idx = evStart(j):evEnd(j);
    [pkH(j), ip] = max(abs(mmg_filt(idx) - restLevel));
    tPk(j) = t_mmg(idx(ip));
end
medInterval = median(diff(tPk));
meanPeak    = mean(pkH);

%% ============================ 8) SYNCHRONIZATION CHECK ============================
% Lag at the maximum of the cross-correlation of the EMG and MMG envelopes
% (0.25 s moving RMS on a 10 ms grid).
dtS  = 0.01;
tS   = (max(t_emg(1), t_mmg(1)) : dtS : min(t_emg(end), t_mmg(end)))';
envE = interp1(t_emg, sqrt(movmean(emg_filt.^2, round(0.25*fs_emg))), tS);
envM = interp1(t_mmg, sqrt(movmean(mmgClean.^2, round(0.25*fs_mmg), 'omitnan')), tS);
envM = fillmissing(envM, 'linear', 'EndValues', 'nearest');
[cS, lagS] = xcorr(envE - mean(envE), envM - mean(envM), round(3/dtS), 'coeff');
[syncR, iS] = max(cS);
syncLagMs = -1000 * lagS(iS) * dtS;           % positive = MMG later than EMG
if abs(syncLagMs) > 300
    warning('EMG and MMG envelopes are offset by %.0f ms - check the PPS synchronization.', syncLagMs);
end

%% ============================ 9) ANALYSIS WINDOWS ============================
% Windows of perfWinSec (50 % overlap) over each contraction, the same time
% spans for all signals; phase of the window centre, mean torque.
% Windows with less than half of the MMG samples left after transient
% removal are skipped for all signals, so all signals use the same windows.
nWinE = round(perfWinSec * fs_emg);
hopE  = round(nWinE * (1 - winOverlap));
rows  = zeros(0, 5);
for k = k_ok
    for i0 = rampStart(k) : hopE : (rampEnd(k) - nWinE + 1)
        i1 = i0 + nWinE - 1;  ic = round((i0 + i1) / 2);
        rows(end+1, :) = [k, phase(ic), mean(force(i0:i1)), t_emg(i0), t_emg(i1)]; %#ok<SAGROW>
    end
end
[~, nOk] = windowRms(mmgClean, t_mmg, rows(:, 4:5));
rows = rows(nOk >= 0.5 * perfWinSec * fs_mmg, :);
W    = array2table(rows(:, 1:3), 'VariableNames', {'Contraction', 'Phase', 'Torque'});
winT = rows(:, 4:5);
isRF = W.Phase ~= 3;                          % rise and fall: the torque varies
WR   = W(isRF, :);
assert(numel(unique(WR.Contraction)) >= 2, 'The performance analysis needs at least 2 contractions.');

% Baseline for the torque estimation: always the mean torque
[rmseBase, yBase] = cvTorque(zeros(height(WR), 0), WR.Torque, WR.Contraction);
rmsePerC  = @(yh) arrayfun(@(k) sqrt(mean((WR.Torque(WR.Contraction == k) - yh(WR.Contraction == k)).^2)), k_ok');
rmseBaseK = rmsePerC(yBase);

%% =====================================================================
%  ANALYSIS PER SIGNAL (10-15)
%  =====================================================================
sig = struct('x',    {emg_filt, mmg_filt, mmgClean}, ...
             'spec', {emg_spec, mmg_spec, mmgSpecClean}, ...
             't',    {t_emg, t_mmg, t_mmg}, ...
             'fs',   {fs_emg, fs_mmg, fs_mmg}, ...
             'ph',   {phase, phaseM, phaseM}, ...
             'hf',   {bandEmgHz, bandMmgHz, bandMmgHz});
iMain = find(abs(aucWinSec - aucMainWinSec) < 1e-9, 1);
inB   = @(f, b) f >= b(1) & f <= b(2);
powDb = @(f, Pp, Pr, ok, b) 10*log10(sum(Pp(ok & inB(f, b))) / sum(Pr(ok & inB(f, b))));
R     = struct();

for i = 1:3
    s = sig(i);

    % --- 10) SNR: plateau RMS / rest RMS, all plateaus and per contraction ---
    noise   = rmsNan(s.x(s.ph == 1));                             % rest RMS
    denoise = @(rms) sqrt(max(rms.^2 - noise^2, 0));              % amplitude with the rest noise power removed
    plRms   = rmsNan(s.x(s.ph == 3));
    plRmsK  = arrayfun(@(j) rmsNan(s.x(s.t >= platInt(j, 1) & s.t <= platInt(j, 2))), (1:nC)');
    R(i).snr    = 20*log10(plRms / noise);
    R(i).snrK   = 20*log10(plRmsK / noise);
    R(i).noise  = noise;
    R(i).plAmp  = denoise(plRms);
    R(i).plAmpK = denoise(plRmsK);

    % --- 11) Detection: AUC and d' of rest vs. plateau windows ---
    [R(i).auc, R(i).dp, R(i).nRest, R(i).nPlat] = deal(nan(numel(aucWinSec), 1));
    for w = 1:numel(aucWinSec)
        r = rmsWindows(s.x, s.t, restInt, aucWinSec(w), s.fs, winOverlap);
        p = rmsWindows(s.x, s.t, platInt, aucWinSec(w), s.fs, winOverlap);
        R(i).nRest(w) = numel(r);  R(i).nPlat(w) = numel(p);   % number of rest / plateau windows
        if w == iMain, rMain = r; end                          % rest windows reused per contraction
        if numel(r) < 3, continue; end
        [R(i).auc(w), R(i).dp(w)] = detection(p, r);
    end
    R(i).minWin = min([aucWinSec(R(i).auc >= aucTarget), NaN]);   % shortest window with AUC >= aucTarget (NaN = not reached)
    % per contraction (main window length): plateau windows of one contraction vs. the rest windows
    [R(i).aucK, R(i).dpK] = deal(nan(nC, 1));
    for j = 1:nC
        p = rmsWindows(s.x, s.t, platInt(j, :), aucMainWinSec, s.fs, winOverlap);
        if numel(rMain) < 3 || numel(p) < 3, continue; end
        [R(i).aucK(j), R(i).dpK(j)] = detection(p, rMain);
    end

    % --- 12) Signal validity: plateau/rest power ratio ---
    % Per band: 10*log10(summed plateau power / summed rest power); bins near
    % the power line and its harmonics excluded. Ratio per frequency for the figure.
    [Pr, f] = segPsd(s.spec, s.t, restInt, s.fs, specWinSec);
    Pp      = segPsd(s.spec, s.t, platInt, s.fs, specWinSec);
    ok      = ~any(abs(f - exclHz) <= notchExclHz, 2);
    R(i).low   = powDb(f, Pp, Pr, ok, lfBand);
    R(i).high  = powDb(f, Pp, Pr, ok, s.hf);
    R(i).f     = f;
    R(i).ratio = 10*log10(Pp ./ Pr);  R(i).ratio(~ok) = NaN;
    [R(i).lowK, R(i).highK] = deal(nan(nC, 1));               % per contraction
    for j = 1:nC
        Ppj = segPsd(s.spec, s.t, platInt(j, :), s.fs, specWinSec);
        R(i).lowK(j)  = powDb(f, Ppj, Pr, ok, lfBand);
        R(i).highK(j) = powDb(f, Ppj, Pr, ok, s.hf);
    end

    % --- 13) Window amplitude: rest noise power removed, mean plateau = 1 ---
    amp = denoise(windowRms(s.x, s.t, winT));
    R(i).ampAbs = amp;                        % noise removed, not normalized (for pooling across levels)
    R(i).amp = amp / mean(amp(W.Phase == 3));

    % --- 14) Amplitude explained by torque (rise and fall windows) ---
    a = R(i).amp(isRF);
    R(i).pLin  = polyfit(WR.Torque, a, 1);
    R(i).pQuad = polyfit(WR.Torque, a, 2);
    R(i).R2cv  = [cvPoly(WR.Torque, a, WR.Contraction, 1), cvPoly(WR.Torque, a, WR.Contraction, 2)];

    % --- 15) Torque estimated from amplitude (rise and fall, leave one contraction out) ---
    [R(i).RMSE, R(i).yhat] = cvTorque([a, a.^2], WR.Torque, WR.Contraction);
    R(i).rmseK = rmsePerC(R(i).yhat);         % error of each left-out contraction
    if nC < 3                                 % leave-one-out with 2 contractions is not interpretable
       R(i).R2cv(:) = NaN;  R(i).RMSE = NaN;  R(i).rmseK(:) = NaN;
    end
    R(i).mov = sqrt(movmean(s.x.^2, round(perfWinSec*s.fs), 'omitnan'));   % for the figures
end


%% ============================ 16) RESULTS AND KEY VALUES ============================
[folder, name] = fileparts(mmgCsvFile);
[~, parent]    = fileparts(folder);
measName = string(parent) + "/" + string(name);
measTag  = replace(measName, ["/", "%"], ["_", ""]);   % for file names

fprintf('==================== %s ====================\n', measName);
fprintf('Contractions: %d. Rest: %.1f s. Sync lag MMG vs. EMG: %+.0f ms (r = %.2f)\n', ...
    nC, tRest1 - tRest0, syncLagMs, syncR);
fprintf('Transients: %d (local threshold, median: rest %.4f, plateaus %.4f nT/cm), median interval %.2f s, mean peak %.4f nT/cm = %.1f x rest RMS\n', ...
    nEv, median(thrTr(phaseM == 1)), median(thrTr(phaseM == 3)), medInterval, meanPeak, meanPeak/restRms);
fprintf('MMG samples removed: %.1f %% (rest %.1f %%, plateaus %.1f %%)\n\n', 100*mean(maskM), remRest, remPlat);

keyOf  = @(r) [r.snr; r.auc(iMain); r.dp(iMain); r.low; r.high; r.R2cv(1); r.RMSE];
Metric = ["SNR (dB)"; "AUC, 0.5 s windows (-)"; "d', 0.5 s windows (-)"; ...
          sprintf("Plateau/rest power, %d-%d Hz (dB)", lfBand); ...
          "Plateau/rest power, 20 Hz to filter limit (dB)"; ...
          "R2cv amplitude vs. torque, rise/fall, linear (-)"; "RMSE torque, rise/fall (% MVC)"];
EMG = keyOf(R(1));  MMG_kept = keyOf(R(2));  MMG_removed = keyOf(R(3));
disp(table(Metric, EMG, MMG_kept, MMG_removed));
fprintf('RMSE baseline (mean torque only): %.1f %% MVC\n', rmseBase);
fprintf('Shortest window with AUC >= %.2f (MMG, transients removed): %s\n', aucTarget, ...
    winText(R(3).minWin));
fprintf('Torque tracking (plateaus): RMSE %.2f %% MVC, CV %.1f %% (per contraction: %s)\n', ...
    mean(trkRmse), mean(trkCv), strjoin(compose('%.2f', trkRmse'), ', '));
fprintf('Noise floor: EMG %.3g µV, MMG %.4f nT/cm | plateau amplitude: EMG %.3g µV, MMG %.4f nT/cm\n', ...
    R(1).noise, R(3).noise, R(1).plAmp, R(3).plAmp);

% --- one row per measurement in resultsCsv ---
% LowBand / HighBand: plateau/rest power ratio, 1-20 Hz / 20 Hz to filter limit
sigKey   = ["EMG", "MMG_kept", "MMG_removed"];
keyNames = ["SNR", "AUC", "dprime", "LowBand", "HighBand", "R2cv", "RMSE"];
colNames = reshape(keyNames + "_" + sigKey', 1, []);
row = [table(measName, 'VariableNames', {'Measurement'}), ...
       array2table(reshape([EMG'; MMG_kept'; MMG_removed'], 1, []), 'VariableNames', cellstr(colNames)), ...
       array2table([rmseBase, nEv, medInterval, meanPeak, meanPeak/restRms, syncLagMs, 100*mean(maskM)], ...
       'VariableNames', {'RMSE_Baseline', 'Transients_n', 'Transient_interval_median_s', 'Transient_peak_mean', ...
       'Transient_peak_x_restRMS', 'Sync_lag_ms', 'Removed_pct'})];
extra = table();
for i = 1:3
    extra.("Noise_"  + sigKey(i)) = R(i).noise;   % EMG in µV, MMG in nT/cm
    extra.("PlAmp_"  + sigKey(i)) = R(i).plAmp;
end
extra.Removed_rest_pct    = remRest;
extra.Removed_plateau_pct = remPlat;
extra.Track_RMSE          = mean(trkRmse);         % % MVC
extra.Track_CV_pct        = mean(trkCv);
% --- additional values for the appendix ---
extra.Sync_r = syncR;                                   % correlation at the estimated lag
wTag = replace(compose("%g", aucWinSec), ".", "p");     % "0p1" "0p25" "0p5" "1" "2"
for i = 1:3
    for w = 1:numel(aucWinSec)                          % AUC and d' for every window length
        extra.("AUC_"    + sigKey(i) + "_w" + wTag(w)) = R(i).auc(w);
        extra.("dprime_" + sigKey(i) + "_w" + wTag(w)) = R(i).dp(w);
    end
    extra.("Nrest_" + sigKey(i)) = R(i).nRest(iMain);   % rest / plateau windows at 0.5 s
    extra.("Nplat_" + sigKey(i)) = R(i).nPlat(iMain);
    extra.("MinWin_AUC90_" + sigKey(i)) = R(i).minWin;
    extra.("R2cvQuad_" + sigKey(i)) = R(i).R2cv(2);
end
extra.N_rise    = nnz(W.Phase == 2);                    % windows of the performance analysis
extra.N_plateau = nnz(W.Phase == 3);
extra.N_fall    = nnz(W.Phase == 4);
row = [row, extra];
appendRows(resultsCsv, row);

% --- one row per contraction in resultsCsv with _contractions ---
TC = table(repmat(measName, nC, 1), k_ok', 'VariableNames', {'Measurement', 'Contraction'});
perC = {'SNR', 'snrK'; 'AUC', 'aucK'; 'dprime', 'dpK'; 'LowBand', 'lowK'; 'HighBand', 'highK'; 'RMSE', 'rmseK'};
for q = 1:size(perC, 1)
    for i = 1:3
        TC.(char(perC{q, 1} + "_" + sigKey(i))) = R(i).(perC{q, 2});
    end
end
TC.RMSE_Baseline = rmseBaseK;
for i = 1:3
    TC.("Noise_" + sigKey(i)) = repmat(R(i).noise, nC, 1);
    TC.("PlAmp_" + sigKey(i)) = R(i).plAmpK;
end
TC.Track_RMSE   = trkRmse;
TC.Track_CV_pct = trkCv;
appendRows(replace(resultsCsv, ".csv", "_contractions.csv"), TC);

% --- analysis windows (for compare_force_levels.m) ---
Wout = W;
Wout.Measurement = repmat(measName, height(W), 1);
Wout.Target      = repmat(targetPlateauValue, height(W), 1);
Wout.AmpAbs_EMG  = R(1).ampAbs;
Wout.AmpAbs_MMG  = R(3).ampAbs;
winFile = replace(resultsCsv, ".csv", "_windows_" + measTag + ".csv");
writetable(Wout, winFile);

%% ============================ 17) FIGURES ============================
if ~exist('BATCH', 'var')
set(groot, 'defaultAxesFontSize', figFontPt, 'defaultTextFontSize', figFontPt, ...
           'defaultAxesTitleFontSizeMultiplier', 1, 'defaultAxesLabelFontSizeMultiplier', 1, ...
           'defaultLegendFontSize', figLegendPt);
phCol = [0.90 0.55 0; 0 0.45 0.74; 0 0.55 0; 0.85 0.33 0.10];   % rest, rise, plateau, fall
phLbl = {'Rest', 'Rise', 'Plateau', 'Fall'};

tAll = [min(t_emg(1), t_mmg(1)), max(t_emg(end), t_mmg(end))];

% --- 1a: synchronization check: filtered signals with moving RMS, removed transients ---
newFig('Synchronization check', figW, 14);
ax = gobjects(3, 1);
ax(1) = subplot(3, 1, 1); hold on;
plot(t_emg, requestedPath, 'Color', [0.6 0.6 0.6]);  plot(t_emg, force, 'b', 'LineWidth', 1.2);
ylabel('Torque (% MVC)'); legend('Requested', 'Performed', 'Location', 'eastoutside');
title('Torque, EMG and MMG on the synchronized time axis'); grid on;
ax(2) = subplot(3, 1, 2); hold on;
plot(t_emg, emg_filt, 'Color', [0.8 0.8 0.8]);
plot(t_emg, R(1).mov, 'Color', cols{1}, 'LineWidth', 1.2);
ylabel('EMG (\muV)'); legend('Filtered', 'Moving RMS', 'Location', 'eastoutside'); grid on;
ax(3) = subplot(3, 1, 3); hold on;
yRem = mmg_filt;  yRem(~maskM) = NaN;
plot(t_mmg, mmgClean, 'Color', [0.95 0.8 0.8]);
plot(t_mmg, yRem, 'Color', [0.3 0.3 0.9]);
plot(t_mmg, R(3).mov, 'Color', cols{3}, 'LineWidth', 1.2);
ylabel('MMG (nT/cm)'); xlabel('Time (s)');
legend('Filtered', 'Transients', 'Moving RMS', 'Location', 'eastoutside'); grid on;
for a = 1:3
    for k = 1:nRamps
        xline(ax(a), t_emg(rampStart(k)), 'g--', 'HandleVisibility', 'off');
        xline(ax(a), t_emg(rampEnd(k)),   'r--', 'HandleVisibility', 'off');
    end
end
alignAxes(ax, tAll);

% --- 1b: phases and SNR: moving RMS only (own scale), SNR of each contraction above its plateau ---
newFig('Phases and SNR', figW, 17);
ax2  = gobjects(4, 1);
rowT = {t_emg, t_emg, t_mmg, t_mmg};
rowY = {force, R(1).mov, R(2).mov, R(3).mov};
rowP = {phase, phase, phaseM, phaseM};
rowL = {'Torque (% MVC)', 'EMG RMS (\muV)', {'MMG RMS (nT/cm)', 'transients kept'}, {'MMG RMS (nT/cm)', 'transients removed'}};
for p = 1:4
    ax2(p) = subplot(4, 1, p); hold on;
    plotPhases(rowT{p}, rowY{p}, rowP{p}, phCol);
    ylabel(rowL{p}); grid on;
    lbl = phLbl;
    if p > 1, lbl{3} = sprintf('Plateau (%.1f dB)', R(p-1).snr); end
    legend(lbl, 'Location', 'eastoutside');
end
xlabel(ax2(4), 'Time (s)');
title(ax2(1), 'Phases and SNR');
ylM = [min([ax2(3).YLim, ax2(4).YLim]), max([ax2(3).YLim, ax2(4).YLim])];
set(ax2(3:4), 'YLim', ylM);                   % same scale for both MMG rows
for p = 2:4
    yl = ax2(p).YLim;
    ax2(p).YLim = [yl(1), yl(1) + 1.2*(yl(2) - yl(1))];
    text(ax2(p), mean(platInt, 2), repmat(yl(2) + 0.09*(yl(2) - yl(1)), size(platInt, 1), 1), ...
        compose('%.1f dB', R(p-1).snrK), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
        'FontSize', figLegendPt, 'Color', phCol(3, :));
end
alignAxes(ax2, tAll);

% --- 2: detection (AUC and d') vs. window length ---
newFig('Detection', figW, 7);
for k = 1:2
    subplot(1, 2, k); hold on;
    for i = 1:3
        if k == 1, y = R(i).auc; else, y = R(i).dp; end
        plot(aucWinSec, y, '-o', 'Color', cols{i}, 'MarkerFaceColor', cols{i}, 'MarkerSize', 4);
    end
    set(gca, 'XScale', 'log', 'XTick', aucWinSec); xlabel('Window length (s)'); grid on;
    if k == 1
        yline(aucTarget, 'k--', 'HandleVisibility', 'off');
        ylim([0.9 1.005]); ylabel('AUC (-)'); title('AUC');
        legend(namesShort, 'Location', 'southeast');
    else
        ylabel('d'' (-)'); title('d''');
    end
end

% --- 3: spectral validity ---
newFig('Spectral validity', figW, 10);
hold on;
for i = 1:3
    plot(R(i).f, R(i).ratio, lsty{i}, 'Color', cols{i}, 'LineWidth', 1 + 0.2*(i > 1));
end
yline(0, 'k-', 'HandleVisibility', 'off');
xline(lfBand(2), 'k:', 'HandleVisibility', 'off');
xline([bandMmgHz(2) bandEmgHz(2)], 'k--', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log'); xlim([1 bandEmgHz(2)]);
xlabel('Frequency (Hz)'); ylabel('Plateau / rest (dB)');
legend(compose('%s: %d-%d Hz %+.1f dB, 20 Hz to filter limit %+.1f dB', names', ...
    lfBand(1), lfBand(2), [R.low]', [R.high]'), 'Location', 'southoutside');
title('Added power during contraction'); grid on;

% --- 4: amplitude vs. torque ---
newFig('Amplitude vs. torque', figW, 7.5);
xx  = linspace(min(W.Torque), max(W.Torque), 200)';
ax5 = gobjects(3, 1);
for i = 1:3
    ax5(i) = subplot(1, 3, i); hold on;
    for c = 2:4
        r = W.Phase == c;
        scatter(W.Torque(r), R(i).amp(r), 8, phCol(c, :), 'filled', 'MarkerFaceAlpha', 0.6);
    end
    plot(xx, polyval(R(i).pLin, xx), 'k--', 'LineWidth', 1.2);
    plot(xx, polyval(R(i).pQuad, xx), 'k-', 'LineWidth', 1.5);
    xlabel('Torque (% MVC)'); grid on;
    title({char(namesShort(i)), sprintf('R^2_{cv} lin. %.2f, quad. %.2f', R(i).R2cv)});
    if i == 1
        ylabel('Amplitude (-, plateau = 1)');
        legend('Rise', 'Plateau', 'Fall', 'Linear', 'Quadratic', 'Location', 'northwest');
    end
end
linkaxes(ax5(2:3), 'y');

% --- 5: torque estimation ---
newFig('Torque estimation', figW, 8);
subplot(1, 2, 1); hold on;
for i = 1:3
    scatter(WR.Torque, R(i).yhat, 8, cols{i}, 'filled', 'MarkerFaceAlpha', 0.5);
end
lim = [0, 1.1*targetPlateauValue];
plot(lim, lim, 'k-'); axis square; xlim(lim); ylim(lim);
xlabel('Measured torque (% MVC)'); ylabel('Estimated torque (% MVC)');
legend([namesShort, "Perfect"], 'Location', 'southeast'); title('Rise and fall windows'); grid on;
subplot(1, 2, 2);
bn = ["Baseline", namesShort];
b  = bar(categorical(bn, bn), [rmseBase, R.RMSE]);
b.FaceColor = 'flat';  b.CData = [0.7 0.7 0.7; vertcat(cols{:})];
ylabel('RMSE rise/fall (% MVC)'); title('Estimation error'); grid on;

end

%% ============================ LOCAL FUNCTIONS ============================

function f = newFig(name, wCm, hCm)
% Figure in its final size in the document, so the fonts are not scaled when exported.
    f = figure('Name', name, 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 wCm hCm]);
end

function y = applyFilter(x, fs, band, notchHz)
% 4th-order Butterworth band-pass (band = [f1 f2]) or high-pass (band = f1),
% then 2nd-order band-stop filters +-2 Hz at notchHz; all zero phase.
    if numel(band) == 2
        d = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', band(1), ...
            'HalfPowerFrequency2', band(2), 'DesignMethod', 'butter', 'SampleRate', fs);
    else
        d = designfilt('highpassiir', 'FilterOrder', 4, 'HalfPowerFrequency', band, ...
            'DesignMethod', 'butter', 'SampleRate', fs);
    end
    y = filtfilt(d, x);
    for nf = notchHz
        d = designfilt('bandstopiir', 'FilterOrder', 2, 'HalfPowerFrequency1', nf-2, ...
            'HalfPowerFrequency2', nf+2, 'DesignMethod', 'butter', 'SampleRate', fs);
        y = filtfilt(d, y);
    end
end

function [P, f] = segPsd(x, t, intervals, fs, winSec)
% Welch PSD averaged over all gap-free pieces of the intervals, weighted by
% their length; pieces shorter than one Welch segment are skipped.
    n = round(winSec * fs);
    P = [];  f = [];  wSum = 0;
    for k = 1:size(intervals, 1)
        idx = find(t >= intervals(k, 1) & t <= intervals(k, 2));
        ok  = ~isnan(x(idx));
        s   = find(diff([false; ok(:)]) == 1);
        e   = find(diff([ok(:); false]) == -1);
        for j = 1:numel(s)
            piece = idx(s(j):e(j));
            if numel(piece) < n, continue; end
            [p, f] = pwelch(x(piece), hann(n), round(n/2), n, fs);
            if isempty(P), P = zeros(size(p)); end
            P = P + p * numel(piece);  wSum = wSum + numel(piece);
        end
    end
    assert(wSum > 0, 'Rest or plateau too short for the spectral analysis.');
    P = P / wSum;
end

function r = rmsWindows(x, t, intervals, winSec, fs, overlap)
% RMS of the overlapping windows inside each interval; windows with more
% than half of their samples removed (NaN) are skipped.
    n = round(winSec * fs);  hop = max(1, round(n * (1 - overlap)));
    r = zeros(0, 1);
    for k = 1:size(intervals, 1)
        idx = find(t >= intervals(k, 1) & t <= intervals(k, 2));
        if numel(idx) < n, continue; end
        for i0 = idx(1) : hop : (idx(end) - n + 1)
            v = x(i0:i0+n-1);
            if mean(isnan(v)) <= 0.5, r(end+1, 1) = rmsNan(v); end %#ok<AGROW>
        end
    end
end

function [r, n] = windowRms(x, t, winT)
% RMS of x in each window [tStart tEnd] (rows of winT) and the number of
% samples present (not NaN). Windows outside the recording give NaN / 0.
    pos = interp1(t, (1:numel(t))', winT);   % fractional sample positions
    i0  = ceil(pos(:, 1) - 1e-6);  i1 = floor(pos(:, 2) + 1e-6);
    r   = nan(size(winT, 1), 1);  n = zeros(size(r));
    for w = 1:numel(r)
        if isnan(i0(w)) || isnan(i1(w)) || i1(w) < i0(w), continue; end
        v = x(i0(w):i1(w));
        n(w) = nnz(~isnan(v));  r(w) = rmsNan(v);
    end
end

function r = rmsNan(x)
    r = sqrt(mean(x.^2, 'omitnan'));
end

function [auc, dp] = detection(pos, neg)
% AUC and d' of plateau (pos) vs. rest (neg) window RMS values.
    [~, ~, ~, auc] = perfcurve([ones(size(pos)); zeros(size(neg))], [pos; neg], 1);
    dp = (mean(pos) - mean(neg)) / sqrt((var(pos) + var(neg)) / 2);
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

function plotPhases(t, y, ph, col)
% Signal in light grey, each phase (1 rest ... 4 fall) in its colour.
    plot(t, y, 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
    for c = 1:4
        yc = y;  yc(ph ~= c) = NaN;
        plot(t, yc, 'Color', col(c, :), 'LineWidth', 1.3);
    end
end

function appendRows(file, rows)
% Append rows to a CSV; rows of the same measurement are replaced. 
    T = rows;
    if isfile(file)
        T_old = readtable(file, 'TextType', 'string');
        if isequal(T_old.Properties.VariableNames, rows.Properties.VariableNames)
            T = [T_old(~ismember(T_old.Measurement, rows.Measurement), :); rows];
        else
            movefile(file, replace(file, ".csv", "_old.csv"));
            warning('Columns of %s changed; the old file was renamed to *_old.csv.', file);
        end
    end
    writetable(T, file);
end

function alignAxes(ax, xl)
% Same x range and plot width in all panels; x axes linked for zooming.
    drawnow;
    pos   = vertcat(ax.Position);
    left  = max(pos(:, 1));  right = min(pos(:, 1) + pos(:, 3));
    for a = 1:numel(ax), ax(a).Position = [left, pos(a, 2), right - left, pos(a, 4)]; end
    linkaxes(ax, 'x');  xlim(ax(1), xl);
end

function s = winText(w)
    if isnan(w), s = 'not reached'; else, s = sprintf('%.3g s', w); end
end
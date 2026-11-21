% =====================================================================
%  ANALYZE_SUSTAINED_CONTRACTION  Contraction held to task failure (C)
%
%  Exploratory: does the MMG show fatigue (falling median frequency,
%  rising amplitude) like the EMG during a contraction held at the target
%  until task failure? Same filters, synchronization, transient detection
%  and noise reference as analyze_single_measurement.m.
%  Task failure: smoothed torque below failFrac x target for failMinSec.
%  Trends: last vs. first 10 % of the hold and R2 over the hold
%  (descriptive, no p-values). Noise checks: upper band and rest after
%  vs. rest before. See README.md.
%
%  Stand-alone (not in run_all.m): set the files under SETTINGS. One
%  contraction; figures are shown, key values go to resultsCsv.
% =====================================================================
clear; clc; close all;

%% ============================ SETTINGS ============================
emgMatFile = "<path to OMGdata>\04_fatigue\fatigue.mat";
mmgCsvFile = "<path to OMGdata>\04_fatigue\fatigue.csv";
resultsCsv = "<path to OMGdata>\04_fatigue\fatigue_results.csv";

fs_emg = 2048;            % EMG sampling rate (Hz)
fs_mmg = 500;             % MMG sampling rate (Hz)
emgScale = 1;             % factor that converts the stored EMG to µV (e.g. 1000 if stored in mV)

% Filters (identical to the main analysis)
bandEmgHz  = [20 500];
bandMmgHz  = [20 240];
notchHzEMG = 50:50:450;
notchHzMMG = [50 100 150 200];

% Channels in the EMG file
emgChan = 1;  ppsChan = 2;  performedPathChan = 5;  requestedPathChan = 6;
ppsThreshold = 3;

% Hold and task failure
targetPlateauValue = 50;  % target of the sustained contraction (% MVC)
plateauTolPct      = 1;   % hold starts when the requested path is within 1 % of the target
failFrac           = 0.8; % task failure: smoothed torque below 80 % of the target ...
failMinSec         = 1;   % ... for at least 1 s
failSmoothSec      = 1;   % moving mean of the torque for the failure criterion (s)
failGraceSec       = 2;   % no failure search in the first 2 s of the hold

edgeTrimSec   = 1;        % s discarded at both ends after filtering
noiseGuardSec = 3;        % rest ends this long before the contraction (s)
postRestThr   = 3;        % rest after: torque below this (% MVC) ...
postGuardSec  = 1;        % ... starting this long after it falls below (s)
postMinSec    = 5;        % rest after is evaluated only if at least this long (s)

% Transients (identical to the main analysis)
transientK      = 6.5;    % |MMG - moving median| > transientK x local robust SD
transientWinSec = 2;      % window of the moving median and MAD (s)
transientPadSec = 0.025;  % removed around each sample above the threshold: +- this (s)

% Window features
winSec     = 1;           % analysis window (s)
winOverlap = 0.5;         % overlap of neighbouring windows
segSec     = 0.25;        % Welch sub-segment inside a window (s) -> 4 Hz resolution
minSegs    = 3;           % at least this many gap-free sub-segments per window
bandCommon  = bandMmgHz;  % common band for MDF/MNF of EMG and MMG: 20-240 Hz
bandEmgFull = bandEmgHz;  % full EMG band (reference): 20-500 Hz
splitBands  = [20 60; 60 240];   % band power change early -> late (Hz)
hiBand      = [160 240];  % upper part of the band, where muscle power is low (noise check)
lowBand     = [1 15];     % low-frequency band, rest after vs. before (Hz)
edgeFrac    = 0.1;        % early / late = first / last 10 % of the hold

% Figures: width = \textwidth of the thesis
figW        = 16;
figFontPt   = 10;
figLegendPt = 9;
colEmg  = [0.2 0.2 0.2];
colEmgF = [0.6 0.6 0.6];
colMmg  = [0.85 0.2 0.2];
colTq   = [0 0.35 0.8];

%% ============================ 1-2) LOAD ============================
S = load(emgMatFile, 'Data');
emgData = S.Data{1};
t_emg         = (0:size(emgData, 1)-1)' / fs_emg;
emg_raw       = emgScale * emgData(:, emgChan);
pps           = emgData(:, ppsChan);
torquePct     = emgData(:, performedPathChan);   % performed path (% MVC), sampling frequency: 16 Hz
requestedPath = emgData(:, requestedPathChan);

mmgData = readtable(mmgCsvFile);
t_mmg   = mmgData{:, 1};
mmg_raw = mmgData{:, 2};
fsCheck = 1 / median(diff(t_mmg));
if abs(fsCheck - fs_mmg) > 0.01*fs_mmg
    warning('MMG time stamps give %.1f Hz, but fs_mmg = %g Hz.', fsCheck, fs_mmg);
end

%% ============================ 3) FILTER ============================
% Analysis signals: band-pass + notch. Spectral signals: 1 Hz high-pass +
% notch only, so that low-frequency content stays visible.
emg_filt = applyFilter(emg_raw, fs_emg, bandEmgHz, notchHzEMG);
mmg_filt = applyFilter(mmg_raw, fs_mmg, bandMmgHz, notchHzMMG);
mmg_spec = applyFilter(mmg_raw, fs_mmg, 1, notchHzMMG);

%% ============================ 4) SYNCHRONIZE AND TRIM ============================
idxPps = find(pps > ppsThreshold, 1, 'first');
assert(~isempty(idxPps), 'No PPS pulse found in the EMG file.');
t_emg = t_emg - t_emg(idxPps);
t_mmg = t_mmg - t_mmg(find(t_mmg >= ceil(t_mmg(1)), 1, 'first'));

keepE = (round(edgeTrimSec*fs_emg) + 1) : (numel(t_emg) - round(edgeTrimSec*fs_emg));
keepM = (round(edgeTrimSec*fs_mmg) + 1) : (numel(t_mmg) - round(edgeTrimSec*fs_mmg));
t_emg = t_emg(keepE);  emg_filt = emg_filt(keepE);
torquePct = torquePct(keepE);  requestedPath = requestedPath(keepE);
t_mmg = t_mmg(keepM);  mmg_filt = mmg_filt(keepM);  mmg_spec = mmg_spec(keepM);

tr = diff([false; requestedPath(:) > 0; false]);
rampStart = find(tr == 1);
rampEnd   = find(tr == -1) - 1;
assert(~isempty(rampStart), 'No contraction found in the requested path.');
if numel(rampStart) > 1
    warning('%d contractions found in the requested path; the first one is analysed.', numel(rampStart));
end
rampStart = rampStart(1);  rampEnd = rampEnd(1);

%% ============================ 5) TRANSIENTS (MMG) ============================
% Same local threshold as in the main analysis
winTr   = round(transientWinSec * fs_mmg);
devM    = abs(mmg_filt - movmedian(mmg_filt, winTr));
thrTr   = transientK * 1.4826 * movmad(mmg_filt, winTr);
hit     = devM > thrTr;
maskM   = movmax(double(hit), 2*round(transientPadSec*fs_mmg) + 1) > 0;
evStart = find(diff([false; maskM]) == 1);
evEnd   = find(diff([maskM; false]) == -1);
nEv     = numel(evStart);
mmgRem  = mmg_filt;  mmgRem(maskM) = NaN;                       % muscle band, transients removed
tmp     = mmg_spec;  tmp(maskM) = NaN;
mmgLow  = fillmissing(tmp, 'linear', 'EndValues', 'nearest');   % low-frequency, gaps of removed transients filled

%% ============================ 6) PHASES ============================
tolPlt = plateauTolPct / 100 * targetPlateauValue;
idx    = rampStart:rampEnd;
isPl   = abs(requestedPath(idx) - targetPlateauValue) < tolPlt;
assert(any(isPl), 'The requested path never reaches %g %% MVC - check targetPlateauValue.', targetPlateauValue);
holdStart = idx(find(isPl, 1, 'first'));
plLast    = idx(find(isPl, 1, 'last'));

% Task failure: smoothed torque below failFrac x target for failMinSec,
% searched from failGraceSec after the start of the hold up to the end of
% the requested plateau
tq     = movmean(torquePct, round(failSmoothSec*fs_emg));
below  = tq < failFrac * targetPlateauValue;
nMin   = round(failMinSec * fs_emg);
runLen = movsum(double(below), [0 nMin-1]);
cand   = (1:numel(below))' >= holdStart + round(failGraceSec*fs_emg) & runLen >= nMin;
iFail  = find(cand, 1, 'first');
failureFound = ~isempty(iFail) && iFail <= plLast;
if failureFound
    holdEnd = iFail - 1;
else
    holdEnd = plLast;
    warning('No task failure found by the criterion; the hold ends with the requested path.');
end
tHold0  = t_emg(holdStart);
tHold1  = t_emg(holdEnd);
holdDur = tHold1 - tHold0;

% Torque tracking during the hold, up to task failure (as in the main
% analysis: RMSE performed vs. requested path, CV of the performed path)
idxH    = holdStart:holdEnd;
trkRmse = sqrt(mean((torquePct(idxH) - requestedPath(idxH)).^2));
trkCv   = 100 * std(torquePct(idxH)) / mean(torquePct(idxH));

% Rest before the contraction (noise reference)
tRest0 = max(t_emg(1), t_mmg(1));
tRest1 = t_emg(rampStart) - noiseGuardSec;
assert(tRest1 - tRest0 >= 2, 'Less than 2 s of rest before the contraction.');
inRestE = t_emg >= tRest0 & t_emg < tRest1;
inRestM = t_mmg >= tRest0 & t_mmg < tRest1;

% Rest after the contraction (evaluated only if at least postMinSec long)
tqS    = movmean(torquePct, round(0.5*fs_emg));
iOff   = find((1:numel(tqS))' > holdEnd & tqS < postRestThr, 1, 'first');
postOk = false;  postDur = NaN;
if ~isempty(iOff)
    tPost0  = t_emg(iOff) + postGuardSec;
    tPost1  = min(t_mmg(end), t_emg(end));
    postDur = tPost1 - tPost0;
    postOk  = postDur >= postMinSec;
end
if postOk
    inPostE = t_emg >= tPost0 & t_emg <= tPost1;
    inPostM = t_mmg >= tPost0 & t_mmg <= tPost1;
    if max(tqS(inPostE)) > postRestThr
        warning('Torque rises above %g %% MVC in the rest after the contraction - check the interval.', postRestThr);
    end
end

% Early / late parts of the hold
inEarlyE = t_emg >= tHold0 & t_emg < tHold0 + edgeFrac*holdDur;
inLateE  = t_emg >  tHold1 - edgeFrac*holdDur & t_emg <= tHold1;
inHoldE  = t_emg >= tHold0 & t_emg <= tHold1;
inEarlyM = t_mmg >= tHold0 & t_mmg < tHold0 + edgeFrac*holdDur;
inLateM  = t_mmg >  tHold1 - edgeFrac*holdDur & t_mmg <= tHold1;
inHoldM  = t_mmg >= tHold0 & t_mmg <= tHold1;

%% ============================ 7) TRANSIENTS: QUALITY, SYNCHRONIZATION ============================
restSig   = mmgRem(inRestM);
restLevel = median(restSig, 'omitnan');
restRms   = rmsNan(restSig - restLevel);
tPk = nan(nEv, 1);  pkH = nan(nEv, 1);
for j = 1:nEv
    ii = evStart(j):evEnd(j);
    [pkH(j), ip] = max(abs(mmg_filt(ii) - restLevel));
    tPk(j) = t_mmg(ii(ip));
end
medInterval = median(diff(tPk));
meanPeak    = mean(pkH);
remRest  = 100*mean(maskM(inRestM));
remHold  = 100*mean(maskM(inHoldM));
remEarly = 100*mean(maskM(inEarlyM));
remLate  = 100*mean(maskM(inLateM));
% A clearly higher share late in the hold would mean that muscle activity crosses the threshold
if remLate > max(1, 3*max(remRest, remEarly))
    warning('Removed samples: rest %.1f %%, early %.1f %%, late %.1f %% - check transientK.', ...
        remRest, remEarly, remLate);
end

% Synchronization check (as in the main analysis): lag at the maximum of the
% cross-correlation of the EMG and MMG envelopes (0.25 s moving RMS on a 10 ms grid)
dtS  = 0.01;
tS   = (max(t_emg(1), t_mmg(1)) : dtS : min(t_emg(end), t_mmg(end)))';
envE = interp1(t_emg, sqrt(movmean(emg_filt.^2, round(0.25*fs_emg))), tS);
envM = interp1(t_mmg, sqrt(movmean(mmgRem.^2, round(0.25*fs_mmg), 'omitnan')), tS);
envM = fillmissing(envM, 'linear', 'EndValues', 'nearest');
[cS, lagS] = xcorr(envE - mean(envE), envM - mean(envM), round(3/dtS), 'coeff');
[syncR, iS] = max(cS);
syncLagMs = -1000 * lagS(iS) * dtS;           % positive = MMG later than EMG
if abs(syncLagMs) > 300
    warning('EMG and MMG envelopes are offset by %.0f ms - check the PPS synchronization.', syncLagMs);
end

%% ============================ 8) NOISE REFERENCE AND SNR ============================
% Noise = rest RMS before the contraction; rest PSD for the noise correction.
noiseE = rmsNan(emg_filt(inRestE));
noiseM = rmsNan(mmgRem(inRestM));
if noiseE < 0.1
    warning('EMG rest RMS = %.3g - the EMG is probably not in µV; set emgScale (e.g. 1000 for mV).', noiseE);
end
[PrestE, fW_E] = winPsd(emg_filt(inRestE), fs_emg, segSec);
[PrestM, fW_M] = winPsd(mmgRem(inRestM),   fs_mmg, segSec);

snr = @(x, noise) 20*log10(rmsNan(x) / noise);
SNR_EMG = [snr(emg_filt(inHoldE), noiseE); snr(emg_filt(inEarlyE), noiseE); snr(emg_filt(inLateE), noiseE)];
SNR_MMG = [snr(mmgRem(inHoldM),  noiseM); snr(mmgRem(inEarlyM),  noiseM); snr(mmgRem(inLateM),  noiseM)];
T_snr = table(["Whole hold"; "First 10 %"; "Last 10 %"], SNR_EMG, SNR_MMG, ...
    'VariableNames', {'Part', 'SNR_EMG_dB', 'SNR_MMG_dB'});

%% ============================ 9) WINDOW FEATURES ALONG THE HOLD ============================
% Windows of winSec (winOverlap) over the hold. Per window: torque SD,
% RMS (noise removed), MDF/MNF in the common band 20-240 Hz (EMG also
% 20-500 Hz), MMG MDF/MNF also with the rest spectrum subtracted.
% TimeNorm = window centre in % of the hold duration.
nWinE  = round(winSec * fs_emg);
hopE   = max(1, round(nWinE * (1 - winOverlap)));
starts = holdStart : hopE : (holdEnd - nWinE + 1);
nWin   = numel(starts);
assert(nWin >= 10, 'The hold is too short for the window analysis (%d windows).', nWin);

[TimeNorm, TorqueSD, EmgRms, EmgMdf, EmgMnf, EmgMdfFull, ...
 MmgRms, MmgMdf, MmgMnf, MmgMdfNc, MmgMnfNc] = deal(nan(nWin, 1));
PE = nan(numel(fW_E), nWin);  PM = nan(numel(fW_M), nWin);

for w = 1:nWin
    i0 = starts(w);  i1 = i0 + nWinE - 1;
    tA = t_emg(i0);  tB = tA + winSec;
    TimeNorm(w) = 100 * ((tA + tB)/2 - tHold0) / holdDur;

    % same windows for all signals: skip if the MMG window is not usable
    m = mmgRem(t_mmg >= tA & t_mmg < tB);
    if mean(~isnan(m)) < 0.5, continue; end
    [pM, ~, nS] = winPsd(m, fs_mmg, segSec);
    if nS < minSegs, continue; end

    TorqueSD(w) = std(detrend(torquePct(i0:i1)));

    e = emg_filt(i0:i1);
    EmgRms(w) = sqrt(max(mean(e.^2) - noiseE^2, 0));          % noise removed
    PE(:, w)  = winPsd(e, fs_emg, segSec);
    [EmgMdf(w), EmgMnf(w)] = specMoments(PE(:, w), fW_E, bandCommon);
    EmgMdfFull(w)          = specMoments(PE(:, w), fW_E, bandEmgFull);

    MmgRms(w) = sqrt(max(mean(m.^2, 'omitnan') - noiseM^2, 0));  % noise removed
    PM(:, w)  = pM;
    [MmgMdf(w),   MmgMnf(w)]   = specMoments(pM, fW_M, bandCommon);
    [MmgMdfNc(w), MmgMnfNc(w)] = specMoments(max(pM - PrestM, 0), fW_M, bandCommon);
end
F = table(TimeNorm, TorqueSD, EmgRms, EmgMdf, EmgMnf, EmgMdfFull, MmgRms, MmgMdf, MmgMnf, MmgMdfNc, MmgMnfNc);
isEarly = F.TimeNorm <= 100*edgeFrac;
isLate  = F.TimeNorm >= 100*(1 - edgeFrac);
nWinUsed = nnz(~isnan(F.MmgMdf));

%% ============================ 10) TRENDS ============================
% Initial: mean of the first 10 % of the hold. Change: last 10 % vs. first
% 10 %, in % of the initial value. R2: linear regression on normalized
% hold duration (descriptive only; overlapping windows, no p-values).
featList = {
    'EMG RMS (uV)',                             'EmgRms'
    'MMG RMS (nT/cm)',                          'MmgRms'
    'EMG MDF 20-240 Hz (Hz)',                   'EmgMdf'
    'MMG MDF 20-240 Hz (Hz)',                   'MmgMdf'
    'MMG MDF 20-240 Hz, noise-corr. (Hz)',      'MmgMdfNc'
    'EMG MNF 20-240 Hz (Hz)',                   'EmgMnf'
    'MMG MNF 20-240 Hz (Hz)',                   'MmgMnf'
    'MMG MNF 20-240 Hz, noise-corr. (Hz)',      'MmgMnfNc'
    'EMG MDF 20-500 Hz, reference (Hz)',        'EmgMdfFull'
    'Torque SD (% MVC)',                        'TorqueSD'
    };
nF = size(featList, 1);
[Initial, Change_pct, R2] = deal(nan(nF, 1));
for q = 1:nF
    [Initial(q), Change_pct(q), R2(q)] = trendStats(F.TimeNorm, F.(featList{q, 2}), edgeFrac);
end
T_trend = table(string(featList(:, 1)), Initial, Change_pct, R2, ...
    'VariableNames', {'Measure', 'Initial', 'Change_pct', 'R2'});
trendOf = @(key) find(strcmp(featList(:, 2), key));

%% ============================ 11) BAND POWER, NOISE CHECKS ============================
% Band power change, last vs. first 10 % of the hold (dB). MMG with and
% without subtracting the rest power: if both show the same change, the
% change is not caused by the noise correction.
chgDb = @(x) 10*log10(mean(x(isLate), 'omitnan') / mean(x(isEarly), 'omitnan'));
nB = size(splitBands, 1);
[Band_EMG_dB, Band_MMG_dB, Band_MMG_uncorr_dB] = deal(nan(nB, 1));
for b = 1:nB
    Band_EMG_dB(b)        = chgDb(bandSum(PE, fW_E, splitBands(b, :)));
    Band_MMG_dB(b)        = chgDb(bandSum(max(PM - PrestM, 0), fW_M, splitBands(b, :)));
    Band_MMG_uncorr_dB(b) = chgDb(bandSum(PM, fW_M, splitBands(b, :)));
end
T_band = table(compose("%d-%d Hz", splitBands), Band_EMG_dB, Band_MMG_dB, Band_MMG_uncorr_dB, ...
    'VariableNames', {'Band', 'EMG_dB', 'MMG_noise_corr_dB', 'MMG_uncorr_dB'});

% Noise check 1: MMG power in the upper band (little muscle power), relative to rest
inHi = fW_M >= hiBand(1) & fW_M <= hiBand(2) & all(abs(fW_M - notchHzMMG) > 6, 2);
pHi  = bandSumMask(PM, inHi);
hiEarly_dB = 10*log10(mean(pHi(isEarly), 'omitnan') / sum(PrestM(inHi)));
hiLate_dB  = 10*log10(mean(pHi(isLate),  'omitnan') / sum(PrestM(inHi)));

% Noise check 2: rest after vs. rest before the contraction
[postMMG_dB, postEMG_dB, postMus_dB, postHi_dB, postLow_dB] = deal(NaN);
if postOk
    postMMG_dB = 20*log10(rmsNan(mmgRem(inPostM))   / noiseM);
    postEMG_dB = 20*log10(rmsNan(emg_filt(inPostE)) / noiseE);
    PpostM     = winPsd(mmgRem(inPostM), fs_mmg, segSec);
    inC        = fW_M >= bandCommon(1) & fW_M <= bandCommon(2);
    postMus_dB = 10*log10(sum(PpostM(inC)) / sum(PrestM(inC)));
    postHi_dB  = 10*log10(sum(PpostM(inHi)) / sum(PrestM(inHi)));
    [PlowPre, fL] = winPsd(mmgLow(inRestM), fs_mmg, 1);   % 1 Hz resolution
    PlowPost      = winPsd(mmgLow(inPostM), fs_mmg, 1);
    inL = fL >= lowBand(1) & fL <= lowBand(2);
    postLow_dB = 10*log10(sum(PlowPost(inL)) / sum(PlowPre(inL)));
end

%% ============================ 12) RESULTS SUMMARY ============================
fprintf('==================== SUSTAINED CONTRACTION TO TASK FAILURE ====================\n');
fprintf('Hold at %g %% MVC: %.1f s (task failure: %s, criterion %.0f %% of target for %g s). Rest before: %.1f s.\n', ...
    targetPlateauValue, holdDur, string(failureFound), 100*failFrac, failMinSec, tRest1 - tRest0);
fprintf('Torque: performed path. Windows used: %d of %d.\n', nWinUsed, nWin);
fprintf('Transients: %d, median interval %.2f s, mean peak %.1f x rest RMS\n', nEv, medInterval, meanPeak/restRms);
fprintf('MMG samples removed: rest %.1f %%, hold %.1f %% (first 10 %% %.1f, last 10 %% %.1f)\n', ...
    remRest, remHold, remEarly, remLate);
fprintf('Noise floor: EMG %.3g µV, MMG %.4f nT/cm\n', noiseE, noiseM);

fprintf('\n--- Data quality (column "Fatigue" of the data quality table) ---\n');
fprintf('Measurements x contractions        1 x 1\n');
fprintf('Tracking RMSE (%% MVC)              %.2f   (hold up to task failure)\n', trkRmse);
fprintf('Tracking CV (%%)                    %.1f\n', trkCv);
fprintf('Transients per recording           %d\n', nEv);
fprintf('Transient interval (s)             %.2f\n', medInterval);
fprintf('Transient peak (x rest RMS)        %.1f\n', meanPeak/restRms);
fprintf('Samples removed, rest (%%)          %.1f\n', remRest);
fprintf('Samples removed, hold (%%)          %.1f\n', remHold);
fprintf('MMG noise floor (pT/cm)            %.1f\n', 1000*noiseM);
fprintf('Sync lag MMG vs. EMG (ms)          %+.0f   (r = %.2f)\n', syncLagMs, syncR);

fprintf('\n--- SNR (RMS / rest RMS, no noise removed) ---\n');
disp(T_snr);

fprintf('--- Changes during the hold (initial = first 10 %%, change = last vs. first 10 %%) ---\n');
disp(T_trend);

fprintf('--- Band power, last vs. first 10 %% of the hold ---\n');
disp(T_band);

fprintf('--- Noise checks ---\n');
fprintf('MMG %d-%d Hz relative to rest: first 10 %% %+.1f dB, last 10 %% %+.1f dB\n', hiBand, hiEarly_dB, hiLate_dB);
if postOk
    fprintf('Rest after the contraction (%.1f s) vs. rest before: MMG %+.1f dB (%d-%d Hz %+.1f | %d-%d Hz %+.1f | %d-%d Hz %+.1f dB), EMG %+.1f dB\n', ...
        postDur, postMMG_dB, bandCommon, postMus_dB, hiBand, postHi_dB, lowBand, postLow_dB, postEMG_dB);
else
    fprintf('Rest after the contraction: %.1f s, shorter than %g s - not evaluated\n', postDur, postMinSec);
end

%% ============================ 13) FIGURES ============================
set(groot, 'defaultAxesFontSize', figFontPt, 'defaultTextFontSize', figFontPt, ...
           'defaultAxesTitleFontSizeMultiplier', 1, 'defaultAxesLabelFontSizeMultiplier', 1, ...
           'defaultLegendFontSize', figLegendPt);
lbl = @(key) sprintf('%+.1f %%, R^2 %.2f', Change_pct(trendOf(key)), R2(trendOf(key)));

% --- 1: overview: torque, EMG and MMG with hold and removed transients ---
emgMov = sqrt(movmean(emg_filt.^2, round(winSec*fs_emg)));
mmgMov = sqrt(movmean(mmgRem.^2,   round(winSec*fs_mmg), 'omitnan'));
fig1 = newFig('Overview', figW, 13);
ax = gobjects(3, 1);
ax(1) = subplot(3, 1, 1); hold on;
plot(t_emg, requestedPath, 'Color', [0.7 0.7 0.7]);
plot(t_emg, torquePct, 'Color', colTq, 'LineWidth', 1);
yline(failFrac*targetPlateauValue, 'k:', 'HandleVisibility', 'off');
ylabel('Torque (% MVC)'); legend('Requested', 'Performed', 'Location', 'eastoutside'); grid on;
ax(2) = subplot(3, 1, 2); hold on;
plot(t_emg, emg_filt, 'Color', [0.82 0.82 0.82]);
plot(t_emg, emgMov, 'Color', colEmg, 'LineWidth', 1);
ylabel('EMG (\muV)'); legend('Filtered', sprintf('%g s RMS', winSec), 'Location', 'eastoutside'); grid on;
ax(3) = subplot(3, 1, 3); hold on;
yRem = mmg_filt;  yRem(~maskM) = NaN;
plot(t_mmg, mmgRem, 'Color', [0.95 0.82 0.82]);
plot(t_mmg, yRem, 'Color', [0.3 0.3 0.9]);
plot(t_mmg, mmgMov, 'Color', colMmg, 'LineWidth', 1);
ylabel('MMG (nT/cm)'); xlabel('Time (s)');
legend('Filtered', 'Transients', sprintf('%g s RMS', winSec), 'Location', 'eastoutside'); grid on;
for a = 1:3
    xline(ax(a), tHold0, 'k--', 'HandleVisibility', 'off');
    xline(ax(a), tHold1, 'k-',  'HandleVisibility', 'off');
end
alignAxes(ax, [tRest0, max(t_emg(end), t_mmg(end))]);

% --- 2: fatigue trends, relative to the first 10 % of the hold ---
fig2 = newFig('Fatigue trends', figW, 9.5);
panels = {
    '(a) Median frequency', {'EmgMdf',     colEmg,  '-',  'EMG 20-240 Hz'; ...
                             'EmgMdfFull', colEmgF, '--', 'EMG 20-500 Hz'; ...
                             'MmgMdf',     colMmg,  '-',  'MMG 20-240 Hz'}
    '(b) Amplitude',        {'EmgRms', colEmg, '-', 'EMG'; ...
                             'MmgRms', colMmg, '-', 'MMG'}
    };
axT = gobjects(2, 1);
for s = 1:2
    axT(s) = subplot(1, 2, s); hold on;
    P_ = panels{s, 2};  h = gobjects(size(P_, 1), 1);
    for j = 1:size(P_, 1)
        y  = F.(P_{j, 1});
        yn = 100 * y / abs(mean(y(isEarly), 'omitnan'));
        ok = ~isnan(yn);
        plot(F.TimeNorm, yn, P_{j, 3}, 'Color', [P_{j, 2} 0.3], 'LineWidth', 0.5);
        cf = polyfit(F.TimeNorm(ok), yn(ok), 1);
        h(j) = plot([0 100], polyval(cf, [0 100]), P_{j, 3}, 'Color', P_{j, 2}, 'LineWidth', 2);
    end
    yline(100, 'k:');
    % legend below the panel, so it never covers the data or exceeds the axes
    legend(h, compose("%s: %s", string(P_(:, 4)), string(cellfun(lbl, P_(:, 1), 'UniformOutput', false))), ...
        'Location', 'southoutside', 'Box', 'off');
    xlabel('Hold duration (%)'); ylabel('Relative to initial value (%)');
    title(panels{s, 1}); grid on; box on;
end

drawnow;
pT = vertcat(axT.Position);
bot = max(pT(:, 2));  top = min(pT(:, 2) + pT(:, 4));
for s = 1:2, axT(s).Position = [pT(s, 1), bot, pT(s, 3), top - bot]; end

% --- 3: spectra early vs. late, normalized to the power in the common band ---
normP = @(P, f) P / sum(P(f >= bandCommon(1) & f <= bandCommon(2)), 'omitnan');
PE_early = normP(mean(PE(:, isEarly), 2, 'omitnan'), fW_E);
PE_late  = normP(mean(PE(:, isLate),  2, 'omitnan'), fW_E);
PMc      = max(PM - PrestM, 0);
PM_early = normP(mean(PMc(:, isEarly), 2, 'omitnan'), fW_M);
PM_late  = normP(mean(PMc(:, isLate),  2, 'omitnan'), fW_M);
fig3 = newFig('Spectra early vs. late', figW, 7);
spec = {'(a) EMG', fW_E, PE_early, PE_late, colEmg; ...
        '(b) MMG, rest spectrum subtracted', fW_M, PM_early, PM_late, colMmg};
for s = 1:2
    subplot(1, 2, s); hold on;
    inV  = spec{s, 2} <= 250;
    yMax = 1.1 * max([spec{s, 3}(inV); spec{s, 4}(inV)]);
    xline(notchHzMMG, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    c0 = spec{s, 5};
    plot(spec{s, 2}, spec{s, 3}, 'Color', 0.45*c0 + 0.55, 'LineWidth', 1.3);
    plot(spec{s, 2}, spec{s, 4}, 'Color', c0, 'LineWidth', 1.3);
    xlim([0 250]); ylim([0 yMax]);
    xlabel('Frequency (Hz)'); ylabel('Normalized PSD (-)');
    title(spec{s, 1}); legend('First 10 % of hold', 'Last 10 % of hold'); grid on; box on;
end


%% ============================ 14) KEY VALUES ============================
% One row per measurement in resultsCsv; measurement name = <folder>/<file>.
[folder, name] = fileparts(mmgCsvFile);
[~, parent]    = fileparts(folder);
keyNames = ["Hold_s", "Failure_found", "Windows_used", ...
            "Track_RMSE", "Track_CV_pct", "Sync_lag_ms", "Sync_r", ...
            "Transients_n", "Transient_interval_median_s", "Transient_peak_x_restRMS", ...
            "Removed_rest_pct", "Removed_hold_pct", "Removed_first10_pct", "Removed_last10_pct", ...
            "Noise_EMG", "Noise_MMG", ...
            "SNR_EMG_hold", "SNR_EMG_first10", "SNR_EMG_last10", ...
            "SNR_MMG_hold", "SNR_MMG_first10", "SNR_MMG_last10", ...
            "Init_" + string(featList(:, 2))', "Chg_" + string(featList(:, 2))', "R2_" + string(featList(:, 2))', ...
            "Band20_60_EMG", "Band20_60_MMG", "Band20_60_MMGuncorr", ...
            "Band60_240_EMG", "Band60_240_MMG", "Band60_240_MMGuncorr", ...
            "Hi_first10_dB", "Hi_last10_dB", ...
            "Post_s", "Post_MMG_dB", "Post_MMG_20_240_dB", "Post_MMG_hi_dB", "Post_MMG_low_dB", "Post_EMG_dB"];
keyVals  = [holdDur, double(failureFound), nWinUsed, ...
            trkRmse, trkCv, syncLagMs, syncR, ...
            nEv, medInterval, meanPeak/restRms, ...
            remRest, remHold, remEarly, remLate, ...
            noiseE, noiseM, ...
            SNR_EMG', SNR_MMG', ...
            Initial', Change_pct', R2', ...
            Band_EMG_dB(1), Band_MMG_dB(1), Band_MMG_uncorr_dB(1), ...
            Band_EMG_dB(2), Band_MMG_dB(2), Band_MMG_uncorr_dB(2), ...
            hiEarly_dB, hiLate_dB, ...
            postDur, postMMG_dB, postMus_dB, postHi_dB, postLow_dB, postEMG_dB];
row = [table(string(parent) + "/" + string(name), 'VariableNames', {'Measurement'}), ...
       array2table(keyVals, 'VariableNames', cellstr(keyNames))];
appendRows(resultsCsv, row);
fprintf('Key values saved: %s\n', resultsCsv);


%% ============================ LOCAL FUNCTIONS ============================

function f = newFig(name, wCm, hCm)
% Figure in its final size in the document, so the fonts are not scaled when exported.
    f = figure('Name', name, 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 wCm hCm]);
end

function y = applyFilter(x, fs, band, notchHz)
% 4th-order Butterworth band-pass (band = [f1 f2]) or high-pass (band = f1),
% then 2nd-order band-stop filters +-2 Hz at notchHz; all zero phase.
% Identical to the main analysis.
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

function [P, f, nUsed] = winPsd(x, fs, segSec)
% One-sided PSD: mean Hann periodogram of the segSec sub-segments of x
% (50 % overlap). Sub-segments containing NaN are skipped.
    x   = x(:);
    n   = round(segSec * fs);
    hop = round(n / 2);
    w   = hann(n);
    U   = sum(w.^2);
    nf  = floor(n/2) + 1;
    P   = zeros(nf, 1);  nUsed = 0;
    for i0 = 1 : hop : (numel(x) - n + 1)
        s = x(i0:i0+n-1);
        if any(isnan(s)), continue; end
        X = fft(w .* (s - mean(s)));
        P = P + abs(X(1:nf)).^2;
        nUsed = nUsed + 1;
    end
    if nUsed == 0
        P(:) = NaN;
    else
        P = P / (nUsed * fs * U);
        P(2:end-1) = 2 * P(2:end-1);
    end
    f = (0:nf-1)' * fs / n;
end

function s = bandSum(P, f, band)
% Power in band for each window (column); windows without a spectrum give NaN.
    s = bandSumMask(P, f >= band(1) & f <= band(2));
end

function s = bandSumMask(P, in)
    Pin = P(in, :);
    s = sum(Pin, 1, 'omitnan')';
    s(all(isnan(Pin), 1)') = NaN;
end

function [mdf, mnf] = specMoments(P, f, band)
% Median frequency (interpolated between bins) and mean frequency of the
% PSD inside band.
    in = f >= band(1) & f <= band(2);
    p  = P(in);  ff = f(in);
    p(isnan(p)) = 0;  p = max(p, 0);
    if sum(p) <= 0, mdf = NaN; mnf = NaN; return; end
    cs = cumsum(p) / sum(p);
    k  = find(cs >= 0.5, 1, 'first');
    if k == 1
        mdf = ff(1);
    else
        mdf = ff(k-1) + (0.5 - cs(k-1)) / (cs(k) - cs(k-1)) * (ff(k) - ff(k-1));
    end
    mnf = sum(ff .* p) / sum(p);
end

function [y0, chg, r2] = trendStats(tn, y, edgeFrac)
% Initial value (first edgeFrac), change last vs. first edgeFrac in % of
% the initial value, and R^2 of the linear regression on normalized time.
    ok = ~isnan(y) & ~isnan(tn);
    tn = tn(ok);  y = y(ok);
    [y0, chg, r2] = deal(NaN);
    if numel(y) < 5, return; end
    y0 = mean(y(tn <= 100*edgeFrac));
    y1 = mean(y(tn >= 100*(1 - edgeFrac)));
    if isnan(y0) || y0 == 0, return; end
    chg = 100 * (y1 - y0) / abs(y0);
    r2  = corr(tn, y)^2;
end

function r = rmsNan(x)
    r = sqrt(mean(x.^2, 'omitnan'));
end

function appendRows(file, rows)
% Append rows to a CSV; rows of the same measurement are replaced. If the
% columns changed, the old file is renamed to *_old.csv.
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
% =====================================================================
%  RUN_ALL  Run analyze_single_measurement.m for all recordings
%
%  Runs analyze_single_measurement.m once per row of the job table and
%  writes results_summary*.csv into the folder of each recording, the
%  input of the compare_*.m scripts. 
%
%  Job table: file relative to B (without extension; .mat and .csv with
%  this name), target (% MVC), contractions to use ([] = all), optional
%  results folder ("" = folder of the recording).
%  All loop state is kept in BATCH, because the analysis script clears
%  every other variable.
% =====================================================================

clear; clc; close all;
mainScript = "analyze_single_measurement";   % name of the analysis script (without .m), must be on the MATLAB path
B = "<path to OMGdata>\";   % data folder; the files in the job table are relative to it
% file (without extension, .mat and .csv must have this name), target (% MVC),
% contractions to keep ([] = all), results folder ("" = folder of the recording)
jobs = {
    % --- positions, 30 % MVC (participant\position) ---
    "01_positions\P1\1",          30, []
    "01_positions\P1\2",          30, []
    "01_positions\P1\3",          30, []
    "01_positions\P2\1",          30, []
    "01_positions\P2\2",          30, []
    "01_positions\P2\3",          30, []
    "01_positions\P3\1",          30, []
    "01_positions\P3\2",          30, []
    "01_positions\P3\3",          30, []
    % --- orientations, 30 % MVC (participant\cardinal direction) ---
    "03_orientations\P4\N",       30, []
    "03_orientations\P4\E",       30, []
    "03_orientations\P4\S",       30, []
    "03_orientations\P4\W",       30, []
    % --- force levels (participant\level\recording; 30 %: only contractions 1 and 2) ---
    "02_force_levels\P1\30%\1",   30, [1 2]
    "02_force_levels\P1\50%\1",   50, []
    "02_force_levels\P1\70%\1",   70, []
    };

% --- job list ---
if size(jobs, 2) == 3, jobs(:, 4) = {""}; end   % job table without results-folder column
assert(size(jobs, 2) == 4, 'The job table needs 3 or 4 columns, found %d.', size(jobs, 2));
BATCH.jobs   = cell2struct(jobs, {'file', 'target', 'keep', 'resultsDir'}, 2);
BATCH.script = mainScript;
BATCH.i      = 0;                 % index of the current job
BATCH.failed = strings(0, 1);     % failed jobs with their error message
BATCH.base   = B;
% All loop state lives in BATCH, because the main script clears every
% other variable.

% --- loop over the recordings ---
while BATCH.i < numel(BATCH.jobs)
    BATCH.i = BATCH.i + 1;
    BATCH.cur = BATCH.jobs(BATCH.i);
    % inputs of analyze_single_measurement.m
    f = BATCH.base + BATCH.cur.file;
    [BATCH.folder, ~] = fileparts(f);
    BATCH.emg     = f + ".mat";
    BATCH.mmg     = f + ".csv";
    if BATCH.cur.resultsDir == ""
        BATCH.results = string(BATCH.folder) + "\results_summary.csv";
    else
        BATCH.results = BATCH.base + BATCH.cur.resultsDir + "\results_summary.csv";
    end
    BATCH.target  = BATCH.cur.target;
    BATCH.keep    = BATCH.cur.keep;
    clear f
    fprintf('\n\n######## %d/%d: %s ########\n', BATCH.i, numel(BATCH.jobs), BATCH.cur.file);
    try
        run(BATCH.script);
    catch err
        % report and go on with the next recording
        fprintf(2, 'FAILED: %s\n  %s\n', BATCH.cur.file, err.message);
        BATCH.failed(end+1, 1) = BATCH.cur.file + "  ->  " + string(err.message);
    end
end

% --- summary ---
fprintf('\n\n######## Done: %d recordings, %d failed ########\n', numel(BATCH.jobs), numel(BATCH.failed));
if ~isempty(BATCH.failed), fprintf('Failed:\n  %s\n', strjoin(BATCH.failed, newline + "  ")); end
clear BATCH
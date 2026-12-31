# Using `PreprocessingWorkflow.m`

Takes one subject (fish) from raw ScanImage TIFFs to quality-checked calcium traces, then bundles subjects into an `Experiment`.

**Run it section by section** (`Ctrl+Enter` in MATLAB), not as a whole script. Several steps open GUIs or need you to check results before going on.

## 1. Setup

- Add the codebase to the MATLAB path.
- Copy `workflow_config.example.json` to `workflow_config.json` in the folder you start MATLAB from, and edit it:

```json
{
    "drive": "W:\\",
    "preprocessing": {
        "datafolder": "path\\to\\datafolder",
        "subjectID": "subjID",
        "group": "uncoupled",
        "odordelay": 0
    },
    "experiment": {
        "datafolder": "path\\to\\datafolder",
        "data_record": "path\\to\\data_record.csv"
    }
}
```

Backslashes must be doubled. `odordelay` is the odor delay from valve switch to the nostril, in seconds.

Registration (`opticflowHisteq2Raw`) is meant to run on Windows with plenty of RAM (128 GB is optimal). - there is a more recent linux-capable version of the OF-Reg repo, but I have not embedded it yet. This is low hanging fruit for HPC at a highly time consuming stage of preprocessing.

## 2. Input files

Everything lives in `<drive>/<datafolder>/<subjectID>/`:

| Path | Content |
| --- | --- |
| `orig_trials/*.tif` | Raw movies (one per trial, or chunks of one continuous acquisition) |
| `orig_trials/<subjectID>_odor.csv` and `_odor_stimtypes.csv` | Odor log and valve names (new odor system) |
| `orig_trials/<subjectID>_<first trial#>` and `..._stimtypes.csv` | Stimulus series (legacy LabVIEW system, instead of the two above) |
| `orig_trials/PMToff_metadata.json`, `noLight_metadata.json` | Background frames, needed for trace extraction |
| `references/rawtrials/metadata.json` | Which frames make the reference image (by convention I used a 101 frames snippet) |
| `references/PMToff/`, `references/noLight/` | Optional: one background movie each (`.tif`, or `.mat` with variable `movie`), used if `Internal_reference` is `false` |

Example `metadata.json`:

```json
{ "Name": "description", "Trial_relativenum": 10, "Frame_range": [650, 750] }
```

`Trial_relativenum` is the position of the file in the sorted trial list, not the trial number.

`PMToff_metadata.json` and `noLight_metadata.json` take `Frame_range` and `Internal_reference` (plus `Trial_relativenum` if `Internal_reference` is `true`). If `Internal_reference` is `false`:

1. The movie in `references/PMToff/` or `references/noLight/` is used in full, as an already cut snippet. `Frame_range` is ignored and can be omitted.
2. Only if there is no such movie, `Frame_range` is taken from the common background movie in `<drive>/<datafolder>/`.

Without an odor log or stimulus series, the data is treated as one continuous recording with no stimulation.

## 3. Steps

| Section | What happens | Your input |
| --- | --- | --- |
| Initialize variables, locations | Reads the config, moves into the subject folder | |
| Bad period inference | Builds the reference image, flags bad frames | **GUI:** set the threshold, review and edit the bad periods, then *Save and Close* |
| Input checks | Reports `ERROR` / `WARN` / `OK` for the inputs | **Fix all errors before continuing** |
| Startup preprocessing | Sets autosave, verbosity and headless mode | |
| Create fish | Creates the subject (`fish1.mat`), replaces bad frames with NaNs, writes `trials/sidebyside.avi` | Confirm if asked to overwrite. **Recommended:** check the movie (see below) |
| Load fish | Loads `fish1.mat` into `p.sj` | Must be run from the subject folder (see below) |
| Early preprocessing | Applies CLAHE, corrects the bidirectional scan artefact | |
| Registration | Optic-flow registration and correction (slow) | |
| PCAICA | Removes the most low-frequency-biased component | |
| Select registration source | Updates anatomy and reference images | Inspect the registration first |
| Traces | ROI selection, trace extraction, QC | **GUIs:** draw ROIs, set manual fields, QC traces |
| Save disk space | Re-saves the intermediate movies as `single` (never `orig_trials`, `trials`, `OFreg_stacks_clahe2raw` or `OFreg_stacks_clahe2raw_IC`), which about halves registered movies. Values are rounded to ~7 digits, and are `double` again when loaded | Run it once you are happy with the traces |

In the bad period GUI, a frame is automatically bad if its similarity to the reference is below the threshold, or if too little of the reference is in view after rigid registration. The result is then cleaned up within each movie file, and manual edits override it. These settings can be changed in the GUI, which updates the labels immediately; `runBadPeriodInference` takes the same names to set the starting values:

| Setting | In the GUI | Default | Effect |
| --- | --- | --- | --- |
| `min_accepted_overlap` | *min. overlap* | 0.8 | Minimum fraction of the reference in view |
| `inner_tolerance` | *bridge gaps <* | 10 | Bad periods with fewer than this many good frames between them are merged |
| `refractory_period` | *tail +* | 2 | Frames added at the end of each bad period, after merging |

Using the GUI:

- **Units:** the window shows *dissimilarity* (1 - similarity, or the RMS difference for `neg_euclidean`), including the threshold: frames above the line are bad. Saved values, and the `threshold` option, are similarities.
- **Review:** `n` / `p` zooms to the next / previous bad period and shows its first frame next to the reference; `j` / `k`, or scrolling on the frame image, steps through frames. Click the similarity plots to show any frame (e.g. to look for missed ones). *log y* switches the traces to a logarithmic axis. *subtract bg* subtracts each trace's sliding low quantile (quantile and window can be set next to it), so that baselines are near zero; the threshold line is shifted along with the reference trace. Both also apply to the heatmap colours. Neither changes the labels.
- **Play:** *Play*, below the frame image, plays the movie from the shown frame to the end of the trial, at 1x, 2x (default) or 4x the recording speed.
- **Edit:** in the bottom (label) plot, left-drag marks frames bad, right-drag good, shift-drag returns them to automatic. `b` / `g` / `a` does the same for the shown frame, `u` undoes.
- **Reopening:** saved labels come back as *pre-existing*. Click *Use pre-existing* to continue from them; otherwise saving replaces them (the old CSV is kept as `.bak.csv`).

Bad periods are saved to `orig_trials/<subjectID>_badperiods.csv` (`trial,start,end`; `trial` is the file position).

### Checking the bad periods before continuing

After *create fish*, watch `trials/sidebyside.avi` for remaining motion artefacts. It shows all movie files next to each other, with bad periods in black:

- **Trial:** tiles run left to right, then top to bottom, in the order of the CSV's `trial` column.
- **Frame:** no frames are skipped, so movie frame n is frame n of each file.
- **Length:** the movie is as long as the first file. Longer files are cut off, and shorter ones turn black at the end.

If something needs fixing:

1. Update `orig_trials/<subjectID>_badperiods.csv`, by hand or in the GUI.
2. Delete the contents of `trials/` and the trial `.mat` files in `orig_trials/` (trial `.mat` files only; keep the `.tif` files).
3. Run *create fish* again and check the new movie.

*Create fish* leaves MATLAB in `trials/`. `cd` back to the subject folder before running *load fish*, or `fish1.mat` is not found.

### Traces of different session types

Trials are handled according to how the session was recorded (detected in *create fish*):

| Session type | Trace arrays | `stim_series` frames | F0 |
| --- | --- | --- | --- |
| `trials`: independently triggered | `[t, roi, trial]`, shorter trials padded with NaNs | relative to each trial | per trial |
| `continuous`: one recording with stimulations | `[t, roi]`, all chunks joined (`ntrials` = 1) | absolute | sliding window |
| `idle`: one recording, no stimulation | `[t, roi]`, all chunks joined (`ntrials` = 1) | (no rows) | sliding window |

- **F0 window:** F0 is the 10th percentile of F. In continuous recordings it is computed in a 180 s sliding window; change it with `p.extractCalciumTraces(tracesfolder, true, <seconds>)` (`Inf`: whole recording). Activity that is sustained for longer than the window is partly removed.
- **Traces around stimuli:** `[M, t, events] = traces.getEventTraces([-4 30])` returns `[t, roi, event]` for any session type, with the stimulus of each event in `events`.
- **Groups:** give each session type its own group in the data record. Loading traces into an `Experiment` lists the session types (`getSessionTab`) and warns about mixed groups.
- The backward-compatible `exp_..._iSR.mat` only supports `trials` sessions.

### Console output

Set `quiet = false` near the top for detailed output.

## 4. Building the Experiment

The last sections combine subjects listed in `data_record` and save the result, including a backward-compatible `exp_..._iSR.mat`. Before running them:

- **`cd` back to the folder with your `workflow_config.json`.** The earlier sections leave you in the subject folder.
- **Edit the hard-coded names**
- Note that it starts with `clear all`.

## Resuming and re-running

- **Resume an existing subject:** run the sections up to *startup preprocessing*, skip *create fish*, then run *load fish* and continue from the step you need.
- **Changed the bad periods?** Delete the trial `.mat` files in `orig_trials` (or the old bad periods are reused), run *create fish* again, then redo every later step.
- **Re-ran registration?** Delete `pcaica.mat` and `pcaica_w.mat` in the subject folder, or the old decomposition is reused.
- Existing output folders are overwritten.

## Saving disk space in existing data folders

`tools/compressExistingData.m` searches a folder and all its subfolders for leftover `compensated.TIFF` files and intermediate movies:

```matlab
compressExistingData('W:\path\to\datafolder')         % only lists what it would do
compressExistingData('W:\path\to\datafolder', true)   % does it
```

- A TIFF is deleted only if all its frames match the `.mat` movie of the same trial.
- Movies are converted to `single` as in the last preprocessing step, with the same exclusions.
- It can be interrupted and restarted: converted movies are listed in `compressExistingData_log.txt` in the searched folder, and skipped next time.

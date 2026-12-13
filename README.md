# calcium_minimal

A MATLAB toolbox for processing and analysing in vivo two-photon calcium imaging data. From raw trial movies to publication figures:

1. **Preprocessing**: detect bad periods, equalise histograms, correct bidirectional scanning, register frames (rigid, affine or optic flow), remove artefacts with PCA/ICA, select ROIs and extract traces.
2. **Data model**: `Subject`, `Experiment`, `ActivityTraces` and related classes that hold the data and metadata for each animal and for whole cohorts.
3. **Postprocessing**: discrimination and decoding, mode decomposition, sliceTCA, manifold capacity analysis (GLUE), topographic and drift analyses, and plotting.

Used for analysis for [this preprint](https://www.biorxiv.org/lookup/doi/10.64898/2026.08.25.747023).

## Requirements

**MATLAB** (a recent release; the code uses `arguments` blocks and `pyenv`), with:
- Image Processing Toolbox (e.g. `adapthisteq`, registration)
- Statistics and Machine Learning Toolbox (SVM decoding, statistics)
- Parallel Computing Toolbox (optional; `parfor` loops fall back to serial)
- [Flow-Registration](https://github.com/FlowRegSuite/flow_registration) (`OF_options`), for optic flow registration. This step is meant to run on Windows with plenty of RAM (128 GB works best).

**Python** (optional, for some analyses). Conda environment files are in `envs/`:

| Environment | File | Used for |
|---|---|---|
| `cascade` | `envs/cascade.yaml` | Spike inference with CASCADE, called from MATLAB via `tools/cascade.m` |
| `manifolds` | `envs/manifolds.yml` | Manifold capacity analysis (`manifold_wrap.py`, GCMC) |
| `slicetca` | `envs/slicetca.yml` | Tensor decomposition (`run_slicetca.py`) |
| `calcium_postp` | `envs/calcium_postp.yaml` | General Python / notebook postprocessing |
| `smk` | `envs/smk.yml` | Snakemake |

```bash
conda env create -f envs/slicetca.yml
```

## Installation

```bash
git clone <repo-url> calcium_minimal
```

Then add the repository to the MATLAB path, with subfolders:

```matlab
addpath(genpath('path/to/calcium_minimal'))
```

## Quick start

The two top-level scripts walk through the full pipeline section by section (`%%` cells). Run them cell by cell, editing paths and IDs for your data.

### Preprocessing (`PreprocessingWorkflow.m`)

```matlab
p = Preprocessing;
p.autosave = true;
p = p.createSubject(subjectID, group, drive, datafolder, odordelay);

p = p.replaceBadPeriodsWithNans;       % mask bad frames
p = p.claheRawTrials;                  % histogram equalisation
p = p.correctBidiScanningHisteq2Raw;   % bidirectional scan artefact
p = p.opticflowHisteq2Raw;             % optic flow registration
p = p.correctRegistrationResults;
p = p.subtractIC;                      % remove low-frequency IC

p = p.selectROIs;                      % manual
p = p.extractCalciumTraces(tracesfolder, true);
p = p.TracesQC;                        % manual
```

Then build an `Experiment` from a subject record spreadsheet and load the traces for all subjects:

```matlab
a = Experiment(recordXlsx, tracesfolder, sheetName);
a = a.loadSubjectTraces;
save(a.name, 'a', '-v7.3')
```

### Bad period inference

`badperiods_inference/runBadPeriodInference.m` computes per-frame quality metrics (`frameQC`) for every trial in a folder, in parallel. It then opens an interactive selector (`badPeriodSelector`) for marking bad periods:

```matlab
[isbadframe, selection] = runBadPeriodInference(datadir, 'pattern', '*.tif');
```

### Postprocessing (`PostprocessingWorkflow.m`)

Load a saved `Experiment`, wrap it in an `ExperimentViewer`, set the `DataFilter` (trace type, time interval, subject groups, stimuli, repetitions…) and run the analyses and figures:

```matlab
experiment = load('my_experiment.mat').a;
v = ExperimentViewer(experiment);
v.dataFilter.traceType = 'pSpike';
v.dataFilter.interval  = [1 20];
```

### Python analyses

```bash
# Manifold capacity (GLUE) on .mat files exported by GCMC_Analysis
python manifold_wrap.py --input <file_or_dir> --outdir <dir> --reps 100 --n_points 70

# sliceTCA on *_input.mat files written by SliceTCA_Analysis.saveInputFiles
python run_slicetca.py <input_dir> <output_dir> --max_rank 6 --sample_size 3 --seed 42
```

`manifold.runnable` is an example SLURM array job that runs `manifold_wrap.py` on a cluster.

## Repository layout

| Folder | Contents |
|---|---|
| `process_architecture/` | Process framework (`Process`, `SingleProcess`, `BatchProcess`) and the `Preprocessing` pipeline steps: bidi correction, PCA/ICA, registration correction… |
| `registration/` | Rigid/affine and optic flow registration, anatomy alignment, bad period tools |
| `badperiods_inference/` | Frame quality metrics, threshold optimisation and the bad period selection GUI |
| `dataclass/` | Core data classes: `Subject`, `Experiment`, `Movie`, `ActivityTraces`, `CellularROI`, `Locations`, HDF5 stack readers |
| `roi_selection/` | Local correlation maps and the ROI selection GUI |
| `large_movies/` | Operations on large movies (cropping, binarisation) |
| `postpUtils/` | Analyses: SVM discrimination, mode decomposition, dPCA, sliceTCA and GCMC interfaces, topographic analysis, ΔF/F movies |
| `plotting/` | Viewers (`ExperimentViewer`, `SubjectViewer`, `TraceViewer`, `RegistrationViewer`), `DataFilter`, `PlotConfig`, `FigureSaver`, figure scripts and publication figures (`Publication/Figure1–7.m`) |
| `toydata/` | Synthetic population activity generator for testing analyses (`Make_toys.m`, `ToyDataGenerator`) |
| `tools/` | General utilities: I/O, TIFF loading, metadata parsing, CASCADE wrapper, statistics |
| `envs/` | Conda environment files |
| `temporary/` | Scratch / legacy scripts (not maintained) |

## Notes

- The example paths in the workflow scripts point to an institutional network drive. Change `drive` and `datafolder` to your own storage before running.
- Several steps need manual input in GUIs (ROI selection, trace QC, bad period selection).
- With `autosave = true`, each preprocessing step writes its output to disk. Creating a subject is never autosaved.

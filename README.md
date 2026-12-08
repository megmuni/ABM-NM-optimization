# Overview
Contains the Nelder-Mead optimization workflow for VUA Lab ABMs. This is based off of [https://github.com/mintary/abm-opt](https://github.com/mintary/abm-opt), but updated to work with the latest ABM input/output structure (for example, the [IVDBM-ABM](https://github.com/megmuni/IVDBM-ABM)).

## Files

| File | Description |
| --- | --- |
| `ABM.py` | Shared driver library. Single source of truth for the output-metric spec (`OUTPUT_METRICS`), world geometry, config paths, and `run_ABM()`. The other scripts import from this |
| `ABM_generate_samples.py` | Phased sample generation: `write-configs`, `run --task N`, `collect`, `count`, `all` |
| `ABM_optimize.py` | The Nelder-Mead optimizer |
| `ABM_verify.py` | Re-runs the ABM against generated samples and scores the agreement |
| `ABM_samples_job.sh` | SLURM **job array** wrapper for `ABM_generate_samples.py run` |
| `ABM_optimize_job.sh` | SLURM **batch** wrapper for `ABM_optimize.py`. Forwards all args as-is |
| `ABM_verify_job.sh` | **Interactive** `srun` wrapper for `ABM_verify.py`. Run with `bash`, not `sbatch` |
| `setup_env.sh` / `activate_env.sh` | Create and activate the persistent Python environment at `~/ABM-env` |
| `parameters.xlsx` | Parameter bounds and which rows to vary |
| `simulation_config.template.json` | ABM config template |
| `experimental_config.csv` | The measurements being fitted |
| `optimization_analysis.ipynb` | Plots results from `output/optimization_results.json` |


## Setup
1. Update `simulation_config.template.json` with your specific ABM's config
1. Update `parameters.xlsx` so its rows match the tagged template lines in the same order, and set `Vary?` for the parameters you want optimized (blank = vary, `N` = hold at `Mean`)
1. Put `experimental_config.csv` in place with your measurements
1. Copy your ABM's `bin/` into this directory, then chmod +x bin/testRun
1. Edit OUTPUT_METRICS in ABM.py if you're fitting different timepoints or biomarkers
1. Check `WORLD_SIZE_MM` in `ABM.py` matches the geometry you want to simulate (see below)
1. Review the #SBATCH headers in the job scripts (account, walltime, resources)
1. Install the Python dependencies for your account (see below); one-time step

### Python requirements

`requirements.txt` has everything you need to install for the optimization scripts to import. Do this once for your account on a given cluster:
```bash
bash setup_env.sh          # creates ~/ABM-env, installs, verifies imports
```

Then, at the beginning of every session, you only need to import modules:
```bash
source activate_env.sh
```
`ABM_optimize_job.sh` and `ABM_samples_job.sh` use `~/ABM-env` when it exists
and build a throwaway venv in `$SLURM_TMPDIR` otherwise

### World size and unit scaling

`ABM.py` defines `WORLD_SIZE_MM` (currently `(1, 1, 1)` mm) and
`GEL_VOLUME_MM3` (60 mm³). The simulated world is usually smaller than the
experimental gel, so simulated aggrecan is scaled by
`WORLD_VOLUME_MM3 / GEL_VOLUME_MM3` before comparison with the measured µg.
**Changing `WORLD_SIZE_MM` changes that conversion**.

# Workflow
There are 3 parts to the optimization workflow, which have to be run in order.

## Part 1: Generate samples

### Step 1 - Generate parameter sets
To generate parameter sets for the ABM, run this from the main optimization directory:

```bash
python ABM_generate_samples.py write-configs --n-samples 10
```
This draws the parameter sets, writes one ready-to-run JSON per (sample, condition) into `configFiles/samples/`, and records the sampled values in `sample_parameters.csv`. Parameters are drawn once per sample and shared across its conditions, so high/low differ only in the scaffold fields (world_init in the JSON). This step also removes the previous attempt's `output/task_metrics/`, to prevent conflicts between new and old parameter values.

### Step 2 - Run the ABM to create output
```bash
mkdir -p logs   # one-time
NTASKS=$(python ABM_generate_samples.py count --n-samples 10)
export EMAIL="you@mail.com"
sbatch --array=0-$((NTASKS-1))%20 --mail-user $EMAIL ABM_samples_job.sh
```

Setting `NTASKS` is important for ensuring that the right number of array jobs are submitted by the `sbatch` statement. Make sure you are consistent with what you selected for `--n-samples` in Part 1. Each array task runs in its own private directory under `$SLURM_TMPDIR` to prevent overwriting of config/output files by concurrent tasks.

### Step 3 - Collect metrics
```bash
python ABM_generate_samples.py collect          # skips missing tasks with a warning
python ABM_generate_samples.py collect --strict # fail if any task is incomplete
```
Joins `sample_parameters.csv` with each task's metrics into `generated_samples_with_outputs.csv`. To re-run individual failed tasks before collecting:
```bash
python ABM_generate_samples.py run --task 7
```

## Part 2: Running Verification

This verification step re-runs the ABM to verify the ABM model outputs against the previously generated results. Run:

```bash
bash ABM_verify_job.sh              # full verification
bash ABM_verify_job.sh --limit 2    # quick test
```

This will re-execute the ABM for each sample, compare the simulated outputs to the expected values, and write a summary of the results (per-sample errors and summary metrics) to `verification_results.json`.
Useful flags:
- --reps N: averages several runs per sample before scoring
- --limit N: for a very quick test
- --samples / --out / --template: to override paths if necessary

## Part 3: Parameter optimization

### Overview

**Goal**: To determine the values of parameters that minimize the error of ABM outputs

**Logistics**: Uses scipy.optimize package from Python (https://docs.scipy.org/doc/scipy/reference/optimize.html); runs on the cluster using a job script

**Objective**: For each fitted target, the **squared relative error**
`((expected - actual) / expected)²`, summed over targets and conditions. Relative
error keeps outputs of different units comparable to each other. A non-finite simulated value scores a flat `1e6` penalty so
a crashed or degenerate run is rejected rather than adding `NaN`s to the simplex. Totals should land on the order of 0.1–10.

### Execution

1. Export your email address for notifications like so:

```bash
export EMAIL="youremail@mail.com"
```

2. Submit the script

```bash
sbatch --mail-user $EMAIL ABM_optimize_job.sh [args]
```
| Flag | Default | Meaning |
| --- | --- | --- |
| `--mode` | `joint` | `joint` = one fit, objective summed over all conditions; `separate` = independent fit and parameter set per condition |
| `--conditions` | `high low` | Which scaffold conditions to fit |
| `--iters` | `3` | ABM runs per condition per function evaluation, averaged (the ABM is stochastic; each replicate gets `IVDBM_SEED = iteration + 1`) |
| `--maxiter` | `50` | Maximum Nelder-Mead **iterations** (not evaluations) |
| `--maxfev` | none | Hard cap on objective evaluations |
| `--numticks` | from `OUTPUT_METRICS` | **Testing only.** Shorten each execution |
| `--xatol` | `1e6` | Parameter-space convergence tolerance. Deliberately large so that **`--fatol` alone decides convergence**. Since the parameters span wildly different magnitudes, a shared absolute tolerance on them is not helpful |
| `--fatol` | `0.01` | Objective-value convergence tolerance. Since this uses relative error, `0.01` is a sensible target |
| `--parallel` | all | Concurrent ABM executions. Within one evaluation the (conditions x iters) executions are independent; `1` for serial |
| `--devices` | `$SLURM_GPUS_ON_NODE` | GPUs to spread executions across, round-robin |
| `--cache` | `output/objective_cache.json` | Checkpoint of evaluated parameter vectors, enables resuming |
| `--no-cache` | off | Disable the cache, re-run every evaluation |
| `--workdir-root` | `$SLURM_TMPDIR/abm_opt` | Where per-execution working directories go |
| `--snapshots` | off | Save periodic biomarker snapshots |
| `--out` | `output/optimization_results.json` | Results path |

3. Results will be outputed in `output`. Every run is also snapshotted to a tarball in `archives/` on exit

#### Notes
**Parallelism.** Nelder-Mead is sequential; that is, each iteration needs the
previous result. However, (conditions x `--iters`) can be parallel and
now run concurrently by default. Each runs in
its own working directory under `$SLURM_TMPDIR`, since the ABM resolves
`./bin/testRun` and its output paths relative to the working directory. The number of `--n-samples` from Part 1 does
not affect optimization runtime; what matters is NM evaluations × conditions ×
`--iters`.

**Initial simplex.** The initial simplex is built from the parameter bounds. Vertex 0 is all lower bounds, vertices 1…N−1 set one parameter to its upper bound at a time, and vertex N is all upper bounds

**Resuming after a timeout.** Every completed evaluation is appended to
`output/objective_cache.json`. Nelder-Mead is deterministic given the
objective values, so **resubmitting the same command** replays the
previous run's path from the cache in minutes and continues from where it
stopped:

```bash
sbatch --mail-user $EMAIL ABM_optimize_job.sh --mode joint   # timed out
sbatch --mail-user $EMAIL ABM_optimize_job.sh --mode joint   # picks up where it left off
```

Other arguments must match, since the cache key includes the conditions and
`--iters`. Delete
the cache to start clean. Parameters optimized are every row of `parameters.xlsx` with a blank
`Vary?` column. Initial
simplex is built from the parameter bounds (all minimums, then one maximum
at a time, then all maximums).

**Joint vs separate.** `--mode separate` runs a full optimization per
condition, so it costs roughly (number of conditions) × a joint run. Results
from the two modes write to the same default `--out` path, so use `--out` to
keep them apart if you run both

### Analysis

`optimization_analysis.ipynb` reads `output/optimization_results.json` (it
globs `*optimization_results*.json` and `results_*.json`, so renamed outputs
are picked up) and produces:

- a summary table of the run
- total objective over evaluations, with best-so-far overlaid
- per-condition error-term panels — which targets dominate the remaining error
- per-parameter trajectories, one figure per parameter
- final parameter values with an `at_bound` flag
- a noise check across replicates

Things to look for are how much the objective decreased (absolute and %),
whether any parameter finished pinned `at_bound` (which means the bounds, not
the data, decided its value), and whether the per-target panel shows one
target absorbing most of the error

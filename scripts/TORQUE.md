# Proton production with Torque

Run from the root of a clean Gryphon clone on a filesystem visible to all
workers. This campaign uses the nine 100 Myr, 48-energy, 1 TeV to 1 PeV
paper models. The separate wide profile and the participation diagnostic
are outside this campaign. No command here updates the paper.

## Build and pilot

Use a C++17 compiler, GSL headers and libraries, CMake and Python 3.9+
for production. Plotting can run elsewhere with the dependencies described
below. Use one fresh build for the whole campaign.
The plan records hashes of the executables, library, inputs and runners.
Keep that checkout and build unchanged while workers are queued or running.

```bash
git pull --ff-only origin main
test -f external/plog/include/plog/Log.h || (cd external && sh get_plog.sh)
cmake -S . -B build-100k -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_TESTING=OFF -DBUILD_EXPERIMENTS=OFF -DBUILD_DIAGNOSTICS=OFF
cmake --build build-100k --target runAnisotropy runAssociations -j 2
pilot="$PWD/runs/torque-pilot"
python3 scripts/run_torque.py plan "$pilot" --seeds 8 --per-job 8 --checkpoint 2
python3 scripts/run_torque.py submit "$pilot" 0 0
qstat -u "$USER"
```

This submits one job with 72 spectra in total. The defaults follow the
LNGS example, queue `gs-custom` and `ncpus=16`. Change `--queue`,
`--cpus` or `--threads` at planning time if required. The scripts use the
absolute checkout, interpreter and output paths determined on the submit
host. Use paths visible on the workers. The runner prepends the chosen
build directory to the library search path. If your compiler requires
additional runtime libraries, make those available on the workers too.

```bash
python3 scripts/run_torque.py status "$pilot"
cat "$pilot/logs/job_000.err"
tail "$pilot/logs/job_000.out"
```

Check the elapsed time, memory usage and applicable queue limits before
choosing the production job size. Change `--per-job` to fit the wall time.
Job times can differ substantially between machines.

## Production

Choose a separate shared directory with enough quota. The defaults make
100 jobs, each covering 1,000 seeds in all nine models. Job 000 uses
0–999 and job 099 uses 99000–99999. The worker runs up to eight processes
with two flux threads each. This preserves matched seeds across halo
heights and injection prescriptions. The numbering always starts at zero.

```bash
run="$PWD/runs/torque-100k"
python3 scripts/run_torque.py plan "$run" --seeds 100000 --per-job 1000
```

Planning creates job scripts, logs directories and a frozen plan. It never
submits. Submit only as many jobs as your queue permits. For example, to
submit the first five jobs and record the scheduler IDs, run

```bash
python3 scripts/run_torque.py submit "$run" 0 4
python3 scripts/run_torque.py status "$run"
```

The last index is inclusive. Use 0 and 99 for the complete default set
if permitted. The submit command records job IDs in `state/job_NNN.id`.
It skips previously attempted indices, even if a submission was interrupted
before Torque returned an ID. Check `qstat -u "$USER"` to reconcile an
uncertain submission. After confirming a job is no longer queued or active,
retry its specific script directly, e.g. `qsub < "$run/jobs/job_003.cmd"`.

Each worker has its own lock. Each checkpoint uses a private temporary
directory for the C++ driver and a separate ZIP per model on shared
storage. The default 25-seed checkpoints give 36,000 archives instead of
roughly three million individual files. Each archive holds the original
flux tables, any population counts, their SHA-256 markers, resolved
parameters and the model identity. A worker checks the contents before
renaming a partial archive into place. Successful per-seed logs stay in
temporary storage. On failure the worker prints the tail of the failing
log to stderr.

The status command reports archive counts. Check the scheduler before
resubmitting an unfinished index. Once that job has stopped, resubmit
the same job script. The runner verifies completed archives and recomputes
unfinished checkpoints. A corrupt completed archive raises an error.
Keep a backup when investigating damaged data. A changed build or model
requires its own campaign directory.

## Analysis

Use the original checkout or copy the campaign's `plan.json` and `data/`
to a machine with the same version of Gryphon, Python 3.9+ and Make.
Install the plotting dependencies once in a virtual environment. On a
cluster without LaTeX, use Matplotlib's built-in renderer as shown here.
Omit `GRYPHON_USETEX=0` for the paper's usual LaTeX fonts.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install ./plotting
GRYPHON_USETEX=0 .venv/bin/python scripts/run_torque.py analyse "$run"
```

Use the pilot path in place of `"$run"` to test the analysis. If plotting
fails, rerun only the analysis after fixing the error. It reuses the
existing archives.

The analysis checks every planned model and seed, archive identity,
header, grid and checksum before plotting. A temporary NumPy cache keeps
the raw inputs packed. Allow at least 1 GiB of temporary space for 100,000
seeds per model and several GiB of RAM. The campaign's `analysis/` directory
receives the paper's five ensemble plots, per-seed statistics, numerical
summaries, four population tables and the interval comparison table.
Both searches fit all 48 samples, with the primary search using the central
32 samples. The full-grid check uses 48 residuals and 44 running indices.

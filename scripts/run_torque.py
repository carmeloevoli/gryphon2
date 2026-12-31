#!/usr/bin/env python3
"""Generate Torque jobs and verify packed results for the 48-bin proton paper.

Production requires only the Python standard library. The analysis can run on a
different machine after copying the campaign directory, without the binaries.
"""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
import zipfile

from run_results import (NAMES, ROOT, atomic_json, digest, exclusive_run,
                         expected_parameters, make_model, parameters,
                         run_seed, validate_parameters)


def batches(plan, index):
    count, size, step = (plan[k] for k in ("seeds", "per_job", "checkpoint"))
    start = index * size
    if index < 0 or start >= count:
        raise ValueError(f"invalid job index {index}")
    stop = min(start + size, count)
    for first in range(start, stop, step):
        for name in NAMES:
            yield name, first, min(first + step, stop)


def job_count(plan):
    return (plan["seeds"] + plan["per_job"] - 1) // plan["per_job"]


def archive_path(root, name, first, stop):
    return root / "data" / name / f"{first:06d}-{stop-1:06d}.zip"


def script_hashes():
    return {f: digest(ROOT / "scripts" / f)
            for f in ("run_torque.py", "run_results.py", "run_halos.py")}


def model_for(name, build, directory):
    return make_model(name, SimpleNamespace(build_dir=build, outdir=directory,
                                            profile="legacy", no_reuse=True))


def plan_jobs(args):
    root, build = args.directory.resolve(), args.build_dir.resolve()
    if min(args.seeds, args.per_job, args.checkpoint, args.cpus, args.threads) < 1:
        raise ValueError("all counts must be positive")
    if args.cpus % args.threads:
        raise ValueError("threads must divide the CPU request")
    if not re.fullmatch(r"[a-zA-Z0-9._-]+", args.queue):
        raise ValueError("invalid queue name")
    if any(c.isspace() for c in str(root)):
        raise ValueError("use a shared campaign path without spaces")
    models = {n: model_for(n, build, root) for n in NAMES}
    plan = dict(seeds=args.seeds, per_job=args.per_job, checkpoint=args.checkpoint,
                cpus=args.cpus, threads=args.threads, queue=args.queue,
                build=str(build), scripts=script_hashes(),
                models={n: m.identity for n, m in models.items()})
    root.mkdir(parents=True, exist_ok=False)
    for sub in ("jobs", "logs", "state"):
        (root / sub).mkdir()
    for name in NAMES:
        (root / "data" / name).mkdir(parents=True)
    atomic_json(root / "plan.json", plan)
    for i in range(job_count(plan)):
        script = root / "jobs" / f"job_{i:03d}.cmd"
        script.write_text(
            "#!/bin/bash\n"
            f"#PBS -q {args.queue}\n#PBS -N gry-{i:03d}\n"
            f"#PBS -l ncpus={args.cpus}\n"
            f"#PBS -o {root}/logs/job_{i:03d}.out\n"
            f"#PBS -e {root}/logs/job_{i:03d}.err\n"
            "set -eu\n"
            f"cd {shlex.quote(str(ROOT))}\n"
            "hostname\n"
            f"exec {shlex.quote(sys.executable)} -u scripts/run_torque.py "
            f"worker {shlex.quote(str(root))} {i}\n")
    print(f"{job_count(plan)} jobs prepared in {root}/jobs. Nothing submitted.")
    print(f"{len(NAMES)} models x {args.seeds} seeds. "
          f"{args.cpus // args.threads} processes x {args.threads} threads per job.")


@contextmanager
def verified_batch(path, identity, name, first, stop):
    """Check CRCs, identity, and per-seed SHA-256 before allowing reuse."""
    with zipfile.ZipFile(path) as z:
        if json.loads(z.read("identity.json")) != identity:
            raise ValueError(f"{path}: configuration or binary mismatch")
        params = z.read("params.ini").decode()
        validate_parameters(params, expected_parameters(name))
        stems = ["flux", "population"] if name.startswith("associations_") else ["flux"]
        if len(z.namelist()) != 2 + (stop-first) * (1+len(stems)):
            raise ValueError(f"{path}: incorrect archive contents")
        rows = []
        for seed in range(first, stop):
            data = {s: z.read(f"{s}_{seed:06d}.txt") for s in stems}
            hashes = {s+"_sha256": hashlib.sha256(raw).hexdigest() for s, raw in data.items()}
            if hashes != json.loads(z.read(f"complete_{seed:06d}.json")):
                raise ValueError(f"{path}: checksum mismatch at seed {seed}")
            for raw in data.values():
                if (f"# seed = {seed}\n".encode() not in raw or
                        f"# simname = {name}\n".encode() not in raw):
                    raise ValueError(f"{path}: header mismatch at seed {seed}")
            rows.append((seed, data, hashes))
        yield params, rows


def compute_batch(root, plan, batch, lock_fd):
    name, first, stop = batch
    path = archive_path(root, *batch)
    identity = plan["models"][name]
    if path.exists():
        with verified_batch(path, identity, *batch):
            return 0
    with tempfile.TemporaryDirectory(prefix="gryphon-") as work:
        model = model_for(name, Path(plan["build"]), Path(work))
        if model.identity != identity:
            raise RuntimeError(f"{name}: build or config changed since planning")
        model.directory.mkdir()
        model.config = model.directory / "input.ini"
        model.config.write_text(identity["config_text"])
        args = SimpleNamespace(threads=plan["threads"], lock_fd=lock_fd)
        part = path.with_suffix(".partial")
        with zipfile.ZipFile(part, "w", compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("identity.json", json.dumps(identity))
            for seed in range(first, stop):
                try:
                    run_seed(model, seed, args)
                except Exception:
                    log = model.directory / f"run_{seed:06d}.log"
                    if log.exists():
                        print(log.read_text()[-4000:], file=sys.stderr)
                    raise
                for stem in model.stems:
                    f = model.directory / f"{stem}_{seed:06d}.txt"
                    z.write(f, f.name)
                marker = model.directory / f"complete_{seed:06d}.json"
                z.write(marker, marker.name)
            z.write(model.directory / "params.ini", "params.ini")
        with verified_batch(part, identity, *batch):
            part.replace(path)
    return stop - first


def check_inputs(root, plan):
    if script_hashes() != plan["scripts"]:
        raise RuntimeError("runner code changed since planning")
    for name in NAMES:
        if model_for(name, Path(plan["build"]), root).identity != plan["models"][name]:
            raise RuntimeError(f"{name}: build or inputs changed since planning")


def submit(root, plan, first, last):
    """Submit an inclusive job range once. Leave retries to explicit qsub."""
    if not 0 <= first <= last < job_count(plan):
        raise ValueError(f"choose indices between 0 and {job_count(plan)-1}")
    check_inputs(root, plan)
    with exclusive_run(root / "state"):
        for i in range(first, last + 1):
            receipt = root / "state" / f"job_{i:03d}.id"
            if receipt.exists():
                print(f"Skipping {i}: {receipt.read_text().strip()}", flush=True)
                continue
            script = root / "jobs" / f"job_{i:03d}.cmd"
            # Keep a pending receipt even if qsub times out after dispatch.
            with receipt.open("x") as f:
                f.write("submission attempted; check qstat before retrying\n")
            try:
                job_id = subprocess.check_output(["qsub"], input=script.read_text(),
                                                 text=True).strip()
            except FileNotFoundError:
                receipt.unlink()
                raise
            if not job_id:
                raise RuntimeError(f"no qsub ID for job {i}, check the queue")
            receipt.write_text(job_id + "\n")
            print(f"{i:03d} {job_id}", flush=True)


def worker(root, plan, index):
    check_inputs(root, plan)
    tasks = list(batches(plan, index))
    state = root / "state" / f"{index:03d}"
    start = time.monotonic()
    with exclusive_run(state) as fd:
        n = plan["cpus"] // plan["threads"]
        with ThreadPoolExecutor(max_workers=n) as pool:
            # Keep each slot busy despite different costs for different models.
            pending = iter(tasks)
            active = {}
            while True:
                while len(active) < n:
                    batch = next(pending, None)
                    if batch is None:
                        break
                    active[pool.submit(compute_batch, root, plan, batch, fd)] = batch
                if not active:
                    break
                done, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in done:
                    print(active.pop(future), future.result(), "new spectra", flush=True)
        print(f"Job {index} verified {sum(b-a for _, a, b in tasks)} spectra "
              f"in {time.monotonic()-start:.1f} s", flush=True)


def status(root, plan):
    complete = {name: 0 for name in NAMES}
    missing = []
    for i in range(job_count(plan)):
        for t in batches(plan, i):
            name, a, b = t
            if archive_path(root, *t).is_file():
                complete[name] += b-a
            elif not missing or missing[-1] != i:
                missing.append(i)
    print("Archived counts (checksums verified at analysis):", complete)
    print("Unfinished job indices:", missing)
    return missing

def unpack_model(root, plan, name, target):
    """Stream verified archives into the analysis cache in exact seed order."""
    import numpy as np

    size = plan["seeds"]
    identity = plan["models"][name]
    if hashlib.sha256(identity["config_text"].encode()).hexdigest() != identity["config_sha256"]:
        raise ValueError(f"{name}: config digest mismatch")
    validate_parameters(identity["config_text"], expected_parameters(name))
    params0 = energy = None
    flux = np.empty((size, 48))
    pop = np.empty((size, 5)) if name.startswith("associations_") else None
    hashes, pop_hashes = [], []
    for i in range(job_count(plan)):
        for t in batches(plan, i):
            if t[0] != name:
                continue
            with verified_batch(archive_path(root, *t), identity, *t) as (params, rows):
                resolved = parameters(params)
                resolved.pop("seed", None)
                if params0 is None:
                    params0 = resolved
                if resolved != params0:
                    raise ValueError(f"{name}: resolved parameters changed")
                for seed, raw, checks in rows:
                    if seed != len(hashes):
                        raise ValueError(f"{name}: gap or repeated seed at {seed}")
                    data = np.loadtxt(raw["flux"].splitlines())
                    if energy is None:
                        energy = data[:, 0].copy()
                    if (data.shape != (48, 6) or not np.array_equal(data[:, 0], energy)
                            or not np.isfinite(data).all() or np.any(data[:, 1] <= 0)):
                        raise ValueError(f"{name}, seed {seed}: invalid spectrum")
                    flux[seed] = data[:, 1]
                    hashes.append(checks["flux_sha256"])
                    if pop is not None:
                        counts = np.loadtxt(raw["population"].splitlines())
                        if counts.shape != (5,) or counts[3] > counts[1] + counts[2]:
                            raise ValueError(f"{name}, seed {seed}: invalid population")
                        pop[seed] = counts
                        pop_hashes.append(checks["population_sha256"])
    if len(hashes) != size or not np.allclose(energy, np.geomspace(1e3, 1e6, 48), rtol=1e-8):
        raise ValueError(f"{name}: missing spectra or incorrect energy grid")
    target.mkdir()
    (target / "params.ini").write_text(params)
    arrays = dict(energy=energy, flux=flux, hashes=np.asarray(hashes, dtype="S64"))
    if pop is not None:
        arrays.update(population=pop, population_hashes=np.asarray(pop_hashes, dtype="S64"))
    cache = target / "verified.npz"
    np.savez(cache, **arrays)
    manifest = ("halos_manifest.json" if name.startswith("halos_") else
                "variations_manifest.json" if name.startswith("variations_") else
                "low_rate_manifest.json" if name == "low_rate" else "benchmark_manifest.json")
    atomic_json(target / manifest, dict(identity, verified_npz_sha256=digest(cache)))


def compare_windows(work, output):
    """Table VI, using the same full-grid fit for both interval choices."""
    import numpy as np
    sys.path.insert(0, str(ROOT / "plotting/projects/hebreaks"))
    from feature_statistics import FIT_RANGE_GEV, SEARCH_RANGE_GEV, excursions

    labels = [r"Identical, $H=2$~kpc", r"Identical, $H=4$~kpc", r"Identical, $H=8$~kpc",
              "Energy scatter", "Index scatter", "Low rate", r"Associations, $f_{\rm a}=0$",
              r"Associations, $f_{\rm a}=0.5$", r"Associations, $f_{\rm a}=1$"]
    rows = [r"\begin{tabular}{lcccc}", r"\hline\hline",
            r"Population & \multicolumn{2}{c}{$A\geq0.20$}",
            r"  & \multicolumn{2}{c}{$\Delta\gamma_{\rm run}\geq0.30$} \\",
            r" & Interior & Full & Interior & Full \\", r"\hline"]
    counts = {}
    for name, label in zip(NAMES, labels):
        with np.load(Path(work) / name / "verified.npz", allow_pickle=False) as data:
            energy, flux = data["energy"], data["flux"]
        a, d = excursions(energy, flux)
        af, df = excursions(energy, flux, search_range=FIT_RANGE_GEV)
        if np.any(a > af) or np.any(d > df):
            raise ValueError(f"{name}: inconsistent nested searches")
        numbers = [int(np.count_nonzero(v >= t))
                   for v, t in ((a, .20), (af, .20), (d, .30), (df, .30))]
        counts[name] = dict(zip(("A_interior", "A_full", "D_interior", "D_full"), numbers))
        rows.append(label + " & " + " & ".join(map(str, numbers)) + r" \\")
    rows.extend([r"\hline\hline", r"\end{tabular}"])
    (output / "search_interval_table.tex").write_text("\n".join(rows) + "\n")
    atomic_json(output / "search_intervals.json", dict(
        fit_gev=FIT_RANGE_GEV, interior_gev=SEARCH_RANGE_GEV, seeds_per_model=len(flux),
        thresholds={"A": .20, "D": .30}, counts=counts))


def analyse(root, plan):
    if status(root, plan):
        raise RuntimeError("incomplete campaign, analysis cancelled")
    if plan["seeds"] < 2:
        raise ValueError("use at least two seeds per model for analysis")
    with tempfile.TemporaryDirectory(prefix="gryphon-analysis-") as work:
        for name in NAMES:
            unpack_model(root, plan, name, Path(work) / name)
            print(f"{name}: verified {plan['seeds']} spectra", flush=True)
        env = dict(os.environ, GRYPHON_RUNS=work, GRYPHON_FIGURES=str(root / "analysis"),
                   MPLBACKEND="Agg")
        env.pop("GRYPHON_PROJECT", None)
        subprocess.run(["make", "-C", str(ROOT / "plotting/projects/hebreaks"), "results",
                        f"SEEDS={plan['seeds']}", f"PYTHON={sys.executable}"], env=env, check=True)
        compare_windows(work, root / "analysis")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    p = actions.add_parser("plan", help="prepare PBS scripts without submitting jobs")
    p.add_argument("directory", type=Path)
    p.add_argument("--build-dir", type=Path, default=ROOT / "build-100k")
    p.add_argument("--seeds", type=int, default=100000)
    p.add_argument("--per-job", type=int, default=1000)
    p.add_argument("--checkpoint", type=int, default=25)
    p.add_argument("--queue", default="gs-custom")
    p.add_argument("--cpus", type=int, default=16)
    p.add_argument("--threads", type=int, default=2)
    for action in ("submit", "worker", "status", "analyse"):
        p = actions.add_parser(action)
        p.add_argument("directory", type=Path)
        if action == "worker":
            p.add_argument("index", type=int)
        if action == "submit":
            p.add_argument("first", type=int, help="first job index, starting at zero")
            p.add_argument("last", type=int, help="last job index, inclusive")
    args = parser.parse_args()
    if args.action == "plan":
        return plan_jobs(args)
    root = args.directory.resolve()
    plan = json.loads((root / "plan.json").read_text())
    if args.action == "submit":
        submit(root, plan, args.first, args.last)
    elif args.action == "worker":
        worker(root, plan, args.index)
    elif args.action == "status":
        status(root, plan)
    else:
        analyse(root, plan)


if __name__ == "__main__":
    main()

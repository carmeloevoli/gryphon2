#!/usr/bin/env python3
"""Re-evaluate participation for matched saved seeds without changing production.

Use the archived Figure 8 binary and verify every reconstructed total flux
against its original production spectrum. Each job has a separate working
directory because the executable writes a shared params.ini within a run.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

from run_halos import ROOT, check_build, digest
from run_effective_sources import MODELS
from run_results import expected_parameters, validate_parameters

sys.path.insert(0, str(ROOT / "plotting/src"))
sys.path.insert(0, str(ROOT / "plotting/projects/hebreaks"))
import numpy as np
import gryphon_plots as gp
from plot_effective_sources import validate_table


def prepare_model(name, args):
    reference = args.reference / name
    config = reference / "input.ini"
    validate_parameters(config.read_text(), expected_parameters(name))
    old = args.archive / name
    archived = json.loads((old / "participation_manifest.json").read_text())
    libraries = sorted(args.executable.parent.glob("libgryphon.*"))
    check_build(args.executable, libraries, archived)
    if digest(config) != archived["config_sha256"]:
        raise ValueError(f"{name}: configuration differs from archived diagnostic")
    reference_manifest = reference / (
        "halos_manifest.json" if name == "halos_H4" else "variations_manifest.json")
    if digest(reference_manifest) != archived["reference_manifest_sha256"]:
        raise ValueError(f"{name}: original production manifest changed")

    directory = args.outdir / name
    directory.mkdir(parents=True, exist_ok=True)
    identity = {
        "selection": "consecutive seeds from zero, no diagnostic selection",
        "executable_path": str(args.executable),
        "executable_sha256": digest(args.executable),
        "library_sha256": {p.name: digest(p) for p in libraries},
        "archived_diagnostic_manifest_sha256": digest(old / "participation_manifest.json"),
        "diagnostic_source_sha256": archived["diagnostic_source_sha256"],
        "config_text": config.read_text(),
        "config_sha256": digest(config),
        "reference_directory": str(reference),
        "reference_manifest_sha256": digest(reference_manifest),
        "reference_build": json.loads(reference_manifest.read_text())["library_sha256"],
        "validation": "each diagnostic total compared to original same-seed spectrum; rtol=1e-8",
    }
    manifest = directory / "participation_ensemble_manifest.json"
    if manifest.exists():
        if json.loads(manifest.read_text()) != identity:
            raise ValueError(f"{name}: diagnostic inputs/build changed; use a new output directory")
    elif any(directory.glob("participation_*.txt")):
        raise ValueError(f"{name}: diagnostic outputs have no ensemble manifest")
    else:
        manifest.write_text(json.dumps(identity, indent=2) + "\n")
        shutil.copy2(config, directory / "input.ini")

    return name, reference, config, old, libraries, directory, identity


def run_seed(context, seed, args):
    name, reference, config, old, libraries, directory, identity = context
    original = reference / f"flux_{seed:06d}.txt"
    original_hash = digest(original)
    completed_original = json.loads(
        (reference / f"complete_{seed:06d}.json").read_text())
    if completed_original != {"flux_sha256": original_hash}:
        raise ValueError(f"{name}: changed production spectrum for seed {seed}")
    output = directory / f"participation_{seed:06d}.txt"
    completed = directory / f"complete_{seed:06d}.json"
    if completed.exists():
        saved = json.loads(completed.read_text())
        if (saved["participation_sha256"] != digest(output) or
                saved["reference_flux_sha256"] != original_hash):
            raise ValueError(f"{name}: changed completed diagnostic {seed}")
        return
    check_build(args.executable, libraries, identity)
    if digest(config) != identity["config_sha256"]:
        raise ValueError(f"{name}: input changed during diagnostic calculation")
    work = args.outdir / "_work" / f"{name}_{seed:06d}"
    work.mkdir(parents=True, exist_ok=True)
    log_path = work / f"run_{seed:06d}.log"
    with log_path.open("w") as log:
        subprocess.run([str(args.executable), str(config), "--seed", str(seed),
                        "--outdir", str(work)], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    check_build(args.executable, libraries, identity)
    pending = work / name / output.name
    table, original_table = gp.load(pending), gp.load(original)
    if (table.meta["simname"] != name or
            int(original_table.meta["seed"]) != seed):
        raise ValueError(f"{name}: model/seed mismatch in diagnostic")
    error = validate_table(table, original_table, seed=seed)
    if seed == 0:
        previous = gp.load(old / "participation_000000.txt")
        if (table.meta["cataloguefnv1a64"] != previous.meta["cataloguefnv1a64"] or
                not np.allclose(table.values, previous.values, rtol=1e-12, atol=0)):
            raise ValueError(f"{name}: archived seed-0 diagnostic not reproduced")
        shutil.copy2(work / name / "params.ini", directory / "params.ini")
    pending.replace(output)
    log_path.replace(directory / log_path.name)
    completed.write_text(json.dumps({
        "participation_sha256": digest(output),
        "reference_flux_sha256": original_hash,
        "maximum_relative_flux_difference": error,
        "catalogue_fnv1a64": table.meta["cataloguefnv1a64"],
        "source_count": int(table.meta["sourcecount"]),
    }, indent=2) + "\n")
    shutil.rmtree(work)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, default=1000)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--executable", type=Path,
                        default=ROOT / "build-effective-sources/inspectEffectiveSources")
    parser.add_argument("--reference", type=Path,
                        default=ROOT / "runs/hebreaks_results_10k")
    parser.add_argument("--archive", type=Path,
                        default=ROOT / "runs/hebreaks_effective_sources")
    parser.add_argument("--outdir", type=Path,
                        default=ROOT / "runs/hebreaks_effective_sources_1000")
    args = parser.parse_args()
    if args.seeds < 1 or args.workers < 1:
        parser.error("--seeds and --workers must be positive")
    for name in ("executable", "reference", "archive", "outdir"):
        setattr(args, name, getattr(args, name).resolve())
    for protected in (args.reference, args.archive):
        if (args.outdir == protected or args.outdir in protected.parents or
                protected in args.outdir.parents):
            parser.error("output must be separate from production and archived diagnostics")
    contexts = [prepare_model(name, args) for name in MODELS]
    started = time.monotonic()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_seed, context, seed, args)
                   for seed in range(args.seeds) for context in contexts]
        try:
            for done, future in enumerate(as_completed(futures), 1):
                future.result()
                if done % 30 == 0 or done == len(futures):
                    print(f"{done}/{len(futures)} diagnostic spectra verified; "
                          f"{time.monotonic()-started:.1f} s elapsed", flush=True)
        except Exception:
            for future in futures:
                future.cancel()
            raise
    for seed in range(args.seeds):
        records = [json.loads((args.outdir/name/f"complete_{seed:06d}.json").read_text())
                   for name in MODELS]
        for key in ("catalogue_fnv1a64", "source_count"):
            if len({record[key] for record in records}) != 1:
                raise ValueError(f"seed {seed}: catalogues differ across models")
    print(f"Verified {args.seeds} matched catalogues across all three models.", flush=True)


if __name__ == "__main__":
    main()

"""Participation numbers and paired ratios for matched source catalogues."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import gryphon_plots as gp

from plot_halos import digest
from plot_variations import MODELS, LINESTYLES, validate_parameters, shared_parameters

ROOT = Path(__file__).resolve().parents[3]
ILLUSTRATED_REALIZATIONS = 20


def validate_table(table, original, seed=0):
    if int(table.meta["seed"]) != seed:
        raise ValueError(f"diagnostic requires seed {seed}")
    energy, flux, neff, largest = table.columns("E", "I", "N_eff", "q_max")
    count = int(table.meta["sourcecount"])
    if len(energy) != 48 or not np.allclose(energy, np.geomspace(1e3, 1e6, 48), rtol=1e-12):
        raise ValueError("unexpected diagnostic energy grid")
    if (not np.all(np.isfinite(table.values)) or np.any(flux <= 0) or
            np.any(neff < 1.-1e-12) or np.any(neff > count*(1+1e-12)) or
            np.any(largest <= 0) or np.any(largest > 1+1e-12)):
        raise ValueError("invalid participation weights/counts")
    # sum q_i^2 lies between q_max^2 and q_max for positive weights.
    if np.any(1/neff < largest**2*(1-1e-10)) or np.any(1/neff > largest*(1+1e-10)):
        raise ValueError("participation number inconsistent with largest source weight")
    if (not np.allclose(energy, original["E"], rtol=1e-8) or
            not np.allclose(flux, original["I"], rtol=1e-8, atol=0)):
        raise ValueError(f"diagnostic does not reproduce the original seed-{seed} spectrum")
    return float(np.max(np.abs(flux / original["I"] - 1)))


def analyse(root):
    """Read the archived single-catalogue diagnostic."""
    curves, models = {}, {}
    catalogues, counts, builds, params_shared = [], [], [], []
    for name, (run, _, _) in MODELS.items():
        directory = root / run
        manifest = json.loads((directory / "participation_manifest.json").read_text())
        if manifest["seed"] != 0 or digest(directory / "participation_000000.txt") != json.loads(
                (directory / "complete_000000.json").read_text())["participation_sha256"]:
            raise ValueError("changed seed/diagnostic output")
        if hashlib.sha256(manifest["config_text"].encode()).hexdigest() != manifest["config_sha256"]:
            raise ValueError("changed diagnostic config manifest")
        reference = Path(manifest["reference_directory"])
        original = reference / "flux_000000.txt"
        if digest(original) != manifest["reference_flux_sha256"]:
            raise ValueError("original reference spectrum changed")
        table = gp.load(directory / "participation_000000.txt")
        if table.meta["simname"] != run:
            raise ValueError("diagnostic model header mismatch")
        error = validate_table(table, gp.load(original))
        params = gp.load_params(directory)
        validate_parameters(params, name)
        if shared_parameters(params) != shared_parameters(gp.load_params(reference)):
            raise ValueError("diagnostic and original physics differ")
        params_shared.append(shared_parameters(params))
        builds.append({k: manifest[k] for k in ("executable_sha256", "library_sha256")})
        catalogues.append(table.meta["cataloguefnv1a64"])
        counts.append(int(table.meta["sourcecount"]))
        curves[name] = table["N_eff"]
        models[name] = {"provenance": manifest, "parameters": params,
                        "participation_sha256": digest(table.path),
                        "maximum_relative_flux_difference_from_overnight": error,
                        "N_eff": table["N_eff"].tolist(), "q_max": table["q_max"].tolist()}
    for values in (catalogues, counts, builds, params_shared):
        if any(value != values[0] for value in values):
            raise ValueError("comparison requires identical catalogues and matched physics/builds")
    energy = table["E"]
    for name, neff in curves.items():
        models[name]["ratio_to_identical"] = (neff/curves["identical"]).tolist()
        models[name]["N_eff_at_1_10_100_1000_TeV_log_interpolated"] = np.exp(
            np.interp(np.log([1e3, 1e4, 1e5, 1e6]), np.log(energy), np.log(neff))).tolist()
    summary = {"seed": 0, "selection": "single fixed catalogue, not selected by spectral features",
               "source_count": counts[0], "catalogue_fnv1a64": catalogues[0],
               "energy_gev": energy.tolist(), "models": models,
               "interpretation": "one-realization illustration, not ensemble quantiles or feature probabilities",
               "analysis_source_sha256": digest(Path(__file__))}
    return energy, curves, summary


def paired_quantiles(curves):
    """Take percentiles after forming each realization's matched ratio."""
    reference = np.asarray(curves["identical"])
    if reference.ndim != 2 or not len(reference):
        raise ValueError("participation ensemble must have shape (seeds, energy)")
    ratios, statistics = {}, {}
    for name, values in curves.items():
        values = np.asarray(values)
        if (values.shape != reference.shape or not np.all(np.isfinite(values)) or
                np.any(values < 1)):
            raise ValueError("invalid or unmatched participation ensemble")
        ratios[name] = values / reference
        statistics[name] = {
            "N_eff_percentiles": {
                str(q): np.percentile(values, q, axis=0).tolist() for q in (5, 50, 95)},
            "paired_ratio_percentiles": {
                str(q): np.percentile(ratios[name], q, axis=0).tolist() for q in (5, 50, 95)},
        }
    return ratios, statistics


def analyse_ensemble(root, number):
    if number < 2:
        raise ValueError("an ensemble spread requires at least two realizations")
    curves, models = {}, {}
    reference_energy = reference_catalogues = reference_counts = None
    reference_build = reference_parameters = None
    for name, (run, _, _) in MODELS.items():
        directory = root / run
        manifest_path = directory / "participation_ensemble_manifest.json"
        manifest = json.loads(manifest_path.read_text())
        if hashlib.sha256(manifest["config_text"].encode()).hexdigest() != manifest["config_sha256"]:
            raise ValueError("diagnostic configuration manifest changed")
        reference = Path(manifest["reference_directory"])
        manifest_name = "halos_manifest.json" if name == "identical" else "variations_manifest.json"
        if (digest(reference / manifest_name) != manifest["reference_manifest_sha256"] or
                digest(reference / "input.ini") != manifest["config_sha256"] or
                digest(directory / "input.ini") != manifest["config_sha256"]):
            raise ValueError("original production inputs changed")
        params = gp.load_params(directory)
        validate_parameters(params, name)
        matched = shared_parameters(params)
        if matched != shared_parameters(gp.load_params(reference)):
            raise ValueError("diagnostic and original physics differ")
        build = {key: manifest[key] for key in ("executable_sha256", "library_sha256")}
        if reference_build is None:
            reference_build, reference_parameters = build, matched
        elif build != reference_build or matched != reference_parameters:
            raise ValueError("participation models require matched physics and builds")
        neff, largest, catalogues, counts, errors, hashes, original_hashes = [], [], [], [], [], [], []
        for seed in range(number):
            path = directory / f"participation_{seed:06d}.txt"
            original = reference / f"flux_{seed:06d}.txt"
            complete = json.loads((directory / f"complete_{seed:06d}.json").read_text())
            original_complete = json.loads((reference / f"complete_{seed:06d}.json").read_text())
            part_hash, original_hash = digest(path), digest(original)
            if (complete["participation_sha256"] != part_hash or
                    complete["reference_flux_sha256"] != original_hash or
                    original_complete != {"flux_sha256": original_hash}):
                raise ValueError(f"changed diagnostic/production output: {run}, seed {seed}")
            table, original_table = gp.load(path), gp.load(original)
            if (table.meta["simname"] != run or original_table.meta["simname"] != run or
                    int(original_table.meta["seed"]) != seed):
                raise ValueError("diagnostic/production model or seed mismatch")
            errors.append(validate_table(table, original_table, seed=seed))
            if reference_energy is None:
                reference_energy = table["E"]
            elif not np.array_equal(table["E"], reference_energy):
                raise ValueError("participation energy grids differ")
            catalogue, count = table.meta["cataloguefnv1a64"], int(table.meta["sourcecount"])
            if (catalogue != complete["catalogue_fnv1a64"] or
                    count != complete["source_count"]):
                raise ValueError("diagnostic catalogue metadata changed")
            neff.append(table["N_eff"])
            largest.append(table["q_max"])
            catalogues.append(catalogue)
            counts.append(count)
            hashes.append(part_hash)
            original_hashes.append(original_hash)
        if reference_catalogues is None:
            reference_catalogues, reference_counts = catalogues, counts
        elif catalogues != reference_catalogues or counts != reference_counts:
            raise ValueError("catalogues are not paired by seed across models")
        curves[name] = np.asarray(neff)
        models[name] = {
            "parameters": {k: v for k, v in params.items() if k != "seed"},
            "provenance": manifest,
            "manifest_sha256": digest(manifest_path),
            "participation_sha256_by_seed": hashes,
            "reference_flux_sha256_by_seed": original_hashes,
            "maximum_relative_flux_difference_from_production": max(errors),
            "N_eff_by_seed": curves[name].tolist(),
            "q_max_by_seed": np.asarray(largest).tolist(),
        }
    ratios, statistics = paired_quantiles(curves)
    targets = [1e3, 1e4, 1e5, 1e6]
    for name, values in curves.items():
        models[name].update(statistics[name])
        sampled = np.asarray([np.exp(np.interp(np.log(targets), np.log(reference_energy),
                                               np.log(row))) for row in values])
        models[name]["N_eff_percentiles_at_1_10_100_1000_TeV"] = {
            str(q): np.percentile(sampled, q, axis=0).tolist() for q in (5, 50, 95)}
    summary = {
        "number_of_realizations_per_model": number,
        "seeds": list(range(number)),
        "selection": "first consecutive production seeds, no diagnostic selection",
        "energy_gev": reference_energy.tolist(),
        "source_count_by_seed": reference_counts,
        "catalogue_fnv1a64_by_seed": reference_catalogues,
        "percentiles": [5, 50, 95],
        "quantile_method": "numpy percentile, linear interpolation",
        "bands": "pointwise central 90% across realizations; not confidence intervals on medians",
        "ratios": "formed seed by seed before calculating percentiles",
        "reported_energy_interpolation": "log-linear interpolation of each realization before percentiles",
        "production_ensemble_size_unchanged": 10000,
        "analysis_source_sha256": digest(Path(__file__)),
        "models": models,
    }
    summary["sample_size_checks"] = {}
    search = (reference_energy >= 1e4) & (reference_energy <= 1e5)
    for count in sorted({min(100, number), max(2, number // 2), number}):
        _, subset = paired_quantiles({name: values[:count] for name, values in curves.items()})
        checks = {}
        for name, stats in subset.items():
            changes = {}
            for kind in ("N_eff_percentiles", "paired_ratio_percentiles"):
                changes[kind] = {}
                for percentile in ("5", "50", "95"):
                    sampled = np.asarray(stats[kind][percentile])
                    full = np.asarray(statistics[name][kind][percentile])
                    relative = np.abs(sampled / full - 1.)
                    changes[kind][percentile] = {
                        "maximum_relative_change_full_energy_range": float(relative.max()),
                        "maximum_relative_change_10_100_TeV": float(relative[search].max()),
                    }
            checks[name] = dict(stats, changes_relative_to_full_sample=changes)
        summary["sample_size_checks"][str(count)] = checks
    return reference_energy, curves, ratios, summary


def plot(energy, curves, output, ratios=None, number=None):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter
    fig, axes = plt.subplots(1, 2, figsize=(16, 7.7))
    for name, (_, label, color) in MODELS.items():
        ratio = curves[name]/curves["identical"] if ratios is None else ratios[name]
        for ax, values in zip(axes, (curves[name], ratio)):
            if number is not None:
                # The same unselected seed prefix is shown in every model/panel.
                for realization in values[:ILLUSTRATED_REALIZATIONS]:
                    ax.plot(energy, realization, color=color, alpha=.25,
                            linewidth=1.1, zorder=1)
                median = np.median(values, axis=0)
            else:
                median = values
            ax.plot(energy, median, color=color, ls=LINESTYLES[name], label=label,
                    linewidth=3.8, zorder=3)
    for ax in axes:
        ax.set(xscale="log", yscale="log", xlim=(1e3, 1e6), xlabel=r"$E$ [GeV]")
        ax.grid(False, which="both")
        ax.xaxis.label.set_fontsize(26)
        ax.yaxis.label.set_fontsize(26)
        ax.tick_params(labelsize=23)
    axes[0].set_ylabel(r"Effective source number $N_{\rm eff}$")
    axes[1].set_ylabel(r"$N_{\rm eff}/N_{\rm eff,identical}$")
    axes[0].legend(loc="best", fontsize=19, frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    axes[1].yaxis.set_major_locator(FixedLocator([.01, .02, .05, .1, .2, .5, 1, 2, 5, 10]))
    axes[1].yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    detail = ("Same catalogue, seed 0\nOne realization" if number is None else
              f"Medians of {number:,} realizations\n"
              f"{min(ILLUSTRATED_REALIZATIONS, number)} individual realizations")
    axes[1].text(.96, .96, "$H=4$ kpc, Xie\n" + detail,
                 ha="right", va="top", transform=axes[1].transAxes, fontsize=18,
                 bbox=dict(facecolor="white", edgecolor="none", pad=3))
    for extension in ("pdf", "png"):
        fig.savefig(output / f"gryphon_effective_sources.{extension}", bbox_inches="tight", dpi=140)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=ROOT / "runs/hebreaks_effective_sources_1000")
    parser.add_argument("--seeds", type=int, default=1000)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    gp.style.use()
    output = args.output or gp.project().figures
    output.mkdir(parents=True, exist_ok=True)
    energy, curves, ratios, summary = analyse_ensemble(args.runs, args.seeds)
    plot(energy, curves, output, ratios=ratios, number=args.seeds)
    summary["figure_display"] = {
        "thick_lines": "medians of the complete diagnostic sample",
        "thin_lines": "individual histories; same seeds across models and panels",
        "illustrated_seeds": list(range(min(ILLUSTRATED_REALIZATIONS, args.seeds))),
        "selection": "first consecutive seeds, not selected by curve shape or amplitude",
        "median_linewidth_pt": 3.8,
        "individual_linewidth_pt": 1.1,
        "individual_alpha": 0.25,
        "percentile_bands_displayed": False,
    }
    (output / "effective_sources_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    for name, model in summary["models"].items():
        print(name, model["N_eff_percentiles_at_1_10_100_1000_TeV"],
              "flux check", model["maximum_relative_flux_difference_from_production"])


if __name__ == "__main__":
    main()

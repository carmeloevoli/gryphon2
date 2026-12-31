"""Preview a concentration-based Figure 8 from saved seed-0 diagnostics."""

import argparse
import json
from pathlib import Path

import numpy as np
import gryphon_plots as gp

from plot_effective_sources import ROOT, analyse
from plot_variations import LINESTYLES, MODELS


def plot(energy, models, output):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    fig, axes = plt.subplots(1, 2, figsize=(16, 7.7))
    for name, (_, label, color) in MODELS.items():
        concentration = 1. / np.asarray(models[name]["N_eff"])
        largest = np.asarray(models[name]["q_max"])
        for ax, values in zip(axes, (concentration, largest)):
            ax.plot(energy, values, color=color, ls=LINESTYLES[name],
                    label=label)
    for ax in axes:
        ax.axvspan(1e4, 1e5, color=".65", alpha=.18, zorder=0)
        ax.set(xscale="log", xlim=(1e3, 1e6))
        ax.set_xlabel(r"$E$ [GeV]", fontsize=26)
        ax.tick_params(labelsize=23)
        ax.grid(False, which="both")
    axes[0].set(yscale="log", ylim=(3e-4, 3e-2))
    axes[0].set_ylabel(r"Flux concentration $C=\sum_i q_i^2$", fontsize=26)
    axes[0].legend(loc="upper left", fontsize=19, frameon=True,
                   facecolor="white", edgecolor="none", framealpha=1)
    axes[1].set(ylim=(0, .10), yticks=np.arange(0, .101, .02))
    axes[1].yaxis.set_major_formatter(PercentFormatter(xmax=1., decimals=0))
    axes[1].set_ylabel(r"Largest-source fraction $q_{\max}$", fontsize=26)
    axes[1].text(.96, .96,
                 "$H=4$ kpc, Xie\nSame catalogue, seed 0\nOne realization",
                 ha="right", va="top", transform=axes[1].transAxes,
                 fontsize=18,
                 bbox=dict(facecolor="white", edgecolor="none", pad=3))
    for extension in ("pdf", "png"):
        fig.savefig(output / f"gryphon_source_concentration_preview.{extension}",
                    bbox_inches="tight", dpi=140)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path,
                        default=ROOT / "runs/hebreaks_effective_sources")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    gp.style.use()
    output = args.output or gp.project().figures
    output.mkdir(parents=True, exist_ok=True)
    energy, _, original = analyse(args.runs)
    report = {
        "status": "alternative Figure 8 preview, not inserted in manuscript",
        "definition": "C = sum(q_i^2) = 1/N_eff; fractional-share HHI, not Gini",
        "source_count": original["source_count"],
        "seed": original["seed"],
        "energy_gev": energy.tolist(),
        "new_simulations": False,
        "interpretation": "one matched catalogue, not ensemble probabilities",
        "models": {},
    }
    nearest = int(np.argmin(np.abs(np.log(energy / 1e5))))
    for name, data in original["models"].items():
        concentration = 1. / np.asarray(data["N_eff"])
        largest = np.asarray(data["q_max"])
        assert np.all(largest**2 <= concentration * (1 + 1e-10))
        assert np.all(concentration <= largest * (1 + 1e-10))
        report["models"][name] = {
            "participation_sha256": data["participation_sha256"],
            "C": concentration.tolist(),
            "q_max": largest.tolist(),
            "nearest_100_TeV": {
                "energy_gev": float(energy[nearest]),
                "C": float(concentration[nearest]),
                "q_max": float(largest[nearest]),
            },
        }
    plot(energy, original["models"], output)
    (output / "source_concentration_preview.json").write_text(
        json.dumps(report, indent=2) + "\n")
    print(output / "gryphon_source_concentration_preview.pdf")


if __name__ == "__main__":
    main()

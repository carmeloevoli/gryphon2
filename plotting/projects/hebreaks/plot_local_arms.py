"""Solar neighbourhood, with the axes and five maser tracks of Wang et al. Fig. 1a."""

import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
TRACKS = ROOT / "data/reid2019_local.csv"
CASES = (("halos_H4", "Xie2024", "Xie et al. (2024)"),
         ("local_arms_H4", "XieReidLocal", "Local maser arms"))
STYLE = {
    "Perseus": ("Perseus", "#ad3424", "-"),
    "Local": ("Local", "#a00083", "-"),
    "Sagittarius": ("Sagittarius", "#00724e", "-"),
    "Carina": ("Carina", "#0057aa", "-"),
    "LoS": ("Local arm spur", "#151515", "--"),
}


def load_tracks():
    table = np.genfromtxt(TRACKS, delimiter=",", names=True, dtype=None, encoding="utf-8")
    if len(table) != 515 or set(table["arm"]) != set(STYLE):
        raise ValueError("Unexpected maser arm data")
    return table


def map_xy(coords, suffix=""):
    """Wang et al. (2026), 11_OSBs_top_view.py, draw_arms."""
    return 8.12 - coords["yy" + suffix], coords["xx" + suffix]


def distance_to_arm(coords):
    """Minimum projected Sun distance over the piecewise-linear centerline in kpc."""
    points = np.column_stack(map_xy(coords))
    delta = np.diff(points, axis=0)
    lengths2 = (delta**2).sum(axis=1)
    t = np.divide(-(points[:-1] * delta).sum(axis=1), lengths2,
                  out=np.zeros_like(lengths2), where=lengths2 > 0)
    closest = points[:-1] + t.clip(0, 1)[:, None] * delta
    return np.linalg.norm(closest, axis=1).min()


def read_density(folder, model):
    params = {}
    for line in (folder / "params.ini").read_text().splitlines():
        if "=" in line and not line.startswith("#"):
            key, value = line.split("=", 1)
            params[key.strip()] = value.strip()
    expected = {"spiralmodel": model, "syntheticassociations": "false", "seed": "0",
                "maxtimemyr": "100", "snrateyr": "0.02", "sunkpc": "8.5",
                "discsizepc": "50", "rgkpc": "20", "timestep": "1"}
    for key, value in expected.items():
        if params.get(key) != value:
            raise ValueError(f"{folder} requires {key} = {value}")
    source = folder / "events_000000.txt"
    with source.open() as f:
        header = [next(f).strip() for _ in range(8)]
    if "# seed = 0" not in header or f"# simname = {folder.name}" not in header:
        raise ValueError("Unexpected simulation header")
    # Heliocentric Gryphon axes point in the opposite directions from the map.
    x, y = -np.loadtxt(source, usecols=(1, 2), unpack=True)
    r = np.hypot(x, y)
    print(model, "events", len(x), "projected counts within 0.5, 1, 3.5 kpc",
          [int((r < d).sum()) for d in (.5, 1., 3.5)])
    counts = np.histogram2d(x, y, bins=70, range=[[-3.5, 3.5]] * 2)[0]
    return counts.T / (float(params["maxtimemyr"]) * .1**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=ROOT / "runs/hebreaks_local_arms")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    table = load_tracks()
    print("Projected distance to Local Arm centerline [kpc]",
          distance_to_arm(table[table["arm"] == "Local"]))
    densities = [read_density(args.runs / name, model) for name, model, _ in CASES]
    print("Maximum rate in each panel [kpc^-2 Myr^-1]", [d.max() for d in densities])
    mpl.rcParams.update({"font.family": "serif", "font.size": 10.5, "mathtext.fontset": "stix",
                         "pdf.fonttype": 42, "axes.linewidth": .7})
    fig = plt.figure(figsize=(7.1, 3.99))
    axs = [fig.add_axes([left, .232, .385, .385*7.1/3.99]) for left in (.085, .508)]
    cax = fig.add_axes([.91, .232, .015, .385*7.1/3.99])
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "events", ["#ffffff", "#dce6ec", "#b8cbd7", "#7d95a8", "#3b5167"])
    for ax, density, (_, _, title) in zip(axs, densities, CASES):
        im = ax.imshow(density, interpolation="nearest", extent=(-3.5, 3.5, -3.5, 3.5),
                       origin="lower", vmin=0, vmax=150, cmap=cmap)
        ax.scatter(0, 0, marker="*", s=108, facecolors="#ffcf42", edgecolors="#151515",
                   linewidths=.7, zorder=5)
        ax.set_title(title, fontsize=11, pad=5)
        ax.set(xlim=(-3.5, 3.5), ylim=(-3.5, 3.5), xticks=range(-3, 4), yticks=range(-3, 4))
        ax.tick_params(direction="in", top=True, right=True, pad=3, length=3)
    axs[0].set_ylabel(r"$Y$ [kpc]", labelpad=0)
    axs[1].tick_params(labelleft=False)
    fig.text(.49, .113, r"$X$ [kpc]    $\longrightarrow$   Galactic centre", ha="center")
    handles = []
    for arm, (label, color, ls) in STYLE.items():
        coords = table[table["arm"] == arm]
        for suffix in ("0", "1", ""):
            axs[1].plot(*map_xy(coords, suffix), color=color,
                        linewidth=.65 if suffix else 1.25, ls=":" if suffix else ls)
        handles.append(Line2D([], [], lw=1.5, color=color, ls=ls, label=label))
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False,
               columnspacing=1.1, handlelength=1.6, handletextpad=.45, fontsize=9.6)
    bar = fig.colorbar(im, cax=cax, ticks=[0, 50, 100, 150])
    bar.set_label(r"Explosions [kpc$^{-2}$ Myr$^{-1}$]", labelpad=5)
    fig.savefig(args.output / "gryphon_local_arms.pdf", bbox_inches="tight", pad_inches=.025)
    plt.close(fig)


if __name__ == "__main__":
    main()

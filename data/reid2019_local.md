# Maser arms in the Solar neighborhood

Set `spiralmodel = XieReidLocal` to use the local comparison shown in the lower
panels of Figure 2. The reference spectra still use `Xie2024`. Its five
logarithmic arms already include a Local Arm. This variant replaces the local
geometry, resolves a spur and preserves the outer Galaxy.

## Data and coordinates

The arm loci are based on [Reid et al. (2019)](https://doi.org/10.3847/1538-4357/ab4a11).
We use the curves overlaid in [Wang et al. (2026), Fig. 1a](https://www.nature.com/articles/s41586-026-11364-z#Fig1)
and the coordinate convention of their [map script](https://github.com/Grapeknight/milky-way-open-superbubbles/blob/V1.0/11_OSBs_top_view.py).
The authors also archive the [analysis on Code Ocean](https://doi.org/10.24433/CO.2438103.v1).
The model uses only the arm traces. It assigns no probabilities from the dust
intensity or superbubble outlines.

The input comes from the [authors' V1.0 release](https://github.com/Grapeknight/milky-way-open-superbubbles/releases/tag/V1.0),
archive `milky-way-open-superbubbles-V1.0-code-data.zip`, under
`milky-way-open-superbubbles-V1.0/data/Reid2019_spirals_xy.csv`.
The original file has SHA-256
`422aaee6f4fe16e12ce0792c0b5e437e22de9ae7c33deee015c0b38970b6a340`,
as listed in the release manifest. The local CSV preserves the header,
row order and numerical precision of the five selected tracks, with LF
line endings. CMake embeds this subset in the library at configure time.
To verify the subset, run this from the Gryphon root with the unpacked
release directory alongside it or adjust the input path.

```python
from pathlib import Path
import hashlib

raw = Path("../milky-way-open-superbubbles-V1.0/data/Reid2019_spirals_xy.csv").read_bytes()
assert hashlib.sha256(raw).hexdigest() == "422aaee6f4fe16e12ce0792c0b5e437e22de9ae7c33deee015c0b38970b6a340"
header, *rows = raw.decode().splitlines()
labels = {"Local", "LoS", "Perseus", "Sagittarius", "Carina"}
subset = [r for r in rows if r.rsplit(",", 1)[1] in labels]
assert len(subset) == 515
assert Path("data/reid2019_local.csv").read_text() == "\n".join([header, *subset]) + "\n"
```

All six numerical columns are in kpc. The pair `xx,yy` gives the centerline
and suffixes `0` and `1` give its two edges. The map uses
`(X,Y) = (8.12 - yy, xx)`, with the Galactic center to the right.
The Gryphon offset is `(-X,-Y)`. We add it to the simulated Sun at
`(8.5,0)` kpc without stretching the map. This preserves the heliocentric
distance of 0.3971 kpc to the closest point on the piecewise-linear
Local Arm centerline. The label `LoS` means Local Arm spur.

## From arm tracks to explosion sites

The following weights and dispersions are choices for this comparison.

1. Draw a standard Xie site. Select it for replacement with probability
   W(s), where s is the projected distance to the Sun in kpc. W is one
   up to 2.5, zero from 3.5 onwards and `(1 + cos(pi*(s-2.5)))/2` in between.
2. Draw uniformly in projected arc length over all five centerlines.
   Exclude zero-length segments and never join different labels. Interpolate
   both edges and the center at the same fractional length.
3. Add a single standard normal variate times half the vector between the
   two edges. This assumes a width for explosion sites. The map alone
   cannot determine this width or their rate per unit length.
4. Accept with probability W at the new location and apply the usual
   Galactic radius and 1 pc observer cuts. Repeat steps 2–4 until accepted.
   Retain the original height. Each selected site produces one replacement.

This preserves the total birth rate and the spatial distribution outside
3.5 kpc before the usual light-cone cut. Extra random draws change the
subsequent stream, so a common seed does not pair successive
events across the two histories.

## Reproduce the comparison

Run from the Gryphon root with the project's dependencies installed.
The two diagnostic catalogs together need roughly 260 MB of disk space.

```sh
cmake -S . -B build-local-arms -DCMAKE_BUILD_TYPE=Debug -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build build-local-arms --target inspectEvents runAnisotropy gryphon_tests -j 6
build-local-arms/gryphon_tests --gtest_filter='LocalMaserArms.*:GalaxyFactory.*'
for model in halos_H4 local_arms_H4; do
  build-local-arms/inspectEvents "configs/hebreaks/$model.ini" --seed 0 --outdir runs/hebreaks_local_arms
done
make -C plotting/projects/hebreaks local-arms PYTHON="$PWD/.venv/bin/python"
```

The plot goes to `plotting/projects/hebreaks/figures/gryphon_local_arms.pdf`.
Each pixel is 0.1 kpc on a side. Counts are divided by pixel area and 100 Myr.
For the two seed-zero catalogs used in the paper the projected counts after
the light-cone cut were

| Model | Within 0.5 kpc | Within 1 kpc | Within 3.5 kpc |
| --- | ---: | ---: | ---: |
| Xie2024 | 1,125 | 7,187 | 128,513 |
| XieReidLocal | 2,808 | 10,775 | 128,458 |

To propagate a single example with the same 48 energies and transport settings
as the reference H = 4 kpc run, use the following command.

```sh
build-local-arms/runAnisotropy configs/hebreaks/local_arms_H4.ini --seed 0 --outdir runs/hebreaks_local_arms
```

The maps demonstrate spatial redistribution. A spectral frequency comparison
requires an ensemble under the new geometry.

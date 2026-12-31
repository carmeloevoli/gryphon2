"""The manuscript's ideal-spectrum excursion statistics, not data-fit p-values."""

from __future__ import annotations

import numpy as np
from scipy.stats import beta


FIT_RANGE_GEV = (1e3, 1e6)
EDGE_MARGIN_DEX = 0.5
SEARCH_RANGE_GEV = (FIT_RANGE_GEV[0] * 10**EDGE_MARGIN_DEX,
                    FIT_RANGE_GEV[1] / 10**EDGE_MARGIN_DEX)
SEARCH_LABEL = (rf"${SEARCH_RANGE_GEV[0] / 1e3:.3g}\leq E/\mathrm{{TeV}}"
                rf"\leq {SEARCH_RANGE_GEV[1] / 1e3:.3g}$")


def search_metadata(energy):
    """Describe the nominal cut and the discrete points used in both scans."""
    lo, hi = SEARCH_RANGE_GEV
    points = energy[(energy >= lo) & (energy <= hi)]
    return {"fit_range_gev": list(FIT_RANGE_GEV),
            "search_range_gev": list(SEARCH_RANGE_GEV),
            "edge_margin_dex": EDGE_MARGIN_DEX,
            "residual_search_gev": points.tolist(),
            "slope_search_centres_gev": points[np.isin(points, energy[2:-2])].tolist()}


def _validate_spectra(energy: np.ndarray, flux: np.ndarray):
    energy = np.asarray(energy, dtype=float)
    flux = np.atleast_2d(np.asarray(flux, dtype=float))
    if energy.ndim != 1 or flux.shape[1] != energy.size or energy.size < 5:
        raise ValueError("need a one-dimensional energy grid and matching spectra with >=5 bins")
    if not np.all(np.isfinite(energy)) or not np.all(np.isfinite(flux)):
        raise ValueError("nonfinite spectrum")
    if np.any(energy <= 0) or np.any(np.diff(energy) <= 0) or np.any(flux <= 0):
        raise ValueError("energies must increase and energies/fluxes must be positive")
    return energy, flux


def running_indices(energy: np.ndarray, flux: np.ndarray):
    """Five-bin centered indices for every spectrum; omit both two-bin edges."""
    energy, flux = _validate_spectra(energy, flux)
    x, y = np.log(energy / 1e3), np.log(flux)
    slopes = []
    for i in range(2, energy.size - 2):
        dx = x[i - 2:i + 3] - np.mean(x[i - 2:i + 3])
        window = y[:, i - 2:i + 3]
        dy = window - window.mean(axis=1, keepdims=True)
        slopes.append(-(dy @ dx) / (dx @ dx))
    return energy[2:-2], np.stack(slopes, axis=1)


def excursions(energy: np.ndarray, flux: np.ndarray, *,
               fit_range=FIT_RANGE_GEV, search_range=SEARCH_RANGE_GEV) -> tuple[np.ndarray, np.ndarray]:
    """Fit the full reference grid and scan the central two decades by default.

    The wide analysis passes fit_range=(100, 1e6), search_range=(1e3, 1e5).
    For the full-grid sensitivity check, set search_range=fit_range.
    This uses all residuals and all available five-bin slope centers.
    """
    energy, flux = _validate_spectra(energy, flux)
    if (len(fit_range) != 2 or len(search_range) != 2 or
            not np.all(np.isfinite([*fit_range, *search_range])) or
            not 0 < fit_range[0] <= search_range[0] < search_range[1] <= fit_range[1]):
        raise ValueError("search interval must be contained in a positive finite fit interval")
    if energy[0] > fit_range[0] * (1 + 1e-8) or energy[-1] < fit_range[1] * (1 - 1e-8):
        raise ValueError("energy grid does not cover the fit interval")
    fit = (energy >= fit_range[0] * (1 - 1e-8)) & (energy <= fit_range[1] * (1 + 1e-8))
    search = (energy >= search_range[0] * (1 - 1e-8)) & (energy <= search_range[1] * (1 + 1e-8))
    if fit.sum() < 5 or search.sum() < 2:
        raise ValueError("insufficient fit/search coverage")
    x, y = np.log(energy / 1e3), np.log(flux)
    design = np.column_stack((np.ones(fit.sum()), x[fit]))
    coefficients = np.linalg.lstsq(design, y[:, fit].T, rcond=None)[0]
    fitted = coefficients[0, :, None] + coefficients[1, :, None] * x
    residual = np.max(np.abs(np.expm1(y[:, search] - fitted[:, search])), axis=1)
    centres, slopes = running_indices(energy, flux)
    if (tuple(search_range) != tuple(fit_range) and
            (centres[0] > search_range[0] or centres[-1] < search_range[1])):
        raise ValueError("search interval requires two padding bins for centered slopes")
    mask = (centres >= search_range[0] * (1 - 1e-8)) & (centres <= search_range[1] * (1 + 1e-8))
    if mask.sum() < 2:
        raise ValueError("insufficient interior bins for slope statistic")
    slope_excursion = np.ptp(slopes[:, mask], axis=1)
    return residual, slope_excursion


def binomial_interval(count, size: int, confidence: float = 0.95):
    """Exact two-sided Clopper-Pearson interval, including zero/all successes."""
    k = np.asarray(count)
    if size < 1 or np.any(k < 0) or np.any(k > size):
        raise ValueError("invalid binomial counts")
    tail = (1. - confidence) / 2.
    lower = np.where(k == 0, 0., beta.ppf(tail, k, size - k + 1))
    upper = np.where(k == size, 1., beta.ppf(1. - tail, k + 1, size - k))
    return lower, upper


def summarize(values: np.ndarray, thresholds: tuple[float, ...]) -> dict:
    values = np.asarray(values)
    n = len(values)
    if n < 1 or not np.all(np.isfinite(values)):
        raise ValueError("empty/nonfinite statistic")
    result = {"number_of_realizations": n,
              "percentiles": {str(q): float(np.percentile(values, q)) for q in (50, 90, 95, 99)},
              "maximum": float(values.max()), "thresholds": {}}
    for threshold in thresholds:
        count = int(np.count_nonzero(values >= threshold))
        lo, hi = binomial_interval(count, n)
        entry = {"exceedances": count, "probability": count / n,
                 "interval95_two_sided": [float(lo), float(hi)]}
        if count == 0:
            entry["upper95_one_sided"] = float(-np.expm1(np.log(0.05) / n))
        result["thresholds"][str(threshold)] = entry
    return result

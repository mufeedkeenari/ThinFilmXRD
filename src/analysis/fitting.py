"""Single-window fits using the original ThinFilmXRD peak parameterization."""

import numpy as np
from scipy.optimize import brentq, curve_fit

from src.core.models import XRDScan


def pseudo_voigt(x, amplitude, center, sigma, fraction):
    """Peak height times a Gaussian/Lorentzian mixture with shared scale sigma."""
    u2 = ((x - center) / sigma) ** 2
    return amplitude * ((1 - fraction) * np.exp(-u2 / 2) + fraction / (1 + u2))


def fit_single_peak(
    scan: XRDScan, guess_center: float, window: float = 0.5, *, background: str = "none"
) -> dict:
    """Fit an isolated peak with an optional local constant or linear background.

    Window and widths are in degrees of 2-theta. The first four standard errors
    and the meaning of sigma are compatible with v0.1. The fitted baseline is
    referenced to guess_center. Errors are local, unweighted covariance estimates.
    """
    if background not in {"none", "constant", "linear"}:
        raise ValueError("background must be none, constant or linear")
    if not np.isfinite([guess_center, window]).all() or window <= 0:
        raise ValueError("Supply a finite center and positive window")
    keep = np.abs(scan.two_theta - guess_center) <= window + 1e-12
    order = np.argsort(scan.two_theta[keep])
    x, y = scan.two_theta[keep][order], scan.intensity[keep][order]
    n_background = {"none": 0, "constant": 1, "linear": 2}[background]
    if np.unique(x).size <= 4 + n_background:
        raise ValueError(
            "Too few distinct angles to fit the requested peak and background"
        )
    if np.ptp(y) == 0:
        raise ValueError("Flat intensity in fit window")
    base = float((y[0] + y[-1]) / 2) if n_background else 0.0
    slope = (y[-1] - y[0]) / np.ptp(x) if background == "linear" else 0.0
    if background == "linear":
        base = y[0] + slope * (guess_center - x[0])
    corrected = y - base - slope * (x - guess_center)
    peak = int(np.argmax(corrected))
    if peak in (0, len(y) - 1) or corrected[peak] <= 0:
        raise ValueError("Window must bracket an isolated positive peak")

    def profile(ang, amp, center, sigma, fraction, *bg):
        curve = pseudo_voigt(ang, amp, center, sigma, fraction)
        if bg:
            curve = curve + bg[0]
        if len(bg) == 2:
            curve = curve + bg[1] * (ang - guess_center)
        return curve

    min_width = max(np.finfo(float).eps, np.min(np.diff(np.unique(x))) / 100)
    p0 = [corrected[peak], x[peak], np.ptp(x) / 10, 0.5, *[base, slope][:n_background]]
    lower = [0, x[0], min_width, 0, *([-np.inf] * n_background)]
    upper = [np.inf, x[-1], np.ptp(x), 1, *([np.inf] * n_background)]
    params, cov = curve_fit(profile, x, y, p0=p0, bounds=(lower, upper), maxfev=10000)
    amp, center, sigma, fraction = params[:4]
    stderr = np.sqrt(np.diag(cov))
    half_max = brentq(lambda u: pseudo_voigt(u, 1, 0, 1, fraction) - 0.5, 0, 2)
    return {
        "amplitude": float(amp),
        "center": float(center),
        "sigma": float(sigma),
        "fraction": float(fraction),
        "errors": stderr[:4].tolist(),
        "background": background,
        "guess_center_deg": float(guess_center),
        "half_window_deg": float(window),
        "background_at_guess": float(params[4]) if n_background else 0.0,
        "background_slope_per_deg": float(params[5]) if n_background == 2 else 0.0,
        "fwhm_deg": float(2 * sigma * half_max),
        "rmse": float(np.sqrt(np.mean((profile(x, *params) - y) ** 2))),
        "points": len(x),
        "window_bounds_deg": [float(x[0]), float(x[-1])],
    }

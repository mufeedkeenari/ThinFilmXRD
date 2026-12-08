"""Bragg spacing and coherent normal thickness for a symmetric diffraction scan."""

import numpy as np
from scipy.stats import linregress

from src.core.models import XRDScan


def _wavelength(value):
    if not np.isfinite(value) or value <= 0:
        raise ValueError("Wavelength must be positive in angstroms")
    return float(value)


def reflection_spacing(
    two_theta_deg,
    wavelength_angstrom,
    *,
    reflection_l=None,
    reference_repeat_angstrom=None,
    center_stderr_deg=None,
):
    """Infer d and optionally the (001) plane repeat under an assigned (00l) index."""
    wavelength = _wavelength(wavelength_angstrom)
    if not 0 < two_theta_deg < 180:
        raise ValueError("Bragg 2-theta must be between 0 and 180 degrees")
    theta = np.deg2rad(two_theta_deg / 2)
    d = float(wavelength / (2 * np.sin(theta)))
    result = {"d_angstrom": d}
    if center_stderr_deg is not None:
        if not np.isfinite(center_stderr_deg) or center_stderr_deg < 0:
            raise ValueError("Center standard error must be finite and nonnegative")
        result["d_fit_stderr_angstrom"] = float(
            d / np.tan(theta) * np.deg2rad(center_stderr_deg / 2)
        )
    if reflection_l is not None:
        if (
            isinstance(reflection_l, bool)
            or not isinstance(reflection_l, (int, np.integer))
            or reflection_l <= 0
        ):
            raise ValueError("The (00l) index must be a positive integer")
        result["reflection_l"] = int(reflection_l)
        result["normal_repeat_angstrom"] = float(reflection_l * d)
    if reference_repeat_angstrom is not None:
        if (
            reflection_l is None
            or not np.isfinite(reference_repeat_angstrom)
            or reference_repeat_angstrom <= 0
        ):
            raise ValueError(
                "Normal strain requires an assigned (00l) and a positive reference repeat"
            )
        result["reference_repeat_angstrom"] = float(reference_repeat_angstrom)
        result["normal_strain_percent"] = 100 * (
            result["normal_repeat_angstrom"] / reference_repeat_angstrom - 1
        )
    return result


def laue_thickness(
    scan: XRDScan,
    orders,
    approximate_two_theta_deg,
    *,
    wavelength_angstrom,
    search_half_width_deg,
):
    """Refine indexed Laue minima in disjoint angular windows and fit qz vs order."""
    wavelength = _wavelength(wavelength_angstrom)
    order = np.asarray(orders, dtype=float)
    centers = np.asarray(approximate_two_theta_deg, dtype=float)
    if (
        order.ndim != 1
        or order.shape != centers.shape
        or len(order) < 3
        or not np.isfinite(order).all()
        or not np.equal(order, np.rint(order)).all()
        or (order == 0).any()
    ):
        raise ValueError(
            "Supply at least three nonzero integer orders with matching center angles"
        )
    idx = np.argsort(order)
    order, centers = order[idx], centers[idx]
    width = float(search_half_width_deg)
    if (
        not np.isfinite(width)
        or width <= 0
        or not np.isfinite(centers).all()
        or np.any(np.diff(order) <= 0)
        or np.any(np.diff(centers) <= 2 * width)
    ):
        raise ValueError(
            "Orders must be distinct and increase with disjoint angle windows"
        )

    idx = np.argsort(scan.two_theta)
    x, y = scan.two_theta[idx], scan.intensity[idx]
    if (np.diff(x) <= 0).any():
        raise ValueError("Minima refinement requires unique scan angles")
    minima = []
    for label, center in zip(order, centers):
        window = np.flatnonzero(np.abs(x - center) <= width)
        if center - width < x[0] or center + width > x[-1] or window.size < 3:
            raise ValueError(f"Incomplete scan coverage around minimum {label:g}")
        low = int(np.argmin(y[window]))
        if low == 0 or low == len(window) - 1:
            raise ValueError(f"No bracketed minimum for order {label:g}")
        i = window[low]
        if not (y[i] < y[i - 1] and y[i] < y[i + 1]):
            raise ValueError(f"No strict local minimum for order {label:g}")
        local_x = x[i - 1 : i + 2] - x[i]
        _, b, a = np.polynomial.polynomial.polyfit(local_x, y[i - 1 : i + 2], 2)
        minima.append(float(x[i] - b / (2 * a)))
    angles = np.asarray(minima)
    if not np.all((angles > 0) & (angles < 180)):
        raise ValueError("Minima must be in the physical 2-theta range")
    qz = 4 * np.pi * np.sin(np.deg2rad(angles / 2)) / wavelength
    fit = linregress(order, qz)
    thickness = 2 * np.pi / (10 * fit.slope)
    return {
        "coherent_thickness_nm": float(thickness),
        "thickness_fit_stderr_nm": float(thickness * fit.stderr / fit.slope),
        "delta_qz_per_angstrom": float(fit.slope),
        "intercept_qz_per_angstrom": float(fit.intercept),
        "orders": order.astype(int).tolist(),
        "minima_two_theta_deg": minima,
        "approx_minima_two_theta_deg": centers.tolist(),
        "search_half_width_deg": width,
        "qz_per_angstrom": qz.tolist(),
        "residuals_qz_per_angstrom": (qz - fit.intercept - order * fit.slope).tolist(),
        "r_squared": float(fit.rvalue**2),
    }

"""Reproduce (002) and (004) Laue thickness estimates from the pinned InAs RAS file."""

import argparse
import bz2
import hashlib
import json
from pathlib import Path

import numpy as np

from src.analysis.fitting import fit_single_peak
from src.analysis.geometry import laue_thickness, reflection_spacing
from src.core.models import XRDScan

SOURCE = (
    "https://raw.githubusercontent.com/dkriegner/xrayutilities/"
    "deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples/data/inas_layer_radial_002_004.ras.bz2"
)
SHA256 = "068aa5d35432a1a945bb0b087d552941202fb801b24c06fb4e12d640cf8bec37"
PICKS = [59.09, 59.48, 59.90, 60.28, 60.70]
PICKS_002 = {
    "low_angle": [27.195, 27.595, 27.959, 28.295, 28.659, 29.003],
    "high_angle": [30.823, 31.175, 31.535, 31.883],
}
WAVELENGTH = 1.5405929  # Cu K-alpha1, angstroms
OFFSET = 0.035  # Correction added to instrument 2-theta, following the source.
WINDOW = 0.055


def read_scans(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("RAS file differs from the pinned measurement")
    sections = bz2.decompress(data).decode("latin1").split("*RAS_INT_START")[1:]
    scans = []
    for section in sections:
        values = np.loadtxt(section.split("*RAS_INT_END")[0].splitlines())
        scans.append(
            XRDScan(values[:, 0] + OFFSET, values[:, 1], {"scan_type": "theta_2theta"})
        )
    scan_002, scan_004 = scans
    return scan_002, scan_004


def cross_check_002(scan):
    """Fit each tail separately with a free intercept and relative consecutive indices."""
    result = {}
    for side, centers in PICKS_002.items():
        relative_orders = np.arange(1, len(centers) + 1)
        fit = laue_thickness(
            scan,
            relative_orders,
            centers,
            wavelength_angstrom=WAVELENGTH,
            search_half_width_deg=WINDOW,
        )
        # Relative indices determine the spacing. Their intercept has no assigned Bragg order.
        fit["relative_indices"] = fit.pop("orders")
        fit["relative_index_intercept_qz_per_angstrom"] = fit.pop(
            "intercept_qz_per_angstrom"
        )
        sensitivity = []
        for half_width in (0.04, 0.07):
            alternate = laue_thickness(
                scan,
                relative_orders,
                centers,
                wavelength_angstrom=WAVELENGTH,
                search_half_width_deg=half_width,
            )
            sensitivity.append(
                {
                    "search_half_width_deg": half_width,
                    "coherent_thickness_nm": alternate["coherent_thickness_nm"],
                    "same_refined_minima": alternate["minima_two_theta_deg"]
                    == fit["minima_two_theta_deg"],
                }
            )
        result[side] = dict(fit, window_sensitivity=sensitivity)
    return {
        "scan_points": len(scan.intensity),
        "indexing": "Relative consecutive indices with a separate intercept on each tail. Absolute orders are unassigned.",
        "high_minus_low_thickness_nm": result["high_angle"]["coherent_thickness_nm"]
        - result["low_angle"]["coherent_thickness_nm"],
        **result,
    }


def plot_fringe_positions(path, scan_002, scan_004, result):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, figsize=(8, 6), layout="constrained")
    pair = result["cross_check_002"]
    groups = [
        [
            ("Low side", pair["low_angle"], "#bf550c", "o"),
            ("High side", pair["high_angle"], "#197c72", "D"),
        ],
        [("Low side", result["film_laue_minima"], "#bf550c", "o")],
    ]
    fig.suptitle(
        "Coherent thickness from two reflections of the same film", fontsize=14
    )
    for ax, scan, label, selected in zip(
        axes, [scan_002, scan_004], ["(002)", "(004)"], groups
    ):
        ax.plot(scan.two_theta, scan.intensity, color="#3b5167", linewidth=0.8)
        for name, estimate, color, marker in selected:
            x = estimate["minima_two_theta_deg"]
            y = np.interp(x, scan.two_theta, scan.intensity)
            nm = estimate["coherent_thickness_nm"]
            ax.scatter(
                x,
                y,
                color=color,
                edgecolors="white",
                linewidths=0.5,
                marker=marker,
                s=40,
                label=f"{name}   {nm:.2f} nm",
                zorder=3,
            )
        ax.set_yscale("log")
        ax.set_ylabel("Recorded intensity")
        ax.set_xlabel("Corrected 2θ (degrees)")
        ax.set_xlim(scan.two_theta[0], scan.two_theta[-1])
        ax.set_title(
            f"InAs / (In,Mn)As  {label}", loc="left", fontsize=11, fontweight="bold"
        )
        ax.legend(frameon=False, loc="upper right", fontsize=9)
        ax.grid(axis="y", color=".9", linewidth=0.65)
        ax.spines[["top", "right"]].set_visible(False)
    fig.supxlabel(
        "Source: xrayutilities, inas_layer_radial_002_004.ras.bz2  ·  deff08f",
        fontsize=8,
        color="#4c5864",
    )
    fig.savefig(path, dpi=140)
    plt.close(fig)


def analyze(path, plot=None):
    scan_002, scan = read_scans(path)
    peak = fit_single_peak(scan, 61.159, 0.03, background="constant")
    spacing = reflection_spacing(peak["center"], WAVELENGTH, reflection_l=4)
    film = laue_thickness(
        scan,
        [-5, -4, -3, -2, -1],
        PICKS,
        wavelength_angstrom=WAVELENGTH,
        search_half_width_deg=WINDOW,
    )
    result = {
        "source_url": SOURCE,
        "source_sha256": SHA256,
        "scan_points": len(scan.intensity),
        "wavelength_angstrom": WAVELENGTH,
        "added_two_theta_offset_deg": OFFSET,
        "substrate_dominated_peak": peak,
        "substrate_spacing": spacing,
        "film_laue_minima": film,
        "approx_minima_deg": PICKS,
        "search_half_width_deg": WINDOW,
        "cross_check_002": cross_check_002(scan_002),
    }
    if plot is not None:
        plot_fringe_positions(plot, scan_002, scan, result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ras_bz2", type=Path, help="Compressed upstream RAS file")
    parser.add_argument(
        "--plot", type=Path, help="Optional figure path (requires matplotlib)"
    )
    args = parser.parse_args()
    print(json.dumps(analyze(args.ras_bz2, args.plot), indent=2, allow_nan=False))

"""Reproduce the measured InAs(004)/(In,Mn)As example from a pinned RAS file."""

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


def analyze(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("RAS file differs from the pinned measurement")
    sections = bz2.decompress(data).decode("latin1").split("*RAS_INT_START")
    values = np.loadtxt(sections[-1].split("*RAS_INT_END")[0].splitlines())
    # Upstream's offset is -0.035 degrees and is subtracted from instrument 2-theta.
    scan = XRDScan(values[:, 0] + 0.035, values[:, 1], {"scan_type": "theta_2theta"})
    wavelength = 1.5405929  # Cu K-alpha1, angstroms
    peak = fit_single_peak(scan, 61.159, 0.03, background="constant")
    spacing = reflection_spacing(peak["center"], wavelength, reflection_l=4)
    film = laue_thickness(
        scan,
        [-5, -4, -3, -2, -1],
        PICKS,
        wavelength_angstrom=wavelength,
        search_half_width_deg=0.055,
    )
    return {
        "source_url": SOURCE,
        "source_sha256": SHA256,
        "scan_points": len(scan.intensity),
        "wavelength_angstrom": wavelength,
        "added_two_theta_offset_deg": 0.035,
        "substrate_dominated_peak": peak,
        "substrate_spacing": spacing,
        "film_laue_minima": film,
        "approx_minima_deg": PICKS,
        "search_half_width_deg": 0.055,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ras_bz2", type=Path, help="Compressed upstream RAS file")
    print(json.dumps(analyze(parser.parse_args().ras_bz2), indent=2, allow_nan=False))

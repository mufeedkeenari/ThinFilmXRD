"""Quantify an isolated reflection in a symmetric theta–2theta scan."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

from src.analysis.fitting import fit_single_peak
from src.analysis.geometry import laue_thickness, reflection_spacing
from src.io.parser import load_xrd_data


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scan", type=Path, help="Two-column scan CSV")
    parser.add_argument(
        "metadata",
        type=Path,
        help="Metadata YAML including wavelength_angstrom and scan_type",
    )
    parser.add_argument(
        "--center",
        type=float,
        required=True,
        help="Approximate peak 2-theta in degrees",
    )
    parser.add_argument(
        "--window", type=float, default=0.5, help="Peak-fit half-width in degrees"
    )
    parser.add_argument(
        "--background", choices=["none", "constant", "linear"], default="constant"
    )
    parser.add_argument(
        "--reflection-l", type=int, help="Assigned positive l for (00l)"
    )
    parser.add_argument(
        "--reference-repeat-angstrom", type=float, help="Reference (001) normal repeat"
    )
    parser.add_argument(
        "--fringes",
        type=Path,
        help="CSV with order,approx_two_theta_deg for Laue minima",
    )
    parser.add_argument(
        "--fringe-window", type=float, help="Minima search half-width in degrees"
    )
    args = parser.parse_args(argv)
    if bool(args.fringes) != (args.fringe_window is not None):
        parser.error("Supply --fringes and --fringe-window together")
    try:
        scan = load_xrd_data(args.scan, args.metadata)
        if scan.metadata.get("scan_type") != "theta_2theta":
            raise ValueError(
                "Expected scan_type: theta_2theta for symmetric out-of-plane analysis"
            )
        wavelength = float(scan.metadata["wavelength_angstrom"])
        fitted = fit_single_peak(
            scan, args.center, args.window, background=args.background
        )
        result = {
            "sample_id": scan.metadata.get("sample_id"),
            "wavelength_angstrom": wavelength,
            "scan_sha256": hashlib.sha256(args.scan.read_bytes()).hexdigest(),
            "metadata_sha256": hashlib.sha256(args.metadata.read_bytes()).hexdigest(),
            "fit": fitted,
            "spacing": reflection_spacing(
                fitted["center"],
                wavelength,
                reflection_l=args.reflection_l,
                reference_repeat_angstrom=args.reference_repeat_angstrom,
                center_stderr_deg=fitted["errors"][1],
            ),
        }
        if args.fringes:
            with args.fringes.open(encoding="utf-8-sig", newline="") as handle:
                rows = list(csv.DictReader(handle))
            result["laue"] = laue_thickness(
                scan,
                [float(row["order"]) for row in rows],
                [float(row["approx_two_theta_deg"]) for row in rows],
                wavelength_angstrom=wavelength,
                search_half_width_deg=args.fringe_window,
            )
            result["fringes_sha256"] = hashlib.sha256(
                args.fringes.read_bytes()
            ).hexdigest()
        print(json.dumps(result, indent=2, allow_nan=False))
    except (KeyError, TypeError, ValueError, RuntimeError, OSError) as exc:
        parser.exit(2, f"Analysis failed: {exc}\n")


if __name__ == "__main__":
    main()

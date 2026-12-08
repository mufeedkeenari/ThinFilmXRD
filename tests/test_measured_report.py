"""Independent checks on the released measured cross-reflection report."""

import json
from pathlib import Path

import numpy as np
import pytest

REPORTS = Path(__file__).resolve().parents[1] / "reports"


def test_combined_measurement_preserves_previously_reported_004_result():
    combined = json.loads((REPORTS / "inas_002_004.json").read_text())
    legacy = json.loads((REPORTS / "inas_004.json").read_text())
    assert {key: combined[key] for key in legacy} == legacy


@pytest.mark.parametrize("side,count", [("low_angle", 6), ("high_angle", 4)])
def test_002_period_from_refined_angles_and_relative_indices(side, count):
    report = json.loads((REPORTS / "inas_002_004.json").read_text())
    check = report["cross_check_002"]
    assert check["scan_points"] == 1501
    fit = check[side]
    angles = np.array(fit["minima_two_theta_deg"])
    numbers = np.array(fit["relative_indices"])
    assert len(angles) == count and np.array_equal(numbers, np.arange(1, count + 1))
    q = 4 * np.pi * np.sin(np.deg2rad(angles / 2)) / report["wavelength_angstrom"]
    # After centering, the least-squares period is invariant to the unknown order offset.
    for shift in (0, 17):
        centered = numbers + shift - np.mean(numbers + shift)
        period = np.dot(centered, q) / np.dot(centered, centered)
        thickness_nm = 2 * np.pi / (10 * period)
        assert thickness_nm == pytest.approx(fit["coherent_thickness_nm"], rel=1e-10)
    for item in fit["window_sensitivity"]:
        assert (
            item["same_refined_minima"]
            and item["coherent_thickness_nm"] == fit["coherent_thickness_nm"]
        )

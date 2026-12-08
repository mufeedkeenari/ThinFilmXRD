"""Read paired numeric CSV and YAML files."""

import csv
from pathlib import Path

import numpy as np
import yaml

from src.core.models import XRDScan


def load_xrd_data(csv_path: str | Path, yaml_path: str | Path) -> XRDScan:
    """Read a header and exactly two numeric columns (2-theta, intensity)."""
    with open(yaml_path, encoding="utf-8") as handle:
        metadata = yaml.safe_load(handle)
    with open(csv_path, encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle), [])
        if len(header) != 2:
            raise ValueError(
                "Expected a two-column CSV with an angle and intensity header"
            )
        try:
            float(header[0])
        except ValueError:
            pass
        else:
            raise ValueError("Expected a header before the first measurement")
        data = np.loadtxt(handle, delimiter=",", ndmin=2)
    if data.shape[1] != 2 or not data.size:
        raise ValueError("Expected exactly two populated numeric columns")
    return XRDScan(data[:, 0], data[:, 1], metadata)

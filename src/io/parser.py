import numpy as np
import yaml
from pathlib import Path
from src.core.models import XRDScan


def load_xrd_data(csv_path: str | Path, yaml_path: str | Path) -> XRDScan:
    """
    Parses raw CSV and YAML files into a validated XRDScan object.

    Args:
        csv_path: Path to the 2-column CSV file (2theta, intensity).
        yaml_path: Path to the YAML metadata file.

    Returns:
        A validated XRDScan instance.
    """
    # 1. Load the experimental metadata
    with open(yaml_path, 'r', encoding='utf-8') as f:
        metadata = yaml.safe_load(f)

    # 2. Load the raw numeric data
    # delimiter=',' handles CSV format. skiprows=1 ignores the text header.
    data = np.loadtxt(csv_path, delimiter=',', skiprows=1)

    # 3. Slice the array into two separate 1D arrays
    two_theta = data[:, 0]
    intensity = data[:, 1]

    # 4. Inject the data into your strict data structure
    return XRDScan(
        two_theta=two_theta,
        intensity=intensity,
        metadata=metadata
    )
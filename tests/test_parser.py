import pytest
import yaml
from src.io.parser import load_xrd_data
from src.core.models import XRDScan


def test_load_xrd_data(tmp_path):
    """Tests that the parser correctly reads CSV and YAML files into an XRDScan object."""

    # --- 1. SETUP (Create controlled dummy data) ---
    csv_file = tmp_path / "dummy_data.csv"
    yaml_file = tmp_path / "dummy_meta.yaml"

    # Write a fake 3-row CSV file
    csv_file.write_text("2theta,intensity\n10.0,100\n10.1,150\n10.2,120")

    # Write a fake YAML file
    dummy_metadata = {"sample_id": "test_film", "substrate": "STO"}
    with open(yaml_file, "w") as f:
        yaml.dump(dummy_metadata, f)

    # --- 2. EXECUTION (Run your code) ---
    scan = load_xrd_data(csv_file, yaml_file)

    # --- 3. ASSERTION (Prove it worked) ---
    assert isinstance(scan, XRDScan)
    assert len(scan.two_theta) == 3
    assert scan.two_theta[0] == 10.0
    assert scan.intensity[1] == 150.0
    assert scan.metadata["sample_id"] == "test_film"
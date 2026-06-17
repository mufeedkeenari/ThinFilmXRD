# ThinFilmXRD 

**A Python-driven materials informatics pipeline for automated thin-film X-ray diffraction (XRD) characterization.**

ThinFilmXRD provides a robust, reproducible data structure and mathematical fitting engine to extract physical parameters (lattice constants, strain, and thickness via Laue fringes) from experimental XRD and XRR data. It is built to bridge the gap between raw instrument output and machine-learning-ready datasets.

## Features (v0.1)
* **Strict Data Ingestion:** Decouples raw instrument data (CSV) from experimental metadata (YAML) using validated Python dataclasses.
* **Pseudo-Voigt Peak Fitting:** Isolated single-peak fitting via `scipy.optimize` with bounded physics constraints for lattice and strain extraction.
* **Automated Testing:** Calibrated using `pytest` to ensure mathematical and structural reproducibility.

## Installation

Clone the repository and install the dependencies in a standard virtual environment:

```bash
git clone [https://github.com/mufeedkeenari/ThinFilmXRD.git](https://github.com/mufeedkeenari/ThinFilmXRD.git)
cd ThinFilmXRD
python -m venv .venv

# Activate the environment
# Windows:
.venv\Scripts\activate
# macOS/Linux:
source .venv/bin/activate

pip install -r requirements.txt # (or pip install numpy scipy pyyaml)
```

## Quick Start

A comprehensive visual demonstration is available in the `examples/demonstration.ipynb` notebook. For programmatic use:

```python
from src.io.parser import load_xrd_data
from src.analysis.fitting import fit_single_peak

# 1. Load the scan and metadata
scan = load_xrd_data("data.csv", "metadata.yaml")

# 2. Extract physics via constrained optimization
results = fit_single_peak(scan, guess_center=46.5, window=0.5)

print(f"Lattice Peak Center: {results['center']:.4f}°")
```

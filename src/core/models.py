"""Numeric scans and their experimental metadata."""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class XRDScan:
    """Intensity sampled at angles in degrees of 2-theta."""

    two_theta: np.ndarray
    intensity: np.ndarray
    metadata: dict = field(default_factory=dict)

    def __post_init__(self):
        self.two_theta = np.asarray(self.two_theta, dtype=float)
        self.intensity = np.asarray(self.intensity, dtype=float)
        if self.two_theta.ndim != 1 or self.two_theta.shape != self.intensity.shape:
            raise ValueError(
                "Angle and intensity must be matched one-dimensional arrays"
            )
        if not self.two_theta.size:
            raise ValueError("Cannot instantiate XRDScan with empty arrays")
        if (
            not np.isfinite(self.two_theta).all()
            or not np.isfinite(self.intensity).all()
        ):
            raise ValueError("Angle and intensity must be finite")
        if not isinstance(self.metadata, dict):
            raise ValueError("Metadata must be a YAML mapping")

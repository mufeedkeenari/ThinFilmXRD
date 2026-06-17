import numpy as np
from dataclasses import dataclass, field
from typing import Dict, Any


@dataclass
class XRDScan:
    """Core data structure representing a single XRD measurement."""
    two_theta: np.ndarray
    intensity: np.ndarray
    metadata: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        """Validate the data immediately upon instantiation."""
        if len(self.two_theta) != len(self.intensity):
            raise ValueError(
                f"Dimension mismatch: 2-theta has {len(self.two_theta)} points, "
                f"but intensity has {len(self.intensity)} points."
            )

        if len(self.two_theta) == 0:
            raise ValueError("Cannot instantiate XRDScan with empty arrays.")
import numpy as np
from scipy.optimize import curve_fit
from src.core.models import XRDScan


def pseudo_voigt(x, amplitude, center, sigma, fraction):
    """
    Calculates a pseudo-Voigt profile (linear combination of Gaussian and Lorentzian).
    fraction = 0 is pure Gaussian, fraction = 1 is pure Lorentzian.
    """
    # Gaussian component
    gaussian = (1 - fraction) * amplitude * np.exp(-((x - center) ** 2) / (2 * sigma ** 2))

    # Lorentzian component
    lorentzian = fraction * amplitude * (sigma ** 2 / ((x - center) ** 2 + sigma ** 2))

    return gaussian + lorentzian


def fit_single_peak(scan: XRDScan, guess_center: float, window: float = 0.5) -> dict:
    """
    Fits a pseudo-Voigt profile to an isolated XRD peak within a defined window.

    Args:
        scan: The validated XRDScan object.
        guess_center: The expected 2-theta position of the peak.
        window: The +/- degree range around the guess_center to isolate for fitting.

    Returns:
        A dictionary containing the optimized parameters and their standard errors.
    """
    # 1. Isolate the data (Masking)
    mask = (scan.two_theta >= guess_center - window) & (scan.two_theta <= guess_center + window)
    x_fit = scan.two_theta[mask]
    y_fit = scan.intensity[mask]

    # Defensive programming: ensure we have enough points to fit
    if len(x_fit) < 5:
        raise ValueError(f"Only {len(x_fit)} points found in window. Cannot fit peak.")

    # 2. Setup Initial Guesses (p0)
    guess_amp = np.max(y_fit)
    p0 = [guess_amp, guess_center, 0.05, 0.5]  # [Amp, Center, Sigma, Fraction]

    # 3. Setup Strict Bounds to prevent math divergence
    bounds = (
        [0, guess_center - window, 0.001, 0.0],  # Lower bounds
        [np.inf, guess_center + window, 1.0, 1.0]  # Upper bounds
    )

    # 4. Execute the mathematical fit
    popt, pcov = curve_fit(pseudo_voigt, x_fit, y_fit, p0=p0, bounds=bounds)

    # 5. Calculate standard errors from the covariance matrix
    perr = np.sqrt(np.diag(pcov))

    return {
        "amplitude": popt[0],
        "center": popt[1],
        "sigma": popt[2],
        "fraction": popt[3],
        "errors": perr.tolist()
    }
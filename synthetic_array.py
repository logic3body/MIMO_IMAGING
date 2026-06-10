"""
Multi-position synthetic virtual array: phase compensation, echo fusion, autofocus.
"""
import numpy as np
from typing import Tuple, List, Optional
from config import RadarConfig, MIMOArray, SimulationConfig
from imaging import range_compress_fft, azimuth_dfft


def estimate_target_position(echo: np.ndarray, cfg: RadarConfig,
                             arr: MIMOArray, sim: SimulationConfig,
                             radar_x: float) -> Tuple[float, float]:
    """
    Estimate dominant target position from a single radar position's echo.

    Steps:
    1. Range compression via FFT
    2. Azimuth DFFT beamforming
    3. Detect strongest peak in range-azimuth image
    4. Convert (range_bin, az_bin) to (x, y) coordinates

    Parameters:
        echo: dechirped IF signal, shape (Nt, n_virtual)
        cfg: radar config
        arr: MIMO array geometry
        sim: simulation config
        radar_x: x-coordinate of this radar position

    Returns:
        target_x, target_y: estimated target position in global coordinates
    """
    # Range compression
    range_profile, range_axis = range_compress_fft(echo, cfg, n_fft=sim.n_range_fft)

    # Azimuth beamforming
    image, az_axis = azimuth_dfft(range_profile, cfg, arr,
                                   n_az_bins=sim.n_azimuth_bins,
                                   az_range_deg=sim.azimuth_deg_range)

    # Only look at positive range
    range_mask = range_axis >= 0
    image_pos = image[range_mask, :]
    range_pos = range_axis[range_mask]

    # Find peak
    peak_idx = np.unravel_index(np.argmax(image_pos), image_pos.shape)
    peak_range = range_pos[peak_idx[0]]
    peak_az_deg = az_axis[peak_idx[1]]
    peak_az_rad = np.deg2rad(peak_az_deg)

    # Convert to global coordinates
    target_x = radar_x + peak_range * np.sin(peak_az_rad)
    target_y = peak_range * np.cos(peak_az_rad)

    return target_x, target_y

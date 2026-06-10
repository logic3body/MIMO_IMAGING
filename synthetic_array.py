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


def compute_phase_compensation(cfg: RadarConfig, positions: np.ndarray,
                                target_x: float, target_y: float) -> np.ndarray:
    """
    Compute phase compensation factors for each radar position.

    Compensates propagation phase difference relative to position 0,
    so all echoes are coherent for the target at (target_x, target_y).

    Parameters:
        cfg: radar config (for wavelength)
        positions: array of radar x-positions
        target_x, target_y: target position for compensation

    Returns:
        comp_factors: complex array of shape (n_positions,), compensation factors e^{-j*Delta_phi}
    """
    n_pos = len(positions)
    comp_factors = np.ones(n_pos, dtype=np.complex128)

    # Reference: position 0
    R0 = np.sqrt((target_x - positions[0])**2 + target_y**2)
    phi0 = 4 * np.pi * R0 / cfg.lam

    for i in range(1, n_pos):
        Ri = np.sqrt((target_x - positions[i])**2 + target_y**2)
        phi_i = 4 * np.pi * Ri / cfg.lam
        delta_phi = phi_i - phi0
        comp_factors[i] = np.exp(-1j * delta_phi)

    return comp_factors


def fuse_echoes(echo_list: List[np.ndarray], comp_factors: np.ndarray,
                arr: MIMOArray, positions: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Phase-compensate and concatenate echoes from all positions.

    Parameters:
        echo_list: list of echo matrices, each shape (Nt, n_virtual)
        comp_factors: phase compensation factors, shape (n_positions,)
        arr: MIMO array geometry
        positions: radar x-positions

    Returns:
        fused_echo: concatenated echo, shape (Nt, n_positions * n_virtual)
        fused_virtual_pos: virtual array element positions, shape (n_positions * n_virtual,)
    """
    compensated = []
    for i, echo in enumerate(echo_list):
        compensated.append(echo * comp_factors[i])

    fused_echo = np.concatenate(compensated, axis=1)

    # Build fused virtual positions
    fused_virtual_pos = np.concatenate([arr.virtual_pos + pos_x for pos_x in positions])

    return fused_echo, fused_virtual_pos


def pga_autofocus(fused_echo: np.ndarray, cfg: RadarConfig,
                  fused_virtual_pos: np.ndarray,
                  n_fft: int = 2048, max_iter: int = 20,
                  convergence_thresh: float = 1e-3) -> Tuple[np.ndarray, List[float]]:
    """
    Phase Gradient Autofocus (PGA) for residual phase error correction.

    Iteratively estimates and corrects phase errors across virtual channels
    by analyzing the azimuth response at each range cell.

    Parameters:
        fused_echo: fused echo, shape (Nt, n_virtual)
        cfg: radar config
        fused_virtual_pos: virtual element positions
        n_fft: range FFT size
        max_iter: maximum iterations
        convergence_thresh: convergence threshold (rad)

    Returns:
        corrected_echo: phase-corrected fused echo
        convergence_history: list of phase correction magnitude changes per iteration
    """
    n_virt = fused_echo.shape[1]
    corrected_echo = fused_echo.copy()
    convergence_history = []

    # Total accumulated phase correction
    total_phase_correction = np.zeros(n_virt)

    for iteration in range(max_iter):
        # Range compression
        range_profile, range_axis = range_compress_fft(corrected_echo, cfg, n_fft=n_fft)

        # Find range cells with significant energy
        range_power = np.sum(np.abs(range_profile)**2, axis=1)
        threshold = np.max(range_power) * 0.1  # -10 dB
        significant_bins = np.where(range_power > threshold)[0]

        if len(significant_bins) == 0:
            break

        # Estimate phase gradient from azimuth response
        phase_gradient = np.zeros(n_virt)

        for r_idx in significant_bins:
            # Azimuth response via DFFT
            snapshot = range_profile[r_idx, :]
            # Simple DFFT across virtual channels
            az_response = np.fft.fft(snapshot, n=n_virt * 4)
            az_power = np.abs(az_response)**2

            # Find peak and shift to center
            peak_idx = np.argmax(az_power)
            # Circular shift to center
            shift = len(az_response) // 2 - peak_idx
            az_response_shifted = np.roll(az_response, shift)

            # Window around peak
            window_half = n_virt
            center = len(az_response) // 2
            start = max(0, center - window_half)
            end = min(len(az_response), center + window_half)
            windowed = az_response_shifted[start:end]

            # IFFT back to get phase across channels
            channel_signal = np.fft.ifft(windowed, n=n_virt * 4)[:n_virt]

            # Phase gradient: angle of conjugate product between adjacent channels
            for ch in range(n_virt - 1):
                phase_gradient[ch] += np.angle(channel_signal[ch+1] * np.conj(channel_signal[ch]))

        # Normalize
        phase_gradient /= len(significant_bins)

        # Integrate to get phase correction
        new_correction = np.cumsum(phase_gradient)

        # Check convergence
        change = np.max(np.abs(new_correction - total_phase_correction))
        convergence_history.append(change)

        if change < convergence_thresh:
            break

        total_phase_correction = new_correction

        # Apply correction
        correction_factors = np.exp(-1j * total_phase_correction)
        corrected_echo = fused_echo * correction_factors[np.newaxis, :]

    return corrected_echo, convergence_history

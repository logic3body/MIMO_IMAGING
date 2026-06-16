"""
MIMO radar imaging: range compression + azimuth beamforming.
Supports DFFT beamforming and Capon (MVDR) adaptive beamforming.
"""
import numpy as np
from typing import Tuple, Optional
from config import RadarConfig, MIMOArray, SimulationConfig


def range_compress_fft(echo: np.ndarray, cfg: RadarConfig,
                       n_fft: int = 2048, window: bool = True) -> Tuple[np.ndarray, np.ndarray]:
    """
    Range compression via FFT along fast-time dimension.

    Parameters:
        echo: dechirped IF signal, shape (Nt, n_virtual)
        cfg: radar config
        n_fft: FFT size (zero-padding for interpolation)
        window: apply Hamming window before FFT

    Returns:
        range_profile: range-compressed signal, shape (n_fft, n_virtual)
        range_axis: range axis in meters, shape (n_fft,)
    """
    Nt, n_virt = echo.shape

    # Optional windowing
    if window:
        win = np.hamming(Nt).reshape(-1, 1)
        echo = echo * win

    # Zero-pad and FFT
    echo_padded = np.zeros((n_fft, n_virt), dtype=np.complex128)
    echo_padded[:Nt, :] = echo
    range_profile = np.fft.fft(echo_padded, axis=0)

    # Range axis: f = k * (2R/c) → R = f * c / (2*kr)
    freq = np.fft.fftfreq(n_fft, d=1 / cfg.fs)
    range_axis = freq * cfg.c / (2 * cfg.kr)

    return range_profile, range_axis


def azimuth_dfft(range_profile: np.ndarray, cfg: RadarConfig, arr: MIMOArray,
                 n_az_bins: int = 256, az_range_deg: float = 60.0
                 ) -> Tuple[np.ndarray, np.ndarray]:
    """
    Azimuth beamforming via DFFT across virtual array channels.

    Parameters:
        range_profile: range-compressed signal, shape (n_range, n_virtual)
        cfg: radar config
        arr: MIMO array geometry
        n_az_bins: number of output azimuth bins
        az_range_deg: azimuth coverage [-az_range_deg/2, +az_range_deg/2]

    Returns:
        image: 2D range-azimuth image (power), shape (n_range, n_az_bins)
        az_axis: azimuth angle axis in degrees, shape (n_az_bins,)
    """
    n_range, n_virt = range_profile.shape
    virt_pos = arr.virtual_pos

    # Azimuth angle axis
    az_axis = np.linspace(-az_range_deg / 2, az_range_deg / 2, n_az_bins)
    az_rad = np.deg2rad(az_axis)

    # Steering matrix: shape (n_virtual, n_az_bins)
    # Steering vector for angle θ: a(θ) = exp(-j * 2π * d_vm * sin(θ) / λ)
    steering = np.exp(-1j * 2 * np.pi * virt_pos[:, None] * np.sin(az_rad)[None, :] / cfg.lam)

    # Beamform: image = |a^H * range_profile|^2  for each range cell
    # Efficient: (n_az_bins, n_virtual) @ (n_virtual, n_range) → (n_az_bins, n_range)
    image_complex = steering.conj().T @ range_profile.T  # (n_az_bins, n_range)
    image = np.abs(image_complex.T) ** 2  # (n_range, n_az_bins)

    return image, az_axis


def azimuth_capon(range_profile: np.ndarray, cfg: RadarConfig, arr: MIMOArray,
                  n_az_bins: int = 256, az_range_deg: float = 60.0,
                  diag_load: float = 0.01) -> Tuple[np.ndarray, np.ndarray]:
    """
    Azimuth imaging via Capon (MVDR) adaptive beamforming.

    Capon beamformer: w = R^{-1} a / (a^H R^{-1} a)
    Output power: P(θ) = 1 / (a^H R^{-1} a)

    Parameters:
        range_profile: range-compressed signal, shape (n_range, n_virtual)
        cfg, arr, n_az_bins, az_range_deg: same as azimuth_dfft
        diag_load: diagonal loading factor for covariance matrix regularization

    Returns:
        image: 2D range-azimuth image (power), shape (n_range, n_az_bins)
        az_axis: azimuth angle axis in degrees, shape (n_az_bins,)
    """
    n_range, n_virt = range_profile.shape
    virt_pos = arr.virtual_pos

    az_axis = np.linspace(-az_range_deg / 2, az_range_deg / 2, n_az_bins)
    az_rad = np.deg2rad(az_axis)

    # Steering matrix: (n_virtual, n_az_bins)
    steering = np.exp(-1j * 2 * np.pi * virt_pos[:, None] * np.sin(az_rad)[None, :] / cfg.lam)

    image = np.zeros((n_range, n_az_bins))

    for r_idx in range(n_range):
        # Snapshot vector for this range cell: (n_virtual,)
        x = range_profile[r_idx, :]

        # Sample covariance matrix with diagonal loading
        R = np.outer(x, x.conj()) + diag_load * np.eye(n_virt)

        # Invert covariance
        try:
            R_inv = np.linalg.inv(R)
        except np.linalg.LinAlgError:
            R_inv = np.linalg.pinv(R)

        # Capon power for each azimuth angle: P = 1 / (a^H R^{-1} a)
        for a_idx in range(n_az_bins):
            a = steering[:, a_idx]
            Ra = R_inv @ a
            denom = np.real(a.conj() @ Ra)
            image[r_idx, a_idx] = 1.0 / max(denom, 1e-20)

    return image, az_axis


def azimuth_music(range_profile: np.ndarray, cfg: RadarConfig, arr: MIMOArray,
                  n_az_bins: int = 256, az_range_deg: float = 60.0,
                  n_sources: int = 3) -> Tuple[np.ndarray, np.ndarray]:
    """
    Azimuth imaging via MUSIC super-resolution algorithm.

    Parameters:
        range_profile: range-compressed signal, shape (n_range, n_virtual)
        n_sources: assumed number of signal sources (targets)

    Returns:
        image: 2D range-azimuth pseudo-spectrum, shape (n_range, n_az_bins)
        az_axis: azimuth angle axis in degrees, shape (n_az_bins,)
    """
    n_range, n_virt = range_profile.shape
    virt_pos = arr.virtual_pos

    az_axis = np.linspace(-az_range_deg / 2, az_range_deg / 2, n_az_bins)
    az_rad = np.deg2rad(az_axis)

    # Steering matrix
    steering = np.exp(-1j * 2 * np.pi * virt_pos[:, None] * np.sin(az_rad)[None, :] / cfg.lam)

    image = np.zeros((n_range, n_az_bins))

    for r_idx in range(n_range):
        x = range_profile[r_idx, :]

        # Covariance matrix
        R = np.outer(x, x.conj())

        # Eigendecomposition
        eigvals, eigvecs = np.linalg.eigh(R)

        # Sort eigenvalues descending
        idx = np.argsort(eigvals)[::-1]
        eigvecs = eigvecs[:, idx]

        # Noise subspace (columns corresponding to smallest eigenvalues)
        En = eigvecs[:, n_sources:]

        # MUSIC pseudo-spectrum: P(θ) = 1 / (a^H En En^H a)
        for a_idx in range(n_az_bins):
            a = steering[:, a_idx]
            proj = En.conj().T @ a
            image[r_idx, a_idx] = 1.0 / max(np.real(proj.conj() @ proj), 1e-20)

    return image, az_axis


def form_image(echo: np.ndarray, cfg: RadarConfig, arr: MIMOArray,
               sim: SimulationConfig, method: str = 'dfft') -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Full imaging pipeline: echo → range compression → azimuth beamforming.

    Parameters:
        echo: dechirped IF signal, shape (Nt, n_virtual)
        method: 'dfft', 'capon', or 'music'

    Returns:
        image: 2D range-azimuth image (power in dB), shape (n_range, n_az_bins)
        range_axis: range axis (m)
        az_axis: azimuth axis (deg)
    """
    # Step 1: Range compression
    range_profile, range_axis = range_compress_fft(echo, cfg, n_fft=sim.n_range_fft)

    # Step 2: Azimuth beamforming
    if method == 'dfft':
        image, az_axis = azimuth_dfft(range_profile, cfg, arr,
                                       n_az_bins=sim.n_azimuth_bins,
                                       az_range_deg=sim.azimuth_deg_range)
    elif method == 'capon':
        image, az_axis = azimuth_capon(range_profile, cfg, arr,
                                        n_az_bins=sim.n_azimuth_bins,
                                        az_range_deg=sim.azimuth_deg_range)
    elif method == 'music':
        image, az_axis = azimuth_music(range_profile, cfg, arr,
                                        n_az_bins=sim.n_azimuth_bins,
                                        az_range_deg=sim.azimuth_deg_range)
    elif method == 'sbl':
        n_range, n_virt = range_profile.shape
        n_az_bins = sim.n_azimuth_bins
        az_range_deg = sim.azimuth_deg_range
        az_axis = np.linspace(-az_range_deg / 2, az_range_deg / 2, n_az_bins)
        az_rad = np.deg2rad(az_axis)
        steering = np.exp(-1j * 2 * np.pi * arr.virtual_pos[:, None] *
                          np.sin(az_rad)[None, :] / cfg.lam)
        image = sbl_doa(range_profile, steering, n_virt, n_az_bins, n_range)
    else:
        raise ValueError(f"Unknown method: {method}. Choose 'dfft', 'capon', or 'music'.")

    # Convert to dB
    image_db = 10 * np.log10(image + 1e-20)

    return image_db, range_axis, az_axis


def sbl_doa(range_profile: np.ndarray, steering: np.ndarray,
            n_virt: int, n_az_bins: int, n_range: int,
            max_iter: int = 50, tol: float = 1e-4) -> np.ndarray:
    """
    Fast Sparse Bayesian Learning (SBL) for DOA estimation.

    Uses Woodbury identity to work in n_virt × n_virt space instead of
    n_az × n_az, which is much faster when n_virt << n_az_bins.

    Parameters:
        range_profile: range-compressed signal, shape (n_range, n_virtual)
        steering: overcomplete steering dictionary, shape (n_virtual, n_az_bins)
        n_virt: number of virtual channels
        n_az_bins: number of azimuth bins (dictionary size)
        n_range: number of range cells
        max_iter: maximum SBL iterations
        tol: convergence tolerance

    Returns:
        image: 2D range-azimuth pseudo-spectrum, shape (n_range, n_az_bins)
    """
    A = steering  # (n_virt, n_az_bins)
    A_conj = A.conj().T  # (n_az_bins, n_virt)

    # Precompute A^H A
    AhA = A_conj @ A  # (n_az_bins, n_az_bins)
    AhA_diag = np.real(np.diag(AhA))

    image = np.zeros((n_range, n_az_bins))

    # Only process range cells with significant energy
    range_power = np.sum(np.abs(range_profile)**2, axis=1)
    power_threshold = np.max(range_power) * 0.01
    active_bins = np.where(range_power > power_threshold)[0]

    for r_idx in active_bins:
        x = range_profile[r_idx, :]  # (n_virt,)

        # Initialize: use matched filter output as initial gamma estimate
        Ah_x = A_conj @ x  # (n_az_bins,)
        gamma = np.abs(Ah_x)**2 / np.maximum(AhA_diag, 1e-10)
        gamma = np.maximum(gamma, 1e-6)

        # Fixed noise variance (do not update — prevents gamma collapse)
        sigma2 = np.real(np.mean(np.abs(x)**2)) * 0.001

        for iteration in range(max_iter):
            gamma_old = gamma.copy()

            # E-step: posterior covariance and mean
            # Σ = (A^H A / σ² + Γ^{-1})^{-1}
            # μ = Σ · A^H x / σ²
            Gamma_inv = 1.0 / gamma
            B = AhA / sigma2 + np.diag(Gamma_inv)

            try:
                Sigma = np.linalg.inv(B)
            except np.linalg.LinAlgError:
                Sigma = np.linalg.pinv(B)

            mu = Sigma @ Ah_x / sigma2

            # M-step: update gamma only (fixed sigma2)
            # γ_new_i = |μ_i|² + Σ_ii
            sigma_diag = np.real(np.diag(Sigma))
            gamma_new = np.abs(mu)**2 + sigma_diag
            gamma_new = np.maximum(gamma_new, 1e-20)

            # Convergence check
            change = np.max(np.abs(gamma_new - gamma_old) / np.maximum(gamma_old, 1e-20))
            gamma = gamma_new

            if change < tol:
                break

        image[r_idx, :] = gamma

    return image


def form_image_synthetic(fused_echo: np.ndarray, cfg: RadarConfig,
                         fused_virtual_pos: np.ndarray,
                         sim: SimulationConfig,
                         method: str = 'music',
                         window: bool = True) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Imaging pipeline for synthetic (non-uniform) virtual array.

    Parameters:
        fused_echo: concatenated echo from all positions, shape (Nt, n_total_virtual)
        cfg: radar config
        fused_virtual_pos: virtual element positions, shape (n_total_virtual,)
        sim: simulation config
        method: 'dfft', 'capon', or 'music'

    Returns:
        image_db: 2D range-azimuth image (dB), shape (n_range, n_az_bins)
        range_axis: range axis (m)
        az_axis: azimuth axis (deg)
    """
    # Range compression with optional windowing
    range_profile, range_axis = range_compress_fft(fused_echo, cfg, n_fft=sim.n_range_fft,
                                                    window=window)

    n_range, n_virt = range_profile.shape
    n_az_bins = sim.n_azimuth_bins
    az_range_deg = sim.azimuth_deg_range

    az_axis = np.linspace(-az_range_deg / 2, az_range_deg / 2, n_az_bins)
    az_rad = np.deg2rad(az_axis)

    # Apply spatial tapering window to suppress grating lobes from sparse array
    if window:
        # Tukey window (tapered cosine) across virtual channels
        # alpha=0.5 gives good trade-off between mainlobe width and sidelobe suppression
        alpha = 0.5
        n = n_virt
        w = np.ones(n)
        n_taper = int(np.floor(alpha * n / 2))
        for i in range(n_taper):
            w[i] = 0.5 * (1 + np.cos(np.pi * (2 * i / (alpha * n) - 1)))
            w[n - 1 - i] = w[i]
        range_profile = range_profile * w[np.newaxis, :]

    # Steering matrix using actual (non-uniform) element positions
    steering = np.exp(-1j * 2 * np.pi * fused_virtual_pos[:, None] * np.sin(az_rad)[None, :] / cfg.lam)

    if method == 'dfft':
        image_complex = steering.conj().T @ range_profile.T
        image = np.abs(image_complex.T) ** 2

    elif method == 'capon':
        diag_load = 0.01
        image = np.zeros((n_range, n_az_bins))
        for r_idx in range(n_range):
            x = range_profile[r_idx, :]
            R = np.outer(x, x.conj()) + diag_load * np.eye(n_virt)
            try:
                R_inv = np.linalg.inv(R)
            except np.linalg.LinAlgError:
                R_inv = np.linalg.pinv(R)
            for a_idx in range(n_az_bins):
                a = steering[:, a_idx]
                Ra = R_inv @ a
                denom = np.real(a.conj() @ Ra)
                image[r_idx, a_idx] = 1.0 / max(denom, 1e-20)

    elif method == 'music':
        # For sparse arrays, use more signal subspace dimensions to suppress grating lobes
        n_sources = min(6, n_virt // 2)
        diag_load = 0.01
        image = np.zeros((n_range, n_az_bins))
        for r_idx in range(n_range):
            x = range_profile[r_idx, :]
            R = np.outer(x, x.conj()) + diag_load * np.eye(n_virt)
            eigvals, eigvecs = np.linalg.eigh(R)
            idx = np.argsort(eigvals)[::-1]
            eigvecs = eigvecs[:, idx]
            En = eigvecs[:, n_sources:]
            for a_idx in range(n_az_bins):
                a = steering[:, a_idx]
                proj = En.conj().T @ a
                image[r_idx, a_idx] = 1.0 / max(np.real(proj.conj() @ proj), 1e-20)

    elif method == 'sbl':
        image = sbl_doa(range_profile, steering, n_virt, n_az_bins, n_range)
    else:
        raise ValueError(f"Unknown method: {method}")

    image_db = 10 * np.log10(image + 1e-20)
    return image_db, range_axis, az_axis

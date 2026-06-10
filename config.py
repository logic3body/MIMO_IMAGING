"""
MIMO Radar Configuration
Parameters derived from RadarEcho project (77 GHz FMCW MIMO, 2T4R)
"""
import numpy as np
from dataclasses import dataclass, field
from typing import List


@dataclass
class RadarConfig:
    """77 GHz FMCW MIMO radar system parameters."""
    # --- Waveform ---
    f0: float = 77e9               # Carrier frequency (Hz)
    kr: float = 30e12              # Chirp slope (Hz/s)
    fs: float = 20e6               # IF sampling rate (Hz)
    Nt: int = 512                  # Fast-time samples per chirp
    pw: float = 512 / 20e6         # Chirp duration (s) = Nt / fs = 25.6 us
    bw: float = 30e12 * 512 / 20e6 # Bandwidth (Hz) ≈ 768 MHz
    c: float = 3e8                 # Speed of light (m/s)
    prf: float = 20.0              # Per-TX pulse repetition frequency (Hz)

    # --- Derived ---
    @property
    def lam(self) -> float:
        """Wavelength (m)."""
        return self.c / self.f0

    @property
    def prt(self) -> float:
        """Pulse repetition time (s)."""
        return 1.0 / self.prf

    @property
    def range_res(self) -> float:
        """Range resolution (m)."""
        return self.c / (2 * self.bw)

    @property
    def max_range(self) -> float:
        """Maximum unambiguous range (m) from IF bandwidth."""
        return self.fs * self.c / (2 * self.kr)

    @property
    def range_axis(self) -> np.ndarray:
        """Default range axis (m) from 0 to max_range."""
        N_fft = self.Nt * 4  # 4x zero-padding for interpolation
        freq = np.fft.fftfreq(N_fft, d=1 / self.fs)
        return freq * self.c / (2 * self.kr)


@dataclass
class MIMOArray:
    """2T4R MIMO antenna array geometry (linear array along x-axis)."""
    tx_pos: np.ndarray = field(default_factory=lambda: np.array([0.0081, 0.0119]))  # TX x-positions (m)
    rx_pos: np.ndarray = field(default_factory=lambda: np.array([-0.0029, -9.55e-4,
                                                                  9.55e-4, 0.0029]))  # RX x-positions (m)

    def __post_init__(self):
        self.n_tx = len(self.tx_pos)
        self.n_rx = len(self.rx_pos)
        self.n_virtual = self.n_tx * self.n_rx
        # Virtual array positions: x_vm = x_tx[m] + x_rx[n]
        self.virtual_pos = (self.tx_pos[:, None] + self.rx_pos[None, :]).ravel()
        # Sort for consistent ordering
        self.virtual_pos = np.sort(self.virtual_pos)


@dataclass
class SimulationConfig:
    """Multi-position simulation parameters."""
    n_positions: int = 10              # Number of radar positions
    position_spacing: float = 0.1     # Spacing between positions (m), 10 cm
    position_start: float = 0.0       # Starting x-position (m)
    # Direction of movement: 'x' (parallel to array axis)
    movement_axis: str = 'x'

    @property
    def positions(self) -> np.ndarray:
        """Array of radar x-positions."""
        return self.position_start + np.arange(self.n_positions) * self.position_spacing

    # Signal model
    snr_db: float = 30.0              # Signal-to-noise ratio (dB)

    # Imaging grid
    n_range_fft: int = 2048           # FFT size for range compression
    n_azimuth_bins: int = 256         # Number of azimuth angle bins
    azimuth_deg_range: float = 60.0   # Azimuth coverage: [-30, +30] degrees

    # Output
    output_dir: str = 'results'
    save_format: str = 'npz'          # 'npz' or 'mat'


if __name__ == '__main__':
    cfg = RadarConfig()
    arr = MIMOArray()
    sim = SimulationConfig()
    print(f"Radar: f0={cfg.f0/1e9:.1f} GHz, BW={cfg.bw/1e6:.1f} MHz")
    print(f"Range resolution: {cfg.range_res:.4f} m")
    print(f"Max range: {cfg.max_range:.1f} m")
    print(f"Wavelength: {cfg.lam*1e3:.2f} mm")
    print(f"Virtual array: {arr.n_virtual} elements, aperture={np.ptp(arr.virtual_pos)*1e3:.2f} mm")
    print(f"Positions: {sim.positions}")

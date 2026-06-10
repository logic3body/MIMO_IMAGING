"""
FMCW MIMO radar echo simulator.
Simulates dechirp-on-receive signals for a stationary radar observing stationary targets.
"""
import numpy as np
from config import RadarConfig, MIMOArray
from scene import TargetScene


def simulate_echo(cfg: RadarConfig, arr: MIMOArray, scene: TargetScene,
                  radar_x: float, add_noise: bool = True,
                  snr_db: float = 30.0) -> np.ndarray:
    """
    Simulate one CPI of dechirped IF signals for a single radar position.

    Parameters:
        cfg: Radar parameters
        arr: MIMO array geometry
        scene: Target scene
        radar_x: x-coordinate of radar position (m)
        add_noise: whether to add thermal noise
        snr_db: signal-to-noise ratio in dB

    Returns:
        echo: dechirped IF signal matrix, shape (Nt, n_virtual)
              fast-time samples × virtual channels
    """
    Nt = cfg.Nt
    n_virt = arr.n_virtual
    echo = np.zeros((Nt, n_virt), dtype=np.complex128)

    # Fast-time axis (sample index → time)
    t = np.arange(Nt) / cfg.fs  # (Nt,)

    # Compute range and angle to each target from this radar position
    ranges, angles = scene.get_range_and_angle(radar_x)

    # Build virtual array positions (sorted)
    virt_pos = arr.virtual_pos  # (n_virtual,)

    # Generate echo for each target
    for i in range(scene.n_targets):
        R_i = ranges[i]
        theta_i = angles[i]
        sigma_i = scene.targets[i].rcs

        # --- Dechirped signal components ---
        # Physical dechirp: s_rx * conj(s_tx) produces exp(-j*2π*f_beat*t)
        # We conjugate the result so range peaks appear at positive FFT bins:
        #   exp(+j * 2π * f_beat * t) → positive frequency bin → correct range axis
        # 1. Beat frequency term: exp(+j * 2π * f_beat * t)
        #    f_beat = 2 * kr * R / c
        f_beat = 2 * cfg.kr * R_i / cfg.c
        beat_phase = 2 * np.pi * f_beat * t  # (Nt,)

        # 2. Residual video phase (RVP): exp(+j * 4π * f0 * R / c)
        rvp_phase = 4 * np.pi * cfg.f0 * R_i / cfg.c

        # 3. Spatial phase per virtual channel: exp(-j * 2π * d_vm * sin(θ) / λ)
        spatial_phase = -2 * np.pi * virt_pos * np.sin(theta_i) / cfg.lam  # (n_virtual,)

        # Combined signal: outer product of fast-time and spatial phases
        fast_time_signal = np.exp(1j * (beat_phase + rvp_phase))  # (Nt,)
        spatial_signal = np.exp(1j * spatial_phase)                # (n_virtual,)
        echo += sigma_i * np.outer(fast_time_signal, spatial_signal)

    # Add noise
    if add_noise:
        noise_power = 10 ** (-snr_db / 10)
        noise = np.sqrt(noise_power / 2) * (
            np.random.randn(Nt, n_virt) + 1j * np.random.randn(Nt, n_virt)
        )
        echo += noise

    return echo


def simulate_all_positions(cfg: RadarConfig, arr: MIMOArray, scene: TargetScene,
                           positions: np.ndarray, add_noise: bool = True,
                           snr_db: float = 30.0) -> list:
    """
    Simulate echoes for all radar positions.

    Returns:
        echo_list: list of echo matrices, one per position
    """
    echo_list = []
    for i, pos_x in enumerate(positions):
        echo = simulate_echo(cfg, arr, scene, pos_x, add_noise, snr_db)
        echo_list.append(echo)
        print(f"  Position {i+1}/{len(positions)}: x={pos_x:.3f} m — echo shape {echo.shape}")
    return echo_list


if __name__ == '__main__':
    from config import SimulationConfig

    cfg = RadarConfig()
    arr = MIMOArray()
    sim = SimulationConfig()
    scene = TargetScene()
    scene.add_target(0.0, 5.0, 1.0, 'test')

    print(f"Simulating echo at x=0.0 m...")
    echo = simulate_echo(cfg, arr, scene, radar_x=0.0, snr_db=30.0)
    print(f"Echo shape: {echo.shape}")
    print(f"Echo power: {np.mean(np.abs(echo)**2):.6f}")

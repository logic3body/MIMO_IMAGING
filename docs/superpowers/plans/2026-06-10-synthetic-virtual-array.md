# Multi-Position Synthetic Virtual Array Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Implement multi-position coherent fusion to synthesize an 80-element virtual array from 10 radar positions, enabling high-resolution DOA estimation and 2D imaging with PGA autofocus.

**Architecture:** Echo-domain coherent fusion — phase-compensate and concatenate raw echoes from all positions before range compression and beamforming. PGA autofocus iteratively refines residual phase errors.

**Tech Stack:** Python 3.10+, numpy, matplotlib (existing dependencies, no new packages)

---

## File Structure

| File | Action | Purpose |
|------|--------|---------|
| `synthetic_array.py` | Create | Core: phase compensation, echo fusion, PGA autofocus, synthetic DOA/imaging |
| `visualize_synthetic.py` | Create | Visualization: DOA comparison, image comparison, autofocus convergence |
| `run_synthetic.py` | Create | Entry script: run simulation and compare with per-position results |
| `imaging.py` | Modify | Add `form_image_synthetic()` for non-uniform virtual arrays |

---

### Task 1: Phase Compensation and Echo Fusion

**Files:**
- Create: `synthetic_array.py`

- [ ] **Step 1: Create `synthetic_array.py` with `estimate_target_position()` function**

This function runs DFFT imaging on position 0's echo and detects the strongest target peak to estimate (x, y) coordinates.

```python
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
```

- [ ] **Step 2: Run verification**

```bash
cd /home/tim/MIMO_Position_Imaging
python -c "
from synthetic_array import estimate_target_position
from config import RadarConfig, MIMOArray, SimulationConfig
from scene import create_default_scene
from echo_simulator import simulate_echo

cfg = RadarConfig()
arr = MIMOArray()
sim = SimulationConfig()
scene = create_default_scene()
echo = simulate_echo(cfg, arr, scene, radar_x=0.0, snr_db=30.0)
tx, ty = estimate_target_position(echo, cfg, arr, sim, radar_x=0.0)
print(f'Estimated target: x={tx:.3f}, y={ty:.3f}')
print(f'True T1: x=0.000, y=3.000')
print(f'Error: dx={abs(tx-0.0):.3f}, dy={abs(ty-3.0):.3f}')
"
```

Expected: target estimate close to T1 at (0.0, 3.0), error < 0.3 m.

- [ ] **Step 3: Commit**

```bash
git add synthetic_array.py
git commit -m "feat: add target position estimation from single-position echo"
```

---

### Task 2: Phase Compensation and Echo Fusion

**Files:**
- Modify: `synthetic_array.py`

- [ ] **Step 1: Add `compute_phase_compensation()` and `fuse_echoes()` functions**

Append to `synthetic_array.py`:

```python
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
```

- [ ] **Step 2: Run verification**

```bash
cd /home/tim/MIMO_Position_Imaging
python -c "
import numpy as np
from synthetic_array import estimate_target_position, compute_phase_compensation, fuse_echoes
from config import RadarConfig, MIMOArray, SimulationConfig
from scene import create_default_scene
from echo_simulator import simulate_echo

cfg = RadarConfig()
arr = MIMOArray()
sim = SimulationConfig()
scene = create_default_scene()
positions = sim.positions

# Simulate echoes for all positions
echo_list = [simulate_echo(cfg, arr, scene, pos, snr_db=30.0) for pos in positions]

# Estimate target from position 0
tx, ty = estimate_target_position(echo_list[0], cfg, arr, sim, radar_x=positions[0])
print(f'Estimated target: ({tx:.3f}, {ty:.3f})')

# Compute compensation and fuse
comp = compute_phase_compensation(cfg, positions, tx, ty)
fused_echo, fused_pos = fuse_echoes(echo_list, comp, arr, positions)
print(f'Fused echo shape: {fused_echo.shape}')
print(f'Fused virtual positions: {len(fused_pos)} elements')
print(f'Array aperture: {np.ptp(fused_pos)*100:.1f} cm')
"
```

Expected: fused echo shape (512, 80), array aperture ~100 cm (10 positions × 10 cm).

- [ ] **Step 3: Commit**

```bash
git add synthetic_array.py
git commit -m "feat: add phase compensation and echo fusion for synthetic array"
```

---

### Task 3: Synthetic DOA Estimation

**Files:**
- Create: `imaging.py` (add `form_image_synthetic()`)

- [ ] **Step 1: Add `form_image_synthetic()` to `imaging.py`**

Append to `imaging.py`:

```python
def form_image_synthetic(fused_echo: np.ndarray, cfg: RadarConfig,
                         fused_virtual_pos: np.ndarray,
                         sim: SimulationConfig,
                         method: str = 'music') -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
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
    # Range compression (same as standard)
    range_profile, range_axis = range_compress_fft(fused_echo, cfg, n_fft=sim.n_range_fft)

    n_range, n_virt = range_profile.shape
    n_az_bins = sim.n_azimuth_bins
    az_range_deg = sim.azimuth_deg_range

    az_axis = np.linspace(-az_range_deg / 2, az_range_deg / 2, n_az_bins)
    az_rad = np.deg2rad(az_axis)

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
        n_sources = 3
        image = np.zeros((n_range, n_az_bins))
        for r_idx in range(n_range):
            x = range_profile[r_idx, :]
            R = np.outer(x, x.conj())
            eigvals, eigvecs = np.linalg.eigh(R)
            idx = np.argsort(eigvals)[::-1]
            eigvecs = eigvecs[:, idx]
            En = eigvecs[:, n_sources:]
            for a_idx in range(n_az_bins):
                a = steering[:, a_idx]
                proj = En.conj().T @ a
                image[r_idx, a_idx] = 1.0 / max(np.real(proj.conj() @ proj), 1e-20)
    else:
        raise ValueError(f"Unknown method: {method}")

    image_db = 10 * np.log10(image + 1e-20)
    return image_db, range_axis, az_axis
```

- [ ] **Step 2: Run verification**

```bash
cd /home/tim/MIMO_Position_Imaging
python -c "
from synthetic_array import estimate_target_position, compute_phase_compensation, fuse_echoes
from imaging import form_image_synthetic
from config import RadarConfig, MIMOArray, SimulationConfig
from scene import create_default_scene
from echo_simulator import simulate_echo

cfg = RadarConfig()
arr = MIMOArray()
sim = SimulationConfig()
scene = create_default_scene()
positions = sim.positions

echo_list = [simulate_echo(cfg, arr, scene, pos, snr_db=30.0) for pos in positions]
tx, ty = estimate_target_position(echo_list[0], cfg, arr, sim, radar_x=positions[0])
comp = compute_phase_compensation(cfg, positions, tx, ty)
fused_echo, fused_pos = fuse_echoes(echo_list, comp, arr, positions)

image_db, range_axis, az_axis = form_image_synthetic(fused_echo, cfg, fused_pos, sim, method='music')
print(f'Image shape: {image_db.shape}')
print(f'Peak power: {image_db.max():.1f} dB')
"
```

Expected: image shape (2048, 256), peak around T1 range/angle.

- [ ] **Step 3: Commit**

```bash
git add imaging.py
git commit -m "feat: add form_image_synthetic for non-uniform virtual arrays"
```

---

### Task 4: PGA Autofocus

**Files:**
- Modify: `synthetic_array.py`

- [ ] **Step 1: Add `pga_autofocus()` function**

Append to `synthetic_array.py`:

```python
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
```

- [ ] **Step 2: Run verification**

```bash
cd /home/tim/MIMO_Position_Imaging
python -c "
from synthetic_array import (estimate_target_position, compute_phase_compensation,
                              fuse_echoes, pga_autofocus)
from config import RadarConfig, MIMOArray, SimulationConfig
from scene import create_default_scene
from echo_simulator import simulate_echo

cfg = RadarConfig()
arr = MIMOArray()
sim = SimulationConfig()
scene = create_default_scene()
positions = sim.positions

echo_list = [simulate_echo(cfg, arr, scene, pos, snr_db=30.0) for pos in positions]
tx, ty = estimate_target_position(echo_list[0], cfg, arr, sim, radar_x=positions[0])
comp = compute_phase_compensation(cfg, positions, tx, ty)
fused_echo, fused_pos = fuse_echoes(echo_list, comp, arr, positions)

corrected_echo, history = pga_autofocus(fused_echo, cfg, fused_pos, max_iter=10)
print(f'PGA iterations: {len(history)}')
print(f'Convergence history: {[f\"{h:.4f}\" for h in history]}')
print(f'Final correction change: {history[-1]:.6f} rad')
"
```

Expected: convergence within 10 iterations, final change < 1e-3.

- [ ] **Step 3: Commit**

```bash
git add synthetic_array.py
git commit -m "feat: add PGA autofocus for residual phase error correction"
```

---

### Task 5: Visualization

**Files:**
- Create: `visualize_synthetic.py`

- [ ] **Step 1: Create `visualize_synthetic.py` with all plot functions**

```python
"""
Visualization for multi-position synthetic virtual array results.
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from typing import Dict, List


def plot_doa_comparison(per_position_image: np.ndarray, synthetic_image: np.ndarray,
                        az_axis: np.ndarray, target_range_idx: int,
                        save_path: str = 'results/synthetic_doa_comparison.png'):
    """
    Compare DOA estimation: single position vs synthetic array.

    Overlays azimuth cuts at the target range cell.
    """
    fig, ax = plt.subplots(figsize=(10, 5))

    # Azimuth cut at target range
    single_cut = per_position_image[target_range_idx, :]
    synthetic_cut = synthetic_image[target_range_idx, :]

    # Normalize to peak
    single_cut_norm = single_cut - np.max(single_cut)
    synthetic_cut_norm = synthetic_cut - np.max(synthetic_cut)

    ax.plot(az_axis, single_cut_norm, 'b-', linewidth=1.0, label='Single Position (8 ch)')
    ax.plot(az_axis, synthetic_cut_norm, 'r-', linewidth=1.0, label='Synthetic Array (80 ch)')
    ax.set_xlabel('Azimuth Angle (deg)')
    ax.set_ylabel('Normalized Power (dB)')
    ax.set_title('DOA Estimation Comparison: Single vs Synthetic Array')
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_ylim([-40, 2])

    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")


def plot_image_comparison(single_image: np.ndarray, synthetic_image: np.ndarray,
                          range_axis: np.ndarray, az_axis: np.ndarray,
                          single_pos_x: float,
                          save_path: str = 'results/synthetic_image_comparison.png'):
    """
    Side-by-side 2D image comparison: single position vs synthetic array.
    """
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    range_mask = range_axis >= 0
    range_show = range_axis[range_mask]
    extent = [az_axis[0], az_axis[-1], range_show[0], range_show[-1]]

    # Global dynamic range
    vmax = max(np.max(single_image), np.max(synthetic_image))
    vmin = vmax - 40

    # Single position
    ax = axes[0]
    img_show = single_image[range_mask, :]
    im = ax.imshow(img_show, aspect='auto', origin='lower', extent=extent,
                   vmin=vmin, vmax=vmax, cmap='jet')
    ax.set_xlabel('Azimuth (deg)')
    ax.set_ylabel('Range (m)')
    ax.set_title(f'Single Position (x={single_pos_x:.2f} m, 8 ch)')
    plt.colorbar(im, ax=ax, label='Power (dB)')

    # Synthetic
    ax = axes[1]
    img_show = synthetic_image[range_mask, :]
    im = ax.imshow(img_show, aspect='auto', origin='lower', extent=extent,
                   vmin=vmin, vmax=vmax, cmap='jet')
    ax.set_xlabel('Azimuth (deg)')
    ax.set_ylabel('Range (m)')
    ax.set_title('Synthetic Array (80 ch)')
    plt.colorbar(im, ax=ax, label='Power (dB)')

    fig.suptitle('2D Imaging Comparison', fontsize=14, fontweight='bold')
    plt.tight_layout()
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")


def plot_autofocus_convergence(convergence_history: List[float],
                                save_path: str = 'results/synthetic_autofocus_convergence.png'):
    """
    Plot PGA autofocus convergence curve.
    """
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(range(1, len(convergence_history) + 1), convergence_history, 'bo-', markersize=4)
    ax.set_xlabel('Iteration')
    ax.set_ylabel('Phase Correction Change (rad)')
    ax.set_title('PGA Autofocus Convergence')
    ax.set_yscale('log')
    ax.grid(True, alpha=0.3)
    ax.axhline(y=1e-3, color='r', linestyle='--', label='Convergence threshold')
    ax.legend()

    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")


def plot_incoherent_vs_coherent(incoherent_image: np.ndarray, coherent_image: np.ndarray,
                                 range_axis: np.ndarray, az_axis: np.ndarray,
                                 save_path: str = 'results/synthetic_incoherent_vs_coherent.png'):
    """
    Compare incoherent fusion (magnitude average) vs coherent fusion.
    """
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    range_mask = range_axis >= 0
    range_show = range_axis[range_mask]
    extent = [az_axis[0], az_axis[-1], range_show[0], range_show[-1]]

    vmax = max(np.max(incoherent_image), np.max(coherent_image))
    vmin = vmax - 40

    ax = axes[0]
    img_show = incoherent_image[range_mask, :]
    im = ax.imshow(img_show, aspect='auto', origin='lower', extent=extent,
                   vmin=vmin, vmax=vmax, cmap='jet')
    ax.set_xlabel('Azimuth (deg)')
    ax.set_ylabel('Range (m)')
    ax.set_title('Incoherent Fusion (magnitude average)')
    plt.colorbar(im, ax=ax, label='Power (dB)')

    ax = axes[1]
    img_show = coherent_image[range_mask, :]
    im = ax.imshow(img_show, aspect='auto', origin='lower', extent=extent,
                   vmin=vmin, vmax=vmax, cmap='jet')
    ax.set_xlabel('Azimuth (deg)')
    ax.set_ylabel('Range (m)')
    ax.set_title('Coherent Fusion (phase-compensated)')
    plt.colorbar(im, ax=ax, label='Power (dB)')

    fig.suptitle('Incoherent vs Coherent Fusion', fontsize=14, fontweight='bold')
    plt.tight_layout()
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")
```

- [ ] **Step 2: Run verification (syntax check)**

```bash
cd /home/tim/MIMO_Position_Imaging
python -c "import visualize_synthetic; print('Module imported successfully')"
```

Expected: "Module imported successfully".

- [ ] **Step 3: Commit**

```bash
git add visualize_synthetic.py
git commit -m "feat: add visualization functions for synthetic array results"
```

---

### Task 6: Main Entry Script

**Files:**
- Create: `run_synthetic.py`

- [ ] **Step 1: Create `run_synthetic.py`**

```python
"""
Main script: multi-position synthetic virtual array simulation.

Compares per-position independent imaging vs synthetic array fusion.
"""
import os
import sys
import numpy as np
import time
import argparse

from config import RadarConfig, MIMOArray, SimulationConfig
from scene import TargetScene, create_default_scene
from echo_simulator import simulate_echo
from imaging import form_image, form_image_synthetic
from synthetic_array import (estimate_target_position, compute_phase_compensation,
                              fuse_echoes, pga_autofocus)
from visualize_synthetic import (plot_doa_comparison, plot_image_comparison,
                                  plot_autofocus_convergence, plot_incoherent_vs_coherent)


def run_synthetic_simulation(scene: TargetScene = None, method: str = 'music',
                             add_noise: bool = True, use_autofocus: bool = True,
                             max_iter: int = 20) -> dict:
    """
    Run the full synthetic virtual array simulation.

    Returns dict with keys:
        - per_position: list of per-position imaging results
        - synthetic_image: fused image (no autofocus)
        - synthetic_image_af: fused image (with autofocus, if enabled)
        - incoherent_image: magnitude-averaged image
        - fused_echo: raw fused echo
        - convergence_history: PGA convergence data
    """
    cfg = RadarConfig()
    arr = MIMOArray()
    sim = SimulationConfig()

    if scene is None:
        scene = create_default_scene()

    positions = sim.positions
    os.makedirs(sim.output_dir, exist_ok=True)

    print("=" * 60)
    print("MIMO Radar Synthetic Virtual Array Simulation")
    print("=" * 60)
    print(f"Radar: {cfg.f0/1e9:.0f} GHz, BW={cfg.bw/1e6:.0f} MHz")
    print(f"Physical array: {arr.n_virtual} virtual channels")
    print(f"Positions: {len(positions)} × {sim.position_spacing*100:.0f} cm spacing")
    print(f"Synthetic array: {arr.n_virtual * len(positions)} virtual channels")
    print(f"Beamforming: {method.upper()}")
    print(f"Autofocus: {'ON' if use_autofocus else 'OFF'}")
    print(f"Scene: {scene.n_targets} targets")
    print("-" * 60)
    print(scene)
    print("-" * 60)

    results = {}
    total_start = time.time()

    # === Step 1: Simulate echoes for all positions ===
    print("\n[Step 1] Simulating echoes...")
    echo_list = []
    per_position_results = []
    for i, pos_x in enumerate(positions):
        echo = simulate_echo(cfg, arr, scene, pos_x, add_noise=add_noise, snr_db=sim.snr_db)
        echo_list.append(echo)

        # Per-position imaging (baseline)
        image_db, range_axis, az_axis = form_image(echo, cfg, arr, sim, method=method)
        per_position_results.append({
            'image': image_db,
            'range_axis': range_axis,
            'az_axis': az_axis,
            'position': pos_x,
        })
        print(f"  Position {i+1}: x={pos_x:.3f} m, echo shape {echo.shape}")

    results['per_position'] = per_position_results

    # === Step 2: Estimate target position from position 0 ===
    print("\n[Step 2] Estimating dominant target position...")
    tx, ty = estimate_target_position(echo_list[0], cfg, arr, sim, radar_x=positions[0])
    print(f"  Estimated target: ({tx:.3f}, {ty:.3f}) m")

    # === Step 3: Phase compensation and fusion ===
    print("\n[Step 3] Phase compensation and echo fusion...")
    comp_factors = compute_phase_compensation(cfg, positions, tx, ty)
    fused_echo, fused_virtual_pos = fuse_echoes(echo_list, comp_factors, arr, positions)
    print(f"  Fused echo shape: {fused_echo.shape}")
    print(f"  Fused array aperture: {np.ptp(fused_virtual_pos)*100:.1f} cm")

    # === Step 4: Synthetic imaging (no autofocus) ===
    print("\n[Step 4] Synthetic array imaging (no autofocus)...")
    t0 = time.time()
    image_synth, range_axis_synth, az_axis_synth = form_image_synthetic(
        fused_echo, cfg, fused_virtual_pos, sim, method=method)
    print(f"  Image shape: {image_synth.shape}  ({time.time()-t0:.1f} s)")
    results['synthetic_image'] = image_synth

    # === Step 5: Incoherent fusion (baseline) ===
    print("\n[Step 5] Incoherent fusion baseline...")
    incoherent_images = []
    for res in per_position_results:
        img_linear = 10 ** (res['image'] / 10)
        incoherent_images.append(img_linear)
    incoherent_avg = np.mean(incoherent_images, axis=0)
    incoherent_db = 10 * np.log10(incoherent_avg + 1e-20)
    results['incoherent_image'] = incoherent_db

    # === Step 6: PGA Autofocus ===
    results['convergence_history'] = []
    if use_autofocus:
        print("\n[Step 6] PGA Autofocus...")
        t0 = time.time()
        corrected_echo, conv_history = pga_autofocus(
            fused_echo, cfg, fused_virtual_pos,
            n_fft=sim.n_range_fft, max_iter=max_iter)
        print(f"  Iterations: {len(conv_history)}  ({time.time()-t0:.1f} s)")
        print(f"  Convergence: {[f'{h:.4f}' for h in conv_history]}")
        results['convergence_history'] = conv_history

        # Imaging with autofocus-corrected echo
        image_synth_af, _, _ = form_image_synthetic(
            corrected_echo, cfg, fused_virtual_pos, sim, method=method)
        results['synthetic_image_af'] = image_synth_af
    else:
        print("\n[Step 6] Autofocus skipped.")

    # === Step 7: Save results ===
    print("\n[Step 7] Saving results...")
    save_path = os.path.join(sim.output_dir, 'synthetic_results.npz')
    np.savez_compressed(save_path,
                        synthetic_image=image_synth,
                        incoherent_image=incoherent_db,
                        range_axis=range_axis_synth,
                        az_axis=az_axis_synth,
                        fused_echo_real=fused_echo.real,
                        fused_echo_imag=fused_echo.imag,
                        fused_virtual_pos=fused_virtual_pos,
                        method=method)
    print(f"  Saved: {save_path}")

    # === Step 8: Visualization ===
    print("\n[Step 8] Generating visualizations...")

    # DOA comparison (at peak range of strongest target)
    single_image = per_position_results[0]['image']
    range_mask = range_axis_synth >= 0
    peak_range_idx = np.unravel_index(np.argmax(image_synth[range_mask, :]),
                                       image_synth[range_mask, :].shape)[0]
    plot_doa_comparison(single_image[range_mask, :], image_synth[range_mask, :],
                        az_axis_synth, peak_range_idx)

    # Image comparison
    plot_image_comparison(single_image, image_synth,
                          range_axis_synth, az_axis_synth, positions[0])

    # Autofocus convergence
    if results['convergence_history']:
        plot_autofocus_convergence(results['convergence_history'])

    # Incoherent vs coherent
    plot_incoherent_vs_coherent(incoherent_db, image_synth,
                                range_axis_synth, az_axis_synth)

    total_elapsed = time.time() - total_start
    print(f"\n{'=' * 60}")
    print(f"Simulation complete. Total time: {total_elapsed:.1f} s")
    print(f"{'=' * 60}")

    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Synthetic virtual array simulation')
    parser.add_argument('--method', type=str, default='music',
                        choices=['dfft', 'capon', 'music'],
                        help='Azimuth beamforming method')
    parser.add_argument('--no-autofocus', action='store_true',
                        help='Skip PGA autofocus iteration')
    parser.add_argument('--max-iter', type=int, default=20,
                        help='Max autofocus iterations')
    parser.add_argument('--no-noise', action='store_true',
                        help='Disable noise')
    parser.add_argument('--snr', type=float, default=30.0,
                        help='SNR in dB')
    parser.add_argument('--no-plot', action='store_true',
                        help='Skip visualization')

    args = parser.parse_args()
    run_synthetic_simulation(method=args.method,
                             add_noise=not args.no_noise,
                             use_autofocus=not args.no_autofocus,
                             max_iter=args.max_iter)
```

- [ ] **Step 2: Run full simulation**

```bash
cd /home/tim/MIMO_Position_Imaging
python run_synthetic.py --method music --snr 30
```

Expected: simulation completes, all plots saved to `results/`, no errors.

- [ ] **Step 3: Verify output files exist**

```bash
ls -la results/synthetic_*.png results/synthetic_results.npz
```

Expected: 4 PNG files + 1 NPZ file.

- [ ] **Step 4: Commit**

```bash
git add run_synthetic.py
git commit -m "feat: add main entry script for synthetic virtual array simulation"
```

---

### Task 7: End-to-End Validation

**Files:** None (verification only)

- [ ] **Step 1: Run with default parameters and check results**

```bash
cd /home/tim/MIMO_Position_Imaging
python run_synthetic.py --method music --snr 30 2>&1 | tee results/synthetic_run_log.txt
```

Expected output should include:
- 10 positions simulated
- Target estimated near (0.0, 3.0)
- Fused echo shape (512, 80)
- PGA convergence in < 20 iterations
- All 4 plots saved

- [ ] **Step 2: Run without autofocus for comparison**

```bash
python run_synthetic.py --method music --snr 30 --no-autofocus
```

Expected: completes faster, plots saved (autofocus convergence plot skipped).

- [ ] **Step 3: Run with DFFT method**

```bash
python run_synthetic.py --method dfft --snr 30
```

Expected: completes, all methods produce valid output.

- [ ] **Step 4: Commit final state**

```bash
git add -A
git commit -m "feat: complete multi-position synthetic virtual array implementation"
```

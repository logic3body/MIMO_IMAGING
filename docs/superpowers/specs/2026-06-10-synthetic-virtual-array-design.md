# Multi-Position Synthetic Virtual Array for High-Resolution DOA Estimation and Imaging

**Date**: 2026-06-10
**Status**: Design approved, ready for implementation

## Problem

The current system processes each radar position independently with 8 virtual channels, limiting angular resolution. By jointly processing echoes from multiple radar positions, we can synthesize a much larger virtual array (8 → 80 channels) and significantly improve DOA estimation and imaging performance.

## Approach

**Echo-domain coherent fusion**: Phase-compensate and concatenate raw echoes from all radar positions before range compression and beamforming. This preserves full phase information and maximizes theoretical performance. A Phase Gradient Autofocus (PGA) iteration refines residual phase errors.

## Architecture

```
Individual position echoes (10 × [512, 8])
        │
        ▼
  Phase compensation (geometry-based + coarse estimate)
        │
        ▼
  Echo concatenation → fused echo [512, 80]
        │
        ▼
  Range compression + azimuth DOA / imaging
        │
        ▼
  Autofocus iteration (residual phase error correction)
        │
        ▼
  Output: DOA results + 2D image
```

## New Files

| File | Purpose |
|------|---------|
| `synthetic_array.py` | Core: phase compensation, echo fusion, autofocus, synthetic DOA/imaging |
| `run_synthetic.py` | Entry script: run synthetic simulation and compare with per-position results |
| `visualize_synthetic.py` | Visualization: DOA comparison, image comparison, autofocus convergence |

**Unchanged files**: `config.py`, `scene.py`, `echo_simulator.py`, `imaging.py`, `visualize.py`

## Detailed Design

### 1. Phase Compensation Model

Physical model: radar at position $p_i$, target at $(x_t, y_t)$.

$$R_i = \sqrt{(x_t - p_i)^2 + y_t^2}$$

Propagation phase: $\phi_i = \frac{4\pi}{\lambda} R_i$

Phase difference (relative to position 0): $\Delta\phi_i = \phi_i - \phi_0$

Compensation: multiply each position's echo by $e^{-j\Delta\phi_i}$.

**Target position estimation**:
1. Run per-position DFFT imaging on position 0
2. Detect the strongest peak in range-azimuth image
3. Convert (range_bin, azimuth_bin) to (x, y) coordinates
4. Use this as the initial target position for phase compensation

**Multi-target handling**: compensate for the dominant target; residual errors for other targets are handled by autofocus.

### 2. Echo Fusion

After phase compensation, concatenate along the virtual channel dimension:

```
fused_echo = np.concatenate([echo_0, echo_1, ..., echo_9], axis=1)
# shape: [Nt, n_virtual_total] = [512, 80]
```

The fused virtual array positions are:

```python
fused_positions = []
for i, pos_x in enumerate(positions):
    fused_positions.append(arr.virtual_pos + pos_x)
fused_virtual_pos = np.concatenate(fused_positions)
```

This creates a non-uniform 80-element array with known element positions.

### 3. DOA Estimation on Synthetic Array

**MUSIC for non-uniform array**:
- Steering vector uses actual element positions (no ULA assumption):
  $a(\theta) = \exp(-j 2\pi d_n \sin(\theta) / \lambda)$ where $d_n$ is the n-th element position
- Same algorithm as existing `azimuth_music` but with 80 channels instead of 8

**Capon for non-uniform array**:
- Same approach, steering vector from actual positions
- Diagonal loading for covariance matrix regularization

**Expected improvement**: 80 channels → ~10× narrower mainlobe compared to 8 channels.

### 4. Autofocus (PGA)

Algorithm:
1. Initialize with coarsely compensated fused echo
2. Form azimuth image via DFFT/MUSIC
3. For each range cell with significant energy:
   a. Shift azimuth peak to center
   b. Window around peak
   c. Estimate phase gradient across virtual channels
4. Integrate phase gradient → residual phase error per channel
5. Apply correction to fused echo
6. Repeat until convergence: $|\Delta\phi^{(k)} - \Delta\phi^{(k-1)}| < 10^{-3}$ rad

Max iterations: 20.

### 5. Comparison Baselines

| Method | Description |
|--------|-------------|
| Per-position DFFT | Current `imaging.py` output, single position |
| Per-position MUSIC | Current `imaging.py` MUSIC, single position |
| Incoherent fusion | Average magnitude images across positions (no phase info) |
| Coherent fusion (no autofocus) | Phase-compensated fusion without PGA iteration |
| Coherent fusion (with autofocus) | Full pipeline with PGA |

### 6. Evaluation Metrics

- **Angular resolution**: 3-dB mainlobe width of azimuth response
- **Sidelobe level**: peak sidelobe relative to mainlobe
- **Target separability**: can two closely-spaced targets be resolved?
- **Autofocus convergence**: iterations to convergence, residual phase error

### 7. Visualization Outputs

| File | Content |
|------|---------|
| `results/synthetic_doa_comparison.png` | Per-position MUSIC vs synthetic MUSIC azimuth spectra overlaid |
| `results/synthetic_image_comparison.png` | Side-by-side: per-position DFFT image vs synthetic image |
| `results/synthetic_autofocus_convergence.png` | Iteration vs phase correction change |
| `results/synthetic_incoherent_vs_coherent.png` | Incoherent vs coherent fusion comparison |
| `results/synthetic_results.npz` | Fused echo, images, DOA results, autofocus phase history |

### 8. CLI Interface

```
python run_synthetic.py [options]

Options:
  --method {dfft,capon,music}    Azimuth method (default: music)
  --no-autofocus                 Skip PGA iteration
  --max-iter N                   Max autofocus iterations (default: 20)
  --no-noise                     Disable noise
  --snr FLOAT                    SNR in dB (default: 30)
  --no-plot                      Skip visualization
```

## Dependencies

No new external dependencies. Uses existing numpy and matplotlib.

## File Dependency Graph

```
config.py ← synthetic_array.py ← run_synthetic.py
scene.py  ←                      ↗
echo_simulator.py ←               ↗
imaging.py ← synthetic_array.py
visualize_synthetic.py ← run_synthetic.py
```

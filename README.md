# MIMO Radar Multi-Position Imaging Simulation

## Project Overview

This project simulates a 77 GHz FMCW MIMO radar that performs imaging at multiple positions along a straight line. It supports two modes:

1. **Independent imaging**: each position forms a 2D range-azimuth image independently
2. **Synthetic virtual array**: coherently fuse echoes from all positions to synthesize a large virtual array for high-resolution DOA estimation and imaging

### Key Features

- **77 GHz FMCW MIMO radar** with 2T4R configuration (8 virtual channels), parameters derived from the RadarEcho project
- **Dechirp-on-receive** signal model with proper beat frequency and residual video phase
- **3 azimuth beamforming algorithms**: DFFT (conventional), Capon/MVDR (adaptive), MUSIC (super-resolution)
- **10 radar positions** with 10 cm spacing along the array axis
- **Synthetic virtual array**: phase-compensated coherent fusion (8 → 80 channels), with PGA autofocus
- **4 point targets** at different ranges and angles (configurable)
- **Per-position output**: 2D range-azimuth image + raw echo data in `.npz` format
- **Visualization**: single-position image, all-positions summary grid, DOA comparison, image comparison

---

## Radar System Parameters

| Parameter | Symbol | Value | Notes |
|---|---|---|---|
| Carrier frequency | f0 | 77 GHz | mmWave band |
| Chirp slope | kr | 30 THz/s | LFM chirp rate |
| Bandwidth | B | 768 MHz | kr × pw |
| IF sampling rate | fs | 20 MHz | Dechirp (stretch) mode |
| Fast-time samples | Nt | 512 | Per chirp |
| Chirp duration | pw | 25.6 μs | Nt / fs |
| Range resolution | ΔR | 0.195 m | c / (2B) |
| Max unambiguous range | R_max | ~100 m | fs × c / (2kr) |
| Wavelength | λ | 3.9 mm | c / f0 |
| Per-TX PRF | prf | 20 Hz | 2 TX time-multiplexed |
| TX antennas | — | 2 | |
| RX antennas | — | 4 | |
| Virtual channels | — | 8 | 2 TX × 4 RX |
| Virtual array aperture | — | ~10.8 mm | ~2.8λ |

### MIMO Array Geometry (linear array along x-axis)

```
         TX1      TX2
          |        |
    x=0.0081   x=0.0119
          |        |
  RX1   RX2    RX3   RX4
-0.0029 -0.955e-3 +0.955e-3 +0.0029   (meters)
```

Virtual array positions: `d_vm = x_tx[m] + x_rx[n]`, producing 8 elements with ~1.9 mm spacing (half-wavelength at 77 GHz).

---

## Coordinate System

```
        y (downrange)
        ^
        |
        |   T1 (0, 3)     T2 (0.1, 3)
        |
        |   T3 (0, 5)
        |
  ------+-----------------> x (cross-range, parallel to array)
        |  Radar
        |  positions
        |  (0.0 ~ 0.9, 0)
        |
        |   T4 (0, 7)
        |
```

- **x-axis**: cross-range, parallel to the MIMO array
- **y-axis**: downrange, radar boresight direction
- **Radar positions**: (x, 0) with x = 0.0, 0.1, 0.2, ..., 0.9 m
- **Targets**: defined by (x, y) position and RCS
- **T1 & T2**: same range (3 m), small azimuth separation — used to test azimuth resolution

---

## Signal Processing Pipeline

For each radar position, the following processing chain is applied:

```
Raw ADC ──> Dechirp ──> Range Compression ──> Azimuth Beamforming ──> 2D Image
             (mix)         (FFT + window)       (DFFT/Capon/MUSIC)
```

### 1. Echo Simulation

For a target at range R and azimuth angle θ from radar at position x_radar, the dechirped IF signal for virtual channel m is:

```
s(t, m) = σ · exp(j·2π·f_beat·t) · exp(j·4π·f₀·R/c) · exp(-j·2π·d_vm·sin(θ)/λ)
```

where:
- `f_beat = 2·kr·R/c` is the beat frequency (proportional to range)
- `d_vm` is the virtual element position
- The spatial phase encodes azimuth angle information

### 2. Range Compression

FFT along the fast-time dimension converts beat frequency to range:

```
R = f · c / (2 · kr)
```

- FFT size: 2048 (4× zero-padding for interpolation)
- Hamming window applied before FFT to reduce sidelobes

### 3. Azimuth Beamforming

Three methods are implemented:

| Method | Type | Resolution | Computational Cost |
|---|---|---|---|
| **DFFT** | Conventional beamforming | Limited by aperture (~22° beamwidth) | Low |
| **Capon (MVDR)** | Adaptive beamforming | Better than DFFT, data-dependent | Medium |
| **MUSIC** | Subspace method | Super-resolution (requires source count) | High |

Steering vector for azimuth angle θ:

```
a(θ) = exp(-j·2π·d_vm·sin(θ) / λ)
```

---

## Project Structure

```
MIMO_Position_Imaging/
├── config.py              # Radar, array, and simulation parameters
├── scene.py               # Target scene definition (point scatterers)
├── echo_simulator.py      # FMCW dechirp-on-receive echo simulation
├── imaging.py             # Range compression + azimuth beamforming (DFFT/Capon/MUSIC)
│                          #   + form_image_synthetic() for non-uniform arrays
├── synthetic_array.py     # Phase compensation, echo fusion, PGA autofocus
├── run_simulation.py      # Entry point: independent per-position imaging
├── run_synthetic.py       # Entry point: synthetic virtual array simulation
├── visualize.py           # Plots for per-position results
├── visualize_synthetic.py # Plots for synthetic array results
├── results/               # Output directory
│   ├── pos_00.npz ~ pos_09.npz         # Per-position results
│   ├── single_pos_00.png               # Single-position visualization
│   ├── all_positions_summary.png       # 10-position grid view
│   ├── position_comparison.png         # Cross-position comparison
│   ├── synthetic_doa_comparison.png    # Single vs synthetic DOA
│   ├── synthetic_image_comparison.png  # Single vs synthetic 2D image
│   ├── synthetic_incoherent_vs_coherent.png  # Incoherent vs coherent fusion
│   ├── synthetic_autofocus_convergence.png   # PGA convergence curve
│   └── synthetic_results.npz           # Synthetic array results
└── README.md
```

### Module Descriptions

| Module | Description |
|---|---|
| `config.py` | Defines `RadarConfig` (waveform parameters), `MIMOArray` (antenna geometry with virtual array computation), `SimulationConfig` (position grid, imaging grid, output settings). All parameters are dataclasses with derived properties. |
| `scene.py` | Defines `PointTarget` (x, y, RCS) and `TargetScene` (collection of targets). Provides `get_range_and_angle(radar_x)` to compute range/angle geometry from any radar position. Includes a default 4-target scene. |
| `echo_simulator.py` | `simulate_echo()` generates one CPI of dechirped IF signals for a given radar position. Models beat frequency, residual video phase, spatial phase per virtual channel, and additive Gaussian noise. |
| `imaging.py` | `range_compress_fft()` performs FFT-based range compression. `azimuth_dfft()`, `azimuth_capon()`, `azimuth_music()` implement three beamforming methods. `form_image()` chains range compression and azimuth processing for uniform arrays. `form_image_synthetic()` handles non-uniform virtual arrays with spatial windowing. |
| `synthetic_array.py` | `estimate_target_position()` detects the dominant target from a single-position echo. `compute_phase_compensation()` calculates propagation phase correction factors. `fuse_echoes()` concatenates compensated echoes into a synthetic virtual array. `pga_autofocus()` iteratively corrects residual phase errors. |
| `run_simulation.py` | Main script for independent per-position imaging. Iterates over all radar positions, simulates echoes, forms images, and saves results. |
| `run_synthetic.py` | Main script for synthetic virtual array simulation. Fuses echoes from all positions, forms high-resolution images, and generates comparison visualizations. |
| `visualize.py` | Generates plots for per-position results: single-position image, all-positions summary grid, cross-position comparison. |
| `visualize_synthetic.py` | Generates plots for synthetic array results: DOA comparison, 2D image comparison, autofocus convergence, incoherent vs coherent fusion. |

---

## Usage

### Independent Per-Position Imaging

```bash
python run_simulation.py                        # Default: DFFT, 10 positions
python run_simulation.py --method capon         # Adaptive beamforming
python run_simulation.py --method music         # Super-resolution
python run_simulation.py --snr 20               # Adjust SNR
python run_simulation.py --no-noise             # Disable noise
```

### Synthetic Virtual Array

```bash
python run_synthetic.py                         # Default: MUSIC, with PGA autofocus
python run_synthetic.py --method dfft           # Fast mode (DFFT)
python run_synthetic.py --no-autofocus          # Skip PGA iteration
python run_synthetic.py --max-iter 10           # Limit PGA iterations
python run_synthetic.py --snr 20                # Adjust SNR
```

The synthetic array script:
1. Simulates echoes at all 10 positions
2. Estimates dominant target position from position 0
3. Phase-compensates and fuses echoes into a 80-channel synthetic array
4. Forms 2D image using non-uniform array beamforming
5. Runs PGA autofocus to correct residual phase errors
6. Generates comparison visualizations

### Output Format

Each position saves a `.npz` file containing:

| Key | Shape | Description |
|---|---|---|
| `image` | (2048, 256) | 2D range-azimuth image in dB |
| `range_axis` | (2048,) | Range axis in meters |
| `az_axis` | (256,) | Azimuth axis in degrees |
| `echo_real` | (512, 8) | Real part of dechirped echo |
| `echo_imag` | (512, 8) | Imaginary part of dechirped echo |
| `position` | scalar | Radar x-coordinate (m) |
| `method` | string | Beamforming method used |
| `snr_db` | scalar | SNR in dB |

### Loading Results

```python
import numpy as np

data = np.load('results/pos_00.npz')
image = data['image']           # (2048, 256) range-azimuth image
range_axis = data['range_axis'] # (2048,)
az_axis = data['az_axis']       # (256,)
echo = data['echo_real'] + 1j * data['echo_imag']  # (512, 8) complex echo
```

---

## Validation Results

### Single-Position Imaging

Default 4-target scene, radar at x=0.0 m, DFFT beamforming, SNR=30 dB:

| Target | True Range | Detected Range | True Angle | Detected Angle |
|---|---|---|---|---|
| T1 | 3.000 m | 2.979 m | 0.00° | -0.12° |
| T2 | 3.002 m | 3.017 m | 1.91° | 1.97° |
| T3 | 5.000 m | 5.029 m | 0.00° | 0.12° |
| T4 | 7.000 m | 6.982 m | 0.00° | -0.12° |

Range errors are within ±0.03 m (< 1 range resolution cell). Angle errors are within ±0.2°.

### Synthetic Virtual Array

| Metric | Single Position (8 ch) | Synthetic Array (80 ch) |
|---|---|---|
| Azimuth 3dB beamwidth | 20.0° | ~2.1° |
| Resolution improvement | — | ~10× |
| Array aperture | 9.6 mm | 910 mm |

Note: the synthetic array suffers from grating lobes due to position spacing (100 mm = 25.7λ) far exceeding λ/2. See `docs/synthetic_array_notes.md` for detailed analysis.

---

## Extending the Project

### Custom Target Scenes

Edit `scene.py` or create scenes programmatically:

```python
from scene import TargetScene

scene = TargetScene()
scene.add_target(x=0.0, y=5.0, rcs=2.0, name='strong_target')
scene.add_target(x=1.0, y=10.0, rcs=0.5, name='weak_target')

from run_simulation import run_simulation
results = run_simulation(scene=scene, method='capon')
```

### Future Work

1. **Grating lobe suppression**: reduce position spacing to < λ/2, or use nested/coprime array design
2. **Covariance matrix reconstruction**: Khatri-Rao product technique for single-snapshot DOA enhancement
3. **Joint range-azimuth processing**: replace sequential range-then-azimuth with joint 2D processing
4. **Realistic error models**: array position errors, attitude jitter, timing errors (refer to RadarEcho `adderr.m`)

---

## Dependencies

- Python 3.7+
- NumPy
- Matplotlib (for visualization)

```bash
pip install numpy matplotlib
```

---

## References

- RadarEcho project: `/home/gyc/SparseMMW/RadarEcho/` — source of radar parameters and reference implementation
- FMCW radar signal model: dechirp-on-receive with LFM chirp
- MIMO virtual array: TX × RX convolution for enhanced spatial sampling

# MIMO Radar Multi-Position Independent Imaging Simulation

## Project Overview

This project simulates a 77 GHz FMCW MIMO radar that performs independent imaging at multiple positions along a straight line. The radar stops every 10 cm, acquires one CPI (Coherent Processing Interval) of data, forms a 2D range-azimuth image, and saves the result. All positions are imaged independently — this is **not** SAR imaging (no coherent combination across positions).

The project is designed as a foundation for **multi-position fusion research**: each position's raw echo data and imaging result are saved separately, enabling subsequent studies on how to combine images from multiple small-aperture MIMO radars into a larger effective aperture.

### Key Features

- **77 GHz FMCW MIMO radar** with 2T4R configuration (8 virtual channels), parameters derived from the RadarEcho project
- **Dechirp-on-receive** signal model with proper beat frequency and residual video phase
- **3 azimuth beamforming algorithms**: DFFT (conventional), Capon/MVDR (adaptive), MUSIC (super-resolution)
- **10 radar positions** with 10 cm spacing along the array axis
- **4 point targets** at different ranges and angles (configurable)
- **Per-position output**: 2D range-azimuth image + raw echo data in `.npz` format
- **Visualization**: single-position image, all-positions summary grid, cross-position comparison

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
        |   T1 (0, 3)
        |     T2 (0.5, 5)
        |       T4 (0.8, 4)
        |
  ------+-----------------> x (cross-range, parallel to array)
        |  Radar
        |  positions
        |  (0.0 ~ 0.9, 0)
        |
        |   T3 (-0.3, 7)
        |
```

- **x-axis**: cross-range, parallel to the MIMO array
- **y-axis**: downrange, radar boresight direction
- **Radar positions**: (x, 0) with x = 0.0, 0.1, 0.2, ..., 0.9 m
- **Targets**: defined by (x, y) position and RCS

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
├── run_simulation.py      # Main entry point: multi-position simulation loop
├── visualize.py           # Plot generation (single position, summary, comparison)
├── results/               # Output directory
│   ├── pos_00.npz         # Position 0 results (image + echo + metadata)
│   ├── pos_01.npz         # Position 1 results
│   ├── ...
│   ├── pos_09.npz         # Position 9 results
│   ├── single_pos_00.png  # Single-position visualization
│   ├── all_positions_summary.png   # 10-position grid view
│   └── position_comparison.png     # Cross-position range/azimuth comparison
└── README.md
```

### Module Descriptions

| Module | Description |
|---|---|
| `config.py` | Defines `RadarConfig` (waveform parameters), `MIMOArray` (antenna geometry with virtual array computation), `SimulationConfig` (position grid, imaging grid, output settings). All parameters are dataclasses with derived properties. |
| `scene.py` | Defines `PointTarget` (x, y, RCS) and `TargetScene` (collection of targets). Provides `get_range_and_angle(radar_x)` to compute range/angle geometry from any radar position. Includes a default 4-target scene. |
| `echo_simulator.py` | `simulate_echo()` generates one CPI of dechirped IF signals for a given radar position. Models beat frequency, residual video phase, spatial phase per virtual channel, and additive Gaussian noise. |
| `imaging.py` | `range_compress_fft()` performs FFT-based range compression with optional Hamming window. `azimuth_dfft()`, `azimuth_capon()`, `azimuth_music()` implement three beamforming methods. `form_image()` chains range compression and azimuth processing. |
| `run_simulation.py` | Main script that iterates over all radar positions, simulates echoes, forms images, and saves results. Supports command-line arguments for method, SNR, position count, and spacing. |
| `visualize.py` | Generates publication-quality plots: single-position range-azimuth image and range profile, all-positions summary grid, and cross-position comparison of range profiles and azimuth cuts. |

---

## Usage

### Basic Run

```bash
cd MIMO_Position_Imaging
python run_simulation.py
```

### Command-Line Options

```bash
# Switch beamforming method
python run_simulation.py --method dfft     # Conventional (default)
python run_simulation.py --method capon    # Adaptive (MVDR)
python run_simulation.py --method music    # Super-resolution

# Adjust SNR
python run_simulation.py --snr 20          # 20 dB SNR

# Change position grid
python run_simulation.py --positions 15 --spacing 0.05   # 15 positions, 5 cm spacing

# Disable noise
python run_simulation.py --no-noise

# Skip plot generation
python run_simulation.py --no-plot
```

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

Default 4-target scene, radar at x=0.0 m, DFFT beamforming, SNR=30 dB:

| Target | True Range | Detected Range | True Angle | Detected Angle | RCS |
|---|---|---|---|---|---|
| T1 | 3.000 m | 2.979 m | 0.00° | -0.12° | 1.0 |
| T2 | 5.025 m | 5.029 m | 5.71° | 5.76° | 0.8 |
| T3 | 7.006 m | 6.982 m | -2.45° | -2.47° | 1.2 |
| T4 | 4.079 m | 4.102 m | 11.31° | 11.18° | 0.6 |

Range errors are within ±0.03 m (< 1 range resolution cell). Angle errors are within ±0.2°.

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

### Multi-Position Fusion (Future Work)

The saved echo data enables various fusion approaches:

1. **Image-level fusion**: combine 10 range-azimuth images (non-coherent averaging, weighted fusion)
2. **Aperture-level fusion**: treat 10 positions as a sparse virtual array, apply joint beamforming
3. **Phase-coherent fusion**: use the raw echo data with phase information for coherent combination (requires motion compensation)

### Adding Realistic Errors

参考 RadarEcho 项目的 `adderr.m`，可以添加：
- 阵列位置误差 (array position errors)
- 姿态抖动 (attitude jitter)
- 时钟同步误差 (timing errors)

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

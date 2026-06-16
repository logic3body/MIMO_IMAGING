# Multi-Position Target Detection and Localization

**Date**: 2026-06-15
**Status**: Design approved

## Problem

Given 10 independent range-azimuth images from 10 radar positions, automatically estimate the number of targets and their (x, y) positions.

## Approach

Simple peak detection on each image + cross-image nearest-neighbor clustering.

## Architecture

```
results/per_position/pos_XX.npz (10 files)
        │
        ▼
  Per-image: peak detection → (range, az) → (x, y) candidates
        │
        ▼
  Merge all candidates → distance-threshold clustering
        │
        ▼
  Output: N targets with (x, y) positions
```

## New Files

| File | Purpose |
|------|---------|
| `target_detector.py` | Peak detection, coordinate conversion, clustering, main detection function |
| `run_detection.py` | Entry script: load images, run detection, compare with ground truth |

## Detailed Design

### 1. Single-Image Peak Detection

For each 2D range-azimuth image:

1. Restrict to positive range (range >= 0)
2. Normalize: subtract max, convert to relative dB
3. Detect local maxima exceeding threshold (default -10 dB)
   - 8-neighbor comparison
   - Minimum spacing between peaks (3 bins in each dimension) to avoid multiple detections of the same target
4. Convert each peak from (range_bin, az_bin) → (range_m, az_deg) → (x, y) global coordinates:
   ```
   x = radar_x + range_m * sin(az_rad)
   y = range_m * cos(az_rad)
   ```

Parameters:
- Detection threshold: -10 dB (configurable)
- Minimum peak spacing: 3 bins (~0.6 m range, ~0.7° azimuth)

### 2. Cross-Image Clustering

After collecting all candidate detections from all 10 images:

1. Greedy distance-threshold clustering:
   - For each candidate, find the nearest existing cluster center
   - If distance < threshold (default 0.5 m), add to that cluster
   - Otherwise, create a new cluster
2. Each cluster represents one target:
   - Position: power-weighted average of all candidates in the cluster
   - Confidence: number of detections / total images (0 to 1)
   - Average power: mean power of detections

Parameters:
- Clustering distance threshold: 0.5 m (~2.5× range resolution)

### 3. Output

**Console output**:
```
=== Target Detection Results ===
Detected 4 targets:

Target  1: x= 0.01 m, y= 3.02 m  (detections: 10/10, avg power: 45.2 dB)
Target  2: x= 0.11 m, y= 2.98 m  (detections:  9/10, avg power: 42.8 dB)
...

Ground truth: 4 targets
Position error: max 0.03 m, mean 0.02 m
```

**Visualization** (`results/detection_results.png`):
- Radar positions (blue squares)
- Ground truth targets (stars, color-coded)
- Detected targets (circles, matching colors)
- Dashed lines connecting detections to nearest ground truth with error labels

**Data output** (`results/detection_results.npz`):
- All candidate detections
- Cluster assignments
- Detected target positions and counts

### 4. CLI Interface

```
python run_detection.py [options]

Options:
  --input-dir DIR       Input directory with pos_XX.npz files (default: results/per_position)
  --threshold FLOAT     Detection threshold in dB (default: -10)
  --cluster-dist FLOAT  Clustering distance threshold in meters (default: 0.5)
  --no-plot             Skip visualization
```

## Dependencies

No new external dependencies. Uses numpy and matplotlib.

## Interface

```python
# Main API
def detect_targets(pos_dir: str, threshold_db: float = -10.0,
                   cluster_dist: float = 0.5) -> dict:
    """
    Detect targets from multiple position images.

    Returns dict with:
        - n_targets: int
        - targets: list of {'x', 'y', 'power', 'count'}
        - candidates: list of all raw detections
    """
```

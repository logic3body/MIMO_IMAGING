"""
Target detection from multiple radar position images.
Supports two methods:
1. Peak detection + cross-image clustering (simple)
2. Model selection with BIC (super-resolution, can resolve targets below beamwidth)
"""
import numpy as np
import os
from typing import List, Dict, Tuple
from config import RadarConfig, MIMOArray


def detect_peaks_in_image(image: np.ndarray, range_axis: np.ndarray,
                          az_axis: np.ndarray, radar_x: float,
                          threshold_db: float = -10.0,
                          min_spacing: int = 3) -> List[Dict]:
    """
    Detect peaks in a single 2D range-azimuth image.

    Parameters:
        image: 2D image in dB, shape (n_range, n_az)
        range_axis: range axis in meters
        az_axis: azimuth axis in degrees
        radar_x: x-coordinate of this radar position
        threshold_db: detection threshold relative to peak (dB)
        min_spacing: minimum bin spacing between peaks

    Returns:
        candidates: list of dicts with 'x', 'y', 'range', 'azimuth', 'power'
    """
    # Only positive range
    range_mask = range_axis >= 0
    image_pos = image[range_mask, :]
    range_pos = range_axis[range_mask]

    # Normalize to relative dB
    image_norm = image_pos - np.max(image_pos)

    n_range, n_az = image_norm.shape
    candidates = []

    # Track which bins are already claimed by a detected peak
    occupied = np.zeros_like(image_norm, dtype=bool)

    # Scan for peaks (sorted by power, strongest first)
    # First find all pixels above threshold
    above_threshold = np.argwhere(image_norm > threshold_db)
    if len(above_threshold) == 0:
        return candidates

    # Sort by power (descending)
    powers = [image_norm[r, a] for r, a in above_threshold]
    sorted_indices = np.argsort(powers)[::-1]

    for idx in sorted_indices:
        r, a = above_threshold[idx]

        # Skip if already claimed by a stronger peak
        if occupied[r, a]:
            continue

        # Check 8-neighbor local maximum
        is_max = True
        for dr in [-1, 0, 1]:
            for da in [-1, 0, 1]:
                if dr == 0 and da == 0:
                    continue
                rr, aa = r + dr, a + da
                if 0 <= rr < n_range and 0 <= aa < n_az:
                    if image_norm[rr, aa] > image_norm[r, a]:
                        is_max = False
                        break
            if not is_max:
                break

        if not is_max:
            continue

        # Mark surrounding bins as occupied
        r_start = max(0, r - min_spacing)
        r_end = min(n_range, r + min_spacing + 1)
        a_start = max(0, a - min_spacing)
        a_end = min(n_az, a + min_spacing + 1)
        occupied[r_start:r_end, a_start:a_end] = True

        # Convert to global coordinates
        range_m = range_pos[r]
        az_deg = az_axis[a]
        az_rad = np.deg2rad(az_deg)
        x = radar_x + range_m * np.sin(az_rad)
        y = range_m * np.cos(az_rad)

        candidates.append({
            'x': x,
            'y': y,
            'range': range_m,
            'azimuth': az_deg,
            'power': image_pos[r, a],  # absolute power in dB
        })

    return candidates


def cluster_candidates(all_candidates: List[Dict],
                       cluster_dist: float = 0.5) -> List[Dict]:
    """
    Cluster candidate detections from multiple images using distance threshold.

    Greedy algorithm: for each candidate, find nearest cluster center.
    If distance < threshold, add to cluster. Otherwise create new cluster.

    Parameters:
        all_candidates: list of candidate dicts with 'x', 'y', 'power'
        cluster_dist: distance threshold in meters

    Returns:
        targets: list of target dicts with 'x', 'y', 'power', 'count'
    """
    if not all_candidates:
        return []

    clusters = []  # list of {'sum_x', 'sum_y', 'sum_power', 'count', 'weights'}

    for cand in all_candidates:
        cx, cy, cp = cand['x'], cand['y'], cand['power']
        weight = 10 ** (cp / 10)  # convert dB to linear for weighted averaging

        # Find nearest cluster
        best_dist = float('inf')
        best_idx = -1
        for i, cl in enumerate(clusters):
            center_x = cl['sum_x'] / cl['sum_weight']
            center_y = cl['sum_y'] / cl['sum_weight']
            dist = np.sqrt((cx - center_x)**2 + (cy - center_y)**2)
            if dist < best_dist:
                best_dist = dist
                best_idx = i

        if best_dist < cluster_dist and best_idx >= 0:
            # Add to existing cluster
            clusters[best_idx]['sum_x'] += cx * weight
            clusters[best_idx]['sum_y'] += cy * weight
            clusters[best_idx]['sum_power'] += cp
            clusters[best_idx]['sum_weight'] += weight
            clusters[best_idx]['count'] += 1
        else:
            # Create new cluster
            clusters.append({
                'sum_x': cx * weight,
                'sum_y': cy * weight,
                'sum_power': cp,
                'sum_weight': weight,
                'count': 1,
            })

    # Convert clusters to targets
    targets = []
    for cl in clusters:
        targets.append({
            'x': cl['sum_x'] / cl['sum_weight'],
            'y': cl['sum_y'] / cl['sum_weight'],
            'power': cl['sum_power'] / cl['count'],
            'count': cl['count'],
        })

    return targets


def detect_targets(pos_dir: str = 'results/per_position',
                   threshold_db: float = -10.0,
                   cluster_dist: float = 0.5,
                   min_spacing: int = 3) -> Dict:
    """
    Main detection function: load images, detect peaks, cluster, return results.

    Parameters:
        pos_dir: directory containing pos_XX.npz files
        threshold_db: detection threshold in dB
        cluster_dist: clustering distance in meters
        min_spacing: minimum peak spacing in bins

    Returns:
        dict with 'n_targets', 'targets', 'candidates'
    """
    cfg = RadarConfig()

    # Load all position images
    all_candidates = []
    position_list = []

    for i in range(100):  # support up to 100 positions
        filepath = os.path.join(pos_dir, f'pos_{i:02d}.npz')
        if not os.path.exists(filepath):
            break
        data = np.load(filepath)
        image = data['image']
        range_axis = data['range_axis']
        az_axis = data['az_axis']
        radar_x = float(data['position'])
        position_list.append(radar_x)

        # Detect peaks in this image
        candidates = detect_peaks_in_image(image, range_axis, az_axis, radar_x,
                                           threshold_db=threshold_db,
                                           min_spacing=min_spacing)
        all_candidates.extend(candidates)

    # Cluster across images
    targets = cluster_candidates(all_candidates, cluster_dist=cluster_dist)

    return {
        'n_targets': len(targets),
        'targets': targets,
        'candidates': all_candidates,
        'positions': position_list,
    }


# === Model Selection Method (super-resolution) ===

def _beam_response(true_az_deg: float, az_axis: np.ndarray,
                   arr: MIMOArray, cfg: RadarConfig) -> np.ndarray:
    """Compute normalized beam pattern response at a given true angle."""
    virt_pos = arr.virtual_pos
    az_rad = np.deg2rad(az_axis)
    true_rad = np.deg2rad(true_az_deg)
    a_true = np.exp(-1j * 2 * np.pi * virt_pos * np.sin(true_rad) / cfg.lam)
    A = np.exp(-1j * 2 * np.pi * virt_pos[:, None] * np.sin(az_rad)[None, :] / cfg.lam)
    resp = np.abs(a_true.conj() @ A) ** 2
    return resp / np.max(resp)


def _fit_n_targets(n_targets: int, az_cuts: np.ndarray,
                   positions: np.ndarray, az_axis: np.ndarray,
                   arr: MIMOArray, cfg: RadarConfig,
                   y_fixed: float = 3.0, x_range: np.ndarray = None
                   ) -> Tuple[Dict, float]:
    """
    Fit n_targets model to azimuth spectra from all positions.

    Uses grid search over cross-range positions. For each candidate set
    of target positions, computes predicted beam patterns at each radar
    position and compares with observed azimuth spectra.

    Parameters:
        n_targets: number of targets to fit (1 or 2)
        az_cuts: azimuth spectra, shape (n_positions, n_az_bins)
        positions: radar x-positions
        az_axis: azimuth axis in degrees
        arr: MIMO array geometry
        cfg: radar config
        y_fixed: downrange position (from range detection)
        x_range: search grid for x positions

    Returns:
        params: dict with 'x1', 'x2' etc.
        residual: sum of squared errors
    """
    if x_range is None:
        x_range = np.arange(-0.3, 1.2, 0.05)

    if n_targets == 1:
        best_err = np.inf
        best_x = 0
        for x in np.arange(-0.5, 1.5, 0.01):
            total_err = 0
            for i, px in enumerate(positions):
                true_az = np.degrees(np.arctan2(x - px, y_fixed))
                pred = _beam_response(true_az, az_axis, arr, cfg)
                pred_norm = pred / np.max(pred)
                obs_norm = az_cuts[i] / np.max(az_cuts[i])
                total_err += np.sum((pred_norm - obs_norm) ** 2)
            if total_err < best_err:
                best_err = total_err
                best_x = x
        return {'x1': best_x}, best_err

    elif n_targets == 2:
        best_err = np.inf
        best_x1, best_x2 = 0, 0
        for x1 in x_range:
            for x2 in x_range:
                if abs(x1 - x2) < 0.1:
                    continue
                total_err = 0
                for i, px in enumerate(positions):
                    az1 = np.degrees(np.arctan2(x1 - px, y_fixed))
                    az2 = np.degrees(np.arctan2(x2 - px, y_fixed))
                    pred = (_beam_response(az1, az_axis, arr, cfg) +
                            _beam_response(az2, az_axis, arr, cfg))
                    pred_norm = pred / np.max(pred)
                    obs_norm = az_cuts[i] / np.max(az_cuts[i])
                    total_err += np.sum((pred_norm - obs_norm) ** 2)
                if total_err < best_err:
                    best_err = total_err
                    best_x1, best_x2 = x1, x2
        return {'x1': best_x1, 'x2': best_x2}, best_err

    else:
        raise ValueError(f"n_targets={n_targets} not supported (use 1 or 2)")


def model_selection_detect(pos_dir: str = 'results/per_position',
                           target_range: float = 3.0,
                           max_targets: int = 2,
                           x_search_step: float = 0.05) -> Dict:
    """
    Multi-position joint target detection using model selection with BIC.

    For a given range cell, extracts azimuth spectra from all positions,
    then fits models with different target counts (1, 2, ...).
    Uses BIC to select the best model and estimate target positions.

    This method can resolve targets below the beamwidth limit by exploiting
    the variation of target angles across radar positions.

    Parameters:
        pos_dir: directory with pos_XX.npz files
        target_range: downrange distance to analyze (meters)
        max_targets: maximum number of targets to consider
        x_search_step: grid search step for x positions (meters)

    Returns:
        dict with 'n_targets', 'targets', 'bic_values', 'method'
    """
    cfg = RadarConfig()
    arr = MIMOArray()

    # Load azimuth cuts at target range from all positions
    az_cuts = []
    positions = []
    az_axis = None
    range_axis = None

    for i in range(100):
        filepath = os.path.join(pos_dir, f'pos_{i:02d}.npz')
        if not os.path.exists(filepath):
            break
        data = np.load(filepath)
        image = data['image']
        range_axis = data['range_axis']
        az_axis = data['az_axis']
        radar_x = float(data['position'])
        positions.append(radar_x)

        # Extract azimuth cut at target range
        range_mask = range_axis >= 0
        range_show = range_axis[range_mask]
        r_idx = np.argmin(np.abs(range_show - target_range))
        cut = image[range_mask, :][r_idx, :]
        az_cuts.append(10 ** (cut / 10))  # convert to linear power

    positions = np.array(positions)
    az_cuts = np.array(az_cuts)
    n_data = az_cuts.size

    # Fit models with increasing complexity
    x_range = np.arange(-0.3, 1.2, x_search_step)
    bic_values = []
    models = []

    for n_tgt in range(1, max_targets + 1):
        params, residual = _fit_n_targets(n_tgt, az_cuts, positions, az_axis,
                                          arr, cfg, y_fixed=target_range,
                                          x_range=x_range)
        # BIC = n * log(RSS/n) + k * log(n)
        # where k = number of parameters
        bic = n_data * np.log(residual / n_data) + n_tgt * np.log(n_data)
        bic_values.append(bic)
        models.append({'params': params, 'residual': residual, 'n_targets': n_tgt})

    # Select best model (lowest BIC)
    best_idx = int(np.argmin(bic_values))
    best_model = models[best_idx]

    # Extract target positions from best model
    targets = []
    params = best_model['params']
    for key in sorted(params.keys()):
        if key.startswith('x'):
            targets.append({
                'x': params[key],
                'y': target_range,
                'power': 0.0,  # not estimated in this method
                'count': len(positions),
            })

    return {
        'n_targets': best_model['n_targets'],
        'targets': targets,
        'bic_values': bic_values,
        'models': models,
        'positions': positions.tolist(),
        'method': 'model_selection',
    }

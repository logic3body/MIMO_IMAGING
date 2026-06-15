"""
Target detection from multiple radar position images.
Detects targets via peak detection + cross-image clustering.
"""
import numpy as np
import os
from typing import List, Dict, Tuple
from config import RadarConfig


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

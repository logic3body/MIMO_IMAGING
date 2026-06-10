"""
Visualization utilities for MIMO radar multi-position imaging results.
All plot titles and labels are in English (per user preference).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend
import matplotlib.pyplot as plt
from typing import Dict, List


def plot_single_position_result(result: dict, cfg, sim,
                                save_dir: str = 'results'):
    """
    Plot imaging result for a single radar position.

    Creates two subplots:
    - 2D range-azimuth image (pseudocolor)
    - Range profile (azimuth-integrated)
    """
    image_db = result['image']
    range_axis = result['range_axis']
    az_axis = result['az_axis']
    pos_x = result['position']
    pos_idx = result.get('pos_index', 0)

    # Dynamic range for display
    vmax = np.max(image_db)
    vmin = vmax - 40  # 40 dB dynamic range

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # --- 2D Range-Azimuth Image ---
    ax = axes[0]
    # Only show positive range
    range_mask = range_axis >= 0
    img_show = image_db[range_mask, :]
    range_show = range_axis[range_mask]

    extent = [az_axis[0], az_axis[-1], range_show[0], range_show[-1]]
    im = ax.imshow(img_show, aspect='auto', origin='lower',
                   extent=extent, vmin=vmin, vmax=vmax, cmap='jet')
    ax.set_xlabel('Azimuth Angle (deg)')
    ax.set_ylabel('Range (m)')
    ax.set_title(f'Range-Azimuth Image  |  Position: x={pos_x:.2f} m')
    plt.colorbar(im, ax=ax, label='Power (dB)')

    # --- Range Profile ---
    ax = axes[1]
    range_profile = np.max(image_db[range_mask, :], axis=1)  # Peak over azimuth
    ax.plot(range_show, range_profile, 'b-', linewidth=0.8)
    ax.set_xlabel('Range (m)')
    ax.set_ylabel('Power (dB)')
    ax.set_title(f'Range Profile (Azimuth Peak)  |  Position: x={pos_x:.2f} m')
    ax.set_xlim([range_show[0], range_show[-1]])
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    save_path = os.path.join(save_dir, f'single_pos_{pos_idx:02d}.png')
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")


def plot_all_positions_summary(results: dict, cfg, sim,
                                save_dir: str = 'results'):
    """
    Plot a grid showing range-azimuth images for all positions.
    """
    n_pos = len(results)
    cols = min(5, n_pos)
    rows = (n_pos + cols - 1) // cols

    fig, axes = plt.subplots(rows, cols, figsize=(4 * cols, 4 * rows))
    if n_pos == 1:
        axes = np.array([[axes]])
    elif rows == 1:
        axes = axes.reshape(1, -1)

    # Global dynamic range
    all_images = [r['image'] for r in results.values()]
    vmax = max(np.max(img) for img in all_images)
    vmin = vmax - 40

    range_axis = list(results.values())[0]['range_axis']
    az_axis = list(results.values())[0]['az_axis']
    range_mask = range_axis >= 0
    range_show = range_axis[range_mask]
    extent = [az_axis[0], az_axis[-1], range_show[0], range_show[-1]]

    for i, (key, result) in enumerate(results.items()):
        row, col = divmod(i, cols)
        ax = axes[row, col]
        img_show = result['image'][range_mask, :]
        ax.imshow(img_show, aspect='auto', origin='lower',
                  extent=extent, vmin=vmin, vmax=vmax, cmap='jet')
        ax.set_title(f"x={result['position']:.2f} m", fontsize=10)
        if row == rows - 1:
            ax.set_xlabel('Azimuth (deg)')
        if col == 0:
            ax.set_ylabel('Range (m)')

    # Hide unused subplots
    for i in range(n_pos, rows * cols):
        row, col = divmod(i, cols)
        axes[row, col].set_visible(False)

    fig.suptitle(f'MIMO Radar Imaging at {n_pos} Positions '
                 f'({sim.position_spacing*100:.0f} cm spacing)',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    save_path = os.path.join(save_dir, 'all_positions_summary.png')
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")


def plot_position_comparison(results: dict, indices: List[int],
                              cfg, sim, save_dir: str = 'results'):
    """
    Compare range profiles and azimuth cuts across selected positions.
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    range_axis = list(results.values())[0]['range_axis']
    az_axis = list(results.values())[0]['az_axis']
    range_mask = range_axis >= 0
    range_show = range_axis[range_mask]

    colors = plt.cm.tab10(np.linspace(0, 1, len(indices)))

    # --- Range profiles comparison ---
    ax = axes[0]
    for j, idx in enumerate(indices):
        key = f'pos_{idx:02d}'
        result = results[key]
        range_prof = np.max(result['image'][range_mask, :], axis=1)
        ax.plot(range_show, range_prof, color=colors[j], linewidth=0.8,
                label=f"x={result['position']:.2f} m")
    ax.set_xlabel('Range (m)')
    ax.set_ylabel('Power (dB)')
    ax.set_title('Range Profile Comparison')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # --- Azimuth cuts at target range ---
    ax = axes[1]
    # Find the range bin with the highest peak across all positions
    peak_ranges = []
    for idx in indices:
        key = f'pos_{idx:02d}'
        img = results[key]['image'][range_mask, :]
        peak_range_idx = np.unravel_index(np.argmax(img), img.shape)[0]
        peak_ranges.append(range_show[peak_range_idx])
    target_range = np.median(peak_ranges)
    range_bin = np.argmin(np.abs(range_show - target_range))

    for j, idx in enumerate(indices):
        key = f'pos_{idx:02d}'
        result = results[key]
        az_cut = result['image'][range_mask, :][range_bin, :]
        ax.plot(az_axis, az_cut, color=colors[j], linewidth=0.8,
                label=f"x={result['position']:.2f} m")
    ax.set_xlabel('Azimuth Angle (deg)')
    ax.set_ylabel('Power (dB)')
    ax.set_title(f'Azimuth Cut at R={target_range:.2f} m')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    save_path = os.path.join(save_dir, 'position_comparison.png')
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {save_path}")

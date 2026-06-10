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

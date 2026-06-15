"""
Entry script: run target detection and compare with ground truth.
"""
import os
import sys
import numpy as np
import argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scene import create_default_scene
from target_detector import detect_targets, model_selection_detect


def print_results(result: dict, scene=None):
    """Print detection results and optionally compare with ground truth."""
    print("=" * 50)
    print("Target Detection Results")
    print("=" * 50)
    print(f"Detected {result['n_targets']} targets:")
    print()

    for i, t in enumerate(result['targets']):
        print(f"Target {i+1}: x={t['x']:+.2f} m, y={t['y']:.2f} m  "
              f"(detections: {t['count']}/{len(result['positions'])}, "
              f"avg power: {t['power']:.1f} dB)")

    if scene is not None:
        print()
        print(f"Ground truth: {scene.n_targets} targets")
        for t in scene.targets:
            print(f"  {t.name}: x={t.x:+.3f} m, y={t.y:.3f} m")

        # Match detected targets to ground truth
        print()
        errors = []
        for i, det in enumerate(result['targets']):
            best_dist = float('inf')
            best_gt = None
            for gt in scene.targets:
                dist = np.sqrt((det['x'] - gt.x)**2 + (det['y'] - gt.y)**2)
                if dist < best_dist:
                    best_dist = dist
                    best_gt = gt
            errors.append(best_dist)
            if best_gt:
                print(f"  Detected {i+1} -> {best_gt.name} (error: {best_dist:.3f} m)")

        if errors:
            print(f"\nPosition error: max={max(errors):.3f} m, mean={np.mean(errors):.3f} m")


def plot_results(result: dict, scene=None,
                 save_path: str = 'results/detection_results.png'):
    """Plot detection results with ground truth."""
    fig, ax = plt.subplots(figsize=(10, 8))

    positions = result['positions']

    # Radar positions
    ax.scatter(positions, np.zeros_like(positions), marker='s', s=60,
               c='blue', zorder=5, label='Radar positions')

    if scene is not None:
        # Ground truth
        gt_x = [t.x for t in scene.targets]
        gt_y = [t.y for t in scene.targets]
        ax.scatter(gt_x, gt_y, marker='*', s=200, c='red', zorder=6,
                   edgecolors='k', linewidths=0.5, label='Ground truth')
        for t in scene.targets:
            ax.annotate(t.name, (t.x + 0.05, t.y), fontsize=9,
                        fontweight='bold', color='red')

    # Detected targets
    det_x = [t['x'] for t in result['targets']]
    det_y = [t['y'] for t in result['targets']]
    ax.scatter(det_x, det_y, marker='o', s=100, facecolors='none',
               edgecolors='lime', linewidths=2, zorder=7, label='Detected')
    for i, t in enumerate(result['targets']):
        ax.annotate(f'D{i+1}', (t['x'] + 0.05, t['y'] - 0.15), fontsize=9,
                    color='lime', fontweight='bold')

    # Error lines
    if scene is not None:
        for det in result['targets']:
            best_dist = float('inf')
            best_gt = None
            for gt in scene.targets:
                dist = np.sqrt((det['x'] - gt.x)**2 + (det['y'] - gt.y)**2)
                if dist < best_dist:
                    best_dist = dist
                    best_gt = gt
            if best_gt:
                ax.plot([det['x'], best_gt.x], [det['y'], best_gt.y],
                        'k--', alpha=0.3, linewidth=0.8)

    ax.set_xlabel('Cross-range x (m)')
    ax.set_ylabel('Downrange y (m)')
    ax.set_title(f'Target Detection: {result["n_targets"]} targets found')
    ax.legend(loc='upper left')
    ax.grid(True, alpha=0.3)
    ax.set_aspect('equal')

    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.tight_layout()
    plt.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"\nSaved: {save_path}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Target detection from radar images')
    parser.add_argument('--input-dir', type=str, default='results/per_position',
                        help='Input directory with pos_XX.npz files')
    parser.add_argument('--method', type=str, default='peak',
                        choices=['peak', 'model'],
                        help='Detection method: peak (simple) or model (BIC super-resolution)')
    parser.add_argument('--threshold', type=float, default=-10.0,
                        help='Detection threshold in dB (peak method only)')
    parser.add_argument('--cluster-dist', type=float, default=0.5,
                        help='Clustering distance in meters (peak method only)')
    parser.add_argument('--target-range', type=float, default=3.0,
                        help='Target downrange distance in meters (model method only)')
    parser.add_argument('--max-targets', type=int, default=2,
                        help='Max targets to consider (model method only)')
    parser.add_argument('--no-plot', action='store_true',
                        help='Skip visualization')

    args = parser.parse_args()

    # Run detection
    if args.method == 'peak':
        result = detect_targets(pos_dir=args.input_dir,
                                threshold_db=args.threshold,
                                cluster_dist=args.cluster_dist)
    elif args.method == 'model':
        result = model_selection_detect(pos_dir=args.input_dir,
                                        target_range=args.target_range,
                                        max_targets=args.max_targets)

    # Load ground truth
    scene = create_default_scene()

    # Print results
    print_results(result, scene)

    # Plot
    if not args.no_plot:
        plot_results(result, scene)

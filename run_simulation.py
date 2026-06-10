"""
Main simulation script: MIMO radar multi-position independent imaging.

Workflow:
1. Set up radar, array, and scene parameters
2. For each of 10 radar positions (10 cm spacing along x-axis):
   a. Simulate FMCW dechirped echoes
   b. Perform range compression + azimuth beamforming
   c. Save imaging results
3. Generate summary visualization
"""
import os
import sys
import numpy as np
import time

from config import RadarConfig, MIMOArray, SimulationConfig
from scene import TargetScene, create_default_scene
from echo_simulator import simulate_echo, simulate_all_positions
from imaging import form_image
from visualize import (plot_single_position_result, plot_all_positions_summary,
                       plot_position_comparison)


def run_simulation(scene: TargetScene = None, method: str = 'dfft',
                   add_noise: bool = True) -> dict:
    """
    Run the full multi-position MIMO radar imaging simulation.

    Parameters:
        scene: target scene (default: 4-point scene)
        method: azimuth beamforming method ('dfft', 'capon', 'music')
        add_noise: whether to add noise to echoes

    Returns:
        results: dict with keys 'pos_0', 'pos_1', ... each containing
                 'image', 'range_axis', 'az_axis', 'position', 'echo'
    """
    # --- Configuration ---
    cfg = RadarConfig()
    arr = MIMOArray()
    sim = SimulationConfig()

    if scene is None:
        scene = create_default_scene()

    positions = sim.positions
    os.makedirs(sim.output_dir, exist_ok=True)

    print("=" * 60)
    print("MIMO Radar Multi-Position Imaging Simulation")
    print("=" * 60)
    print(f"Radar: {cfg.f0/1e9:.0f} GHz, BW={cfg.bw/1e6:.0f} MHz, {arr.n_virtual} virtual channels")
    print(f"Range resolution: {cfg.range_res:.3f} m")
    print(f"Azimuth bins: {sim.n_azimuth_bins}, coverage: ±{sim.azimuth_deg_range/2:.0f}°")
    print(f"Beamforming: {method.upper()}")
    print(f"Positions: {len(positions)} × {sim.position_spacing*100:.0f} cm spacing")
    print(f"SNR: {sim.snr_db:.0f} dB")
    print(f"Scene: {scene.n_targets} targets")
    print("-" * 60)
    print(scene)
    print("-" * 60)

    results = {}
    total_start = time.time()

    for i, pos_x in enumerate(positions):
        print(f"\n[Position {i+1}/{len(positions)}] x = {pos_x:.3f} m")
        t0 = time.time()

        # Step 1: Simulate echo
        echo = simulate_echo(cfg, arr, scene, pos_x,
                             add_noise=add_noise, snr_db=sim.snr_db)

        # Step 2: Form image
        image_db, range_axis, az_axis = form_image(echo, cfg, arr, sim, method=method)

        # Step 3: Save results
        result = {
            'image': image_db,
            'range_axis': range_axis,
            'az_axis': az_axis,
            'position': pos_x,
            'echo': echo,
            'method': method,
            'snr_db': sim.snr_db,
            'pos_index': i,
        }
        results[f'pos_{i:02d}'] = result

        # Save to file
        save_path = os.path.join(sim.output_dir, f'pos_{i:02d}.npz')
        np.savez_compressed(save_path,
                            image=image_db,
                            range_axis=range_axis,
                            az_axis=az_axis,
                            position=pos_x,
                            echo_real=echo.real,
                            echo_imag=echo.imag,
                            method=method,
                            snr_db=sim.snr_db)

        elapsed = time.time() - t0
        print(f"  Echo shape: {echo.shape}, Image shape: {image_db.shape}")
        print(f"  Saved: {save_path}  ({elapsed:.2f} s)")

    total_elapsed = time.time() - total_start
    print(f"\n{'=' * 60}")
    print(f"Simulation complete. Total time: {total_elapsed:.1f} s")
    print(f"Results saved to: {sim.output_dir}/")
    print(f"{'=' * 60}")

    return results


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description='MIMO radar multi-position imaging simulation')
    parser.add_argument('--method', type=str, default='dfft',
                        choices=['dfft', 'capon', 'music'],
                        help='Azimuth beamforming method')
    parser.add_argument('--no-noise', action='store_true',
                        help='Disable noise in echo simulation')
    parser.add_argument('--snr', type=float, default=30.0,
                        help='Signal-to-noise ratio in dB')
    parser.add_argument('--positions', type=int, default=10,
                        help='Number of radar positions')
    parser.add_argument('--spacing', type=float, default=0.1,
                        help='Position spacing in meters')
    parser.add_argument('--no-plot', action='store_true',
                        help='Skip visualization')

    args = parser.parse_args()

    # Apply command-line overrides
    if args.snr != 30.0:
        from config import SimulationConfig
        SimulationConfig.snr_db = args.snr
    if args.positions != 10:
        SimulationConfig.n_positions = args.positions
    if args.spacing != 0.1:
        SimulationConfig.position_spacing = args.spacing

    # Run simulation
    results = run_simulation(method=args.method, add_noise=not args.no_noise)

    # Generate visualizations
    if not args.no_plot:
        print("\nGenerating visualizations...")
        cfg = RadarConfig()
        arr = MIMOArray()
        sim = SimulationConfig()

        # Single position result (first position)
        plot_single_position_result(results['pos_00'], cfg, sim)

        # All positions summary
        plot_all_positions_summary(results, cfg, sim)

        # Position comparison (if enough positions)
        if len(results) >= 3:
            indices = [0, len(results) // 2, len(results) - 1]
            plot_position_comparison(results, indices, cfg, sim)

        print("Plots saved to results/")

"""
Main script: multi-position synthetic virtual array simulation.

Compares per-position independent imaging vs synthetic array fusion.
"""
import os
import sys
import numpy as np
import time
import argparse

from config import RadarConfig, MIMOArray, SimulationConfig
from scene import TargetScene, create_default_scene
from echo_simulator import simulate_echo
from imaging import form_image, form_image_synthetic
from synthetic_array import (estimate_target_position, compute_phase_compensation,
                              fuse_echoes, pga_autofocus)
from visualize_synthetic import (plot_doa_comparison, plot_image_comparison,
                                  plot_autofocus_convergence, plot_incoherent_vs_coherent)


def run_synthetic_simulation(scene: TargetScene = None, method: str = 'music',
                             add_noise: bool = True, use_autofocus: bool = True,
                             max_iter: int = 20) -> dict:
    """
    Run the full synthetic virtual array simulation.

    Returns dict with keys:
        - per_position: list of per-position imaging results
        - synthetic_image: fused image (no autofocus)
        - synthetic_image_af: fused image (with autofocus, if enabled)
        - incoherent_image: magnitude-averaged image
        - fused_echo: raw fused echo
        - convergence_history: PGA convergence data
    """
    cfg = RadarConfig()
    arr = MIMOArray()
    sim = SimulationConfig()

    if scene is None:
        scene = create_default_scene()

    positions = sim.positions
    os.makedirs(sim.output_dir, exist_ok=True)

    print("=" * 60)
    print("MIMO Radar Synthetic Virtual Array Simulation")
    print("=" * 60)
    print(f"Radar: {cfg.f0/1e9:.0f} GHz, BW={cfg.bw/1e6:.0f} MHz")
    print(f"Physical array: {arr.n_virtual} virtual channels")
    print(f"Positions: {len(positions)} x {sim.position_spacing*100:.0f} cm spacing")
    print(f"Synthetic array: {arr.n_virtual * len(positions)} virtual channels")
    print(f"Beamforming: {method.upper()}")
    print(f"Autofocus: {'ON' if use_autofocus else 'OFF'}")
    print(f"Scene: {scene.n_targets} targets")
    print("-" * 60)
    print(scene)
    print("-" * 60)

    results = {}
    total_start = time.time()

    # === Step 1: Simulate echoes for all positions ===
    print("\n[Step 1] Simulating echoes...")
    echo_list = []
    per_position_results = []
    for i, pos_x in enumerate(positions):
        echo = simulate_echo(cfg, arr, scene, pos_x, add_noise=add_noise, snr_db=sim.snr_db)
        echo_list.append(echo)

        # Per-position imaging (baseline)
        image_db, range_axis, az_axis = form_image(echo, cfg, arr, sim, method=method)
        per_position_results.append({
            'image': image_db,
            'range_axis': range_axis,
            'az_axis': az_axis,
            'position': pos_x,
        })
        print(f"  Position {i+1}: x={pos_x:.3f} m, echo shape {echo.shape}")

    results['per_position'] = per_position_results

    # === Step 2: Estimate target position from position 0 ===
    print("\n[Step 2] Estimating dominant target position...")
    tx, ty = estimate_target_position(echo_list[0], cfg, arr, sim, radar_x=positions[0])
    print(f"  Estimated target: ({tx:.3f}, {ty:.3f}) m")

    # === Step 3: Phase compensation and fusion ===
    print("\n[Step 3] Phase compensation and echo fusion...")
    comp_factors = compute_phase_compensation(cfg, positions, tx, ty)
    fused_echo, fused_virtual_pos = fuse_echoes(echo_list, comp_factors, arr, positions)
    print(f"  Fused echo shape: {fused_echo.shape}")
    print(f"  Fused array aperture: {np.ptp(fused_virtual_pos)*100:.1f} cm")

    # === Step 4: Synthetic imaging (no autofocus) ===
    print("\n[Step 4] Synthetic array imaging (no autofocus)...")
    t0 = time.time()
    image_synth, range_axis_synth, az_axis_synth = form_image_synthetic(
        fused_echo, cfg, fused_virtual_pos, sim, method=method)
    print(f"  Image shape: {image_synth.shape}  ({time.time()-t0:.1f} s)")
    results['synthetic_image'] = image_synth

    # === Step 5: Incoherent fusion (baseline) ===
    print("\n[Step 5] Incoherent fusion baseline...")
    incoherent_images = []
    for res in per_position_results:
        img_linear = 10 ** (res['image'] / 10)
        incoherent_images.append(img_linear)
    incoherent_avg = np.mean(incoherent_images, axis=0)
    incoherent_db = 10 * np.log10(incoherent_avg + 1e-20)
    results['incoherent_image'] = incoherent_db

    # === Step 6: PGA Autofocus ===
    results['convergence_history'] = []
    if use_autofocus:
        print("\n[Step 6] PGA Autofocus...")
        t0 = time.time()
        corrected_echo, conv_history = pga_autofocus(
            fused_echo, cfg, fused_virtual_pos,
            n_fft=sim.n_range_fft, max_iter=max_iter)
        print(f"  Iterations: {len(conv_history)}  ({time.time()-t0:.1f} s)")
        print(f"  Convergence: {[f'{h:.4f}' for h in conv_history]}")
        results['convergence_history'] = conv_history

        # Imaging with autofocus-corrected echo
        image_synth_af, _, _ = form_image_synthetic(
            corrected_echo, cfg, fused_virtual_pos, sim, method=method)
        results['synthetic_image_af'] = image_synth_af
    else:
        print("\n[Step 6] Autofocus skipped.")

    # === Step 7: Save results ===
    print("\n[Step 7] Saving results...")
    save_path = os.path.join(sim.output_dir, 'synthetic_results.npz')
    np.savez_compressed(save_path,
                        synthetic_image=image_synth,
                        incoherent_image=incoherent_db,
                        range_axis=range_axis_synth,
                        az_axis=az_axis_synth,
                        fused_echo_real=fused_echo.real,
                        fused_echo_imag=fused_echo.imag,
                        fused_virtual_pos=fused_virtual_pos,
                        method=method)
    print(f"  Saved: {save_path}")

    # === Step 8: Visualization ===
    print("\n[Step 8] Generating visualizations...")

    # DOA comparison (at peak range of strongest target)
    single_image = per_position_results[0]['image']
    range_mask = range_axis_synth >= 0
    peak_range_idx = np.unravel_index(np.argmax(image_synth[range_mask, :]),
                                       image_synth[range_mask, :].shape)[0]
    plot_doa_comparison(single_image[range_mask, :], image_synth[range_mask, :],
                        az_axis_synth, peak_range_idx)

    # Image comparison
    plot_image_comparison(single_image, image_synth,
                          range_axis_synth, az_axis_synth, positions[0])

    # Autofocus convergence
    if results['convergence_history']:
        plot_autofocus_convergence(results['convergence_history'])

    # Incoherent vs coherent
    plot_incoherent_vs_coherent(incoherent_db, image_synth,
                                range_axis_synth, az_axis_synth)

    total_elapsed = time.time() - total_start
    print(f"\n{'=' * 60}")
    print(f"Simulation complete. Total time: {total_elapsed:.1f} s")
    print(f"{'=' * 60}")

    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Synthetic virtual array simulation')
    parser.add_argument('--method', type=str, default='music',
                        choices=['dfft', 'capon', 'music'],
                        help='Azimuth beamforming method')
    parser.add_argument('--no-autofocus', action='store_true',
                        help='Skip PGA autofocus iteration')
    parser.add_argument('--max-iter', type=int, default=20,
                        help='Max autofocus iterations')
    parser.add_argument('--no-noise', action='store_true',
                        help='Disable noise')
    parser.add_argument('--snr', type=float, default=30.0,
                        help='SNR in dB')
    parser.add_argument('--no-plot', action='store_true',
                        help='Skip visualization')

    args = parser.parse_args()
    run_synthetic_simulation(method=args.method,
                             add_noise=not args.no_noise,
                             use_autofocus=not args.no_autofocus,
                             max_iter=args.max_iter)

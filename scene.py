"""
Target scene definition for MIMO radar simulation.
Targets are defined by (x, y) position and radar cross-section (RCS).
"""
import numpy as np
from dataclasses import dataclass, field
from typing import List, Tuple


@dataclass
class PointTarget:
    """A single point scatterer."""
    x: float          # x-position in global coordinates (m)
    y: float          # y-position in global coordinates (m) — downrange
    rcs: float = 1.0  # Radar cross-section (linear scale, m^2)
    name: str = ''    # Optional label

    @property
    def pos(self) -> np.ndarray:
        return np.array([self.x, self.y])


@dataclass
class TargetScene:
    """Collection of point targets forming the imaging scene."""
    targets: List[PointTarget] = field(default_factory=list)

    def add_target(self, x: float, y: float, rcs: float = 1.0, name: str = ''):
        self.targets.append(PointTarget(x, y, rcs, name))

    @property
    def n_targets(self) -> int:
        return len(self.targets)

    def get_range_and_angle(self, radar_x: float) -> Tuple[np.ndarray, np.ndarray]:
        """
        Compute range and azimuth angle from radar at (radar_x, 0) to each target.

        Coordinate system:
            x-axis: parallel to array (cross-range)
            y-axis: downrange (radar looks along +y)
            Radar is at (radar_x, 0)

        Parameters:
            radar_x: x-coordinate of the radar position (m)

        Returns:
            ranges: array of ranges (m), shape (N,)
            angles_rad: array of azimuth angles (rad), shape (N,)
                        angle = atan2(target_x - radar_x, target_y)
        """
        dx = np.array([t.x - radar_x for t in self.targets])
        dy = np.array([t.y for t in self.targets])  # y is always positive (downrange)
        ranges = np.sqrt(dx**2 + dy**2)
        angles_rad = np.arctan2(dx, dy)  # angle from boresight
        return ranges, angles_rad

    def __repr__(self):
        lines = [f"TargetScene: {self.n_targets} targets"]
        for i, t in enumerate(self.targets):
            label = t.name if t.name else f"target_{i}"
            lines.append(f"  {label}: x={t.x:.3f} m, y={t.y:.3f} m, rcs={t.rcs:.2f}")
        return '\n'.join(lines)


def create_default_scene() -> TargetScene:
    """
    Create a default test scene with 4 point targets.

    Layout designed to test azimuth resolution:
    - T1 & T2: same range (3 m), small azimuth separation (0.1 m ≈ 1.9°)
    - T3: same azimuth as T1, different range (5 m)
    - T4: same azimuth as T1, far range (7 m)

    Coordinate system: x = cross-range, y = downrange (radar looks along +y)
    """
    scene = TargetScene()
    scene.add_target(x=0.0,   y=3.0,  rcs=1.0,  name='T1')  # Reference, boresight
    scene.add_target(x=0.1,   y=3.0,  rcs=1.0,  name='T2')  # Same range as T1, 0.1m right
    scene.add_target(x=0.0,   y=5.0,  rcs=1.0,  name='T3')  # Same azimuth as T1, 5 m
    scene.add_target(x=0.0,   y=7.0,  rcs=1.0,  name='T4')  # Same azimuth as T1, 7 m
    return scene


if __name__ == '__main__':
    scene = create_default_scene()
    print(scene)
    print()
    # Show ranges/angles from radar at x=0
    ranges, angles = scene.get_range_and_angle(radar_x=0.0)
    for i, t in enumerate(scene.targets):
        print(f"  {t.name}: R={ranges[i]:.3f} m, theta={np.degrees(angles[i]):.2f} deg")

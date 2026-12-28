"""Kinematics of the four-bar hinge.

The shank carries pivots S1 and S2, the thigh carries T1 and T2. Two links join them:
link A (S1-T1) runs on the leg side of the ears, link B (S2-T2) on the outside.
Flexion rotates the thigh clockwise in the hinge frame (x back, y up).
"""
import math
from dataclasses import dataclass

import numpy as np
import shapely.affinity as affinity

from .config import KNEE_CENTRE


def rotation(angle_rad):
    """Counter-clockwise 2x2 rotation matrix."""
    c, s = math.cos(angle_rad), math.sin(angle_rad)
    return np.array([[c, -s], [s, c]])


@dataclass(frozen=True)
class FourBar:
    S1: np.ndarray
    S2: np.ndarray
    T1: np.ndarray
    T2: np.ndarray

    @classmethod
    def from_params(cls, hinge):
        return cls(*(np.array(hinge['pivots'][k], float) for k in ('S1', 'S2', 'T1', 'T2')))

    def pivot(self, name):
        return getattr(self, name)

    @property
    def link_lengths(self):
        return dict(A=float(np.linalg.norm(self.T1 - self.S1)),
                    B=float(np.linalg.norm(self.T2 - self.S2)))

    def solve(self, angles_deg):
        """Thigh shift and the thigh pivots in the shank frame, one row per model angle."""
        phi = np.radians(np.atleast_1d(np.asarray(angles_deg, float)))
        c, s = np.cos(phi), np.sin(phi)

        def rotated(p):
            return np.stack([c * p[0] + s * p[1], -s * p[0] + c * p[1]], axis=-1)

        # The shift lies on two circles, because each link keeps its length.
        middle, half_chord = self._intersect(self.S1 - rotated(self.T1), self.S2 - rotated(self.T2))
        # Of the two assembly branches we need the one with zero shift at model angle 0.
        middle0, half_chord0 = self._intersect((self.S1 - self.T1)[None], (self.S2 - self.T2)[None])
        branch = np.sign(-(middle0 * half_chord0).sum()) or 1.0
        shift = middle + branch * half_chord
        return shift, rotated(self.T1) + shift, rotated(self.T2) + shift

    def _intersect(self, centre1, centre2):
        """Middle of the common chord and the half-chord vector of the two circles."""
        r1, r2 = self.link_lengths.values()
        d = centre2 - centre1
        dist = np.linalg.norm(d, axis=-1)
        along = (r1 ** 2 - r2 ** 2 + dist ** 2) / (2 * dist)
        height_sq = r1 ** 2 - along ** 2
        if (height_sq < 0).any():
            raise ValueError('the linkage cannot be assembled at one of the angles')
        normal = np.stack([-d[..., 1], d[..., 0]], axis=-1) / dist[..., None]
        middle = centre1 + (along / dist)[..., None] * d
        return middle, np.sqrt(height_sq)[..., None] * normal

    def link_angles(self, angles_deg):
        """Direction of links A and B in the shank frame, rad; shape (n, 2)."""
        _, t1, t2 = self.solve(angles_deg)
        a, b = t1 - self.S1, t2 - self.S2
        return np.stack([np.arctan2(a[:, 1], a[:, 0]), np.arctan2(b[:, 1], b[:, 0])], axis=1)

    def link_angle_sine(self, angles_deg):
        """|sin| of the angle between the links. Below 0.5 the forces in the links grow fast."""
        angles = self.link_angles(angles_deg)
        return np.abs(np.sin(angles[:, 1] - angles[:, 0]))

    def links_at(self, angle_deg):
        """{link: (pivot on the shank, direction in rad)} at one model angle."""
        a, b = self.link_angles([angle_deg])[0]
        return dict(A=(self.S1, a), B=(self.S2, b))

    def shank_pose(self, angle_deg):
        """Shank frame -> thigh frame, both brace frames: p' = R p + offset."""
        turn = rotation(math.radians(angle_deg))
        shift = self.solve([angle_deg])[0][0]
        return turn, KNEE_CENTRE - turn @ KNEE_CENTRE - turn @ shift

    def rotation_centre(self, angle_deg, shift):
        """Instant centre of rotation in the thigh frame: where the two link lines cross."""
        s1, s2 = (point_to_thigh(p, angle_deg, shift) for p in (self.S1, self.S2))
        k = np.linalg.solve(np.array([self.T1 - s1, s2 - self.T2]).T, s2 - s1)[0]
        return s1 + (self.T1 - s1) * k


def to_thigh(geometry, angle_deg, shift):
    """Shapely geometry from the shank frame to the thigh frame at a model angle."""
    c, s = math.cos(math.radians(angle_deg)), math.sin(math.radians(angle_deg))
    offset = -(c * shift[0] - s * shift[1]), -(s * shift[0] + c * shift[1])
    return affinity.affine_transform(geometry, [c, -s, s, c, *offset])


def to_shank(geometry, angle_deg, shift):
    """Shapely geometry from the thigh frame to the shank frame at a model angle."""
    c, s = math.cos(math.radians(angle_deg)), math.sin(math.radians(angle_deg))
    return affinity.affine_transform(geometry, [c, s, -s, c, *shift])


def point_to_thigh(point, angle_deg, shift):
    return rotation(math.radians(angle_deg)) @ (np.asarray(point) - np.asarray(shift))


def move(points, turn, offset):
    """Apply an in-plane motion to (n, 3) points; z stays."""
    return np.c_[points[:, :2] @ turn.T + offset, points[:, 2]]

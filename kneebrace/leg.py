"""The scanned leg, split into a thigh and a shank that bend together with the brace.

There is one scan, of a bent knee. The thigh stays fixed in the brace frame, the shank is carried
by the hinge. Near the knee the skin changes shape in a way a single scan cannot show, so the two
parts are blended smoothly there. That zone is an approximation.
"""
import math

import numpy as np
import trimesh

from .config import DATA
from .kinematics import move

SCAN_CUT_MARGIN = 1.5      # the scan ends with a flat cap; points this close to it are not skin
BLEND_MM = 60.0            # length of the smooth transition between the thigh and the shank


def smoothstep(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


class Leg:
    def __init__(self, design, linkage):
        p = design.params['leg']
        self.linkage = linkage
        self.mesh = trimesh.load(DATA / p['scan'])
        self.mesh.merge_vertices()
        trimesh.repair.fix_normals(self.mesh)
        self.vertices = np.asarray(self.mesh.vertices)
        self.scan_end = self.vertices[:, 0].max()

        self.knee = np.array(p['knee_in_scan'])
        self.knee_in_brace = np.array(p['knee_in_brace'])
        self.thigh_axes = np.array(p['thigh_axes'])                    # rows: back, up, across
        turn, offset = linkage.shank_pose(p['model_angle_deg'])
        turn3 = np.eye(3)
        turn3[:2, :2] = turn
        self.shank_axes = turn3.T @ self.thigh_axes
        self.knee_in_shank = (self.knee_in_brace - np.r_[offset, 0.]) @ turn3
        between = self.thigh_axes[1] + self.shank_axes[1]
        self.up = between / np.linalg.norm(between)
        self.segment_axes = {k: np.array(v) for k, v in p['segment_axes'].items()}

    def thigh(self, points):
        """Scan points as part of the thigh, brace frame."""
        return (points - self.knee) @ self.thigh_axes.T + self.knee_in_brace

    def shank(self, points):
        """Scan points as part of the shank, brace frame at model angle 0."""
        return (points - self.knee) @ self.shank_axes.T + self.knee_in_shank

    def thigh_share(self, points):
        """1 on the thigh, 0 on the shank, smooth in between."""
        return smoothstep(((points - self.knee) @ self.up) / BLEND_MM + .5)

    def at(self, angle_deg, points):
        """Scan points on the leg bent to a model angle, brace frame."""
        turn, offset = self.linkage.shank_pose(angle_deg)
        share = self.thigh_share(points)[:, None]
        return share * self.thigh(points) + (1 - share) * move(self.shank(points), turn, offset)

    def sample(self, count=400_000):
        """Even random points on the skin with outward normals, scan frame."""
        points, faces = trimesh.sample.sample_surface(self.mesh, count, seed=0)
        keep = points[:, 0] < self.scan_end - SCAN_CUT_MARGIN
        return points[keep], self.mesh.face_normals[faces][keep]

    def segment_angles(self, angle_deg):
        """Flexion between the thigh and shank axes and the lean of the leg from vertical, deg."""
        turn, _ = self.linkage.shank_pose(angle_deg)
        thigh = (self.thigh_axes @ self.segment_axes['thigh'])[:2]
        shank = turn @ (self.shank_axes @ -self.segment_axes['shank'])[:2]
        a, b = (math.degrees(math.atan2(*v)) for v in (thigh, shank))
        return a - b, (a + b) / 2

    def viewer_mesh(self, cell=4.0, below_knee=250.0):
        """Light mesh for the viewer: vertices as thigh, as shank, the thigh share and faces."""
        faces = self.mesh.faces[self.mesh.triangles_center[:, 1] > self.knee[1] - below_knee]
        used, faces = np.unique(faces, return_inverse=True)
        vertices, faces = self.vertices[used], faces.reshape(-1, 3)
        _, index = np.unique(np.round(vertices / cell).astype(int), axis=0, return_inverse=True)
        index = index.ravel()
        count = np.bincount(index)
        merged = np.stack([np.bincount(index, vertices[:, k]) / count for k in range(3)], 1)
        faces = index[faces]
        a, b, c = faces.T
        faces = faces[(a != b) & (b != c) & (a != c)]
        return self.thigh(merged), self.shank(merged), self.thigh_share(merged), faces

"""Hinge pads: soft wedges between the steel cup and the knee.

A pad does not move with the hinge, because the cup stands still on the thigh. There are no
adjusters: fit is tuned by choosing a thickness from the series, the same on both sides.
"""
from functools import partial

import numpy as np
import trimesh
from scipy.spatial import Delaunay
from shapely import contains_xy, distance, points as shapely_points
from shapely.geometry import Polygon, box

from .config import KNEE_CENTRE, SIDES
from .curves import cross2, resample
from .hardware import Dimensions, Part


def knee_bulge(design, leg, side, low, high, cell=2.):
    """The most prominent skin under the hinge over the whole range of motion: cells and |z|."""
    sign = SIDES[side]
    skin, _ = leg.sample()
    size = np.ceil((high - low) / cell).astype(int)
    top = np.full(size, -99.)
    for angle in range(int(design.extension_deg), int(design.max_angle_deg) + 1, 10):
        q = leg.at(angle, skin)
        q = q[(q[:, 2] * sign > 25) & (q[:, :2] > low).all(1) & (q[:, :2] < high).all(1)]
        index = np.minimum(((q[:, :2] - low) / cell).astype(int), size - 1)
        np.maximum.at(top, tuple(index.T), q[:, 2] * sign)
    index = np.stack(np.nonzero(top > 0), 1)
    return low + (index + .5) * cell, top[top > 0]


def cushion(outline, back, front, step_lines=()):
    """Closed mesh over an outline between two height functions of (x, y).

    step_lines are rings of points where the height changes abruptly.
    """
    rings = [resample(np.asarray(outline.buffer(-e, 64).exterior.coords), 1.)[:-1]
             for e in (0., .15, .4, .8, 1.3, 1.9, 2.6, 3.4)]
    x0, y0, x1, y1 = outline.bounds
    grid = np.stack(np.meshgrid(np.arange(x0, x1, 1.), np.arange(y0, y1, 1.), indexing='ij'), -1).reshape(-1, 2)
    grid = grid[contains_xy(outline.buffer(-4.), *grid.T)]
    for line in step_lines:
        band = Polygon(line)
        grid = grid[~contains_xy(band.buffer(.45), *grid.T) | contains_xy(band.buffer(-.45), *grid.T)]
    nodes = np.vstack([*rings, grid, *step_lines])
    faces = Delaunay(nodes).simplices
    area = cross2(nodes[faces[:, 1]] - nodes[faces[:, 0]], nodes[faces[:, 2]] - nodes[faces[:, 0]])
    faces, area = faces[np.abs(area) > 1e-9], area[np.abs(area) > 1e-9]
    faces[area < 0] = faces[area < 0][:, ::-1]

    edges = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]).tolist()
    known = {tuple(e) for e in edges}
    border = np.array([e for e in edges if (e[1], e[0]) not in known])
    n = len(nodes)
    wall = np.vstack([np.c_[border[:, 0], border[:, 0] + n, border[:, 1]],
                      np.c_[border[:, 1], border[:, 0] + n, border[:, 1] + n]])
    mesh = trimesh.Trimesh(np.vstack([np.c_[nodes, front(nodes)], np.c_[nodes, back(nodes)]]),
                           np.vstack([faces, faces[:, ::-1] + n, wall]), process=False)
    assert mesh.is_watertight and mesh.is_winding_consistent
    return mesh


class PadBuilder:
    """Pads for both sides. Depth is measured from the hinge plane towards the leg."""

    def __init__(self, design, hinge, leg):
        self.design, self.p = design, design.params['pad']
        self.cup = hinge.cover
        self.cup_face = -Dimensions.of(design).cup[0]
        self.outline = self.cup.buffer(self.p['lip_mm'], 96)
        self.middle = np.array(self.cup.centroid.coords[0])
        pocket = self.cup.buffer(-self.p['fastener_inset_mm'], 64)
        pocket = pocket.intersection(box(-99, -99, 99, self.p['fastener_top_mm']))
        self.pocket = pocket.buffer(-4, 64).buffer(4, 64)

        x0, y0, x1, y1 = self.outline.bounds
        low, high = np.array([x0, y0]) - 4 + KNEE_CENTRE, np.array([x1, y1]) + 4 + KNEE_CENTRE
        self.room = {}                                        # side -> cells and the room under the cup there
        for side in SIDES:
            cells, bulge = knee_bulge(design, leg, side, low, high)
            cells = cells - KNEE_CENTRE
            under = contains_xy(self.cup, *cells.T)
            room = abs(design.hinge_plane[side]) - self.cup_face - bulge
            self.room[side] = cells, room, under
        wanted = np.mean([self.room_in_middle(side) for side in SIDES]) + self.p['press_mm']
        self.thickness = min(self.p['series_mm'], key=lambda t: abs(t - wanted))

    def room_in_middle(self, side):
        cells, room, _ = self.room[side]
        return float(np.median(room[np.hypot(*(cells - self.middle).T) < 10]))

    def wedge(self, q, thickness):
        """Thicker at the bottom, because the leg is narrower there."""
        return np.maximum(thickness + self.p['slope'] * (self.middle[1] - q[:, 1]), self.p['thin_mm'])

    def _front(self, q, thickness):
        """Depth of the face that touches the knee, with a rounded edge."""
        full = self.wedge(q, thickness)
        r = np.minimum(self.p['round_mm'], full - .8)
        from_edge = distance(self.outline.exterior, shapely_points(q))
        return self.cup_face + full - r * (1 - np.sqrt(1 - np.clip(1 - from_edge / r, 0, 1) ** 2))

    def _to_brace(self, mesh, side):
        v = np.asarray(mesh.vertices)
        z = SIDES[side] * (abs(self.design.hinge_plane[side]) - v[:, 2])
        out = trimesh.Trimesh(np.c_[v[:, :2] + KNEE_CENTRE, z], mesh.faces, process=False)
        if out.volume < 0:
            out.invert()
        return out

    def pad(self, side, thickness=None):
        """The pad with a pocket for the hook-and-loop tape."""
        depth = self.p['fastener_mm']
        steps = [resample(np.asarray(self.pocket.buffer(e, 64).exterior.coords), .8)[:-1] for e in (-.15, .15)]

        def back(q):
            return np.where(contains_xy(self.pocket, *q.T), self.cup_face + depth, self.cup_face + .02)

        front = partial(self._front, thickness=thickness or self.thickness)
        return self._to_brace(cushion(self.outline, back, front, steps), side)

    def tape(self, side):
        z0, z1 = self.cup_face + .02, self.cup_face + self.p['fastener_mm'] - .02
        mesh = cushion(self.pocket.buffer(-.3), lambda q: np.full(len(q), z0), lambda q: np.full(len(q), z1))
        return self._to_brace(mesh, side)

    def parts(self, side):
        return [Part('Pad', 'pad', 'thigh', self.pad(side), side, -1),
                Part('Hook-and-loop tape', 'tape', 'thigh', self.tape(side), side, -1)]

    def report(self, side):
        cells, room, under = self.room[side]
        press = self.wedge(cells[under], self.thickness) - room[under]
        nearest = float(room[under].min())
        assert nearest > .3, f'the cup touches the skin on side {side}: {nearest:.1f} mm'
        return dict(thickness_mm=self.thickness, room_mm=round(self.room_in_middle(side), 1),
                    room_min_mm=round(nearest, 1),
                    press_mm=[round(float(v), 1) for v in np.percentile(press, [5, 50, 95])],
                    area_cm2=round(self.outline.area / 100, 1))

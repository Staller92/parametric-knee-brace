"""Every rivet, bolt and tube must pass through holes in all parts on its way.

Probe points run along each fastener, on its axis and on a circle slightly smaller than the
fastener. None of them may lie inside another part. The shrink lets a tapped hole pass, while
solid metal or an undersized hole does not. Checked at 0 and 60 degrees and at full flexion.
"""
import math

import numpy as np
import trimesh

from ..assembly import Assembly

SHRINK = .36
OBSTACLES = ('titanium', 'steel', 'cover', 'washer', 'carbon', 'lining')


def inside(mesh, points):
    """Points inside a closed mesh: parity of the crossings of a ray along +z."""
    triangles = mesh.triangles
    low, high = triangles[:, :, :2].min(1), triangles[:, :, :2].max(1)
    out = np.zeros(len(points), bool)
    for i, p in enumerate(points):
        under = np.nonzero((low <= p[:2]).all(1) & (high >= p[:2]).all(1))[0]
        if not len(under):
            continue
        a, b, c = (triangles[under, k] for k in range(3))
        v0, v1, v2 = b[:, :2] - a[:, :2], c[:, :2] - a[:, :2], p[:2] - a[:, :2]
        det = v0[:, 0] * v1[:, 1] - v1[:, 0] * v0[:, 1]
        usable = np.abs(det) > 1e-12
        det = np.where(usable, det, 1.)
        u = (v2[:, 0] * v1[:, 1] - v1[:, 0] * v2[:, 1]) / det
        w = (v0[:, 0] * v2[:, 1] - v2[:, 0] * v0[:, 1]) / det
        hit = usable & (u >= 0) & (w >= 0) & (u + w <= 1)
        z = a[:, 2] + u * (b[:, 2] - a[:, 2]) + w * (c[:, 2] - a[:, 2])
        out[i] = (hit & (z > p[2])).sum() % 2 == 1
    return out


def probes(mesh):
    """Probe points of a body of revolution about a line parallel to z."""
    v, edges = mesh.vertices, mesh.edges_unique
    centre = (v[:, :2].max(0) + v[:, :2].min(0)) / 2
    a, b = v[edges[:, 0]], v[edges[:, 1]]
    angles = np.linspace(0, 2 * math.pi, 8, endpoint=False) + .123
    circle = np.c_[np.cos(angles), np.sin(angles)]

    def radius(z):
        crossing = ((np.minimum(a[:, 2], b[:, 2]) <= z) & (np.maximum(a[:, 2], b[:, 2]) >= z)
                    & (np.abs(a[:, 2] - b[:, 2]) > 1e-6))
        share = ((z - a[crossing, 2]) / (b[crossing, 2] - a[crossing, 2]))[:, None]
        at = a[crossing, :2] + share * (b[crossing, :2] - a[crossing, :2])
        return np.hypot(*(at - centre).T).max()

    out = []
    for z in np.arange(v[:, 2].min() + .15, v[:, 2].max() - .1, .25):
        r = max(min(radius(z - .06), radius(z + .06)) - SHRINK, 0.)      # at a step the part rests on a face
        ring = np.vstack([[0, 0], circle * r]) + centre + [1.3e-4, 2.7e-4]
        out.append(np.c_[ring, np.full(9, z)])
    return np.vstack(out)


def run(design):
    assembly = Assembly.load(design)
    angles = (design.extension_deg, design.extension_deg + 60, design.max_angle_deg)
    fasteners = assembly.select(kind='fastener')
    blocked = set()
    for angle in angles:
        def placed(part):
            return trimesh.Trimesh(assembly.place(part.mesh.vertices, part.moves_with, angle), part.mesh.faces,
                                   process=False)

        obstacles = [(part, placed(part)) for part in assembly.parts if part.kind in OBSTACLES]
        for fastener in fasteners:
            points = probes(placed(fastener))
            for part, mesh in obstacles:
                low, high = mesh.bounds
                if (points.max(0) < low).any() or (points.min(0) > high).any():
                    continue
                if inside(mesh, points).any():
                    blocked.add(f'{fastener.name} ({fastener.side}) through {part.name} ({part.side})')
    assert not blocked, f'fasteners without a hole: {sorted(blocked)}'
    print(f'fasteners: all {len(fasteners)} pass through holes at 0, 60 and {design.flexion_range_deg:g} deg')
    return dict(fasteners_checked=len(fasteners))

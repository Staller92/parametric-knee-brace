"""Clearances between all moving parts, and to the skin, over the whole range of motion.

Surfaces are sampled with points, so a clearance is accurate to a few tenths of a millimetre.
Exact interference of the solids is checked in FreeCAD (cad/check_interference.py).
"""
from collections import defaultdict

import numpy as np
import trimesh
from scipy.spatial import cKDTree

from ..assembly import Assembly
from ..config import CUFFS, KNEE_CENTRE, SIDES
from ..leg import Leg

LIMIT_MM = .3
SEARCH_MM = 40.


def sample(mesh, count):
    return trimesh.sample.sample_surface(mesh, count, seed=1)[0]


def body_groups(design, assembly):
    """Sampled points of each body: {(body, group): points}, body is thigh, shank, A or B."""
    groups = defaultdict(list)
    for cuff in CUFFS:
        for kind in ('carbon', 'lining'):
            groups[cuff, kind].append(sample(assembly.select(kind=kind, moves_with=cuff)[0].mesh, 60000))
        # The flat ears run between the links with a layer gap; they are a group of their own.
        frame = sample(assembly.select(kind='titanium', moves_with=cuff)[0].mesh, 90000)
        up = 1 if cuff == 'thigh' else -1
        joint = assembly.hinge.anchors[cuff][1] + KNEE_CENTRE[1] + up * design.cuff(cuff)['flat_mm']
        band = (frame[:, 1] - joint) * up > 0
        groups[cuff, 'band'].append(frame[band])
        groups[cuff, 'ear'].append(frame[~band])
    for part in assembly.parts:
        if part.kind in ('pad', 'tape', 'steel', 'cover'):
            groups['thigh', 'hinge body'].append(sample(part.mesh, 12000))
        elif part.moves_with in 'AB' and part.kind != 'washer':          # washers slide on their neighbours
            groups[part.moves_with, 'links'].append(sample(part.mesh, 8000))
    return {key: np.vstack(points) for key, points in groups.items()}


def run(design, step=5):
    assembly = Assembly.load(design)
    leg = Leg(design, assembly.linkage)
    groups = body_groups(design, assembly)
    skin, _ = leg.sample(120000)
    nearest, where = {}, {}

    def record(pair, value, angle):
        if value < nearest.get(pair, SEARCH_MM):
            nearest[pair], where[pair] = float(value), float(angle - design.extension_deg)

    def measure(pair, tree, points, angle):                   # look only for something closer than known
        limit = nearest.get(pair, SEARCH_MM)
        record(pair, tree.query(points, distance_upper_bound=limit + 1e-9, workers=4)[0].min(), angle)

    thigh = {name: cKDTree(points) for (body, name), points in groups.items() if body == 'thigh'}
    for angle in design.sweep(step):
        shank = {name: assembly.place(points, body, angle) for (body, name), points in groups.items() if body == 'shank'}
        links = np.vstack([assembly.place(groups[k, 'links'], k, angle) for k in 'AB'])
        link_tree = cKDTree(links)
        for name, points in shank.items():
            for other, tree in thigh.items():
                if (name, other) != ('ear', 'ear'):           # checked exactly in hinge.build
                    measure(f'shank {name} - thigh {other}', tree, points, angle)
            if name != 'ear':
                measure(f'shank {name} - links', link_tree, points, angle)
        for name in ('carbon', 'lining', 'band'):
            measure(f'thigh {name} - links', link_tree, groups['thigh', name], angle)
        measure('hinge body - links', thigh['hinge body'], links, angle)

        bent_skin = leg.at(angle, skin)
        cups = np.vstack([sample(p.mesh, 12000) for p in assembly.select(kind='steel')])
        metal = np.vstack([groups['thigh', 'band'], groups['thigh', 'ear'], cups, shank['band'], shank['ear'], links])
        for side, sign in SIDES.items():
            around = metal[(metal[:, 2] * sign > 30) & (np.abs(metal[:, :2] - KNEE_CENTRE).max(1) < 45)]
            near_skin = bent_skin[bent_skin[:, 2] * sign > 0]
            distance, index = cKDTree(near_skin[:, :2]).query(around[:, :2], k=6, workers=4)
            on_leg = distance[:, 0] < 4
            above = around[on_leg][:, 2] * sign - (near_skin[index[on_leg]][:, :, 2] * sign).max(1)
            record(f'metal - skin beside the knee ({side})', above.min(), angle)

    # Parts of neighbouring hinge layers slide past each other with the layer gap.
    sliding = design.hinge['layer_gap_mm'] - .05
    clashes = [pair for pair, value in nearest.items()
               if value < (sliding if pair in ('hinge body - links', 'thigh band - links', 'shank band - links')
                           else LIMIT_MM)]
    print(f'clearances over 0-{design.flexion_range_deg:g} deg, smallest first:')
    for pair, value in sorted(nearest.items(), key=lambda item: item[1])[:8]:
        print(f'   {pair:40s}{value:5.1f} mm at {where[pair]:g} deg')
    assert not clashes, f'collisions: {clashes}'
    return dict(clearance_mm={pair: [round(value, 1), where[pair]] for pair, value in sorted(nearest.items())})

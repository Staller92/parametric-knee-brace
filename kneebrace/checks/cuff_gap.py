"""Gap between the two cuffs from full extension to full flexion. The viewer shows it on its scale."""
import json

import numpy as np
import trimesh
from scipy.spatial import cKDTree

from ..assembly import Assembly

STEP_DEG = 2
POINTS = 40000
NEAR_MM = 6.
MAX_TESTED = 700


def winding_number(triangles, points):
    """Generalized winding number: works for several closed bodies at once."""
    out = np.zeros(len(points))
    for start in range(0, len(points), 100):
        a, b, c = (triangles[None, :, k] - points[start:start + 100, None] for k in range(3))
        la, lb, lc = (np.linalg.norm(v, axis=2) for v in (a, b, c))
        numerator = np.einsum('ijk,ijk->ij', a, np.cross(b, c))
        denominator = la * lb * lc + (a * b).sum(2) * lc + (b * c).sum(2) * la + (c * a).sum(2) * lb
        out[start:start + 100] = 2 * np.arctan2(numerator, denominator).sum(1) / (4 * np.pi)
    return out


def run(design):
    assembly = Assembly.load(design)

    def cuff(name):
        return trimesh.util.concatenate([assembly.select(kind=kind, moves_with=name)[0].mesh
                                         for kind in ('carbon', 'lining')])

    thigh, shank = cuff('thigh'), cuff('shank')
    points, faces = trimesh.sample.sample_surface(thigh, POINTS, seed=1)
    normals, tree = thigh.face_normals[faces], cKDTree(points)
    triangles = np.asarray(thigh.triangles, np.float32)
    moving = trimesh.sample.sample_surface(shank, POINTS, seed=2)[0]
    rng, rows = np.random.default_rng(3), []
    last = int(design.flexion_range_deg)
    for flexion in [*range(0, last, STEP_DEG), last]:                    # the end counts most
        at = assembly.place(moving, 'shank', flexion + design.extension_deg)
        limit = max(float(tree.query(at[::40])[0].min()), NEAR_MM) + 1e-6
        distance, index = tree.query(at, distance_upper_bound=limit, workers=4)
        index = np.minimum(index, len(points) - 1)
        behind = ((at - points[index]) * normals[index]).sum(1) < .5
        suspects = np.nonzero((distance < NEAR_MM) & behind)[0]          # only these may be inside
        if len(suspects) > MAX_TESTED:
            suspects = rng.choice(suspects, MAX_TESTED, replace=False)
        crossing = len(suspects) and (np.abs(winding_number(triangles, at[suspects].astype(np.float32))) > .5).any()
        rows.append((flexion, 0. if crossing else round(float(distance.min()), 1)))
    folder = design.out / 'viewer'
    folder.mkdir(exist_ok=True)
    (folder / 'cuff_gap.json').write_text(json.dumps(dict(step_deg=STEP_DEG, gap_mm=[gap for _, gap in rows])))
    crossing = [flexion for flexion, gap in rows if gap == 0]
    assert not crossing, f'the cuffs touch at {crossing} deg'
    shown = {str(f): gap for f, gap in rows if f in (0, 40, 90)} | {str(last): rows[-1][1]}
    print('gap between the cuffs, mm:', ', '.join(f'{gap} at {f} deg' for f, gap in shown.items()))
    return dict(cuff_gap_mm=shown)

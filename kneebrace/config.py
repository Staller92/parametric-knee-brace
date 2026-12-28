"""Project paths and the parameters of one design (designs/<id>/design.json).

Coordinate frames
-----------------
hinge frame   x points back, y up; the origin is the knee centre. Hinge outlines live here.
brace frame   the same axes shifted by KNEE_CENTRE, plus z across the leg. Surfaces and meshes
              live here. z- is the inner side of the leg, z+ the outer side.
link frame    the origin is the pivot on the shank, x points to the pivot on the thigh.

Angles
------
Parts are modelled in the pose of model angle 0. Full extension of the knee is model angle
`Design.extension_deg` (negative), so knee flexion = model angle - extension_deg.
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'data'
DESIGNS = ROOT / 'designs'
BUILD = ROOT / 'build'
DEFAULT_DESIGN = 'kh-s17'

KNEE_CENTRE = np.array([-18.2422, -8.2692])   # origin of the hinge frame in the brace frame, mm
SIDES = {'m': -1, 'p': 1}                     # side of the leg -> sign of z
SIDE_NAMES = {'m': 'inner', 'p': 'outer'}
CUFFS = ('thigh', 'shank')

# g/mm3
DENSITY = dict(titanium=4.43e-3, steel=7.8e-3, carbon=1.55e-3, petg=1.27e-3)


class Design:
    """Parameters of a design and the folders its results go to."""

    def __init__(self, design_id=DEFAULT_DESIGN):
        self.id = design_id
        self.source = DESIGNS / design_id
        self.params = json.loads((self.source / 'design.json').read_text(encoding='utf-8'))
        self.name = self.params['name']
        self.hinge = self.params['hinge']
        self.frame = self.params['frame']
        self.extension_deg = float(self.hinge['extension_deg'])
        self.max_angle_deg = float(self.hinge['max_angle_deg'])

        sides = self.params['sides']
        mid, half = sides['knee_middle_mm'], sides['half_width_mm']
        # z of the ear-side plane every hinge layer is measured from, and the outward direction
        self.hinge_plane = {'m': round(mid - half, 3), 'p': round(mid + half, 3)}

        self.report_file = self.source / 'report.json'         # kept in git to see how the numbers change
        self.out = BUILD / design_id
        self.work = self.out / 'work'
        self.cad = self.out / 'cad'
        self.prints = self.out / 'print'
        self.production = self.out / 'production'
        for folder in (self.work, self.cad, self.prints, self.production):
            folder.mkdir(parents=True, exist_ok=True)

    @property
    def flexion_range_deg(self):
        """Knee flexion from full extension to the end of travel."""
        return self.max_angle_deg - self.extension_deg

    def cuff(self, name):
        """Frame parameters of one cuff: shared values overridden by the cuff's own."""
        shared = {k: v for k, v in self.frame.items() if k not in CUFFS}
        return {**shared, **self.frame[name]}

    def sweep(self, step=5.0):
        """Model angles used by the motion checks."""
        return np.unique(np.r_[self.extension_deg,
                               np.arange(self.extension_deg, self.max_angle_deg + 1, step)])

    def layers(self):
        """Hinge layers from the leg outwards: {name: (z0, z1)} and the total thickness, mm."""
        z, layers, gap = 0.0, {}, self.hinge['layer_gap_mm']
        for name, thickness in self.hinge['layers_mm']:
            layers[name] = (z, z + thickness)
            z += thickness + gap
        return layers, z - gap


def available_designs():
    return sorted(path.parent.name for path in DESIGNS.glob('*/design.json'))

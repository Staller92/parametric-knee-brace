"""Exact interference check of the solids in FreeCAD, independent of the point-based checks.

  FLEXION=0,90 freecadcmd cad/check_interference.py

Every pair of solids is intersected at the given knee flexions (0, 60, 90 and 135 by default). Parts
that move together are compared at 0 degrees only. Soft parts are meshes and are not included.
"""
import os
import sys
from pathlib import Path

import FreeCAD as App

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_assembly import build, load_manifest, set_flexion  # noqa: E402

LIMIT_MM3 = .05
# Washers and tubes lie flat on the ears. An ear may be 0.003 mm thicker after joining it with the
# band, so a thin film of overlap between these parts is contact, not a collision.
CONTACT_MM3 = .5


def solids(document):
    out = []
    for item in document.Objects:
        if item.TypeId == 'Part::Feature' and item.Shape.Volume > 0:
            shape = item.Shape.copy()
            shape.Placement = item.getGlobalPlacement()
            out.append((item.Label, item.InList[0].Name, shape))
    return out


def lies_on(first, second):
    names = first, second
    return any('frame' in n for n in names) and any(n.startswith(('Washer', 'Tube', 'Inner', 'Outer')) for n in names)


def check(document, manifest, flexions):
    collisions = 0
    for flexion in flexions:
        set_flexion(document, manifest, flexion)
        bodies, pairs = solids(document), 0
        for i, (name_a, group_a, a) in enumerate(bodies):
            for name_b, group_b, b in bodies[i + 1:]:
                if (flexion and group_a == group_b) or not a.BoundBox.intersect(b.BoundBox):
                    continue
                pairs += 1
                volume = a.common(b).Volume
                if volume > (CONTACT_MM3 if lies_on(name_a, name_b) else LIMIT_MM3):
                    collisions += 1
                    print(f'COLLISION at {flexion:g} deg: {name_a} x {name_b}, {volume:.2f} mm3')
        print(f'{flexion:g} deg: {len(bodies)} solids, {pairs} pairs checked', flush=True)
    print('no collisions' if not collisions else f'{collisions} collisions', flush=True)
    return collisions


MANIFEST = load_manifest()
FLEXIONS = [float(v) for v in os.environ.get('FLEXION', '0,60,90,135').split(',')]
FOUND = check(build(MANIFEST), MANIFEST, FLEXIONS)
if not App.GuiUp:
    os._exit(1 if FOUND else 0)

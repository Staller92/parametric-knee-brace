"""Build the FreeCAD assembly from build/<design>/cad/assembly, written by `python -m kneebrace build`.

Nothing is drawn by hand: bodies are STEP solids from the pipeline, soft parts are meshes, and the
positions come from the same kinematics as the checks.

Without a window:  freecadcmd cad/build_assembly.py                     -> build/kh-s17/KH-S17.FCStd
In FreeCAD:        open the .FCStd file, or run this file as a macro and call set_flexion(90)
The design is taken from the environment variable DESIGN, kh-s17 by default.
"""
import json
import os
from pathlib import Path

import FreeCAD as App
import Mesh
import Part
from FreeCAD import Placement, Rotation, Vector

ROOT = Path(__file__).resolve().parent.parent
DESIGN = os.environ.get('DESIGN', 'kh-s17')
SOURCE = ROOT / 'build' / DESIGN / 'cad' / 'assembly'
GROUPS = dict(thigh='Thigh', shank='Shank', A='Links A (leg side)', B='Links B (outer side)')
COLORS = dict(titanium=(206, 203, 196), steel=(150, 152, 156), cover=(52, 55, 60), fastener=(214, 180, 92),
              washer=(236, 234, 226), pad=(90, 128, 60), tape=(30, 31, 34), carbon=(44, 46, 51), lining=(134, 160, 60))


def load_manifest():
    path = SOURCE / 'manifest.json'
    if not path.exists():
        raise SystemExit(f'{path} is missing, run: python -m kneebrace build {DESIGN}')
    return json.loads(path.read_text())


def placement(pose):
    degrees, x, y = pose
    return Placement(Vector(x, y, 0), Rotation(Vector(0, 0, 1), degrees))


def set_flexion(document, manifest, degrees):
    """Move the shank and the links to a knee flexion that is in the manifest (every 5 degrees)."""
    pose = manifest['poses'][f'{degrees:g}']
    shank = placement(pose['shank'])
    document.shank.Placement = shank
    for link in 'AB':
        document.getObject(f'link_{link}').Placement = shank.multiply(placement(pose[link]))
    document.recompute()


def build(manifest):
    document = App.newDocument(manifest['design'].replace('-', '_'))
    root = document.addObject('App::Part', 'Brace')
    root.Label = manifest['design']
    root.Placement = Placement(Vector(), Rotation(Vector(1, 0, 0), 90))       # y of the model points up
    groups = {}
    for key, label in GROUPS.items():
        groups[key] = document.addObject('App::Part', f'link_{key}' if key in 'AB' else key)
        groups[key].Label = label
        root.addObject(groups[key])
    for body in manifest['bodies']:
        path = str(SOURCE / body['file'])
        if path.endswith('.step'):
            item = document.addObject('Part::Feature', 'Body')
            item.Shape = Part.read(path)
        else:
            item = document.addObject('Mesh::Feature', 'Soft')
            item.Mesh = Mesh.Mesh(path)
        side = {'m': ', inner side', 'p': ', outer side'}.get(body['side'], '')
        item.Label = body['name'] + side
        groups[body['moves_with']].addObject(item)
        if App.GuiUp:
            item.ViewObject.ShapeColor = tuple(c / 255 for c in COLORS[body['kind']])
    set_flexion(document, manifest, 0)
    return document


if __name__ in ('__main__', 'build_assembly'):
    MANIFEST = load_manifest()
    DOCUMENT = build(MANIFEST)
    target = ROOT / 'build' / DESIGN / f'{MANIFEST["design"]}.FCStd'
    DOCUMENT.saveAs(str(target))
    App.Console.PrintMessage(f'{len(MANIFEST["bodies"])} parts -> {target}\n')

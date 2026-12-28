"""Files for the 3D printer: parts turned to need little support, and one 3MF with everything."""
import zipfile

import numpy as np
import trimesh

from .assembly import Assembly
from .config import CUFFS

BED_MM = (250., 250., 250.)
OVERHANG = np.cos(np.radians(45))          # steeper overhangs need support


def orient(mesh, directions=400):
    """Turn a mesh so that it needs the least support, height included, and set it on z = 0."""
    i = np.arange(directions) + .5
    polar, turn = np.arccos(1 - 2 * i / directions), np.pi * (1 + 5 ** .5) * i
    ups = np.vstack([np.c_[np.cos(turn) * np.sin(polar), np.sin(turn) * np.sin(polar), np.cos(polar)],
                     np.eye(3), -np.eye(3)])
    best, best_cost = None, np.inf
    for up in ups:
        height = np.ptp(mesh.vertices @ up)
        level = mesh.triangles_center @ up
        hanging = (mesh.face_normals @ up < -OVERHANG) & (level > level.min() + .6)
        cost = mesh.area_faces[hanging].sum() + 4 * height
        if height <= BED_MM[2] and cost < best_cost:
            best, best_cost = up, cost
    out = mesh.copy()
    out.apply_transform(trimesh.geometry.align_vectors(best, [0, 0, 1]))
    square = np.eye(4)
    square[:2, :2] = trimesh.bounds.oriented_bounds_2D(out.vertices[:, :2])[0][:2, :2]
    out.apply_transform(square)
    low, high = out.bounds
    out.apply_translation([-(low[0] + high[0]) / 2, -(low[1] + high[1]) / 2, -low[2]])
    return out


def save_3mf(path, items):
    """Named meshes in one 3MF file, mm."""
    head = '<?xml version="1.0" encoding="UTF-8"?>'
    package = 'http://schemas.openxmlformats.org/package/2006'
    objects = []
    for i, (name, mesh) in enumerate(items, 1):
        vertices = ''.join('<vertex x="%.4f" y="%.4f" z="%.4f"/>' % tuple(p) for p in mesh.vertices)
        triangles = ''.join('<triangle v1="%d" v2="%d" v3="%d"/>' % tuple(t) for t in mesh.faces)
        objects.append(f'<object id="{i}" type="model" name="{name}"><mesh><vertices>{vertices}</vertices>'
                       f'<triangles>{triangles}</triangles></mesh></object>')
    build = ''.join(f'<item objectid="{i + 1}"/>' for i in range(len(items)))
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as archive:
        archive.writestr('[Content_Types].xml', (
            f'{head}<Types xmlns="{package}/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>'))
        archive.writestr('_rels/.rels', (
            f'{head}<Relationships xmlns="{package}/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel0" '
            'Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>'))
        archive.writestr('3D/3dmodel.model', (
            f'{head}<model unit="millimeter" xml:lang="en-US" '
            'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">'
            f'<resources>{"".join(objects)}</resources><build>{build}</build></model>'))


def run(design):
    """Printed parts of the brace and a plastic mock-up of the parts that will be metal or carbon."""
    from .hinge import Hinge
    from .leg import Leg
    from .pads import PadBuilder
    assembly = Assembly.load(design)
    parts = {}
    for cuff in CUFFS:
        frame, carbon, foam = (assembly.select(kind=kind, moves_with=cuff)[0].mesh
                               for kind in ('titanium', 'carbon', 'lining'))
        parts[f'mockup_{cuff}_frame'] = frame
        parts[f'mockup_{cuff}_cuff'] = trimesh.util.concatenate([carbon, frame])
        parts[f'lining_{cuff}_tpu'] = foam
    hinge = Hinge.load(design)
    pads = PadBuilder(design, hinge, Leg(design, hinge.linkage))
    for side, label in (('m', 'inner'), ('p', 'outer')):
        for thickness in pads.p['series_mm']:
            parts[f'pad_{label}_{thickness:g}mm_tpu'] = pads.pad(side, thickness)
        for name, file in (('Cover', 'hinge_cover'), ('Cup', 'mockup_cup'), ('Link A', 'mockup_link_a'),
                           ('Link B', 'mockup_link_b')):
            parts[f'{file}_{label}'] = assembly.select(name=name, side=side)[0].mesh

    for old in design.prints.glob('*.stl'):
        old.unlink()
    items, x, extents = [], 0., {}
    for name, mesh in parts.items():
        ready = orient(mesh)
        ready.export(design.prints / f'{design.name}_{name}.stl')
        extents[name] = [int(v) for v in ready.extents.round()]
        ready.apply_translation([x - ready.bounds[0, 0], 0, 0])
        x += ready.extents[0] + 8
        items.append((name, ready))
    save_3mf(design.prints / f'{design.name}_all_parts.3mf', items)
    print(f'print: {len(items)} parts')
    return dict(print_mm=extents)

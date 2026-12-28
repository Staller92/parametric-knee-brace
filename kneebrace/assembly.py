"""Build all parts of the brace, put them together and export them.

Results
  build/<id>/work/assembly.pkl    parts as meshes, read by the checks, the mould and the drawings
  build/<id>/viewer/model.json    the model for the web viewer
  build/<id>/cad/                 STEP files and the manifest for the FreeCAD assembly
"""
import base64
import json
import pickle
from dataclasses import replace
from multiprocessing import get_context

import numpy as np
import trimesh
from shapely import contains_xy
from shapely.geometry import Polygon

from . import hardware, lining
from .config import CUFFS, DENSITY, KNEE_CENTRE, SIDES
from .cuff import Cuff
from .hardware import Dimensions, Part
from .hinge import Hinge
from .kinematics import move, rotation
from .leg import Leg
from .pads import PadBuilder
from .profiles import load_step, save_step, to_mesh

COLORS = dict(titanium=(206, 203, 196), steel=(150, 152, 156), cover=(52, 55, 60), fastener=(214, 180, 92),
              washer=(236, 234, 226), pad=(90, 128, 60), tape=(30, 31, 34), carbon=(44, 46, 51),
              lining=(134, 160, 60))


class Assembly:
    """All parts of the brace plus the linkage that moves them."""

    def __init__(self, hinge, parts, cuffs):
        self.hinge, self.parts, self.cuffs = hinge, parts, cuffs

    @property
    def linkage(self):
        return self.hinge.linkage

    def save(self, design):
        with open(design.work / 'assembly.pkl', 'wb') as file:
            pickle.dump(self, file)

    @staticmethod
    def load(design):
        with open(design.work / 'assembly.pkl', 'rb') as file:
            return pickle.load(file)

    def select(self, **wanted):
        """Parts by attributes: select(kind='carbon', moves_with='thigh')."""
        return [p for p in self.parts if all(getattr(p, k) == v for k, v in wanted.items())]

    def place(self, points, moves_with, angle_deg):
        """Points of a body at a model angle, in the frame of the thigh."""
        if moves_with == 'thigh':
            return points
        if moves_with in 'AB':
            pivot, direction = self.linkage.links_at(angle_deg)[moves_with]
            points = move(points, rotation(direction), pivot + KNEE_CENTRE)
        return move(points, *self.linkage.shank_pose(angle_deg))


# --- one cuff ----------------------------------------------------------------------------------

def fuse_ears(band, ears_at, path):
    """Join the bent band and its two flat ears into one solid, save it as STEP and mesh it.

    The kernel sometimes fails on coplanar faces, so the volume and the mesh are checked and the
    ears are tried a few microns thinner or thicker.
    """
    for grow in (0., -.003, .003, .02):
        ears = ears_at(grow)
        wanted = band.Volume() + sum(e.Volume() for e in ears) - sum(band.intersect(e).Volume() for e in ears)
        for tolerance in (None, 1e-4, 1e-3, 5e-3, 1e-2, 2e-2):
            for first, rest in ((band, ears), (ears[0], [band, ears[1]])):
                try:
                    joined = first.fuse(*rest, tol=tolerance)
                except ValueError:                            # the kernel returned an empty shape
                    continue
                if joined.isValid() and len(joined.Solids()) == 1 and abs(joined.Volume() / wanted - 1) < .02:
                    mesh = step_mesh(joined, path)
                    if mesh.is_watertight and mesh.body_count == 1:
                        return joined, mesh
    raise AssertionError('the band and the ears did not join into one solid')


def step_mesh(solid, path):
    """Mesh of a solid after a STEP round trip: freshly fused bodies mesh with holes."""
    save_step(solid, path)
    return to_mesh(load_step(path), .04, .15)


def build_cuff(design, name):
    """One cuff with its titanium frame, carbon and lining. Runs in its own process."""
    import cadquery as cq
    hinge = Hinge.load(design)
    leg = Leg(design, hinge.linkage)
    cuff = Cuff(design, hinge, name, leg)
    ear = hardware.ear_with_holes(design, hinge, name)
    anchor = hinge.anchors[name][1]
    reach = ear.bounds[3] - anchor if name == 'thigh' else anchor - ear.bounds[1]
    assert reach <= cuff.p['flat_mm'] - .9, f'{name}: the flat ear is longer than the flat part of the band'

    band, (outer, inner, plugs), foam = cuff.band(), cuff.carbon(), cuff.lining()
    band_mesh = band.mesh(1.2, 1)
    carbon_mesh = trimesh.util.concatenate([outer.mesh(), inner.mesh(), *[plug.mesh(1., 1) for plug in plugs]])
    foam_mesh = foam.mesh(2., 2)
    assert band_mesh.is_watertight and carbon_mesh.is_watertight, name

    def ears_at(grow):
        return [hardware.ear_solid(design, hinge, name, side, grow) for side in SIDES]

    path = design.cad / f'{design.name}_frame_{name}.step'
    frame, frame_mesh = fuse_ears(band.solid(), ears_at, path)
    if name == 'shank':
        frame = hardware.countersink_shank(design, hinge, frame)
        frame_mesh = step_mesh(frame, path)
        assert frame_mesh.is_watertight and frame_mesh.body_count == 1, 'the countersinks left holes in the mesh'
    carbon = cq.Compound.makeCompound([s.solid() for s in (outer, inner, *plugs)])
    save_step(carbon, design.cad / f'{design.name}_carbon_{name}.step')

    bending = cuff.unbend()
    foam_report, foam_drawing = lining.pattern(cuff)
    report = dict(carbon_g=round(carbon_mesh.volume * DENSITY['carbon']),
                  carbon_cm3=round(carbon_mesh.volume / 1e3, 1),
                  frame_g=round(frame.Volume() * DENSITY['titanium'], 1), frame_mm3=round(frame.Volume(), 1),
                  bending=bending, edges=cuff.edges, lining=foam_report, **distances(cuff, outer))
    data = dict(blank=cuff.blank, blank_windows=cuff.blank_windows, ends=cuff.ends, bending=cuff.bending,
                blank_seen_from_outside=cuff.blank_seen_from_outside, lining=foam_drawing, band_mesh=band_mesh)
    parts = [Part(f'{name.capitalize()} frame', 'titanium', name, frame_mesh, layer=hardware.VIEW_LAYER['ears']),
             Part(f'{name.capitalize()} carbon', 'carbon', name, carbon_mesh),
             Part(f'{name.capitalize()} lining', 'lining', name, foam_mesh)]
    print(f'{name}: skin to titanium {report["skin_to_titanium_mm"]} mm, skin to the outside '
          f'{report["skin_to_outside_mm"]} mm (5/50/95%); carbon {report["carbon_g"]} g, frame {report["frame_g"]} g, '
          f'band {bending["length_mm"]} mm, bend radius from {bending["bend_radius_mm"]} mm', flush=True)
    return name, report, data, parts


def distances(cuff, outer):
    """How far the titanium and the outside of the cuff are from the skin, 5/50/95 percent."""
    def scatter(area, seed):
        x0, y0, x1, y1 = area.bounds
        points = np.random.default_rng(seed).uniform((x0, y0), (x1, y1), (40000, 2))
        return points[contains_xy(area, *points.T)]

    at = scatter(Polygon(cuff.loops[0], cuff.loops[1:]), 0)
    outside = ((outer.outer(at) - cuff.skin(at)) * cuff.skin.normal(at)).sum(1)
    titanium = cuff.room_for_lining(scatter(cuff.band_area(-1, 15), 1)) + cuff.p['carbon_under_mm']

    def percent(values):
        return [round(float(v), 1) for v in np.percentile(values, [5, 50, 95])]

    return dict(skin_to_outside_mm=percent(outside), skin_to_titanium_mm=percent(titanium),
                skin_to_titanium_max_mm=round(float(titanium.max()), 1))


# --- the whole brace ---------------------------------------------------------------------------

def build(design):
    hinge = Hinge.load(design)
    with get_context('spawn').Pool(2) as pool:
        results = pool.starmap(build_cuff, [(design, name) for name in CUFFS])
    cuffs = {name: data for name, _, data, _ in results}
    report = {name: r for name, r, _, _ in results}
    parts = [part for *_, cuff_parts in results for part in cuff_parts]
    check_clear_of_links(design, hinge, parts)

    leg = Leg(design, hinge.linkage)
    pads = PadBuilder(design, hinge, leg)
    report['pads'] = {side: pads.report(side) for side in SIDES}
    for side in SIDES:
        parts += pads.parts(side) + hardware.fixed_parts(design, hinge, side)
    parts += hardware.moving_parts(design, hinge)
    report.update(masses(design, hinge, report), **sizes(design))

    export_cad(design, hinge, parts)
    parts = [replace(part, solid=None) for part in parts]
    assembly = Assembly(hinge, parts, cuffs)
    assembly.save(design)
    export_viewer(design, assembly, leg)
    report['leg_flexion_at_extension_deg'] = round(leg.segment_angles(design.extension_deg)[0], 1)
    print(f'mass, g: titanium {report["titanium_g"]}, steel {report["steel_g"]}, carbon {report["carbon_g"]}, '
          f'covers {report["covers_g"]}; {report["across_hinges_mm"]} mm across the hinges')
    return report


def check_clear_of_links(design, hinge, parts):
    """The links pass over the shank cuff near the hinge: nothing may stick out towards them."""
    layers, _ = design.layers()
    limit = hinge.anchors['shank'][1] + KNEE_CENTRE[1] - design.cuff('shank')['clear_of_links_mm']
    for part in parts:
        if part.moves_with != 'shank' or part.kind == 'lining':
            continue
        for side, sign in SIDES.items():
            v = part.mesh.vertices
            near = v[(v[:, 2] * sign > 30) & (v[:, 1] > limit)][:, 2] * sign
            gap = abs(design.hinge_plane[side]) + layers['OUT'][0] - max(near, default=-np.inf)
            assert gap > design.hinge['layer_gap_mm'] - .03, f'{part.name} reaches into the link layer: {gap:.2f} mm'


def masses(design, hinge, report):
    v = hardware.volumes(design, hinge)
    return dict(
        titanium_g=round(sum(report[n]['frame_g'] for n in CUFFS) + v['titanium'] * DENSITY['titanium']),
        steel_g=round((v['cups'] + v['fasteners']) * DENSITY['steel']),
        covers_g=round(v['covers'] * DENSITY['petg']),
        carbon_g=sum(report[n]['carbon_g'] for n in CUFFS))


def sizes(design):
    size = Dimensions.of(design)
    half = [abs(z) + size.cover_top for z in design.hinge_plane.values()]
    return dict(across_hinges_mm=round(sum(half), 1), half_width_mm={s: round(h, 1) for s, h in zip(SIDES, half)},
                hinge_thickness_mm=round(size.cover_top - size.cup[0], 1))


# --- export ------------------------------------------------------------------------------------

def _encode(array, dtype):
    return base64.b64encode(np.asarray(array, dtype).tobytes()).decode()


def export_viewer(design, assembly, leg):
    """Everything the viewer needs in one JSON file. Angles are knee flexion, whole degrees."""
    folder = design.out / 'viewer'
    folder.mkdir(exist_ok=True)
    linkage, angles = assembly.linkage, np.arange(design.extension_deg, design.max_angle_deg + .5)
    parts = [dict(name=p.name, kind=p.kind, moves_with=p.moves_with, side=SIDES.get(p.side, 0), layer=p.layer,
                  color=COLORS[p.kind], vertices=_encode(p.mesh.vertices, np.float32),
                  faces=_encode(p.mesh.faces, np.uint32)) for p in assembly.parts]
    thigh, shank, share, faces = leg.viewer_mesh()
    model = dict(
        name=design.name, extension_deg=design.extension_deg, max_flexion_deg=int(design.flexion_range_deg),
        lean_deg=round(leg.segment_angles(design.extension_deg)[1], 1), parts=parts,
        pivots={k: (linkage.pivot(p) + KNEE_CENTRE).tolist() for k, p in (('A', 'S1'), ('B', 'S2'))},
        shank_offsets=[linkage.shank_pose(a)[1].round(4).tolist() for a in angles],
        link_directions=linkage.link_angles(angles).round(6).tolist(),
        leg=dict(thigh=_encode(thigh, np.float32), shank=_encode(shank, np.float32),
                 share=_encode(share, np.float32), faces=_encode(faces, np.uint32)))
    (folder / 'model.json').write_text(json.dumps(model, separators=(',', ':')))


def export_cad(design, hinge, parts):
    """Single parts and every placed body as STEP, with a manifest for cad/build_assembly.py."""
    for name, solid in hardware.single_parts(design, hinge).items():
        save_step(solid, design.cad / f'{design.name}_{name}.step')
    folder = design.cad / 'assembly'
    folder.mkdir(exist_ok=True)
    for old in folder.glob('*.st*'):
        old.unlink()
    bodies = []
    for name in CUFFS:
        for kind in ('frame', 'carbon'):
            material = 'titanium' if kind == 'frame' else 'carbon'
            bodies.append(dict(name=f'{name.capitalize()} {kind}', kind=material, moves_with=name, side=None,
                               file=f'../{design.name}_{kind}_{name}.step'))
    for part in parts:
        if part.kind in ('titanium', 'carbon') and part.side is None:
            continue                                          # added above
        file = f'{part.name} {part.side or ""}'.strip().lower().replace(',', '').replace(' ', '_')
        if part.solid is None:
            file += '.stl'
            part.mesh.export(folder / file)
        else:
            file += '.step'
            save_step(part.solid, folder / file)
        bodies.append(dict(name=part.name, kind=part.kind, moves_with=part.moves_with, side=part.side, file=file))
    angles = np.arange(0, design.flexion_range_deg + 1, 5)
    poses = {}
    for flexion in angles:
        angle = flexion + design.extension_deg
        _, offset = hinge.linkage.shank_pose(angle)
        poses[f'{flexion:g}'] = dict(
            shank=[float(angle), *map(float, offset)],
            **{k: [float(np.degrees(w)), *map(float, s + KNEE_CENTRE)]
               for k, (s, w) in hinge.linkage.links_at(angle).items()})
    manifest = dict(design=design.name, bodies=bodies, poses=poses)
    (folder / 'manifest.json').write_text(json.dumps(manifest, indent=1))

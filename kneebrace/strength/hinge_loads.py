"""Strength of one hinge and the ends of the titanium frames.

Two load cases per side of the brace:
  stop      hyperextension: the leg is pushed past full extension by a moment, the ears touch
  sideways  a force across the leg on the hinge, half of it goes into each frame

Pin forces come from plane statics, because the links only carry force along their length. Rivets,
bolts, links and the stop face are checked with formulas. The ears and the neck of the frame are
checked with finite elements; the band is clamped where the carbon starts. The result is the load at
which the first part reaches its yield strength.

Not covered: the carbon, the bond between carbon and titanium, fatigue, wear and impact.
"""
import json
import math
from multiprocessing import get_context

import numpy as np
import shapely
from shapely.geometry import LineString

from ..config import CUFFS, KNEE_CENTRE, SIDES
from ..hardware import Dimensions
from ..hinge import Hinge
from ..kinematics import point_to_thigh, rotation, to_shank, to_thigh
from ..profiles import load_step, save_step
from . import ccx

STOP_MOMENT = 10000.              # N mm, per side
SIDE_FORCE = 100.                 # N, per side
M6_PITCH = 1.
RIVET_YIELD, BOLT_YIELD = 210., 450.      # A2 annealed rod (EN 10088-3) and A2-70 bolt (ISO 3506), MPa


def pin_forces(design, hinge):
    """Forces at full extension under STOP_MOMENT: on the thigh in its frame, on the shank in its own."""
    link, angle = hinge.linkage, design.extension_deg
    shift = link.solve(angle)[0][0]
    s1, s2 = (point_to_thigh(p, angle, shift) for p in (link.S1, link.S2))
    contact = to_thigh(hinge.ears['shank'], angle, shift).buffer(.03).intersection(hinge.ears['thigh'].exterior)
    contact = max(getattr(contact, 'geoms', [contact]), key=lambda g: g.length)
    line = np.asarray(contact.segmentize(.1).coords)
    middle, chord = line.mean(0), line[-1] - line[0]
    normal = np.array([-chord[1], chord[0]]) / np.linalg.norm(chord)
    normal *= 1 if normal @ (link.T1 - middle) > 0 else -1               # from the shank to the thigh

    def moment(r, f):
        return r[0] * f[1] - r[1] * f[0]

    along_a, along_b = ((t - s) / np.linalg.norm(t - s) for t, s in ((link.T1, s1), (link.T2, s2)))
    matrix = np.array([[-normal[0], along_a[0], along_b[0]], [-normal[1], along_a[1], along_b[1]],
                       [moment(middle, -normal), moment(s1, along_a), moment(s2, along_b)]])
    stop, a, b = max((np.linalg.solve(matrix, [0, 0, sign * STOP_MOMENT]) for sign in (1, -1)), key=lambda f: f[0])
    back = rotation(math.radians(angle)).T
    return dict(stop=float(stop), link_a=float(a), link_b=float(b), contact=line, shift=shift,
                thigh=dict(T1=-a * along_a, T2=-b * along_b, stop=stop * normal),
                shank=dict(S1=back @ (a * along_a), S2=back @ (b * along_b), stop=back @ (-stop * normal)))


def formulas(design, hinge, forces):
    """Stress in the hardware under STOP_MOMENT, MPa. Tubes, cup and cover are not counted on."""
    size, h = Dimensions.of(design), design.hinge
    sheet, link = design.frame['titanium_mm'], size.link[1] - size.link[0]
    lever = sum(size.link) / 2
    force = max(abs(forces['link_a']), abs(forces['link_b']))

    def pin(diameter):
        bending = force * lever * 32 / math.pi / diameter ** 3
        shear = force * 4 / math.pi / diameter ** 2
        return math.hypot(bending, math.sqrt(3) * shear)

    return dict(rivet=pin(2 * size.rod_r), bolt=pin(h['bolt']['d_mm'] - 1.2269 * M6_PITCH),
                link_bearing=force / (2 * size.tube_r) / link,
                link_net_section=force / (2 * (h['link_radius_mm'] - size.hole_r) * link),
                ear_bearing=force / (2 * size.rod_r) / (sheet - size.ear_sink / 2),
                stop_face=forces['stop'] / hinge.stop_face_mm / sheet)


def frame_end(design, name, side, forces):
    """Finite elements of one end of a frame, from the ear to the edge of the carbon."""
    import cadquery as cq
    hinge, cuff = Hinge.load(design), design.cuff(name)
    up, sign = (1 if name == 'thigh' else -1), SIDES[side]
    anchor = hinge.anchors[name] + KNEE_CENTRE
    clamp_y = anchor[1] + up * cuff['carbon_from_mm']
    low, high = sorted((anchor[1] - up * 40, clamp_y + up * 6))
    window = cq.Workplane('XY').box(300, high - low, 200, centered=(True, False, False))
    window = window.translate((0, low, 0 if sign > 0 else -200)).val()
    frame = load_step(design.cad / f'{design.name}_frame_{name}.step')
    piece = max(frame.intersect(window).Solids(), key=lambda s: s.Volume())
    folder = design.out / 'strength'
    folder.mkdir(exist_ok=True)
    path = folder / f'{name}_{side}'
    save_step(piece, path.with_suffix('.step'))

    plane = abs(design.hinge_plane[side])
    ear = design.layers()[0]['MID']
    ear_z = sign * (plane + sum(ear) / 2)
    pivots = {k: hinge.linkage.pivot(k) + KNEE_CENTRE for k in (('T1', 'T2') if name == 'thigh' else ('S1', 'S2'))}
    fine = [(anchor[0], anchor[1] + up * 12, ear_z, 14, .7), *[(*p, ear_z, 5, .7) for p in pivots.values()]]
    nodes, elements = ccx.mesh(path.with_suffix('.step'), path, 1.6, fine)

    on_ear = nodes[:, 2] * sign > plane
    clamped = np.nonzero((nodes[:, 1] - clamp_y) * up > 0)[0]
    hole_r = design.hinge['axis']['hole_mm'] / 2
    from_pivot = {k: np.hypot(*(nodes[:, :2] - p).T) for k, p in pivots.items()}
    holes = {k: np.nonzero((np.abs(r - hole_r) < .03) & on_ear)[0] for k, r in from_pivot.items()}
    contact = LineString(forces['contact'])
    if name == 'shank':
        contact = to_shank(contact, design.extension_deg, forces['shift'])
    to_contact = shapely.distance(shapely.points(nodes[:, :2] - KNEE_CENTRE), contact)
    stop = np.nonzero((to_contact < .06) & on_ear)[0]
    assert min(map(len, (stop, *holes.values()))) > 20, f'{name} {side}: the mesh misses a loaded face'

    # A link pulls beside the ear, not in its middle: the offset adds an out-of-plane moment.
    offset = design.frame['titanium_mm'] / 2 + sum(Dimensions.of(design).link) / 2

    def pulled(pivot):
        x, y = forces[name][pivot]
        z = sign * offset * (-1 if pivot in ('S1', 'T1') else 1)
        return ccx.RigidLoad(holes[pivot], (x, y, 0.), (-z * y, z * x, 0.))

    cases = dict(stop=[*map(pulled, pivots), ccx.NodalLoad(stop, (*forces[name]['stop'], 0.))],
                 sideways=[ccx.RigidLoad(holes[k], (0., 0., -sign * SIDE_FORCE / 4)) for k in pivots])

    # Stress is overestimated next to rigid sets and point forces, so these nodes are left out.
    skip = (nodes[:, 1] - clamp_y) * up > -1.
    skip[stop] = True
    for r in from_pivot.values():
        skip |= r < hole_r + .8
    result = {}
    for case, loads in cases.items():
        solution = ccx.solve(nodes, elements, f'{path}_{case}', clamped, loads)
        stress = np.where(skip, 0, solution.mises)
        ear_shift = solution.displacement[np.concatenate(list(holes.values()))].mean(0)
        result[case] = dict(mpa=round(float(np.sort(stress)[-6:].mean())),
                            ear_shift_mm=round(float(np.linalg.norm(ear_shift)), 2))
        np.savez_compressed(f'{path}_{case}.npz', nodes=nodes, tetrahedra=elements[:, :4], mises=solution.mises)
    print(f'{name} {side}: {len(elements)} tetrahedra; ' + '; '.join(
        f'{case} {r["mpa"]} MPa, the ear moves {r["ear_shift_mm"]} mm' for case, r in result.items()), flush=True)
    return f'{name}_{side}', result


def run(design):
    if not ccx.available():
        raise SystemExit(f'gmsh and ccx were not found in {ccx.FREECAD_BIN}; install FreeCAD or set FREECAD_BIN')
    hinge = Hinge.load(design)
    forces = pin_forces(design, hinge)
    hardware = formulas(design, hinge, forces)
    with get_context('spawn').Pool(2) as pool:
        frames = dict(pool.starmap(frame_end, [(design, n, s, forces) for n in CUFFS for s in SIDES], chunksize=1))
    worst = {case: max(r[case]['mpa'] for r in frames.values()) for case in ('stop', 'sideways')}
    moment, titanium = STOP_MOMENT / 1000, ccx.TITANIUM['yield_mpa']
    limits = dict(frame=titanium / worst['stop'] * moment, rivet=RIVET_YIELD / hardware['rivet'] * moment,
                  bolt=BOLT_YIELD / hardware['bolt'] * moment,
                  link=titanium / hardware['link_net_section'] * moment,
                  stop_face=titanium / hardware['stop_face'] * moment)
    report = dict(
        design=design.name, loads_are='per side of the brace',
        forces_n_at_10nm={k: round(forces[k]) for k in ('stop', 'link_a', 'link_b')},
        hardware_mpa_at_10nm={k: round(v) for k, v in hardware.items()}, frames=frames,
        yield_moment_nm_by_part={k: round(v, 1) for k, v in limits.items()},
        yield_moment_nm=round(min(limits.values()), 1), weakest=min(limits, key=limits.get),
        yield_side_force_n=round(titanium / worst['sideways'] * SIDE_FORCE))
    (design.source / 'strength.json').write_text(json.dumps(report, indent=1) + '\n')
    print(f'first yield: {report["yield_moment_nm"]} N m per side in hyperextension ({report["weakest"]}), '
          f'{report["yield_side_force_n"]} N sideways')
    return report

"""Hinge hardware: no turned parts, only sheet, rod, tube, standard bolts and washers.

Shank pivots S1 and S2 are rivets: a 6 mm rod set into two countersinks, one in the ear and one in
a steel washer. Thigh pivots T1 and T2 are M6 bolts that go through the whole hinge; the thread is
in the steel cup on the leg side. Each link turns on an 8x1 steel tube, so neither the upset rivet
nor the bolt preload can clamp it. The outer tubes pass through the cover, so the bolt head presses
on steel and the cover can be a plain 3D print.

Two z coordinates are used: layers count from the leg outwards (Design.layers), and depth `t`
counts from the face of an ear towards the link.
"""
import math
from dataclasses import dataclass

import numpy as np
import trimesh
from shapely.geometry import Point
from shapely.ops import unary_union

from .config import KNEE_CENTRE, SIDES
from .profiles import plate, to_mesh

BOLT_CLEARANCE = .05                 # per side, between a bolt and its tubes
LINK_END = dict(S1=('A', 0), T1=('A', 1), S2=('B', 0), T2=('B', 1))   # pivot -> link, end of the link
LINK_LAYER = dict(A='IN', B='OUT')
OUTWARD = dict(A=-1, B=1)            # direction from the ear to the link, in layers
VIEW_LAYER = dict(cup=0, A=1, ears=2, B=3, cover=4)


@dataclass
class Part:
    """A body of the assembly.

    kind        titanium, steel, cover, fastener, washer, pad, tape, carbon or lining
    moves_with  thigh, shank, or link A or B; the mesh is in the frame of that body
    layer       position in the exploded view, None if the part stays in place
    """
    name: str
    kind: str
    moves_with: str
    mesh: trimesh.Trimesh
    side: str = None
    layer: float = None
    solid: object = None


@dataclass(frozen=True)
class Dimensions:
    rod_r: float; tube_r: float; hole_r: float; cap_r: float
    washer: tuple; link: tuple; cap: tuple          # depths t of the washer, the link and the steel cap
    ear_sink: float; cap_sink: float
    ear: tuple; cup: tuple; shelf: tuple; cover_top: float      # layers
    to_cup: float; to_cover: float

    @classmethod
    def of(cls, design):
        h = design.hinge
        axis, rivet, cover = h['axis'], h['rivet'], h['cover']
        layers, top = design.layers()
        thickness = layers['IN'][1] - layers['IN'][0]
        washer = axis['washer_mm']
        cap = 2 * washer + thickness + axis['play_mm']
        cup = (layers['IN'][0] - cover['gap_mm'] - cover['cup_mm'], layers['IN'][0] - cover['gap_mm'])
        shelf = (top + cover['gap_mm'], top + cover['gap_mm'] + cover['shelf_mm'])
        size = cls(rod_r=rivet['d_mm'] / 2, tube_r=axis['tube_mm'] / 2,
                   hole_r=(axis['tube_mm'] + axis['fit_mm']) / 2, cap_r=axis['cap_d_mm'] / 2,
                   washer=(0., washer), link=(washer, washer + thickness), cap=(cap, cap + axis['cap_mm']),
                   ear_sink=rivet['ear_countersink_mm'], cap_sink=rivet['cap_countersink_mm'],
                   ear=layers['MID'], cup=cup, shelf=shelf, cover_top=shelf[1] + cover['dome_mm'],
                   to_cup=layers['MID'][0] - cup[1], to_cover=shelf[0] - layers['MID'][1])
        assert size.to_cover - size.cap[1] >= .25, 'the rivet head touches the cover'
        assert abs(size.to_cover - size.to_cup) < 1e-6
        return size

    @property
    def ear_thickness(self):
        return self.ear[1] - self.ear[0]


def revolve(profile):
    """Body of revolution about z from a polyline (radius, z)."""
    import cadquery as cq
    return cq.Workplane('XZ').polyline(profile).close().revolve(360, (0, 0, 0), (0, 1, 0)).val()


def ring(inner_r, outer_r, z0, z1):
    return revolve([(inner_r, z0), (outer_r, z0), (outer_r, z1), (inner_r, z1)])


# --- single parts ------------------------------------------------------------------------------

def rivet(size):
    """The rivet after setting, from the flush face of the ear to the top of the steel cap."""
    r, back, top = size.rod_r - .02, -size.ear_thickness, size.cap[1]
    return revolve([(0, back), (r + size.ear_sink, back), (r, back + size.ear_sink),
                    (r, top - size.cap_sink), (r + size.cap_sink, top), (0, top)])


def rivet_cap(size):
    """Steel washer with a countersink for the upset end of the rivet."""
    r, (z0, z1) = size.rod_r, size.cap
    return revolve([(r, z0), (size.cap_r, z0), (size.cap_r, z1), (r + size.cap_sink, z1), (r, z1 - size.cap_sink)])


def bolt(design, size):
    """M6 button-head bolt in layer coordinates. The thread is drawn as a cylinder of the tap drill."""
    import cadquery as cq
    p = design.hinge['bolt']
    r, thread = p['d_mm'] / 2 - BOLT_CLEARANCE, p['thread_hole_mm'] / 2 - .01
    head_r, head = p['head_d_mm'] / 2, p['head_mm']
    z0, z1, seat = size.cup[0], size.cup[1], size.shelf[1]
    body = (cq.Workplane('XZ')
            .polyline([(0, z0), (thread, z0), (thread, z1), (r, z1), (r, seat), (head_r, seat), (head_r, seat + .5)])
            .threePointArc((head_r * .86, seat + head * .72), (head_r * .48, seat + head))
            .lineTo(0, seat + head).close().revolve(360, (0, 0, 0), (0, 1, 0)))
    socket = (cq.Workplane('XY', origin=(0, 0, seat + head - p['hex_deep_mm']))
              .polygon(6, p['hex_mm'] / math.cos(math.pi / 6)).extrude(9))
    return body.cut(socket).val()


def link_solid(design, hinge, size, name='A'):
    """A flat link with two holes for the tubes, link frame."""
    outline = hinge.links[name]
    holes = [Point(x, 0).buffer(size.hole_r, 64) for x in (0, hinge.linkage.link_lengths[name])]
    assert design.hinge['link_radius_mm'] - size.hole_r > 2.2, 'the link is too narrow around the hole'
    return plate(outline.difference(unary_union(holes)), *design.layers()[0][LINK_LAYER[name]])


def cup_solid(design, hinge, size):
    """Steel plate on the leg side with two threaded holes."""
    r = design.hinge['bolt']['thread_hole_mm'] / 2
    holes = [Point(p).buffer(r, 64) for p in (hinge.linkage.T1, hinge.linkage.T2)]
    return plate(hinge.cover.difference(unary_union(holes)), *size.cup)


def cover_solid(design, hinge, size):
    """Printed cover with rounded edges. The bolt heads are sunk into it and sit on the tubes."""
    import cadquery as cq
    p = design.hinge['cover']
    c = p['corner_radius_mm']
    outline = hinge.cover.buffer(-c, 64).buffer(c, 64)
    body = cq.Workplane(obj=plate(outline, size.shelf[0], size.cover_top))
    body = body.faces('>Z').edges().fillet(p['dome_radius_mm']).val()
    head_r = design.hinge['bolt']['head_d_mm'] / 2 + .25
    for pivot in (hinge.linkage.T1, hinge.linkage.T2):
        x, y = map(float, pivot)
        body = body.cut(cq.Solid.makeCylinder(size.hole_r, 20, cq.Vector(x, y, size.shelf[0] - 1)))
        body = body.cut(cq.Solid.makeCylinder(head_r, 20, cq.Vector(x, y, size.shelf[1])))
    assert body.isValid() and len(body.Solids()) == 1, 'the cover is not one solid'
    return body


# --- placing -----------------------------------------------------------------------------------

def from_layers(design, solid, side):
    """Solid in layer coordinates -> z of the brace frame on the chosen side."""
    import cadquery as cq
    solid = solid if SIDES[side] > 0 else solid.mirror('XY')
    return solid.translate(cq.Vector(0, 0, design.hinge_plane[side]))


def on_pivot(design, size, solid, pivot, side, x):
    """Body of revolution with depth t along z -> its pivot, link frame."""
    import cadquery as cq
    link = LINK_END[pivot][0]
    face = size.ear[0] if OUTWARD[link] < 0 else size.ear[1]
    if OUTWARD[link] * SIDES[side] < 0:
        solid = solid.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), 180)
    return solid.translate(cq.Vector(float(x), 0, design.hinge_plane[side] + SIDES[side] * face))


def moving_parts(design, hinge):
    """Links and everything that turns with them. The rivets are round, so they are counted here too."""
    size, axis = Dimensions.of(design), design.hinge['axis']
    link_top = size.link[1]
    ear_washer = ring(size.hole_r, axis['washer_d_mm'] / 2, *size.washer)
    cap_washer = ring(size.hole_r, size.cap_r, link_top, link_top + axis['washer_mm'])
    spacer = ring(size.hole_r, size.cap_r, link_top + axis['play_mm'], size.to_cover - axis['play_mm'])
    tube = ring(size.rod_r, size.tube_r, 0., size.cap[0])
    parts = []

    def add(name, kind, solid, link, side):
        parts.append(Part(name, kind, link, to_mesh(solid, .01, .15), side, VIEW_LAYER[link], solid))

    for side in SIDES:
        for link in 'AB':
            solid = from_layers(design, link_solid(design, hinge, size, link), side)
            add(f'Link {link}', 'titanium', solid, link, side)
        for pivot, (link, end) in LINK_END.items():
            x = end * hinge.linkage.link_lengths[link]

            def put(solid):
                return on_pivot(design, size, solid, pivot, side, x)

            add(f'Washer {pivot}, at the ear', 'washer', put(ear_washer), link, side)
            if end == 1:                                      # bolts and tubes stand on the thigh
                add(f'Spacer {pivot}', 'washer', put(spacer), link, side)
                continue
            add(f'Washer {pivot}, under the steel cap', 'washer', put(cap_washer), link, side)
            add(f'Tube {pivot}', 'fastener', put(tube), link, side)
            add(f'Rivet cap {pivot}', 'fastener', put(rivet_cap(size)), link, side)
            add(f'Rivet {pivot}', 'fastener', put(rivet(size)), link, side)
    return parts


def fixed_parts(design, hinge, side):
    """Bolts, tubes, cup and cover: they stand still on the thigh. Brace frame."""
    import cadquery as cq
    size, parts = Dimensions.of(design), []

    def add(name, kind, solid, at=(0, 0), layer=None):
        x, y = map(float, np.add(at, KNEE_CENTRE))
        solid = from_layers(design, solid, side).translate(cq.Vector(x, y, 0))
        assert solid.isValid() and len(solid.Solids()) == 1, name
        parts.append(Part(name, kind, 'thigh', to_mesh(solid, .02, .12), side, layer, solid))

    for pivot in ('T2', 'T1'):
        at = hinge.linkage.pivot(pivot)
        add(f'Bolt M6 {pivot}', 'fastener', bolt(design, size), at)
        add(f'Outer tube {pivot}', 'fastener', ring(size.rod_r, size.tube_r, size.ear[1], size.shelf[1]), at)
        add(f'Inner tube {pivot}', 'fastener', ring(size.rod_r, size.tube_r, size.cup[1], size.ear[0]), at)
    add('Cup', 'steel', cup_solid(design, hinge, size), layer=VIEW_LAYER['cup'])
    add('Cover', 'cover', cover_solid(design, hinge, size), layer=VIEW_LAYER['cover'])
    return parts


def ear_with_holes(design, hinge, cuff):
    """Ear outline with the pivot holes, hinge frame."""
    pivots = ('T1', 'T2') if cuff == 'thigh' else ('S1', 'S2')
    r = design.hinge['axis']['hole_mm'] / 2
    return hinge.ears[cuff].difference(unary_union(
        [Point(hinge.linkage.pivot(p)).buffer(r, 64) for p in pivots]))


def ear_solid(design, hinge, cuff, side, grow=0.):
    """The ear as a plate in the brace frame."""
    import shapely.affinity as affinity
    z0, z1 = design.layers()[0]['MID']
    plane, sign = design.hinge_plane[side], SIDES[side]
    outline = affinity.translate(ear_with_holes(design, hinge, cuff), *KNEE_CENTRE)
    return plate(outline, plane + sign * (z0 - grow), plane + sign * (z1 + grow))


def countersink_shank(design, hinge, frame):
    """Cut the rivet countersinks into the shank ears, on the face away from the link."""
    import cadquery as cq
    size, over = Dimensions.of(design), .2                    # reach past the edge to avoid sliver faces
    for side, sign in SIDES.items():
        for pivot in ('S1', 'S2'):
            outward = OUTWARD[LINK_END[pivot][0]]
            back = size.ear[1] if outward < 0 else size.ear[0]
            direction = sign * outward
            x, y = map(float, hinge.linkage.pivot(pivot) + KNEE_CENTRE)
            z = design.hinge_plane[side] + sign * back - direction * over
            cone = cq.Solid.makeCone(size.rod_r + size.ear_sink + over, size.rod_r - over, size.ear_sink + 2 * over,
                                     cq.Vector(x, y, z), cq.Vector(0, 0, direction))
            frame = frame.cut(cone)
    assert frame.isValid() and len(frame.Solids()) == 1, 'the rivet countersinks failed'
    return frame


# --- quantities --------------------------------------------------------------------------------

def single_parts(design, hinge):
    """One of each part for STEP export: {file name: solid}."""
    size = Dimensions.of(design)
    return dict(link=link_solid(design, hinge, size), cup=cup_solid(design, hinge, size),
                cover=cover_solid(design, hinge, size), bolt_M6=bolt(design, size), rivet=rivet(size),
                rivet_cap=rivet_cap(size))


def volumes(design, hinge):
    """Volume of the hinge parts of a whole brace by material, mm3."""
    size, solids = Dimensions.of(design), single_parts(design, hinge)
    v = {name: solid.Volume() for name, solid in solids.items()}
    tube_area = math.pi * (size.tube_r ** 2 - size.rod_r ** 2)
    tubes = tube_area * (size.cap[0] + size.to_cup + size.shelf[1] - size.ear[1])
    return dict(titanium=4 * v['link'], cups=2 * v['cup'], covers=2 * v['cover'],
                fasteners=4 * (v['bolt_M6'] + v['rivet'] + v['rivet_cap'] + tubes))


def cut_lengths(design):
    """What to cut from rod, tube and bolts, mm. The rod is longer than the pack: the excess fills the countersinks."""
    size = Dimensions.of(design)
    r = size.rod_r

    def cone(depth):                                          # rod length that fills one countersink
        return depth * ((r + depth) ** 2 + (r + depth) * r - 2 * r * r) / (3 * r * r)

    return dict(rivet=size.ear_thickness + size.cap[1] + cone(size.ear_sink) + cone(size.cap_sink),
                rivet_tube=size.cap[0], outer_tube=size.shelf[1] - size.ear[1], inner_tube=size.to_cup,
                bolt=size.shelf[1] - size.cup[0])

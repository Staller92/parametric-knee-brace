"""3D-printed moulds for laying up the carbon, one per cuff, each in three parts.

The outer face of the mould is the inner face of the carbon. The mould is also the assembly jig and
the bending gauge: both ears are bolted to bosses in their nests, so the hinge axes on the two sides
stay parallel and in place while the resin cures. A groove 0.4 mm deep marks the trim lines, which
leaves a ridge on the part to cut along.

The cuff wraps around the leg, so a one-piece mould would be locked in. The middle wedge goes out
to the back first, then the two sides move inwards and leave through the opening.
"""
import math
from multiprocessing import get_context

import numpy as np
import shapely
import shapely.affinity as affinity
import trimesh
from scipy.spatial import cKDTree
from shapely.geometry import LineString, Polygon, box
from shapely.ops import unary_union

from .config import CUFFS, KNEE_CENTRE, SIDES
from .cuff import Cuff, largest
from .curves import close, resample
from .hinge import Hinge
from .leg import Leg
from .printing import BED_MM, orient
from .profiles import load_step, plate, save_step, to_mesh
from .surfaces import FULL_TURN, Shell

SKIP = .02          # keeps faces of joined bodies from being exactly coplanar, mm
FAR = 999.


def vector(*xyz):
    import cadquery as cq
    return cq.Vector(*map(float, xyz))


def parts_of(geometry):
    return getattr(geometry, 'geoms', [geometry])


def join(body, other, what):
    """Fuse two solids and check that nothing was lost."""
    joined = body.fuse(other)
    volumes = body.Volume(), other.Volume()
    ok = joined.isValid() and len(joined.Solids()) == 1 and max(volumes) * .999 < joined.Volume() < sum(volumes) * 1.001
    if not ok:
        raise ArithmeticError(f'the mould did not join: {what}')
    return joined


def boss(cuff, side, joint_y, lap, deep, rim_y):
    """Seat for an ear: a flat pad with a nest around the ear and holes for threaded inserts."""
    import cadquery as cq
    p, sign, up = cuff.design.params['mould'], SIDES[side], cuff.up
    ear = affinity.translate(cuff.hinge.ears[cuff.name], *KNEE_CENTRE)
    pivots = ('T1', 'T2') if cuff.name == 'thigh' else ('S1', 'S2')
    axes = [cuff.hinge.linkage.pivot(k) + KNEE_CENTRE for k in pivots]
    face = cuff.plane(side)

    def beyond(y):
        return box(-FAR, y, FAR, FAR) if up > 0 else box(-FAR, -FAR, FAR, y)

    seat = ear.buffer(p['rim_mm'], 32).difference(beyond(joint_y + up * lap))
    rim = seat.buffer(-.05, 32).difference(ear.buffer(p['nest_gap_mm'], 32)).difference(beyond(rim_y))
    body = plate(seat, face - sign * (p['wall_mm'] + deep), face - sign * SKIP)
    for piece in parts_of(rim):
        if piece.area > 8:
            body = body.fuse(plate(piece, face - sign * 1., face + sign * p['rim_height_mm']))
    inwards = vector(0, 0, -sign)
    for axis in axes if deep < 2 else ():                     # a shallow boss needs a post under the insert
        body = body.fuse(cq.Solid.makeCylinder(p['insert_d_mm'] / 2 + 4, p['insert_mm'] + 1.5,
                                               vector(*axis, face - sign * SKIP), inwards))
    for axis in axes:
        body = body.cut(cq.Solid.makeCylinder(p['insert_d_mm'] / 2, p['insert_mm'], vector(*axis, face), inwards))
    return body


def spine(face, depth, heights, middle_z, half_width):
    """Body behind the working face, from `depth` mm under it and further to the back."""
    import cadquery as cq
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
    from OCP.gp import gp_Vec
    inner = face.offset(-depth)
    limits = []
    for step in (-1, 1):
        u = FULL_TURN / 2
        while (abs(inner(np.c_[np.full(len(heights), u), heights])[:, 2] - middle_z) < half_width + 2).any():
            u += step
        limits.append(u)
    patch = BRepBuilderAPI_MakeFace(inner.to_occ(), min(limits), max(limits), float(min(heights)) - 3,
                                    float(max(heights)) + 3, 1e-6).Face()
    return cq.Shape.cast(BRepPrimAPI_MakePrism(patch, gp_Vec(90, 0, 0)).Shape())


def build_solids(cuff):
    """The three parts of one mould: wedge, inner side, outer side."""
    import cadquery as cq
    p, up, wall = cuff.design.params['mould'], cuff.up, cuff.design.params['mould']['wall_mm']
    surface = cuff.mould_face
    area = unary_union([Polygon(cuff.loops[0]).buffer(p['margin_mm']), cuff.band_area(p['band_margin_mm'])])
    area = area.buffer(12, 24).buffer(-12, 24)
    area = area.intersection(box(surface.grid_u[0] + 2, surface.grid_v[0] + 1,
                                 surface.grid_u[-1] - 2, surface.grid_v[-1] - 1))
    joint_y = cuff.anchor[1] + up * cuff.p['start_mm']
    area = largest(area.intersection(cuff._beyond(joint_y) if up < 0 else box(-FAR, joint_y, FAR, FAR)))
    outline = resample(np.asarray(area.exterior.coords), 1.)
    body = Shell(surface, surface.offset(-wall), [outline], square=True).solid(segments=8)

    # The kernel is picky about nearly tangent faces: try a few overlaps and depths of the boss.
    rim_y = cuff.anchor[1] + up * min(p['rim_to_mm'], cuff.p['start_mm'] - 2)
    flat_length = cuff.p['flat_mm'] - cuff.p['start_mm'] + .01
    for side in SIDES:
        for deep, lap in ((d, l) for d in (.3, -1., 3., 4.5, 2.) for l in (2.5, 1.5, 2., 1.) if l <= flat_length):
            try:
                body = join(body, boss(cuff, side, joint_y, lap, deep, rim_y), f'boss {side}')
                break
            except ArithmeticError:
                continue
        else:
            raise ArithmeticError(f'{cuff.name}: no boss on side {side}')

    # Spine at the front with clamping bolts through all three parts.
    half = p['spine_mm'] / 2
    heights = np.linspace(area.bounds[1] + 6, area.bounds[3] - 6, 40)
    line = LineString(np.c_[np.full(40, FULL_TURN / 2), heights]).intersection(area.buffer(-6))
    line = max(parts_of(line), key=lambda g: g.length)
    heights = np.linspace(line.bounds[1], line.bounds[3], 30)
    front = surface(np.c_[np.full(30, FULL_TURN / 2), heights])
    front[:, 0] = np.maximum(front[:, 0], np.polyval(np.polyfit(front[:, 1], front[:, 0], 5), front[:, 1]))
    back = wall + p['spine_deep_mm']
    profile = Polygon(np.vstack([np.c_[front[:, 0] - 30, front[:, 1]],
                                 np.c_[front[:, 0] + back, front[:, 1]][::-1]])).buffer(0)
    z = float(front[:, 2].mean())
    body = join(body, spine(surface, 3., heights, z, half).intersect(plate(profile, z - half, z + half, .1)), 'spine')

    for inset in (14, 16, 12, 18):                            # a hole that grazes the inner wall breaks the mesh
        drilled = body
        for y in np.linspace(front[0, 1] + inset, front[-1, 1] - inset, 3):
            x = np.interp(y, front[:, 1], front[:, 0]) + wall + p['spine_deep_mm'] / 2
            drilled = drilled.cut(cq.Solid.makeCylinder(p['bolt_d_mm'] / 2, 2 * half + 4, vector(x, y, z - half - 2),
                                                        vector(0, 0, 1)))
        if drilled.isValid() and to_mesh(drilled, .1, .35).is_watertight:
            break
    body = drilled

    # The wedge widens to the back, so it comes loose as soon as it moves.
    x0, x1 = front[:, 0].min() - 30, front[:, 0].max() + back + 60
    grow = (x1 - x0) * math.tan(math.radians(p['wedge_draft_deg']))

    def wedge(gap):
        k = p['wedge_mm'] / 2 + gap
        corners = [(x0, z - k), (x1, z - k - grow), (x1, z + k + grow), (x0, z + k)]
        wire = cq.Wire.makePolygon([vector(x, -400, w) for x, w in corners], close=True)
        return cq.Solid.extrudeLinear(wire, [], vector(0, 800, 0))

    middle = max(body.intersect(wedge(0.)).Solids(), key=lambda s: s.Volume())
    sides = sorted((s for s in body.cut(wedge(p['joint_gap_mm'])).Solids() if s.Volume() > 2000),
                   key=lambda s: s.Center().z)
    assert len(sides) == 2, f'{cuff.name}: the mould did not split into two sides'
    solids = dict(wedge=middle, side_inner=sides[0], side_outer=sides[1])
    assert all(s.isValid() for s in solids.values()), cuff.name
    return solids


# --- trim lines --------------------------------------------------------------------------------

def split_long_edges(vertices, faces, near, size, passes=12):
    """Refine a mesh where near(middle, half length) is true. The mesh stays closed."""
    for _ in range(passes):
        edges = np.sort(np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), 1)
        unique, inverse = np.unique(edges, axis=0, return_inverse=True)
        length = np.linalg.norm(vertices[unique[:, 0]] - vertices[unique[:, 1]], axis=1)
        middle = vertices[unique].mean(1)
        cut = (length > size) & near(middle, length / 2)
        if not cut.any():
            break
        new = np.full(len(unique), -1)
        new[cut] = len(vertices) + np.arange(cut.sum())
        vertices = np.vstack([vertices, middle[cut]])
        mid = new[inverse.ravel()].reshape(3, -1).T           # new vertex on edges ab, bc, ca
        count = (mid >= 0).sum(1)
        out = [faces[count == 0]]
        for turn in range(3):
            a, b, c = np.roll(faces, -turn, 1).T
            x, y, z = np.roll(mid, -turn, 1).T
            one = (count == 1) & (x >= 0)
            two = (count == 2) & (z < 0)
            out += [np.c_[a, x, c][one], np.c_[x, b, c][one],
                    np.c_[x, b, y][two], np.c_[a, x, y][two], np.c_[a, y, c][two]]
        a, b, c = faces.T
        x, y, z = mid.T
        three = count == 3
        out += [np.c_[a, x, z][three], np.c_[x, b, y][three], np.c_[z, y, c][three], np.c_[x, y, z][three]]
        faces = np.vstack(out)
    return vertices, faces


def inward(points):
    """Roughly towards the inside of the leg."""
    return np.c_[40. - points[:, 0], np.zeros(len(points)), -points[:, 2]]


def scribe(mesh, surface, loops, radius):
    """Press a round groove into the mesh along the trim lines."""
    uv = np.vstack([resample(close(loop), .1) for loop in loops])
    tree = cKDTree(surface(uv))
    vertices, faces = split_long_edges(np.asarray(mesh.vertices), np.asarray(mesh.faces),
                                       lambda q, half: tree.query(q)[0] < half + 1.2 * radius, .7 * radius)
    distance, index = tree.query(vertices)
    near = distance < radius
    nearest = tree.data[index[near]]
    normal = surface.normal(uv[index[near]])
    normal *= np.sign((normal * inward(nearest)).sum(1))[:, None]
    height = ((vertices[near] - nearest) * normal).sum(1)
    lateral_sq = np.maximum(distance[near] ** 2 - height ** 2, 0)
    depth = np.sqrt(np.maximum(radius ** 2 - lateral_sq, 0)) - height
    on_face = np.abs(height) < .1
    vertices = vertices.copy()
    vertices[near] += normal * (depth * on_face)[:, None]
    return trimesh.Trimesh(vertices, faces, process=False)


def closed_mesh(solid, scratch):
    """Watertight mesh of a solid: several mesh sizes, then the same after a STEP round trip."""
    settings = ((.05, .2), (.02, .2), (.08, .3), (.03, .1))
    for attempt in range(2):
        for tolerance, angle in settings:
            mesh = to_mesh(solid, tolerance, angle)
            if mesh.is_watertight:
                return mesh
        if not attempt:
            save_step(solid, scratch)
            solid = load_step(scratch)
            scratch.unlink()
    volume = mesh.volume
    mesh.merge_vertices(digits_vertex=2)
    mesh.update_faces(mesh.nondegenerate_faces())
    mesh.fill_holes()
    assert mesh.is_watertight and abs(mesh.volume / volume - 1) < 1e-3, 'the mould mesh has holes'
    return mesh


def release(cuff, meshes):
    """Can the mould be taken out of the cured part?

    The wedge moves to the back. A side moves inwards by `inward` mm, then to the back. Returns the
    smallest inward travel that works and the smallest gap on the way.
    """
    surface = cuff.mould_face
    grid = np.stack(np.meshgrid(np.arange(surface.grid_u[0], surface.grid_u[-1], 1.),
                                np.arange(surface.grid_v[0], surface.grid_v[-1], 1.)), -1).reshape(-1, 2)
    area = unary_union([Polygon(cuff.loops[0]), cuff.band_area()])
    grid = grid[shapely.contains_xy(area, *grid.T)]
    part = surface(grid)
    normal = surface.normal(grid)
    normal *= np.sign((normal * inward(part)).sum(1))[:, None]
    tree, rng, out = cKDTree(part), np.random.default_rng(0), {}
    for name, mesh in meshes.items():
        points = mesh.vertices[rng.permutation(len(mesh.vertices))[:5000]]
        points = points[(points[:, 1] - cuff.anchor[1]) * cuff.up > cuff.p['start_mm'] + 1]
        direction = dict(wedge=0, side_inner=1, side_outer=-1)[name]

        def gap(shift):
            distance, index = tree.query(points + shift, distance_upper_bound=40.)
            found = np.isfinite(distance)
            d = (points + shift)[found] - part[index[found]]
            height = (d * normal[index[found]]).sum(1)
            facing = np.sqrt(np.maximum((d ** 2).sum(1) - height ** 2, 0)) < 1.5
            return float(height[facing].min()) if facing.any() else 99.

        for travel in ([0] if name == 'wedge' else range(4, 44, 4)):
            path = [(0, 0, direction * z) for z in np.linspace(1, travel, 4) if travel]
            path += [(x, 0, direction * travel) for x in range(2, 160, 6)]
            smallest = min(gap(np.array(shift, float)) for shift in path)
            out[name] = dict(inward_mm=travel, gap_mm=round(smallest, 2))
            if smallest > -.15:
                break
        assert smallest > -.15, f'{cuff.name}: the mould part {name} is locked in'
    return out


def build_cuff_mould(design, name):
    hinge = Hinge.load(design)
    cuff = Cuff(design, hinge, name, Leg(design, hinge.linkage))
    cuff.band()
    cuff.carbon()
    folder = design.production / 'mould'
    folder.mkdir(exist_ok=True)
    meshes, parts = {}, {}
    for part, solid in build_solids(cuff).items():
        plain = meshes[part] = closed_mesh(solid, folder / f'.{name}_{part}.step')
        marked = scribe(plain, cuff.mould_face, cuff.loops, design.params['mould']['scribe_mm'])
        assert marked.is_watertight and 0 < plain.volume - marked.volume < 2000, f'{name} {part}: bad trim groove'
        marked.export(design.work / f'mould_{name}_{part}.stl')          # in the brace frame, for pictures
        ready = orient(marked)
        assert (np.sort(ready.extents) <= np.sort(BED_MM)).all(), f'{name} {part} does not fit the printer'
        ready.export(folder / f'{design.name}_mould_{name}_{part}.stl')
        save_step(solid, folder / f'{design.name}_mould_{name}_{part}.step')
        bounds = solid.BoundingBox()
        parts[part] = dict(size_mm=[round(v) for v in (bounds.xlen, bounds.ylen, bounds.zlen)],
                           cm3=round(solid.Volume() / 1e3))
    way_out = release(cuff, meshes)
    print(f'{name} mould: {sum(p["cm3"] for p in parts.values())} cm3 in three parts; to release, wedge to the back, '
          f'sides {way_out["side_inner"]["inward_mm"]} and {way_out["side_outer"]["inward_mm"]} mm inwards and to the back')
    return dict(parts=parts, release=way_out)


def run(design):
    with get_context('spawn').Pool(2) as pool:
        moulds = pool.starmap(build_cuff_mould, [(design, name) for name in CUFFS])
    return dict(mould=dict(zip(CUFFS, moulds)))

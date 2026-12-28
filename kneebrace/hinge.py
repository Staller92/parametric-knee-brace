"""Hinge layout: outlines of the ears, links and covers, and the extension stop.

Layers from the leg outwards: cup | link A | ears of both cuffs | link B | cover.
The cup and the cover share one outline and stand still on the thigh. The links move between
them and stay inside that outline at every angle, so nothing sticks out of the hinge.
At full extension the shank ear meets the thigh ear, and that contact is the stop.
"""
import math
import pickle
from dataclasses import dataclass
from functools import reduce

import numpy as np
import shapely.affinity as affinity
from shapely.geometry import LineString, MultiPoint, Point, Polygon, box
from shapely.ops import unary_union

from .kinematics import FourBar, point_to_thigh, to_shank, to_thigh

ARC = 96      # segments per quarter circle in the outlines
FAR = 99.0


@dataclass
class Hinge:
    """Everything the later steps need to know about the hinge (hinge frame)."""
    linkage: FourBar
    ears: dict            # cuff -> ear outline without holes
    links: dict           # 'A', 'B' -> link outline without holes, link frame
    cover: Polygon        # shared outline of the cup and the cover
    anchors: dict         # cuff -> point the titanium band is measured from
    stop_face_mm: float
    stop_arm_mm: float

    def save(self, design):
        with open(design.work / 'hinge.pkl', 'wb') as file:
            pickle.dump(self, file)

    @staticmethod
    def load(design):
        with open(design.work / 'hinge.pkl', 'rb') as file:
            return pickle.load(file)


def largest(geometry):
    return max(getattr(geometry, 'geoms', [geometry]), key=lambda part: part.area)


def rounded(geometry, concave_mm, convex_mm):
    """Round inner corners to concave_mm and outer corners to convex_mm."""
    filled = largest(geometry.buffer(concave_mm, ARC).buffer(-concave_mm, ARC))
    return largest(filled.buffer(-convex_mm, ARC).buffer(convex_mm, ARC))


def disc_hull(outline, radius):
    """Smallest shape around the outline whose edge has no part flatter than the given radius.

    It is the intersection of all discs of that radius that cover the outline.
    """
    def covered_by_all(points):
        discs = [Point(p).buffer(radius, 180) for p in points]
        return reduce(lambda a, b: a.intersection(b), discs)

    centres = covered_by_all(np.asarray(outline.convex_hull.simplify(.02).exterior.coords)[:-1])
    assert not centres.is_empty, 'the disc is smaller than the outline'
    return covered_by_all(np.asarray(centres.segmentize(.6).exterior.coords)[:-1])


def ear_outline(first, second, neck_x, end_y, neck_mm, fillet_mm, params):
    """An ear: round eyes around two pivots and a tapered neck that runs into the band."""
    up = 1 if end_y > (first[1] + second[1]) / 2 else -1
    half = neck_mm / 2
    start_y = end_y - up * params['taper_mm']
    eyes = LineString([first, second]).buffer(params['ear_radius_mm'], ARC)
    far_y = end_y + up * 40                                   # trimmed later by trim_neck
    neck = box(neck_x - half, min(start_y, far_y), neck_x + half, max(start_y, far_y))
    root = box(neck_x - half, min(start_y, start_y + up), neck_x + half, max(start_y, start_y + up))
    taper = unary_union([eyes, root]).convex_hull
    return rounded(unary_union([eyes, neck, taper]), fillet_mm, params['corner_mm'])


def trim_neck(outline, neck_mm, inside_y, end_y):
    """Cut the neck at end_y and check that it already has its full, constant width there."""
    up = 1 if end_y > inside_y else -1
    keep = box(-FAR, -FAR, FAR, end_y) if up > 0 else box(-FAR, end_y, FAR, FAR)
    outline = outline.intersection(keep)
    probe = LineString([(-FAR, end_y - up * .6), (FAR, end_y - up * .6)])
    width = outline.intersection(probe).length
    assert abs(width - neck_mm) < .03, f'the ear fillet runs past the band joint: {width:.2f} mm'
    return outline


def ears_with_stop(design, linkage, angles, shifts):
    """Ears of both cuffs with the stop.

    The contact face lies on a ray from the centre of rotation, so the contact force is
    perpendicular to the ray and has the longest possible arm. The thigh nose is trimmed by the
    path of the shank ear, widened by free_mm except right at the stop.
    Returns the ears, the length of the face and the arm of the contact force.
    """
    p, stop = design.hinge, design.hinge['stop']
    s1, s2, t1, t2 = linkage.S1, linkage.S2, linkage.T1, linkage.T2
    start, shift0 = angles[0], shifts[0]
    centre = linkage.rotation_centre(start, shift0)
    tilt = math.radians(stop['ray_tilt_deg'])
    along = np.array([-math.cos(tilt), -math.sin(tilt)])
    across = np.array([math.sin(tilt), -math.cos(tilt)])      # towards the shank
    near, far, radius = stop['from_mm'], stop['to_mm'], stop['round_mm']

    def at(distance, depth):
        return centre + distance * along + depth * across

    thigh = ear_outline(t1, t2, p['neck_x']['thigh'], p['neck_end_y']['thigh'],
                        p['neck_mm']['thigh'], p['fillet_mm']['thigh'], p)
    shank = ear_outline(s1, s2, p['neck_x']['shank'], p['neck_end_y']['shank'],
                        p['neck_mm']['shank'], p['fillet_mm']['shank'], p)

    shoulder = [to_shank(Point(at(d, radius)).buffer(radius, 64), start, shift0)
                for d in (near, far - radius)]
    shoulder = unary_union(shoulder + [Point(stop['root']).buffer(1.)]).convex_hull
    shank = rounded(unary_union([shank, shoulder]), p['fillet_mm']['shank'], radius)

    fine = np.r_[np.arange(start, start + 6, .25), np.arange(start + 6, angles[-1] + .5, 1.)]
    fine_shifts = linkage.solve(fine)[0]
    touching = to_thigh(shank, start, shift0)
    swept = unary_union([
        to_thigh(shank, a, v).buffer(stop['free_mm'] * min(1, (a - start) / 5) + 1e-3, 32)
        for a, v in zip(fine, fine_shifts)])

    nose = unary_union([Point(t1).buffer(p['ear_radius_mm'], ARC),
                        Point(at(far - radius, -radius)).buffer(radius, 64),
                        Point(at(near, 1.)).buffer(1.)]).convex_hull
    trimmed = largest(rounded(unary_union([thigh, nose]), p['fillet_mm']['thigh'], .5)
                      .difference(swept))
    trimmed = largest(trimmed.buffer(-radius, 64).buffer(radius, 64))
    thigh = largest(unary_union([trimmed, largest(thigh.difference(swept))]).buffer(.02).buffer(-.02))

    contact = touching.buffer(.03).intersection(thigh.exterior)
    pieces = [g for g in getattr(contact, 'geoms', [contact]) if g.length > .05]
    assert pieces, 'the ears do not touch at full extension'
    moment = face = 0.
    for piece in pieces:                                      # the force is normal to the face
        points = np.asarray(piece.segmentize(.1).coords)
        steps = np.diff(points, axis=0)
        arms = (points[1:] + points[:-1]) / 2 - centre
        moment += float(np.abs((arms * steps).sum(1)).sum())
        face += float(np.hypot(*steps.T).sum())
    return thigh, shank, face, moment / face


def cover_outline(design, linkage, angles, shifts, thigh_ear):
    """Outline of the cup and the cover: the whole path of the links and the stop plus a margin."""
    p, cover = design.hinge, design.hinge['cover']
    t1, t2 = linkage.T1, linkage.T2
    pivots = np.vstack([[t1, t2]] + [[point_to_thigh(s, a, v) for s in (linkage.S1, linkage.S2)]
                                     for a, v in zip(angles, shifts)])
    radius = p['link_radius_mm'] + cover['margin_mm']
    path = MultiPoint(pivots).convex_hull.buffer(radius, 64)
    middle = np.array(path.centroid.coords[0])
    nose = thigh_ear.intersection(box(-FAR, -FAR, *t1))
    tip = max(np.asarray(nose.exterior.coords), key=lambda v: np.hypot(*(v - middle)))
    inwards = (middle - tip) / np.hypot(*(middle - tip)) * p['link_radius_mm']
    outline = disc_hull(unary_union([path, Point(tip + inwards).buffer(radius, 64)]),
                        cover['edge_radius_mm'])
    assert outline.buffer(.05 - cover['margin_mm']).contains(nose), 'the stop sticks out of the cover'
    return outline


def build(design):
    """Lay out the hinge, check it over the whole range of motion and save it for later steps."""
    p, cover = design.hinge, design.hinge['cover']
    linkage = FourBar.from_params(p)
    start = design.extension_deg
    angles = np.arange(start, design.max_angle_deg + .5, 1.)
    shifts = linkage.solve(angles)[0]
    directions = linkage.link_angles(angles)
    lengths = linkage.link_lengths
    assert abs(lengths['A'] - lengths['B']) < .02, 'all links must be the same part'

    thigh, shank, face, arm = ears_with_stop(design, linkage, angles, shifts)
    outline = cover_outline(design, linkage, angles, shifts, thigh)
    pivot_y = dict(thigh=(linkage.T1[1] + linkage.T2[1]) / 2,
                   shank=(linkage.S1[1] + linkage.S2[1]) / 2)
    neck_x, end_y, neck_mm = p['neck_x'], p['neck_end_y'], p['neck_mm']
    thigh = trim_neck(thigh, neck_mm['thigh'], pivot_y['thigh'], end_y['thigh'])
    shank = trim_neck(shank, neck_mm['shank'], pivot_y['shank'], end_y['shank'])

    # The ears must not meet during flexion, even with the band that continues the shank neck.
    half = neck_mm['shank'] / 2
    band = LineString([[neck_x['shank'], end_y['shank'] + 2], [neck_x['shank'], end_y['shank'] - 25]])
    long_shank = shank.union(band.buffer(half + .3, cap_style='flat'))
    moving = [to_thigh(long_shank, a, v) for a, v in zip(angles, shifts)]
    clashes = [a for a, g in zip(angles, moving) if g.intersection(thigh).area > .02]
    ear_gap = min(g.distance(thigh) for a, g in zip(angles, moving) if a >= start + 5)

    radius = p['link_radius_mm']
    links = {k: LineString([(0, 0), (length, 0)]).buffer(radius, ARC) for k, length in lengths.items()}
    swept = {}
    for i, (name, pivot) in enumerate((('A', linkage.S1), ('B', linkage.S2))):
        swept[name] = unary_union([
            to_thigh(affinity.translate(affinity.rotate(links[name], w[i], origin=(0, 0),
                                                        use_radians=True), *pivot), a, v)
            for a, v, w in zip(angles, shifts, directions)])
    spacer = p['axis']['tube_mm'] / 2
    to_bolts = (swept['A'].distance(Point(linkage.T2)) - spacer,
                swept['B'].distance(Point(linkage.T1)) - spacer)
    to_edge = min(outline.exterior.distance(g) for g in swept.values())
    assert all(outline.contains(g) for g in swept.values()), 'a link leaves the cover'
    assert min(to_bolts) > .3, 'a link hits a bolt of the other link'

    wall = min([Point(x).distance(thigh.exterior) for x in (linkage.T1, linkage.T2)]
               + [Point(x).distance(shank.exterior) for x in (linkage.S1, linkage.S2)])
    sine = linkage.link_angle_sine(angles)
    assert not clashes and ear_gap > .3, f'the ears collide at {clashes}'
    assert wall > p['axis']['hole_mm'] / 2 + 3 and sine.min() > .5 and face > 4
    assert thigh.geom_type == shank.geom_type == 'Polygon'

    # The bands must stay flat under the covers.
    column = {n: box(neck_x[n] - neck_mm['shank'] / 2, -FAR, neck_x[n] + neck_mm['shank'] / 2, FAR)
              for n in neck_x}
    lowest = min(to_shank(outline, a, v).intersection(column['shank']).bounds[1]
                 for a, v in zip(angles, shifts))
    highest = outline.intersection(column['thigh']).bounds[3]
    anchors = {k: np.array(v, float) for k, v in p['anchors'].items()}
    flat = {n: design.cuff(n)['flat_mm'] for n in anchors}
    assert lowest > anchors['shank'][1] - flat['shank'], 'the shank band bends under the cover'
    assert highest < anchors['thigh'][1] + flat['thigh'], 'the thigh band bends under the cover'

    Hinge(linkage, dict(thigh=thigh, shank=shank), links, outline, anchors, face, arm).save(design)

    width = moving_width(p, linkage, outline, shank, angles, shifts)
    x0, y0, x1, y1 = outline.bounds
    lean = math.radians(16.)                                  # axis of the straight leg
    across = np.asarray(outline.exterior.coords) @ np.array([math.cos(lean), -math.sin(lean)])
    pressure = 1e4 / arm / face / design.frame['titanium_mm']
    print(f'cover {x1 - x0:.1f} x {y1 - y0:.1f} mm; links stay {to_edge:.1f} mm inside its edge, '
          f'{to_bolts[0]:.1f} and {to_bolts[1]:.1f} mm from the bolts')
    print(f'stop: face {face:.1f} mm, arm {arm:.1f} mm; at 10 N m {1e4 / arm:.0f} N '
          f'and {pressure:.0f} MPa on the face')
    print(f'links {lengths["A"]:.2f} mm, sine between them from {sine.min():.2f}; '
          f'ears stay {ear_gap:.1f} mm apart; no contact before the stop')
    return dict(
        flexion_deg=[0, round(design.flexion_range_deg)],
        link_sine_min=round(float(sine.min()), 2),
        stop_face_mm=round(face, 1), stop_arm_mm=round(float(arm), 1),
        hinge_mm=[round(x1 - x0, 1), round(y1 - y0, 1)],
        hinge_across_leg_mm=round(float(np.ptp(across)), 1),
        hinge_cm2=round(outline.area / 100, 1),
        width_in_motion_mm=width)


def moving_width(params, linkage, outline, shank_ear, angles, shifts):
    """Largest front-to-back size of the hinge over the motion: seen from the thigh, from the shank."""
    top = box(-FAR, min(linkage.S1[1], linkage.S2[1]) - params['link_radius_mm'], FAR, FAR)
    ear = shank_ear.intersection(top)

    def extent(geometry):
        return float(np.ptp(np.asarray(geometry.convex_hull.exterior.coords)[:, 0]))

    from_thigh = max(extent(unary_union([outline, to_thigh(ear, a, v)])) for a, v in zip(angles, shifts))
    from_shank = max(extent(unary_union([to_shank(outline, a, v), ear])) for a, v in zip(angles, shifts))
    return [round(from_thigh), round(from_shank)]

"""Flat parts for production: polygons become true lines and arcs in DXF and STEP.

Shapely outlines consist of hundreds of short segments. A laser stutters on them, and such a part
cannot be dimensioned or edited in CAD.
"""
import math

import numpy as np
import trimesh
from shapely.geometry import Polygon

from .curves import cross2


def circle_through(a, b, c):
    """Centre and radius of the circle through three points, or None for a straight line."""
    d = 2 * cross2(b - a, c - a)
    if abs(d) < 1e-9:
        return None
    u, v = (b ** 2).sum() - (a ** 2).sum(), (c ** 2).sum() - (a ** 2).sum()
    centre = np.array([u * (c[1] - a[1]) - v * (b[1] - a[1]), v * (b[0] - a[0]) - u * (c[0] - a[0])]) / d
    return centre, float(np.linalg.norm(a - centre))


def to_arcs(ring, tolerance=.01):
    """Closed outline -> [(start, end, middle)]; middle is None for a straight line."""
    p = np.asarray(ring, float)[:, :2]
    if np.allclose(p[0], p[-1]):
        p = p[:-1]
    p = p[np.linalg.norm(p - np.roll(p, 1, 0), axis=1) > 1e-6]
    longest = int(np.argmax(np.linalg.norm(np.roll(p, -1, 0) - p, axis=1)))
    p = np.roll(p, -longest, 0)                               # do not start inside an arc
    q = np.vstack([p, p[:1]])
    n = len(q)

    def deviation(i, j):
        """How far the piece i..j is from one line or arc, and the middle point of that arc."""
        piece = q[i:j + 1]
        probes = np.vstack([piece, (piece[1:] + piece[:-1]) / 2])
        chord = piece[-1] - piece[0]
        span = np.linalg.norm(chord)
        from_line = np.abs(cross2(chord, probes - piece[0])).max() / span if span > 1e-9 else 9.
        if from_line < tolerance or j - i < 2:
            return from_line, None
        length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(piece, axis=0), axis=1))]
        middle = np.array([np.interp(length[-1] / 2, length, piece[:, k]) for k in (0, 1)])
        circle = circle_through(piece[0], middle, piece[-1])
        if circle is None:
            return from_line, None
        centre, radius = circle
        spokes = probes - centre
        angle = np.unwrap(np.arctan2(spokes[:, 1], spokes[:, 0])[:len(piece)])
        turn = angle[-1] - angle[0]
        if abs(turn) > math.radians(175) or np.any(np.diff(angle) * np.sign(turn) < -1e-6):
            return 9., None                                   # at most half a circle, no turning back
        on_arc = centre + (middle - centre) / np.linalg.norm(middle - centre) * radius
        return np.abs(np.hypot(*spokes.T) - radius).max(), on_arc

    out, i = [], 0
    while i < n - 1:                                          # longest piece within the tolerance
        low, high = i + 1, min(i + 2, n - 1)
        while high < n - 1 and deviation(i, high)[0] < tolerance:
            low, high = high, min(n - 1, i + (high - i) * 2)
        if deviation(i, high)[0] < tolerance:
            low = high
        while high - low > 1:
            k = (low + high) // 2
            low, high = (k, high) if deviation(i, k)[0] < tolerance else (low, k)
        out.append((q[i], q[low], deviation(i, low)[1]))
        i = low
    return out


def bulge(start, end, middle):
    """DXF bulge of an arc: tan(angle / 4), positive counter-clockwise."""
    if middle is None:
        return 0.
    a, b = start - middle, end - middle
    cosine = np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)
    angle = math.pi - math.acos(cosine)
    return math.tan(angle / 2) * (1 if cross2(a, b) < 0 else -1)


def polyline_measure(vertices):
    """Length and area of a closed DXF polyline [(x, y, bulge)], as the cutting machine reads it."""
    length = area = 0.
    for (x0, y0, b), (x1, y1, _) in zip(vertices, vertices[1:] + vertices[:1]):
        chord = math.hypot(x1 - x0, y1 - y0)
        area += (x0 * y1 - x1 * y0) / 2
        if abs(b) > 1e-9:
            angle = 4 * math.atan(b)
            radius = chord / 2 / math.sin(angle / 2)
            area += radius * radius / 2 * (angle - math.sin(angle))
            length += radius * angle
        else:
            length += chord
    return length, abs(area)


def as_circle(ring, tolerance=.02):
    """(centre, diameter) of a round ring, otherwise None."""
    points = np.asarray(ring.coords)[:, :2]
    polygon = Polygon(ring)
    centre = np.array(polygon.centroid.coords[0])
    probes = np.vstack([points, (points[1:] + points[:-1]) / 2])          # corners of a square lie on a circle too
    if np.ptp(np.hypot(*(probes - centre).T)) > tolerance:
        return None
    return centre, 2 * math.sqrt(polygon.area / math.pi)


def dxf_ring(modelspace, ring, layer='CUT', tolerance=.01):
    """Draw a ring in a DXF file as a circle or as a polyline with arcs."""
    circle = as_circle(ring)
    if circle:
        return modelspace.add_circle(tuple(circle[0]), circle[1] / 2, dxfattribs=dict(layer=layer))
    vertices = [(float(a[0]), float(a[1]), float(bulge(a, b, m))) for a, b, m in to_arcs(ring.coords, tolerance)]
    area = Polygon(ring).area
    assert abs(polyline_measure(vertices)[1] / area - 1) < .003, 'the DXF outline differs from the part'
    return modelspace.add_lwpolyline(vertices, format='xyb', close=True, dxfattribs=dict(layer=layer))


def wire(ring, z=0., tolerance=.01):
    import cadquery as cq

    def vector(p):
        return cq.Vector(float(p[0]), float(p[1]), float(z))

    return cq.Wire.assembleEdges([
        cq.Edge.makeLine(vector(a), vector(b)) if m is None
        else cq.Edge.makeThreePointArc(vector(a), vector(m), vector(b))
        for a, b, m in to_arcs(ring, tolerance)])


def plate(polygon, z0, z1, tolerance=.01):
    """Flat part as a CAD solid with true arcs and round holes."""
    import cadquery as cq
    z0, z1 = sorted((float(z0), float(z1)))
    openings, holes = [], []
    for ring in polygon.interiors:
        circle = as_circle(ring)
        if circle:
            holes.append(circle)
        else:
            openings.append(wire(ring.coords, z0, tolerance))
    outline = wire(polygon.exterior.coords, z0, tolerance)
    solid = cq.Solid.extrudeLinear(outline, openings, cq.Vector(0, 0, z1 - z0))
    for centre, diameter in holes:
        drill = cq.Solid.makeCylinder(diameter / 2, z1 - z0 + 2, cq.Vector(*map(float, centre), z0 - 1),
                                      cq.Vector(0, 0, 1))
        solid = solid.cut(drill)
    return solid


def to_mesh(solid, tolerance=.02, angle=.12):
    """CAD solid -> closed trimesh."""
    vertices, faces = solid.tessellate(tolerance, angle)
    mesh = trimesh.Trimesh([(p.x, p.y, p.z) for p in vertices], faces, process=True)
    mesh.merge_vertices()
    if mesh.volume < 0:
        mesh.invert()
    return mesh


def save_step(solid, path):
    import cadquery as cq
    cq.exporters.export(cq.Workplane(obj=solid), str(path))


def load_step(path):
    import cadquery as cq
    return cq.importers.importStep(str(path)).val()

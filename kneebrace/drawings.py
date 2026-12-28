"""Drawings of the production package, made with matplotlib."""
import math
import re

import matplotlib
import numpy as np
import shapely.affinity as affinity
import trimesh
from shapely.geometry import LineString, Polygon, box
from shapely.ops import polygonize, unary_union

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle  # noqa: E402
from matplotlib.path import Path  # noqa: E402

INK, DIMENSION, BEND, STOCK = '#1b1c1e', '#1f5fa8', '#b3341f', '#e0662f'
FILL = dict(titanium='#c9cdd3', steel='#b9a98c', cover='#4a4f57', fastener='#e3b04b', washer='#f4f1e6',
            pad='#8fae5d', tape='#3b3d44', carbon='#2f3237', lining='#a9c36f', jig='#d9c9a0')


def fill(ax, geometry, **style):
    """Polygon with holes."""
    for polygon in getattr(geometry, 'geoms', [geometry]):
        if polygon.geom_type != 'Polygon' or polygon.is_empty:
            continue
        rings = [np.asarray(ring.coords)[:, :2] for ring in (polygon.exterior, *polygon.interiors)]
        codes = np.concatenate([[Path.MOVETO] + [Path.LINETO] * (len(ring) - 1) for ring in rings])
        ax.add_patch(PathPatch(Path(np.vstack(rings), codes), **style))


def dimension(ax, start, end, text, offset=(0, 0), **style):
    start, end, offset = map(np.asarray, (start, end, offset))
    ax.annotate('', start + offset, end + offset, arrowprops=dict(arrowstyle='<->', lw=.7, color=DIMENSION))
    ax.text(*((start + end) / 2 + offset), text, color=DIMENSION, fontsize=8, ha='center', va='bottom', **style)
    for point in (start, end):
        ax.plot(*np.c_[point, point + offset], color=DIMENSION, lw=.4)


def finish(ax, title, margin=.03):
    ax.set_title(title, fontsize=9.5)
    ax.set_aspect('equal')
    ax.margins(margin)
    ax.autoscale_view()
    ax.axis('off')


def overall(ax, geometry, gap):
    x0, y0, x1, y1 = geometry.bounds
    dimension(ax, (x0, y1), (x1, y1), f'{x1 - x0:.1f}', (0, gap))
    dimension(ax, (x1, y0), (x1, y1), f'{y1 - y0:.1f}', (gap, 0), rotation=90)


def cutting_sheet(design, hinge, blanks, parts, bounds, placed, path):
    """Frame blanks with bending stations, link, cup, sheet layout and drill jig."""
    from .hardware import Dimensions
    from .production import PILOT_MM, STOP_STOCK_MM, drill_jig, pivot_distances
    size, thickness = Dimensions.of(design), design.frame['titanium_mm']
    figure = plt.figure(figsize=(17, 13))
    grid = figure.add_gridspec(3, 4, height_ratios=[1.25, 1.25, 1])

    notes = dict(thigh=f'orange: {STOP_STOCK_MM:g} mm of stock on the stop face, filed at assembly',
                 shank=f'countersink {size.ear_sink:g} x 45 deg for the rivets on the face away from the link')
    for row, (name, blank) in enumerate(blanks.items()):
        ax = figure.add_subplot(grid[row, :])
        fill(ax, blank.cut.difference(Polygon(blank.finished.exterior)), fc=STOCK, ec=BEND, lw=.6)
        fill(ax, blank.finished, fc=FILL['titanium'], ec=INK, lw=1)
        for station in blank.stations:
            x, y = station['at']
            radius = station['radius']
            label = '-' if radius is None else f'R{abs(radius)}' + ('' if radius < 0 else '↑')
            ax.plot(x, y, '|', color=BEND, ms=7)
            ax.text(x, y - 6.5, f'{station["s"]:g}\n{label}', fontsize=5.8, color=BEND, ha='center', va='top')
        middle = (blank.finished.bounds[0] + blank.finished.bounds[2]) / 2
        for pair in (blank.pivots[:2], blank.pivots[2:]):
            low, high = sorted(pair, key=lambda p: p[1])
            dimension(ax, low, high, f'{math.dist(low, high):.2f}', (26 if low[0] > middle else -26, 0))
        overall(ax, blank.finished, 9)
        finish(ax, f'{blank.title}: 1 pc, Ti-6Al-4V {thickness:g} mm, seen from outside. Pivots: pilot holes '
                   f'{PILOT_MM:g} mm, drill to 6 mm through the jig; {notes[name]}.\n'
                   'Red: bending stations, distance along the band and finished radius (towards the leg; ↑ away from it)')

    distances = pivot_distances(hinge)

    def flat(column, outline, holes, radius, color, title):
        ax = figure.add_subplot(grid[2, column])
        fill(ax, outline, fc=color, ec=INK, lw=1)
        for hole in holes:
            ax.add_patch(plt.Circle(hole, radius, fc='white', ec=INK, lw=.8))
        overall(ax, outline, 4)
        finish(ax, title, .08)
        return ax

    link_holes = [(0., 0.), (distances['link'], 0.)]
    ax = flat(0, hinge.links['A'], link_holes, size.hole_r, FILL['titanium'],
              f'Link: 4 equal pcs, titanium {thickness:g} mm\nholes {2 * size.hole_r:g} mm for the tube')
    dimension(ax, *link_holes, f'{distances["link"]:.2f}')
    cup_holes = [tuple(hinge.linkage.T2), tuple(hinge.linkage.T1)]
    ax = flat(1, hinge.cover, cup_holes, 2.5, FILL['steel'],
              f'Cup: 2 pcs, stainless {design.hinge["cover"]["cup_mm"]:g} mm, laser\nholes 5 mm, tap M6')
    dimension(ax, *cup_holes, f'{distances["thigh"]:.2f}')

    ax = figure.add_subplot(grid[2, 2])
    width, height = bounds[2] - bounds[0], bounds[3] - bounds[1]
    ax.add_patch(Rectangle(bounds[:2], width, height, fc='#f3f0e8', ec='#777', lw=.8))
    for i, angle, x, y in placed:
        item = affinity.translate(affinity.rotate(parts[i].outline, angle, origin=(0, 0)), x, y)
        fill(ax, item, fc=FILL['titanium'], ec=INK, lw=.7)
    finish(ax, f'All titanium of one brace\nsheet {thickness:g} mm, {width:.0f} x {height:.0f} mm')

    outline, rows = drill_jig(hinge)
    ax = flat(3, outline, [p for *_, pair in rows for p in pair], 3., FILL['jig'],
              'Drill jig: 1 pc, steel 5 mm\nholes 6 mm; both sides are drilled through it')
    for label, distance, pair in rows:
        ax.text(0, pair[0][1] + 1.5, f'{label}\n{distance:.2f}', ha='center', fontsize=7.5, color=DIMENSION)
    figure.tight_layout()
    figure.savefig(path, dpi=110)
    plt.close(figure)


# --- section through the hinge -----------------------------------------------------------------

def slice_mesh(mesh, origin, direction):
    """Cut a mesh with the plane through `origin` that contains `direction` and z -> polygons (along, z)."""
    from .checks.fasteners import inside
    u = np.array([*direction, 0.])
    start = np.array([*origin, 0.])
    segments = trimesh.intersections.mesh_plane(mesh, np.cross(u, [0, 0, 1.]), start)
    if not len(segments):
        return None
    lines = np.c_[((segments - start) @ u).ravel(), segments[:, :, 2].ravel()].round(4).reshape(-1, 2, 2)
    pieces = polygonize(unary_union([LineString(s) for s in lines if np.linalg.norm(s[0] - s[1]) > 1e-4]))
    solid = []
    for piece in pieces:
        if piece.area > 1e-3:
            along, z = piece.representative_point().coords[0]
            probe = np.array([[origin[0] + direction[0] * along + 1.3e-5, origin[1] + direction[1] * along + 2.1e-5, z]])
            if inside(mesh, probe)[0]:
                solid.append(piece)
    return unary_union(solid) if solid else None


def kind_of_part(name):
    """'Washer S2, at the ear' -> 'Washer at the ear': the same part at two pivots gets one label."""
    return re.sub(r',? [ST][12]\b,?', '', name)


def hinge_section(design, assembly, path, side='p'):
    """Two sections of the outer hinge at full extension: through the rivets and through the bolts."""
    angle, linkage = design.extension_deg, assembly.linkage
    plane = abs(design.hinge_plane[side])
    parts = []
    for part in assembly.parts:
        if part.side in (None, side) and part.kind not in ('carbon', 'lining'):
            vertices = assembly.place(part.mesh.vertices, part.moves_with, angle)
            parts.append((part, trimesh.Trimesh(vertices, part.mesh.faces, process=False)))

    from .config import KNEE_CENTRE
    s1, s2 = assembly.place(np.array([[*(p + KNEE_CENTRE), 0] for p in (linkage.S1, linkage.S2)]), 'shank', angle)[:, :2]
    t1, t2 = linkage.T1 + KNEE_CENTRE, linkage.T2 + KNEE_CENTRE
    rows = [(s2, s1, ('S2', 'S1'), 'Shank ear: the links turn on tubes held by rivets', 9),
            (t2, t1, ('T2', 'T1'), 'Thigh ear: M6 bolts hold the cup and the cover, the pad sits on the cup', 17)]
    above, width = 13.5, 96.
    figure, axes = plt.subplots(2, 1, figsize=(13, 8.8), height_ratios=[above + row[-1] for row in rows])
    for ax, (a, b, names, title, below) in zip(axes, rows):
        length = math.dist(a, b)
        left = -23 if length < 20 else -20
        direction = (b - a) / length
        seen = {}
        for part, mesh in parts:
            polygon = slice_mesh(mesh, a, direction)
            if polygon is None:
                continue
            polygon = polygon.intersection(box(-22, plane - below, length + 26, plane + above))
            if polygon.is_empty:
                continue
            fill(ax, polygon, fc=FILL[part.kind], ec=INK, lw=.7, zorder=3 if part.kind == 'fastener' else 2)
            largest = max(getattr(polygon, 'geoms', [polygon]), key=lambda g: g.area)
            point, name = largest.representative_point(), kind_of_part(part.name)
            if name not in seen or point.x > seen[name].x:
                seen[name] = point
        labels = sorted(seen.items(), key=lambda item: item[1].y)
        for (name, point), y in zip(labels, np.linspace(plane + 1.2 - below, plane + above - 1.5, len(labels))):
            ax.plot([point.x, length + 27, length + 32], [point.y, y, y], color='#555', lw=.7, zorder=9)
            ax.plot(point.x, point.y, 'o', ms=3, color=INK, zorder=10)
            ax.text(length + 33, y, name, fontsize=11, va='center')
        for x, name in ((0, names[0]), (length, names[1])):
            ax.plot([x, x], [plane - 5, plane + 11], '-.', color=BEND, lw=.7, zorder=8)
            ax.text(x, plane + 11.6, name, ha='center', fontsize=11, color=BEND)
        ax.set_title(f'{title}. The leg is below', fontsize=12, loc='left', color=INK)
        ax.set_xlim(left, left + width)
        ax.set_ylim(plane - below, plane + above)
        ax.set_aspect('equal')
        ax.axis('off')
    figure.tight_layout()
    figure.savefig(path, dpi=110)
    plt.close(figure)

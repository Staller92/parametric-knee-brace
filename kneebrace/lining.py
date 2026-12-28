"""The foam lining is cut from a flat sheet: flat pattern, stretch and the second layer.

The mid surface of the sheet is flattened with the as-rigid-as-possible method: every triangle may
only rotate, and the sheet looks for the smallest distortion.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay
from shapely import contains_xy
from shapely.geometry import LineString, Polygon
from shapely.ops import polygonize, unary_union

from .config import CUFFS
from .curves import close, cross2

MESH_MM = 5.
A4 = (297., 210.)


def _length(v):
    return float(np.hypot(*v))


def flatten(points, faces, start, iterations=150):
    """Mesh in space -> flat coordinates, triangle areas and principal stretches (leg : sheet)."""
    a, b, c = (points[faces[:, k]] for k in range(3))
    base = b - a
    length = np.linalg.norm(base, axis=1)
    x = base / length[:, None]
    along = ((c - a) * x).sum(1)
    height = np.linalg.norm(c - a - along[:, None] * x, axis=1)
    own = np.stack([np.zeros((len(faces), 2)), np.c_[length, 0 * length], np.c_[along, height]], 1)
    area = length * height / 2

    rows, columns, weights, edges = [], [], [], []
    for i in range(3):                                        # cotangent weights
        j, k = (i + 1) % 3, (i + 2) % 3
        p, q = own[:, i] - own[:, k], own[:, j] - own[:, k]
        weights.append(np.maximum((p * q).sum(1) / (2 * area), .02) / 2)
        rows.append(faces[:, i])
        columns.append(faces[:, j])
        edges.append(own[:, i] - own[:, j])
    i, j, w, d = np.concatenate(rows), np.concatenate(columns), np.concatenate(weights), np.vstack(edges)
    triangle = np.tile(np.arange(len(faces)), 3)
    n = len(points)
    laplacian = coo_matrix((np.r_[w, w, -w, -w], (np.r_[i, j, i, j], np.r_[i, j, j, i])), (n, n)).tolil()
    laplacian[0, :] = 0
    laplacian[0, 0] = 1
    solver = splu(laplacian.tocsc())

    flat = start.copy()
    for _ in range(iterations):
        covariance = np.zeros((len(faces), 2, 2))
        np.add.at(covariance, triangle, w[:, None, None] * d[:, :, None] * (flat[i] - flat[j])[:, None, :])
        u, _, v = np.linalg.svd(covariance)
        turn = np.einsum('nij,njk->nik', v.transpose(0, 2, 1), u.transpose(0, 2, 1))
        turn[np.linalg.det(turn) < 0] = np.eye(2)
        pull = w[:, None] * np.einsum('nij,nj->ni', turn[triangle], d)
        rhs = np.zeros((n, 2))
        np.add.at(rhs, i, pull)
        np.add.at(rhs, j, -pull)
        rhs[0] = 0
        flat = np.c_[solver.solve(rhs[:, 0]), solver.solve(rhs[:, 1])]

    on_sheet = np.stack([flat[faces[:, 1]] - flat[faces[:, 0]], flat[faces[:, 2]] - flat[faces[:, 0]]], -1)
    on_leg = np.stack([own[:, 1], own[:, 2]], -1)
    to_sheet = np.linalg.solve(on_leg.transpose(0, 2, 1), on_sheet.transpose(0, 2, 1)).transpose(0, 2, 1)
    return flat, area, 1 / np.linalg.svd(to_sheet, compute_uv=False)


def even_points(loop, step):
    line = LineString(close(np.asarray(loop)))
    count = max(int(line.length / step), 8)
    return np.array([line.interpolate(t, normalized=True).coords[0]
                     for t in np.linspace(0, 1, count, endpoint=False)])


def second_layer(outline, levels, nodes, room, limit):
    """Pieces of the pattern where the skin is further away than the limit."""
    def extended(line):                                       # reach past the edge of the pattern
        points = np.asarray(line)
        if np.allclose(points[0], points[-1]):
            return points
        first, last = points[0] - points[1], points[-1] - points[-2]
        return np.vstack([points[0] + first + 3 * first / np.linalg.norm(first), points,
                          points[-1] + last + 3 * last / np.linalg.norm(last)])

    pieces = polygonize(unary_union([outline.boundary, *[LineString(extended(v)) for v in levels]]))
    out = []
    for piece in pieces:
        if piece.area > 60 and outline.buffer(.1).contains(piece):
            inside = contains_xy(piece.buffer(-.2), *nodes.T)
            if inside.any() and room[inside].mean() > limit:
                out.append(np.asarray(piece.exterior.coords)[:-1])
    return out


def pattern(cuff):
    """Flat pattern of one lining as seen from the carbon side, and its numbers."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation

    foam = cuff.p['lining']
    domain = Polygon(cuff.lining_loops[0], cuff.lining_loops[1:])
    borders = [even_points(loop, MESH_MM / 2.5) for loop in cuff.lining_loops]
    x0, y0, x1, y1 = domain.bounds
    gx, gy = np.meshgrid(np.arange(x0, x1, MESH_MM), np.arange(y0, y1, MESH_MM))
    gx = gx + MESH_MM / 2 * (np.arange(len(gx)) % 2)[:, None]
    grid = np.c_[gx.ravel(), gy.ravel()]
    grid = grid[contains_xy(domain.buffer(-MESH_MM * .6), *grid.T)]
    uv = np.vstack(borders + [grid])
    faces = Delaunay(uv).simplices
    faces = faces[contains_xy(Polygon(borders[0], borders[1:]), *uv[faces].mean(1).T)]
    assert len(np.unique(faces)) == len(uv), 'a point of the pattern is outside the mesh'
    clockwise = cross2(uv[faces[:, 1]] - uv[faces[:, 0]], uv[faces[:, 2]] - uv[faces[:, 0]]) < 0
    faces[clockwise] = faces[clockwise][:, ::-1]

    points = cuff.band_face.offset(-.05 - cuff.p['carbon_under_mm'] - foam['sheet_mm'] / 2)(uv)
    centres = uv[faces].mean(1)
    facing = np.cross(points[faces[:, 1]] - points[faces[:, 0]], points[faces[:, 2]] - points[faces[:, 0]])
    outside = np.sign((facing * cuff.band_face.normal(centres)).sum(1)).mean()
    assert abs(outside) > .99
    flat, area, stretch = flatten(points, faces, uv - uv[0])
    flat[:, 0] *= outside
    stretch = np.abs(stretch - 1).max(1)

    limit, room_at_nodes = foam['second_layer_from_mm'], cuff.room_for_lining(uv)
    figure = plt.figure()
    levels = plt.tricontour(Triangulation(*flat.T, faces), room_at_nodes, [limit]).allsegs[0]
    plt.close(figure)
    ends = np.cumsum([0] + [len(b) for b in borders])
    loops = [flat[a:b] for a, b in zip(ends, ends[1:])]
    outline = Polygon(loops[0], loops[1:])
    assert outline.is_valid, 'the pattern overlaps itself'
    patches = second_layer(outline, [v for v in levels if len(v) > 4], flat, room_at_nodes, limit)

    order = np.argsort(stretch)
    cumulative = np.cumsum(area[order]) / area.sum()

    def stretch_at(share):
        index = min(np.searchsorted(cumulative, share), len(order) - 1)
        return round(float(stretch[order][index] * 100), 1)

    room = cuff.room_for_lining(centres)
    corners = np.asarray(outline.minimum_rotated_rectangle.exterior.coords)
    size = sorted((_length(corners[1] - corners[0]), _length(corners[2] - corners[1])), reverse=True)
    report = dict(area_cm2=round(float(area.sum()) / 100, 1), sheet_mm=[round(v) for v in size],
                  stretch_pct=dict(half=stretch_at(.5), p95=stretch_at(.95), max=stretch_at(1.)),
                  second_layer_share=round(float(area[room > limit].sum() / area.sum()), 3))
    drawing = dict(loops=[v.tolist() for v in loops], patches=[v.tolist() for v in patches], nodes=flat.tolist(),
                   faces=faces.tolist(), stretch_pct=(stretch * 100).round(2).tolist())
    return report, drawing


# --- files -------------------------------------------------------------------------------------

def lengthwise(loop):
    """Rotation that puts the long side of the pattern along the page."""
    corners = np.asarray(Polygon(loop).minimum_rotated_rectangle.exterior.coords)
    a, b = corners[1] - corners[0], corners[2] - corners[1]
    u = a if _length(a) > _length(b) else b
    u = u / _length(u)
    u = u if u[0] >= 0 else -u
    turn = np.array([[u[0], u[1]], [-u[1], u[0]]])
    return lambda points: np.asarray(points) @ turn.T


def save_template(design, drawings, path):
    """Full-size pattern on A4 sheets: print without scaling, cut out, trace on the foam."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    width, height = A4
    sheet = design.frame['lining']['sheet_mm']
    with PdfPages(path) as pdf:
        for name, drawing in drawings.items():
            turn = lengthwise(drawing['loops'][0])
            loops = [turn(v) for v in drawing['loops']]
            x0, y0, x1, y1 = Polygon(loops[0]).bounds
            assert x1 - x0 < width - 10 and y1 - y0 < height - 20, f'the {name} pattern does not fit on A4'
            shift = np.array([(width - x0 - x1) / 2, (height - y0 - y1) / 2 + 5])
            figure = plt.figure(figsize=(width / 25.4, height / 25.4))
            ax = figure.add_axes([0, 0, 1, 1])
            ax.set(xlim=(0, width), ylim=(0, height))
            ax.axis('off')
            for loop in loops:
                ax.plot(*(close(loop) + shift).T, color='#111', lw=1)
            for patch in drawing['patches']:
                ax.fill(*(turn(patch) + shift).T, fc='#f2c9a0', ec='#b3541f', lw=.8, ls='--')
            ax.plot([10, 110], [8, 8], color='#1f5fa8', lw=1)
            for x in (10, 110):
                ax.plot([x, x], [6, 10], color='#1f5fa8', lw=1)
            ax.text(60, 10, 'scale check: exactly 100 mm', color='#1f5fa8', ha='center', fontsize=8)
            ax.text(125, 7, f'{design.name}, {name} lining. Foam {sheet:g} mm, seen from the carbon side. '
                            'Orange: second layer. Print at 100%, no "fit to page".', fontsize=7)
            pdf.savefig(figure)
            plt.close(figure)


def save_files(design, drawings, folder):
    """DXF per cuff (CUT and PATCH layers), a full-size PDF and a picture of the stretch."""
    import ezdxf
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation
    sheet = design.frame['lining']['sheet_mm']
    figure, axes = plt.subplots(1, 2, figsize=(15, 5.6))
    for ax, name in zip(axes, CUFFS):
        drawing = drawings[name]
        turn = lengthwise(drawing['loops'][0])
        document = ezdxf.new(units=4)
        for layer, color in (('CUT', 7), ('PATCH', 30), ('TEXT', 2)):
            document.layers.add(layer, color=color)
        space = document.modelspace()
        for layer, loops in (('CUT', drawing['loops']), ('PATCH', drawing['patches'])):
            for loop in loops:
                space.add_lwpolyline(turn(loop).tolist(), close=True, dxfattribs=dict(layer=layer))
        x0, y0, x1, y1 = Polygon(turn(drawing['loops'][0])).bounds
        note = f'{design.name} {name} lining  EVA/PE foam {sheet:g} mm  1 pc'
        space.add_text(note, height=4, dxfattribs=dict(layer='TEXT')).set_placement((x0, y0 - 8))
        document.saveas(folder / f'{design.name}_lining_{name}.dxf')

        nodes = turn(drawing['nodes'])
        picture = ax.tripcolor(Triangulation(*nodes.T, drawing['faces']), np.minimum(drawing['stretch_pct'], 6),
                               cmap='Blues', vmin=0, vmax=6)
        for loop in drawing['loops']:
            ax.plot(*close(turn(loop)).T, color='#111', lw=1)
        for patch in drawing['patches']:
            ax.plot(*turn(patch).T, color='#b3541f', lw=1.2, ls='--')
        ax.set_aspect('equal')
        ax.axis('off')
        ax.set_title(f'{name.capitalize()}: {x1 - x0:.0f} x {y1 - y0:.0f} mm. Dashed orange: second layer', fontsize=11)
    figure.colorbar(picture, ax=axes, shrink=.75, label='stretch or compression of the foam, %')
    figure.suptitle(f'{design.name}: flat pattern of the {sheet:g} mm foam lining', fontsize=13)
    figure.savefig(folder / f'{design.name}_lining.png', dpi=110, bbox_inches='tight')
    plt.close(figure)
    save_template(design, drawings, folder / f'{design.name}_lining_A4.pdf')

"""Smooth shell parts: a bicubic B-spline surface, a fair outline and a thickness.

`Shell` turns one description into both a mesh for 3D printing and an exact CAD solid for STEP,
so the two can be checked against each other.

Surface parameters are (u, v): u is the length around the leg (angle x UNROLL_RADIUS), v the height.
"""
import numpy as np
import scipy.sparse as sparse
import trimesh
from scipy.interpolate import BSpline, NdBSpline, make_interp_spline
from scipy.sparse.linalg import spsolve
from scipy.spatial import Delaunay
from shapely import contains_xy, distance, points as shapely_points
from shapely.geometry import Polygon

from .curves import close, cross2, resample

UNROLL_RADIUS = 65.0
FULL_TURN = 2 * np.pi * UNROLL_RADIUS


def knots(low, high, step, degree=3):
    count = int(np.ceil((high - low) / step))
    return np.r_[[low] * degree, np.linspace(low, high, count + 1), [high] * degree]


def fit_surface(u, v, value, weight, box, step, smooth):
    """Smoothing B-spline value(u, v): least squares plus a bending penalty.

    Empty places are bridged smoothly. Returns the spline and the residuals at the points.
    """
    u0, u1, v0, v1 = box
    tu, tv = knots(u0, u1, step), knots(v0, v1, step)
    nu, nv = len(tu) - 4, len(tv) - 4
    basis_u = BSpline.design_matrix(np.clip(u, u0, u1), tu, 3).tocsr()
    basis_v = BSpline.design_matrix(np.clip(v, v0, v1), tv, 3).tocsr()
    columns = (basis_u.indices.reshape(-1, 4)[:, :, None] * nv + basis_v.indices.reshape(-1, 4)[:, None])
    values = basis_u.data.reshape(-1, 4)[:, :, None] * basis_v.data.reshape(-1, 4)[:, None]
    rows = np.repeat(np.arange(len(u)), 16)
    matrix = sparse.csr_matrix((values.ravel(), (rows, columns.ravel())), (len(u), nu * nv))

    def second(n):
        return sparse.diags([1., -2., 1.], [0, 1, 2], (n - 2, n))

    def first(n):
        return sparse.diags([-1., 1.], [0, 1], (n - 1, n))

    bend_u = sparse.kron(second(nu), sparse.identity(nv))
    bend_v = sparse.kron(sparse.identity(nu), second(nv))
    twist = sparse.kron(first(nu), first(nv))
    penalty = bend_u.T @ bend_u + bend_v.T @ bend_v + 2 * twist.T @ twist
    normal = matrix.T @ matrix.multiply(weight[:, None]) + smooth * penalty
    coefficients = spsolve(normal.tocsc(), matrix.T @ (weight * value))
    spline = NdBSpline((tu, tv), coefficients.reshape(nu, nv), 3)
    return spline, matrix @ coefficients - value


class Surface:
    """C2 surface in space interpolated through a grid of points."""

    def __init__(self, grid_u, grid_v, points):
        self.grid_u, self.grid_v, self.points = grid_u, grid_v, points
        along_u = make_interp_spline(grid_u, points, k=3, axis=0)
        along_v = make_interp_spline(grid_v, np.moveaxis(along_u.c, 1, 0), k=3, axis=0)
        self.tu, self.tv = along_u.t, along_v.t
        self.coefficients = np.moveaxis(along_v.c, 1, 0)
        self.spline = NdBSpline((self.tu, self.tv), self.coefficients, 3)

    def __call__(self, uv, derivative=(0, 0)):
        low, high = [self.grid_u[0], self.grid_v[0]], [self.grid_u[-1], self.grid_v[-1]]
        return self.spline(np.clip(np.asarray(uv, float), low, high), nu=derivative)

    def tangents(self, uv):
        return self(uv, (1, 0)), self(uv, (0, 1))

    def normal(self, uv):
        """Unit normal, away from the leg."""
        along_u, along_v = self.tangents(uv)
        n = np.cross(along_v, along_u)
        return n / np.linalg.norm(n, axis=-1, keepdims=True)

    def offset(self, distance_mm):
        """Surface shifted along the normal by a number or by a function of uv."""
        uv = np.stack(np.meshgrid(self.grid_u, self.grid_v, indexing='ij'), -1)
        shift = distance_mm(uv) if callable(distance_mm) else distance_mm
        moved = self.points + self.normal(uv) * np.asarray(shift)[..., None]
        return Surface(self.grid_u, self.grid_v, moved)

    def to_occ(self):
        return occ_surface(self.tu, self.tv, self.coefficients)


def occ_surface(tu, tv, coefficients):
    from OCP.Geom import Geom_BSplineSurface
    from OCP.gp import gp_Pnt
    from OCP.TColgp import TColgp_Array2OfPnt
    rows, columns = coefficients.shape[:2]
    poles = TColgp_Array2OfPnt(1, rows, 1, columns)
    for i in range(rows):
        for j in range(columns):
            poles.SetValue(i + 1, j + 1, gp_Pnt(*map(float, coefficients[i, j])))
    (ku, mu), (kv, mv) = occ_knots(tu), occ_knots(tv)
    return Geom_BSplineSurface(poles, ku, kv, mu, mv, 3, 3)


def occ_knots(t):
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    unique, count = np.unique(t, return_counts=True)
    values, multiplicity = TColStd_Array1OfReal(1, len(unique)), TColStd_Array1OfInteger(1, len(unique))
    for i, (value, times) in enumerate(zip(unique, count), 1):
        values.SetValue(i, float(value))
        multiplicity.SetValue(i, int(times))
    return values, multiplicity


class Shell:
    """A part between an outer and an inner surface that share their parameters.

    loops    closed outlines in uv: the outer one first, then the openings
    square   straight cut edges; otherwise the edges are rounded with half the thickness
    """

    def __init__(self, outer, inner, loops, square=False):
        self.outer, self.inner, self.square = outer, inner, square
        loops = [np.asarray(loop) for loop in loops]
        self.loops = loops if square else [self._inset(loop, i == 0) for i, loop in enumerate(loops)]

    def _edge_frame(self, loop, is_outline):
        """Edge points on both surfaces, thickness direction, direction out of the material."""
        tangent = np.roll(loop, -1, 0) - np.roll(loop, 1, 0)
        along_u, along_v = self.outer.tangents(loop)
        direction = along_u * tangent[:, :1] + along_v * tangent[:, 1:]
        a, b = self.outer(loop), self.inner(loop)
        thickness = np.linalg.norm(a - b, axis=1, keepdims=True)
        normal = (a - b) / thickness
        side = np.cross(direction, normal)
        side /= np.linalg.norm(side, axis=1, keepdims=True)
        side *= self._outward_sign(loop, side, along_u, along_v) * (1 if is_outline else -1)
        return a, b, normal, side, thickness, along_u, along_v

    @staticmethod
    def _outward_sign(loop, side, along_u, along_v):
        step = np.stack([(side * along_u).sum(1) / (along_u ** 2).sum(1),
                         (side * along_v).sum(1) / (along_v ** 2).sum(1)], 1)
        step /= np.linalg.norm(step, axis=1, keepdims=True)
        inside = contains_xy(Polygon(loop), *(loop - .3 * step).T)
        return 1 if inside.mean() > .5 else -1

    def _inset(self, loop, is_outline):
        """The line where the faces end and the rounded edge begins: half a thickness inside."""
        _, _, _, side, thickness, su, sv = self._edge_frame(loop, is_outline)
        metric = np.stack([np.stack([(su * su).sum(1), (su * sv).sum(1)], 1),
                           np.stack([(su * sv).sum(1), (sv * sv).sum(1)], 1)], 1)
        rhs = np.stack([(side * su).sum(1), (side * sv).sum(1)], 1)[..., None]
        shift = np.linalg.solve(metric, rhs)[..., 0]
        polygon = Polygon(loop - shift * thickness / 2).buffer(0)
        polygon = max(getattr(polygon, 'geoms', [polygon]), key=lambda g: g.area)
        return resample(np.asarray(polygon.exterior.coords), 1.0)

    def _edge(self, loop, is_outline, steps):
        """Points of the edge surface from the outer to the inner face."""
        if self.square:
            a, b = self.outer(loop), self.inner(loop)
            return a + (b - a) * np.linspace(0, 1, steps + 1)[:, None, None]
        a, b, normal, side, thickness, *_ = self._edge_frame(loop, is_outline)
        angle = np.linspace(0, np.pi, steps + 1)[:, None, None]
        return (a + b) / 2 + thickness / 2 * (normal * np.cos(angle) + side * np.sin(angle))

    def mesh(self, size=1.5, edge_steps=6):
        """Watertight mesh of nearly equilateral triangles with sides of about `size` mm."""
        loops = [resample(close(loop), size) for loop in self.loops]
        if self.square:                          # collinear points break the triangulation
            noise = np.random.default_rng(0)
            loops = [loop + noise.uniform(-1e-4, 1e-4, loop.shape) for loop in loops]
        nodes, faces = triangulate(loops, size)

        count = len(nodes)
        vertices, all_faces, total = [self.outer(nodes), self.inner(nodes)], [faces[:, ::-1], faces + count], 2 * count
        start = 0
        for k, loop in enumerate(loops):
            n = len(loop)
            edge = self._edge(loop, k == 0, edge_steps)
            rings = [np.arange(start, start + n)]
            for step in range(1, edge_steps):
                vertices.append(edge[step])
                rings.append(np.arange(total, total + n))
                total += n
            rings.append(np.arange(start, start + n) + count)
            for a, b in zip(rings, rings[1:]):
                a2, b2 = np.roll(a, -1), np.roll(b, -1)
                all_faces.append(np.vstack([np.c_[a, a2, b2], np.c_[a, b2, b]]))
            start += n
        mesh = trimesh.Trimesh(np.vstack(vertices), np.vstack(all_faces), process=False)
        trimesh.repair.fix_normals(mesh)
        return mesh

    def solid(self, segments=6, tolerance=.02):
        """CAD solid: two trimmed NURBS faces and the edge surfaces, sewn together."""
        from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                        BRepBuilderAPI_MakeSolid, BRepBuilderAPI_MakeWire,
                                        BRepBuilderAPI_Sewing)
        from OCP.BRepLib import BRepLib
        from OCP.Geom2d import Geom2d_BSplineCurve
        from OCP.gp import gp_Pnt2d
        from OCP.ShapeFix import ShapeFix_Face
        from OCP.TColgp import TColgp_Array1OfPnt2d
        from OCP.TopAbs import TopAbs_SHELL
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        import cadquery as cq

        sewing = BRepBuilderAPI_Sewing(tolerance)
        outlines = []
        for k, loop in enumerate(self.loops):
            nodes = resample(close(loop), 2.0)
            n = len(nodes)
            at = np.arange(n + 1.)
            curve = make_interp_spline(at, close(nodes), k=3, bc_type='periodic')
            edge = self._edge(nodes, k == 0, 12)
            edge = np.concatenate([edge, edge[:, :1]], 1)
            edge_spline = make_interp_spline(at, np.moveaxis(edge, 1, 0), k=3, axis=0, bc_type='periodic')
            cuts = np.round(np.linspace(0, n, segments + 1)).astype(int)
            pieces = []
            for a, b in zip(cuts, cuts[1:]):
                grid = np.linspace(a, b, 2 * (b - a) + 1)
                piece = make_interp_spline(grid, curve(grid), k=3)
                poles = TColgp_Array1OfPnt2d(1, len(piece.c))
                for i, point in enumerate(piece.c, 1):
                    poles.SetValue(i, gp_Pnt2d(*map(float, point)))
                values, multiplicity = occ_knots(piece.t)
                pieces.append(Geom2d_BSplineCurve(poles, values, multiplicity, 3))
                points = edge_spline(grid)
                points[:, 0], points[:, -1] = self.outer(curve(grid)), self.inner(curve(grid))
                side = Surface(grid, np.linspace(0, 1, 13), points)
                sewing.Add(BRepBuilderAPI_MakeFace(side.to_occ(), 1e-6).Face())
            outlines.append(pieces)

        for surface in (self.outer, self.inner):
            geometry = surface.to_occ()
            wires = []
            for pieces in outlines:
                wire = BRepBuilderAPI_MakeWire()
                for piece in pieces:
                    edge = BRepBuilderAPI_MakeEdge(piece, geometry).Edge()
                    BRepLib.BuildCurves3d_s(edge)
                    wire.Add(edge)
                assert wire.IsDone(), 'an outline does not close'
                wires.append(wire.Wire())
            face = BRepBuilderAPI_MakeFace(geometry, wires[0], True)
            for wire in wires[1:]:
                face.Add(wire)
            fixed = ShapeFix_Face(face.Face())
            fixed.FixOrientation()
            sewing.Add(fixed.Face())

        sewing.Perform()
        shells = TopExp_Explorer(sewing.SewedShape(), TopAbs_SHELL)
        assert shells.More() and sewing.NbFreeEdges() == 0, 'the faces of a part do not join'
        solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(shells.Current())).Solid()
        BRepLib.OrientClosedSolid_s(solid)
        solid = cq.Shape.cast(solid)
        assert solid.isValid(), 'a part is not a valid solid'
        return solid


def triangulate(loops, size, relax=25):
    """Even triangles inside the first loop and outside the others. Loop points come first."""
    domain = Polygon(loops[0], loops[1:])
    border = np.vstack(loops)
    x0, y0, x1, y1 = domain.bounds
    gx, gy = np.meshgrid(np.arange(x0, x1, size), np.arange(y0, y1, size * .866))
    gx = gx + (np.arange(len(gx)) % 2)[:, None] * size / 2
    inner = np.c_[gx.ravel(), gy.ravel()]
    inner = inner[contains_xy(domain, *inner.T)]
    inner = inner[distance(shapely_points(inner), domain.boundary) > .55 * size]
    fixed = len(border)

    def triangles(nodes):
        faces = Delaunay(nodes).simplices
        return faces[contains_xy(domain, *nodes[faces].mean(1).T)]

    def edges(faces):
        return np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])

    for _ in range(relax):                                    # move inner points to the neighbours' mean
        nodes = np.vstack([border, inner])
        links = edges(triangles(nodes))
        links = np.vstack([links, links[:, ::-1]])
        total = np.zeros_like(nodes)
        np.add.at(total, links[:, 0], nodes[links[:, 1]])
        count = np.bincount(links[:, 0], minlength=len(nodes))[fixed:]
        mean = np.where(count[:, None] > 0, total[fixed:] / np.maximum(count, 1)[:, None], inner)
        good = contains_xy(domain, *mean.T)
        inner = np.where(good[:, None], .4 * inner + .6 * mean, inner)

    nodes = np.vstack([border, inner])
    faces = triangles(nodes)
    unique, count = np.unique(np.sort(edges(faces), 1), axis=0, return_counts=True)
    open_edges, start = {tuple(edge) for edge in unique[count == 1]}, 0
    for loop in loops:
        n = len(loop)
        wanted = {tuple(sorted((start + i, start + (i + 1) % n))) for i in range(n)}
        assert wanted <= open_edges, 'an outline is missing from the mesh'
        open_edges -= wanted
        start += n
    assert not open_edges, 'the mesh has extra open edges'
    a, b, c = (nodes[faces[:, k]] for k in range(3))
    clockwise = cross2(b - a, c - a) < 0
    faces[clockwise] = faces[clockwise][:, ::-1]
    return nodes, faces

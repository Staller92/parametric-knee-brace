"""Closed and open curves in the unrolled skin: resampling, smoothing and fair cuff edges."""
import numpy as np
import shapely
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, identity, vstack
from shapely.geometry import Polygon


def cross2(a, b):
    """z component of the cross product of plane vectors."""
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def close(points):
    return np.vstack([points, points[:1]])


def resample(points, step):
    """Evenly spaced points along a polyline, without the last one."""
    length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    count = max(12, int(round(length[-1] / step)))
    at = np.linspace(0, length[-1], count + 1)[:-1]
    return np.stack([np.interp(at, length, points[:, k]) for k in (0, 1)], 1)


def smooth_loop(points, sigma):
    """Gaussian smoothing of a closed curve along its length."""
    dense = resample(points, .5)
    dense = gaussian_filter1d(dense, sigma / .5, axis=0, mode='wrap')
    return resample(close(dense), 1.)


def spline_through(points, per_segment=20):
    """Open centripetal Catmull-Rom curve through the points; it does not overshoot."""
    points = np.vstack([2 * points[0] - points[1], points, 2 * points[-1] - points[-2]])
    out = []
    for i in range(1, len(points) - 2):
        p0, p1, p2, p3 = points[i - 1:i + 3]
        chords = [max(np.linalg.norm(v), 1e-6) ** .5 for v in (p1 - p0, p2 - p1, p3 - p2)]
        t = np.cumsum([0, *chords])
        x = np.linspace(t[1], t[2], per_segment, endpoint=False)[:, None]

        def lerp(a, b, i, j):
            return ((t[j] - x) * a + (x - t[i]) * b) / (t[j] - t[i])

        a, b, c = lerp(p0, p1, 0, 1), lerp(p1, p2, 1, 2), lerp(p2, p3, 2, 3)
        out.append(lerp(lerp(a, b, 0, 2), lerp(b, c, 1, 3), 1, 2))
    return np.vstack(out + [points[-2:-1]])


def signed_distance(polygon, points):
    """Distance to the edge, positive outside."""
    sign = np.where(shapely.contains_xy(polygon, *points.T), -1, 1)
    return sign * shapely.distance(polygon.exterior, shapely.points(points))


def arc_loop(points, tolerance, min_radius, must_cover=None, limit_y=None, up=1, back_off=0.,
             iterations=10):
    """Redraw a closed outline as a chain of arcs and straight lines that touch smoothly.

    The curve stays within `tolerance` of the original and never bends tighter than `min_radius`.
    Each iteration solves a linear program: the unknowns are normal shifts x of the points, the
    curvature is c0 + C x, and minimising the sum of curvature jumps gives piecewise constant
    curvature, which is exactly a chain of arcs.

    must_cover   area the outline has to contain (the titanium band with its margin)
    limit_y      height the outline must not cross; `up` tells on which side it may be
    back_off     how far to retreat from the other cuff where the edge faces the knee at the back
    """
    original = Polygon(points).buffer(0)
    if not original.exterior.is_ccw:
        original = Polygon(np.asarray(original.exterior.coords)[::-1])
    p = gaussian_filter1d(resample(np.asarray(original.exterior.coords), 1.), 4, axis=0, mode='wrap')

    for iteration in range(iterations):
        p = resample(close(p), 1.)
        n = len(p)
        index = np.arange(n)
        before, after = np.roll(index, 1), np.roll(index, -1)
        tangent = p[after] - p[before]
        tangent /= np.linalg.norm(tangent, axis=1)[:, None]
        normal = np.c_[tangent[:, 1], -tangent[:, 0]]
        step_sq = np.linalg.norm(p[after] - p, axis=1).mean() ** 2

        rows = np.r_[index, index, index]
        c0 = ((p[before] - 2 * p + p[after]) * normal).sum(1) / step_sq
        curvature = csr_matrix((np.r_[(normal[before] * normal).sum(1), np.full(n, -2.),
                                      (normal[after] * normal).sum(1)] / step_sq,
                                (rows, np.r_[before, index, after])), (n, n))
        jump = csr_matrix((np.r_[np.ones(n), -np.ones(n)],
                           (np.r_[index, index], np.r_[after, index])), (n, n))

        offset = signed_distance(original, p)
        low, high = -tolerance - offset, tolerance - offset
        if must_cover is not None:
            inside = signed_distance(must_cover, p)
            low = np.where(inside < tolerance + 6, np.maximum(low, -inside), low)
        if back_off:
            faces_knee = np.clip((-up * normal[:, 1] - .2) / .4, 0, 1)
            beside = np.maximum(must_cover.bounds[0] - p[:, 0], p[:, 0] - must_cover.bounds[2])
            share = faces_knee * np.clip((beside - 12) / 15, 0, 1)
            high = np.minimum(high, tolerance - share * (tolerance + back_off) - offset)
        if limit_y is not None:
            towards = -up * normal[:, 1]
            room = up * (p[:, 1] - limit_y) / np.maximum(towards, .2)
            high = np.where(towards > .2, np.minimum(high, room), high)

        trust = max(3. * .6 ** iteration, .15)
        high = np.maximum(high, low + .02)
        low, high = (np.maximum(low, np.minimum(-trust, high - .01)),
                     np.minimum(high, np.maximum(trust, low + .01)))

        # variables: shifts x, curvature jumps s >= |D(c0 + C x)|, excess w >= |c| - 1/min_radius
        eye, zero = identity(n, format='csr'), csr_matrix((n, n))
        jumps, jumps0 = jump @ curvature, jump @ c0
        result = linprog(
            np.r_[np.zeros(n), np.ones(n), np.full(n, 5.)],
            A_ub=vstack([hstack([jumps, -eye, zero]), hstack([-jumps, -eye, zero]),
                         hstack([curvature, zero, -eye]), hstack([-curvature, zero, -eye])]).tocsr(),
            b_ub=np.r_[-jumps0, jumps0, 1 / min_radius - c0, 1 / min_radius + c0],
            bounds=list(zip(np.r_[low, np.zeros(2 * n)], np.r_[high, np.full(2 * n, np.inf)])),
            method='highs')
        assert result.status == 0, result.message
        p = p + result.x[:n, None] * normal
    return p


def edge_report(points):
    """Number of arcs and inflections, smallest radius and length of a closed outline."""
    q = resample(close(points), 1.)
    step = np.roll(q, -1, 0) - q
    heading = np.arctan2(step[:, 1], step[:, 0])
    length = np.linalg.norm(step, axis=1)
    curvature = ((heading - np.roll(heading, 1) + np.pi) % (2 * np.pi) - np.pi) / length
    sign = np.sign(np.where(np.abs(curvature) < 1e-3, 0, curvature))
    sign = sign[sign != 0]
    jumps = np.abs(np.roll(curvature, -3) - np.roll(curvature, 3)) > 3e-3
    return dict(arcs=int((jumps & ~np.roll(jumps, 1)).sum()),
                inflections=int((np.roll(sign, 1) != sign).sum()),
                min_radius_mm=round(float(1 / np.abs(curvature).max()), 1),
                length_mm=round(float(length.sum())))

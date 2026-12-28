"""The skin of a leg segment as a smooth surface in unrolled coordinates."""
import numpy as np

from .config import DATA
from .surfaces import FULL_TURN, UNROLL_RADIUS, Surface, fit_surface


class Unroll:
    """Cylindrical coordinates around the axis of a segment: (u, v) and the radius.

    The axis is a design parameter, because the cuff outlines are drawn in these coordinates.
    """

    def __init__(self, axis):
        self.x, self.z = np.array(axis['x']), np.array(axis['z'])

    def axis_at(self, y):
        return np.polyval(self.x, y), np.polyval(self.z, y)

    def uv(self, points):
        points = np.asarray(points, float)
        x, z = self.axis_at(points[..., 1])
        angle = np.arctan2(points[..., 2] - z, points[..., 0] - x) % (2 * np.pi)
        return np.stack([UNROLL_RADIUS * angle, points[..., 1]], -1)

    def radius(self, points):
        x, z = self.axis_at(points[:, 1])
        return np.hypot(points[:, 0] - x, points[:, 2] - z)

    def point(self, uv, radius):
        angle, y = uv[..., 0] / UNROLL_RADIUS, uv[..., 1]
        x, z = self.axis_at(y)
        return np.stack([x + radius * np.cos(angle), y, z + radius * np.sin(angle)], -1)

    def radius_of_plane(self, uv, z):
        """Radius at which the ray at uv meets the plane of constant z."""
        return (z - self.axis_at(uv[:, 1])[1]) / np.sin(uv[:, 0] / UNROLL_RADIUS)


def skin_surface(leg, cuff_name, cuff, unroll):
    """Smooth skin of the thigh or the shank, fitted to the scan."""
    y0, y1 = cuff['height_range_mm']
    points, normals = leg.sample()
    share = leg.thigh_share(points)
    if cuff_name == 'thigh':
        on_segment, points, normals = share > .5, leg.thigh(points), normals @ leg.thigh_axes.T
    else:
        on_segment, points, normals = share < .5, leg.shank(points), normals @ leg.shank_axes.T
    keep = on_segment & (points[:, 1] > y0) & (points[:, 1] < y1)
    points, normals = points[keep], normals[keep]

    uv, radius = unroll.uv(points), unroll.radius(points)
    outwards = unroll.point(uv, radius + 1) - points
    outer = (normals * outwards).sum(1) > .3
    uv, radius, weight = uv[outer], radius[outer], np.ones(outer.sum())

    if 'skin_extension' in cuff:                              # the scan ends below the top of the cuff
        angle, height, r, w = np.loadtxt(DATA / cuff['skin_extension'], delimiter=',', skiprows=1).T
        uv = np.vstack([uv, np.c_[np.radians(angle) * UNROLL_RADIUS, height]])
        radius, weight = np.r_[radius, r], np.r_[weight, w]

    spline, _ = fit_surface(*uv.T, radius, weight, (0., FULL_TURN, y0, y1), cuff['knots_mm'],
                            cuff['smooth'])
    grid_u = np.linspace(.5 * UNROLL_RADIUS, 5.78 * UNROLL_RADIUS, 121)
    grid_v = np.linspace(y0, y1, int((y1 - y0) / 2.75) + 1)
    grid = np.stack(np.meshgrid(grid_u, grid_v, indexing='ij'), -1)
    r = spline(grid)

    limit = cuff.get('skin_straight_above_mm')
    if limit:                                                 # hardly any data above: go on straight
        above = grid[..., 1] > limit
        at_limit = grid[above].copy()
        at_limit[:, 1] = limit
        slope = spline(at_limit) - spline(at_limit - [0., 1.])
        r[above] = spline(at_limit) + (grid[above][:, 1] - limit) * slope
    return Surface(grid_u, grid_v, unroll.point(grid, r))

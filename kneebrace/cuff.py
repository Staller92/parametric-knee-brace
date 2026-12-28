"""One cuff: the titanium band shaped to the leg, the carbon around it and the foam lining.

Order from the skin outwards: foam lining | inner carbon plies | titanium band | outer carbon plies.
The band is a horseshoe that runs from the outer hinge around the front of the leg to the inner
hinge. It is flat only at the hinges, elsewhere it follows the skin.
"""
import math

import numpy as np
from scipy.interpolate import splev, splprep
from scipy.ndimage import gaussian_filter1d
from shapely import distance, points as shapely_points
from shapely.geometry import LineString, Polygon, box
from shapely.ops import unary_union

from .config import KNEE_CENTRE, SIDES
from .curves import arc_loop, close, edge_report, resample, smooth_loop, spline_through
from .leg import smoothstep
from .skin import Unroll, skin_surface
from .surfaces import FULL_TURN, UNROLL_RADIUS, Shell, Surface, fit_surface

FILM = .02          # gap between touching bodies in the model, mm
FAR = 999.


def largest(geometry):
    return max(getattr(geometry, 'geoms', [geometry]), key=lambda part: part.area)


class Cuff:
    def __init__(self, design, hinge, name, leg):
        self.design, self.hinge, self.name = design, hinge, name
        self.p = design.cuff(name)
        self.up = 1 if name == 'thigh' else -1                # away from the knee
        self.anchor = hinge.anchors[name] + KNEE_CENTRE
        layers, _ = design.layers()
        self.ear_layer = layers['MID']

        self.unroll = Unroll(self.p['unroll_axis'])
        self.skin = skin_surface(leg, name, self.p, self.unroll)
        self.band_face = self._band_face()                    # inner face of the titanium
        self.mould_face = self.band_face.offset(-self.p['carbon_under_mm'])
        self._lay_out_band()

    def plane(self, side):
        """z of the inner face of the ear on one side."""
        return self.design.hinge_plane[side] + SIDES[side] * self.ear_layer[0]

    # --- surface under the titanium -----------------------------------------------------------

    def _band_face(self):
        """Smooth surface that lies in the hinge planes at the ears and follows the skin elsewhere."""
        p, y_range = self.p, self.p['height_range_mm']
        grid_u = np.linspace(.45 * UNROLL_RADIUS, 5.83 * UNROLL_RADIUS, 220)
        grid_v = np.linspace(*y_range, int((y_range[1] - y_range[0]) / 1.5) + 1)
        grid = np.stack(np.meshgrid(grid_u, grid_v, indexing='ij'), -1)
        flat_grid = grid.reshape(-1, 2)

        over_skin = self.skin.offset(p['skin_to_titanium_mm'])(flat_grid)
        uv = self.unroll.uv(over_skin)
        spline, _ = fit_surface(uv[:, 0], np.clip(uv[:, 1], *y_range), self.unroll.radius(over_skin),
                                np.ones(len(uv)), (0., FULL_TURN, *y_range), p['knots_mm'], .05)
        follow = spline(grid).ravel()

        # Exactly flat under the ears; a cubic ramp of weights lets the fit choose the transition.
        target, cap = follow.copy(), np.full(len(follow), FAR)
        to_flat = np.full(len(follow), 99.)
        footprints = {side: self._flat_footprint(side) for side in SIDES}
        for side, sign in SIDES.items():
            plane_radius = self.unroll.radius_of_plane(flat_grid, self.plane(side))
            d = distance(shapely_points(flat_grid), footprints[side])
            target = np.where(d < 1.6, plane_radius, target)
            to_flat = np.minimum(to_flat, d)
            if 'clear_of_links_mm' in p:                      # the links pass here on the outside
                space = self.unroll.point(flat_grid, follow)
                near = ((np.abs(space[:, 0] - self.anchor[0]) < 24)
                        & ((flat_grid[:, 1] - self.anchor[1]) * self.up < p['clear_of_links_mm'])
                        & (space[:, 2] * sign > 20))
                cap = np.where(near, plane_radius, cap)
        flat = to_flat < 1.6
        target = np.minimum(target, cap)
        ramp = np.clip(to_flat / p['bend_mm'], 0, 1) ** 3
        base_weight = np.where(flat, 1e9, np.maximum(ramp, 1e-4))
        weight = base_weight
        for _ in range(8):                                    # push back where it cuts into the skin or the links
            spline, error = fit_surface(*flat_grid.T, target, weight, (grid_u[0], grid_u[-1], *y_range),
                                        5., p['bend_smooth'])
            weight = np.where((error < -p['press_mm']) & ~flat, np.maximum(base_weight, .3) * 3, base_weight)
            weight = np.where((error + target > cap) & ~flat, 1e3, weight)
        assert np.abs(error[flat]).max() < .02, f'{self.name}: the band is not flat at the hinge'

        # The fit is flat to a micron, which is not enough for a clean CAD joint: set the exact plane.
        radius = spline(grid).ravel()
        for side in SIDES:
            d = distance(shapely_points(flat_grid), footprints[side])
            near = d < 6.6
            blend = 1 - smoothstep((d[near] - 1.6) / 5)
            plane_radius = self.unroll.radius_of_plane(flat_grid[near], self.plane(side))
            radius[near] += blend * (plane_radius - radius[near])
        return Surface(grid_u, grid_v, self.unroll.point(grid, radius.reshape(grid.shape[:2])))

    def _flat_footprint(self, side):
        """Unrolled outline of the part of the band that has to stay flat."""
        p = self.p
        y0 = self.anchor[1] + self.up * min(4, p['start_mm'] - 2)
        y1 = self.anchor[1] + self.up * p['flat_mm']
        y = np.linspace(*sorted((y0, y1)), 12)
        half = p['neck_mm'] / 2 + 1.
        left, right = (self.unroll.uv(np.c_[np.full(12, self.anchor[0] + a), y, np.full(12, self.plane(side))])
                       for a in (-half, half))
        return Polygon(np.vstack([left, right[::-1]])).buffer(0)

    # --- centre line of the band and coordinates (s along, w across) ---------------------------

    def _lay_out_band(self):
        p = self.p
        ends = {side: np.array([self.unroll.uv(np.array([self.anchor[0], self.anchor[1] + self.up * a,
                                                          self.plane(side)]))
                                for a in (p['start_mm'], p['start_mm'] + 5, p['start_mm'] + 10)])
                for side in SIDES}

        def towards_front(side, name):
            u = ends[side][-1][0]
            return [[u + share * (FULL_TURN / 2 - u), v] for share, v in p['band_path'][name]]

        outer, inner = towards_front('p', 'outer'), towards_front('m', 'inner')
        line = np.vstack([ends['p'], outer, inner[-2::-1], ends['m'][::-1]])
        line = np.vstack([resample(spline_through(line), 3.), ends['m'][:1]])
        line[3:-3] = gaussian_filter1d(line, 2.5, axis=0, mode='nearest')[3:-3]
        spline, _ = splprep(line.T, s=len(line) * .5 ** 2, k=3)
        line = np.stack(splev(np.linspace(0, 1, 3000), spline), 1)

        def length_along(uv):
            steps = np.linalg.norm(np.diff(self.band_face(uv), axis=0), axis=1)
            return np.r_[0, np.cumsum(steps)]

        # Near the ends the line runs exactly along the neck, so the band meets the ear without a step.
        length = length_along(line)
        for side, from_end in (('p', length), ('m', length[-1] - length)):
            blend = 1 - smoothstep((from_end - 3) / 30)
            on_axis = self.unroll.uv(np.c_[np.full(len(line), self.anchor[0]), line[:, 1],
                                           np.full(len(line), self.plane(side))])
            line[:, 0] += blend * (on_axis[:, 0] - line[:, 0])

        length = length_along(line)
        self.length = length[-1]
        self.s = np.linspace(0, self.length, int(self.length) + 1)
        self.line = np.stack([np.interp(self.s, length, line[:, k]) for k in (0, 1)], 1)

        along_u, along_v = self.band_face.tangents(self.line)
        step = np.gradient(self.line, self.s, axis=0)
        tangent = along_u * step[:, :1] + along_v * step[:, 1:]
        across = np.cross(self.band_face.normal(self.line), tangent)
        across /= np.linalg.norm(across, axis=1, keepdims=True)
        across_uv = np.stack([np.linalg.lstsq(np.c_[a, b], c, rcond=None)[0]
                              for a, b, c in zip(along_u, along_v, across)])
        sign = np.sign(across_uv[len(across) // 2, 1]) * self.up
        self.line_points = self.band_face(self.line)
        self.across, self.across_uv = across * sign, across_uv * sign        # + is away from the knee

    def at(self, s, w):
        """Unrolled position of the point s along the band and w across it, both in mm on the surface."""
        s, w = np.broadcast_arrays(np.asarray(s, float), np.asarray(w, float))

        def along(values):
            return np.stack([np.interp(s, self.s, values[:, k]) for k in range(values.shape[1])], -1)

        w = w[..., None]
        uv = along(self.line) + w * along(self.across_uv)
        goal = along(self.line_points) + w * along(self.across)
        for _ in range(3):                                    # project onto the surface
            miss = goal - self.band_face(uv)
            a, b = self.band_face.tangents(uv)
            aa, ab, bb, da, db = ((x * y).sum(-1) for x, y in ((a, a), (a, b), (b, b), (miss, a), (miss, b)))
            det = aa * bb - ab * ab
            uv = uv + np.stack([(da * bb - db * ab) / det, (db * aa - da * ab) / det], -1)
        return uv

    def band_width(self, s):
        """The band widens towards the ears."""
        from_end = np.minimum(s, self.length - s)
        share = smoothstep((from_end - 12) / 35)
        return self.p['neck_mm'] + (self.p['width_mm'] - self.p['neck_mm']) * share

    def band_area(self, grow=0., trim=0.):
        s = np.linspace(trim, self.length - trim, 400)
        half = self.band_width(s) / 2 + grow
        return Polygon(np.vstack([self.at(s, half), self.at(s, -half)[::-1]])).buffer(0)

    # --- parts ---------------------------------------------------------------------------------

    def window_ranges(self):
        """(start, end) of the straight part of every window in the band, the same from both ends."""
        p = self.p
        edge, r = p['carbon_from_mm'] - p['start_mm'], p['band_window_mm'] / 2
        ranges = []
        for near, far in p['band_window_ranges_mm']:
            ranges += [(edge + near + r, edge + far - r),
                       (self.length - edge - far + r, self.length - edge - near - r)]
        return ranges

    def _window(self, start, end):
        r = self.p['band_window_mm'] / 2
        s = np.linspace(start, end, 24)
        turn = np.linspace(np.pi / 2, -np.pi / 2, 12)
        outline = np.vstack([np.c_[s, np.full(24, r)],
                             np.c_[end + r * np.cos(turn), r * np.sin(turn)],
                             np.c_[s[::-1], np.full(24, -r)],
                             np.c_[start - r * np.cos(turn), -r * np.sin(turn)]])
        return self.at(*close(outline).T)

    def band(self):
        """The titanium band. No fasteners: resin and carbon in the windows hold it."""
        s = np.linspace(0, self.length, 700)
        half = self.band_width(s) / 2
        outline = np.vstack([self.at(s, half), self.at(s, -half)[::-1]])
        self.windows = [resample(self._window(*r), .6) for r in self.window_ranges()]
        return Shell(self.band_face.offset(self.p['titanium_mm']), self.band_face,
                     [resample(close(outline), .8), *self.windows], square=True)

    def _beyond(self, y):
        """Half plane on the far side of the height y, away from the knee."""
        return box(-99, y, FAR, FAR) if self.up > 0 else box(-99, -FAR, FAR, y)

    def _outlines(self):
        """Edge of the carbon and its openings, redrawn as smooth chains of arcs."""
        p = self.p
        limit = self.anchor[1] + self.up * p['carbon_from_mm']
        area = Polygon(p['outline']).buffer(0).union(self.band_area(p['lip_mm']))
        area = largest(area.intersection(self._beyond(limit)))
        area = largest(area.buffer(8, 32).buffer(-8, 32).buffer(-2.5, 24).buffer(5, 24).buffer(-2.5, 24))
        must_cover = self.band_area(1.5).intersection(self._beyond(limit + self.up * 8))
        tolerance, radius = p['edge_tolerance_mm'], p['edge_radius_mm']
        loops = [arc_loop(np.asarray(area.exterior.coords), tolerance, radius, must_cover, limit,
                          self.up, p['edge_back_mm'])]
        loops += [arc_loop(np.asarray(Polygon(w).exterior.coords), tolerance, radius) for w in p['windows']]
        self.edges = [edge_report(loop) for loop in loops]
        assert min(e['min_radius_mm'] for e in self.edges) > .9 * radius, f'{self.name}: a kink in the edge'
        loops = [smooth_loop(close(loop), 1.5) for loop in loops]
        slots = [LineString(slot).buffer(p['slot_mm'] / 2, 24) for slot in p['strap_slots']]
        return loops, [resample(np.asarray(slot.exterior.coords), .7) for slot in slots]

    def carbon(self):
        """Outer plies, inner plies and the carbon that fills the windows of the band."""
        p = self.p
        openings, slots = self._outlines()
        self.window_count = len(openings) - 1
        self.loops = openings + slots
        band, titanium, under = self.band_area(1.), p['titanium_mm'], p['carbon_under_mm']

        def near_band(uv):
            uv = np.asarray(uv)
            d = distance(shapely_points(uv.reshape(-1, 2)), band)
            return (1 - smoothstep((d - 1) / 8)).reshape(uv.shape[:-1])

        lift = titanium + FILM
        outer = Shell(self.band_face.offset(lambda uv: p['carbon_mm'] - under + lift * near_band(uv)),
                      self.band_face.offset(lambda uv: FILM + titanium * near_band(uv)), self.loops)
        inner = Shell(self.band_face.offset(-FILM), self.mould_face, self.loops)
        plugs = []
        for window in self.windows:
            outline = np.asarray(Polygon(window).buffer(-.05).exterior.coords)
            plugs.append(Shell(self.band_face.offset(lift - .04), self.band_face.offset(FILM),
                               [resample(outline, .6)], square=True))
        return outer, inner, plugs

    def room_for_lining(self, uv):
        """Distance from the inner face of the carbon to the skin."""
        return ((self.lining_face(uv) - self.skin(uv)) * self.lining_face.normal(uv)).sum(-1)

    def lining(self):
        """Foam sheet between the carbon and the skin. It reaches past every carbon edge."""
        from skimage.measure import find_contours
        p, foam = self.p, self.p['lining']
        self.lining_face = self.band_face.offset(-.05 - p['carbon_under_mm'])
        limit = self.anchor[1] + self.up * p['lining_from_mm']
        area = unary_union([Polygon(self.loops[0]).buffer(foam['over_mm']), self.band_area(p['lip_mm'])])
        area = largest(area.intersection(self._beyond(limit)).buffer(-2).buffer(2))

        # No foam where the carbon stands too far from the skin.
        x0, y0, x1, y1 = area.bounds
        grid_u, grid_v = np.arange(x0 - 3, x1 + 3, 1.), np.arange(y0 - 3, y1 + 3, 1.)
        grid = np.stack(np.meshgrid(grid_u, grid_v, indexing='ij'), -1)
        excess = self.room_for_lining(grid.reshape(-1, 2)).reshape(grid.shape[:2]) - foam['reach_mm']
        for contour in find_contours(np.pad(excess, 1, constant_values=-9.), 0.):
            if len(contour) > 12:
                area = area.difference(Polygon(contour + [grid_u[0] - 1, grid_v[0] - 1]).buffer(0))
        area = largest(area.buffer(-7., 24).buffer(14., 24).buffer(-7., 24))

        self.lining_loops = [resample(np.asarray(area.exterior.coords), 1.)]
        for i, loop in enumerate(self.loops[1:]):
            grow = -foam['over_mm'] if i < self.window_count else 1.
            self.lining_loops.append(resample(np.asarray(Polygon(loop).buffer(grow).exterior.coords), 1.))
        inner = self.lining_face.offset(lambda uv: -np.clip(self.room_for_lining(uv), 1.2, foam['max_mm']))
        return Shell(self.lining_face, inner, self.lining_loops, square=True)

    # --- bending -------------------------------------------------------------------------------

    def unbend(self):
        """Flat blank of the band and the bending data, measured at the middle of the thickness.

        The blank keeps the length of the centre line and its curvature in the plane of the sheet.
        """
        p, thickness = self.p, self.p['titanium_mm']
        middle = self.band_face.offset(thickness / 2)
        x = middle(self.line)
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
        normal = middle.normal(self.line)
        tangent = np.gradient(x, s, axis=0)
        tangent -= (tangent * normal).sum(1, keepdims=True) * normal
        tangent /= np.linalg.norm(tangent, axis=1, keepdims=True)
        across = np.cross(normal, tangent)
        across *= np.sign((across * self.across).sum(1, keepdims=True))
        d_tangent, d_normal = np.gradient(tangent, s, axis=0), np.gradient(normal, s, axis=0)
        in_plane, bend, twist = ((d_tangent * across).sum(1), (d_tangent * normal).sum(1),
                                 (d_normal * across).sum(1))

        heading = np.r_[0, np.cumsum((in_plane[1:] + in_plane[:-1]) / 2 * np.diff(s))]
        t2 = np.c_[np.cos(heading), np.sin(heading)]
        a2 = np.c_[-np.sin(heading), np.cos(heading)]
        line2 = np.vstack([[0, 0], np.cumsum((t2[1:] + t2[:-1]) / 2 * np.diff(s)[:, None], axis=0)])

        def on_blank(at, w):
            return np.stack([np.interp(at, self.s, line2[:, k]) + w * np.interp(at, self.s, a2[:, k])
                             for k in (0, 1)], -1)

        half = self.band_width(self.s) / 2
        stretch, window = 0., np.ones(15) / 15
        for sign in (1, -1):
            bent, flat = (np.linalg.norm(np.diff(line + sign * half[:, None] * side, axis=0), axis=1)
                          for line, side in ((x, across), (line2, a2)))
            ratio = np.convolve(bent, window, 'valid') / np.convolve(flat, window, 'valid')
            stretch = max(stretch, float(np.abs(ratio - 1).max()))

        at = np.linspace(0, self.s[-1], 600)
        width = self.band_width(at) / 2
        self.blank = Polygon(np.vstack([on_blank(at, width), on_blank(at, -width)[::-1]]))
        r, turn = p['band_window_mm'] / 2, np.linspace(np.pi / 2, -np.pi / 2, 24)
        self.blank_windows = []
        for start, end in self.window_ranges():
            along = np.linspace(start, end, 24)
            self.blank_windows.append(Polygon(np.vstack([
                on_blank(along, np.full(24, r)), on_blank(end + r * np.cos(turn), r * np.sin(turn)),
                on_blank(along, np.full(24, -r))[::-1], on_blank(start - r * np.cos(turn), -r * np.sin(turn))])))
        # The ends of the band in space and on the blank: used to place the ears on the blank.
        self.ends = [dict(point=x[i].tolist(), along=(tangent[i] * sign).tolist(), across=(across[i] * sign).tolist(),
                          flat_point=line2[i].tolist(), flat_along=(t2[i] * sign).tolist(),
                          flat_across=(a2[i] * sign).tolist())
                     for i, sign in ((0, 1), (-1, -1))]
        self.blank_seen_from_outside = bool(((np.cross(tangent, across) * normal).sum(1) > 0).all())
        bend, in_plane, twist = (gaussian_filter1d(v, 2.) for v in (bend, in_plane, twist))
        self.bending = dict(s=s.tolist(), bend=bend.tolist(), twist=twist.tolist(), in_plane=in_plane.tolist())
        core = slice(4, -4)
        radius = 1 / np.abs(bend[core]).max()
        return dict(length_mm=round(float(s[-1]), 1), bend_radius_mm=round(float(radius), 1),
                    bend_radius_over_thickness=round(float(radius / thickness), 1),
                    in_plane_radius_mm=round(float(1 / np.abs(in_plane[core]).max()), 1),
                    twist_deg_per_mm=round(math.degrees(np.abs(twist[core]).max()), 2),
                    edge_stretch_pct=round(100 * stretch, 1))

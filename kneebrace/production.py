"""Production package: files for the cutting shops, bend table, parts list and drawings.

A frame is cut as one flat part: the band plus a hinge ear at each end. The blank is unrolled at
the middle of the thickness. Pivots are marked with small pilot holes and drilled later through a
jig, so an ordinary waterjet cut is accurate enough.

DXF layers: CUT is cut, BEND marks bending stations and is not cut, TEXT is a note.
"""
import csv
import json
import math
from dataclasses import dataclass

import numpy as np
import shapely.affinity as affinity
from shapely.geometry import Point, Polygon, box
from shapely.ops import unary_union

from . import drawings, hardware, lining
from .assembly import Assembly
from .config import CUFFS, DENSITY, KNEE_CENTRE
from .hardware import Dimensions
from .hinge import Hinge
from .kinematics import to_thigh
from .profiles import dxf_ring, plate, save_step

PILOT_MM = 3.
STOP_STOCK_MM = .5            # metal left on the stop face, filed off at assembly
TITANIUM_E, TITANIUM_YIELD = 113800., 880.      # MPa; take the real yield from the sheet certificate
BEND_STEP_MM = 10.


@dataclass
class FlatPart:
    """A titanium part to be cut from the sheet."""
    file: str
    title: str
    count: int
    outline: Polygon          # what the shop cuts, pivots only as pilot holes
    pivots: list


@dataclass
class Blank:
    """Flat blank of a frame, seen from the outside of the leg."""
    title: str
    cut: Polygon              # with the stock on the stop face
    finished: Polygon         # with the final pivot holes
    pivots: list              # two at one end, then two at the other
    stations: list            # bending stations: dict(at, s, radius, tool_radius, twist)


# --- frame blanks ------------------------------------------------------------------------------

def tool_radius(radius, thickness):
    """Radius to bend to, so that `radius` remains after springback (elastic - perfectly plastic)."""
    from scipy.optimize import brentq

    def left_over(tool):
        x = tool * TITANIUM_YIELD / TITANIUM_E / thickness
        return tool / max(4 * x ** 3 - 3 * x + 1, 1e-9) - radius

    return brentq(left_over, 1., .4999 * TITANIUM_E * thickness / TITANIUM_YIELD)


def bending_stations(design, bending, blank):
    """Radius and twist every 10 mm along the band. A negative radius bends towards the leg."""
    s, bend = np.array(bending['s']), np.array(bending['bend'])
    twist = np.array(bending['twist'])
    twist = np.degrees(np.r_[0, np.cumsum((twist[1:] + twist[:-1]) / 2 * np.diff(s))])
    edge = np.asarray(blank.exterior.coords)
    middle = (edge[:600] + edge[600:1200][::-1]) / 2
    at = np.arange(0, s[-1] + 1e-6, BEND_STEP_MM)
    stations = []
    for position in at:
        curvature = float(np.interp(position, s, bend))
        straight = abs(curvature) < 1 / 1000
        stations.append(dict(
            at=[np.interp(position, np.linspace(0, s[-1], 600), middle[:, k]) for k in (0, 1)],
            s=round(float(position), 1), radius=None if straight else round(1 / curvature),
            tool_radius=None if straight else round(tool_radius(abs(1 / curvature), design.frame['titanium_mm'])),
            twist=round(float(np.interp(position, s, twist)), 1)))
    return stations


def stop_stock(design, hinge):
    """Strip of metal on the stop face of the thigh ear, hinge frame."""
    angle = design.extension_deg
    shank_ear = to_thigh(hinge.ears['shank'], angle, hinge.linkage.solve(angle)[0][0])
    touching = shank_ear.buffer(.03).intersection(hinge.ears['thigh'].exterior)
    longest = max(getattr(touching, 'geoms', [touching]), key=lambda g: g.length)
    return longest.buffer(STOP_STOCK_MM, cap_style='flat').buffer(.01)


def frame_blank(design, hinge, name, cuff):
    """Attach the flat ears to the unrolled band and turn the blank for the drawing."""
    ear = hardware.ear_with_holes(design, hinge, name)
    pivots = [hinge.linkage.pivot(p) for p in (('T1', 'T2') if name == 'thigh' else ('S1', 'S2'))]
    solid, stock, holes = [cuff['blank'].buffer(0)], [], []
    for end in cuff['ends']:                                  # hinge plane -> sheet, at each end of the band
        point, along, across = (np.array(end[k])[:2] for k in ('point', 'along', 'across'))
        flat_point, flat_along, flat_across = (np.array(end[k]) for k in ('flat_point', 'flat_along', 'flat_across'))
        assert abs(np.hypot(*along) - 1) < 2e-3, f'{name}: the band end is not in the hinge plane'
        turn = np.outer(flat_along, along) + np.outer(flat_across, across)
        shift = flat_point + turn @ (KNEE_CENTRE - point)
        matrix = [*turn.ravel(), *shift]
        solid.append(affinity.affine_transform(Polygon(ear.exterior), matrix))
        holes.append([shift + turn @ p for p in pivots])
        if name == 'thigh':
            stock.append(affinity.affine_transform(stop_stock(design, hinge), matrix))
    whole = unary_union([g.buffer(.02) for g in solid]).buffer(-.02)
    assert whole.geom_type == 'Polygon' and not whole.interiors, name

    direction = holes[1][0] - holes[0][0]
    centre = tuple(whole.centroid.coords[0])
    mirror = 1 if cuff['blank_seen_from_outside'] else -1

    def turned(geometry):
        level = affinity.rotate(geometry, -math.atan2(direction[1], direction[0]), origin=centre, use_radians=True)
        return affinity.scale(level, mirror, 1, origin=centre)

    def turned_point(p):
        return np.array(turned(Point(p)).coords[0])

    windows = unary_union(cuff['blank_windows'])
    r = design.hinge['axis']['hole_mm'] / 2
    drilled = unary_union([Point(p).buffer(r, 64) for pair in holes for p in pair])
    with_stock = unary_union([whole, *stock]).buffer(.02).buffer(-.02)
    stations = bending_stations(design, cuff['bending'], cuff['blank'])
    for station in stations:
        station['at'] = turned_point(station['at'])
    return Blank(f'{name.capitalize()} frame', turned(with_stock.difference(windows)),
                 turned(whole.difference(windows).difference(drilled)),
                 [turned_point(p) for pair in holes for p in pair], stations)


# --- cutting the sheet -------------------------------------------------------------------------

def pivot_distances(hinge):
    """Hole spacing of the link and the two ears."""
    link = hinge.linkage
    return dict(link=math.dist(link.S1, link.T1), thigh=math.dist(link.T1, link.T2),
                shank=math.dist(link.S1, link.S2))


def titanium_parts(hinge, blanks):
    length = pivot_distances(hinge)['link']
    frames = [FlatPart(f'blank_{name}', blank.title, 1, blank.cut, blank.pivots) for name, blank in blanks.items()]
    return [*frames, FlatPart('link', 'Link', 4, hinge.links['A'], [(0., 0.), (length, 0.)])]


def slide_under(a, b, gap):
    """How far down b must go to clear a. The U-shaped frames partly slide into each other."""
    a, b = (affinity.translate(g, -g.centroid.x, -g.centroid.y) for g in (a, b))

    def drop(dx):
        return next(y for y in np.arange(8., 200., .5) if a.distance(affinity.translate(b, dx, -y)) >= gap)

    return min((drop(dx), dx) for dx in np.arange(-12., 13., 2.))


def nest(parts, gap=3., edge=5.):
    """One set on a sheet: frames stacked, links in the free space between them.

    Returns the sheet bounds and [(index of the part, angle, dx, dy)].
    """
    items = [(i, part.outline) for i, part in enumerate(parts) for _ in range(part.count)]
    (first, a), (second, b) = items[:2]
    down, aside = slide_under(a, b, gap)
    shift = np.array([a.centroid.x, a.centroid.y]) + (aside, -down) - (b.centroid.x, b.centroid.y)
    placed = [(first, 0., 0., 0.), (second, 0., *shift)]
    frames = unary_union([a, affinity.translate(b, *shift)])
    x0, y0, x1, y1 = frames.buffer(edge, join_style='mitre').bounds
    free, busy = box(x0, y0, x1, y1).buffer(-edge), frames.buffer(gap)
    for i, outline in items[2:]:
        spots = ((angle, x, y) for y in np.arange(y0, y1, 3.) for x in np.arange(x0, x1, 3.)
                 for angle in range(0, 180, 30))
        for angle, x, y in spots:
            item = affinity.translate(affinity.rotate(outline, angle, origin=(0, 0)), x, y)
            if box(*item.bounds).within(free) and not item.intersects(busy):
                placed.append((i, angle, x, y))
                busy = busy.union(item.buffer(gap))
                break
        else:
            raise AssertionError('a link does not fit between the frames')
    return (x0, y0, x1, y1), placed


def sheet_per_set(parts, thickness, sets=(1, 2, 10, 50), gap=3., edge=5.):
    """Kilograms of titanium sheet per brace when several sets are cut together."""
    a, b = parts[0].outline, parts[1].outline
    pitch_a, pitch_b, between = (slide_under(p, q, gap)[0] for p, q in ((a, a), (b, b), (a, b)))
    width = max(g.bounds[2] - g.bounds[0] for g in (a, b)) + 2 * edge
    top, bottom = a.bounds[3] - a.centroid.y, b.centroid.y - b.bounds[1]
    return {n: round(width * (top + (n - 1) * (pitch_a + pitch_b) + between + bottom + 2 * edge)
                     * thickness * DENSITY['titanium'] / 1000 / n, 3) for n in sets}


def drill_jig(hinge):
    """Steel plate with a pair of holes for each part. Both hinges are drilled through the same
    pairs, so they are equal even if the plate itself is slightly off."""
    rows = []
    for i, (part, distance) in enumerate(pivot_distances(hinge).items()):
        y = 16. * i
        rows.append((part if part == 'link' else f'{part} ear', distance, [(-distance / 2, y), (distance / 2, y)]))
    return box(-24, -8, 24, 40).buffer(-3).buffer(3, 16), rows


class Dxf:
    def __init__(self):
        import ezdxf
        self.document = ezdxf.new(units=4)
        for layer, color in (('CUT', 7), ('BEND', 8), ('TEXT', 2)):
            self.document.layers.add(layer, color=color)
        self.space = self.document.modelspace()

    def part(self, outline, holes, diameter=PILOT_MM):
        for ring in (outline.exterior, *outline.interiors):
            dxf_ring(self.space, ring)
        for hole in holes:
            self.space.add_circle(tuple(map(float, hole)), diameter / 2, dxfattribs=dict(layer='CUT'))
        return self

    def note(self, text, outline, height=3.):
        at = (outline.bounds[0], outline.bounds[1] - 2 * height)
        self.space.add_text(text, height=height, dxfattribs=dict(layer='TEXT')).set_placement(at)
        return self

    def save(self, path):
        self.document.saveas(path)


def with_holes(outline, holes, diameter):
    return outline.difference(unary_union([Point(p).buffer(diameter / 2, 64) for p in holes]))


def save_cutting_files(design, hinge, blanks, folder):
    """A DXF per part, one DXF with the whole titanium sheet, and STEP solids for quotations."""
    prefix, thickness = folder / design.name, design.frame['titanium_mm']
    parts = titanium_parts(hinge, blanks)
    for part in parts:
        drawing = Dxf().part(part.outline, part.pivots)
        drawing.note(f'{design.name} {part.file}  Ti-6Al-4V {thickness:g} mm  {part.count} pcs  '
                     f'pivots: pilot holes D{PILOT_MM:g}', part.outline)
        if part.file.startswith('blank'):
            for station in blanks[part.file.removeprefix('blank_')].stations:
                drawing.space.add_circle(tuple(station['at']), .4, dxfattribs=dict(layer='BEND'))
        drawing.save(f'{prefix}_{part.file}.dxf')
        solid = plate(with_holes(part.outline, part.pivots, PILOT_MM), 0, thickness)
        assert solid.isValid(), part.file
        save_step(solid, f'{prefix}_{part.file}.step')

    bounds, placed = nest(parts)
    size = bounds[2] - bounds[0], bounds[3] - bounds[1]
    sheet = Dxf()
    for i, angle, x, y in placed:
        def moved(geometry):
            turned = affinity.rotate(geometry, angle, origin=(0, 0))
            return affinity.translate(turned, x - bounds[0], y - bounds[1])

        sheet.part(moved(parts[i].outline), [moved(Point(p)).coords[0] for p in parts[i].pivots])
    sheet.note(f'{design.name}  Ti-6Al-4V {thickness:g} mm  1 set on {size[0]:.0f} x {size[1]:.0f} mm', box(0, 0, 1, 1))
    sheet.save(f'{prefix}_titanium_sheet.dxf')

    cup_mm, thread = design.hinge['cover']['cup_mm'], design.hinge['bolt']['thread_hole_mm']
    pivots = [tuple(hinge.linkage.T2), tuple(hinge.linkage.T1)]
    cup = Dxf().part(hinge.cover, pivots, thread)
    cup.note(f'{design.name} cup  stainless 1.4301 {cup_mm:g} mm  2 pcs  holes D{thread:g} for M6 thread', hinge.cover)
    cup.save(f'{prefix}_cup.dxf')
    save_step(plate(with_holes(hinge.cover, pivots, thread), 0, cup_mm), f'{prefix}_cup.step')

    outline, rows = drill_jig(hinge)
    jig = Dxf().part(outline, [p for *_, pair in rows for p in pair])
    jig.note(f'{design.name} drill jig  steel 5 mm  1 pc  pilot D{PILOT_MM:g}, then drill D6', outline).save(
        f'{prefix}_drill_jig.dxf')
    return parts, bounds, placed


# --- tables ------------------------------------------------------------------------------------

def parts_list(design):
    """Bill of materials: what to cut, buy, saw off and print."""
    name, frame, axis, cover = design.name, design.frame, design.hinge['axis'], design.hinge['cover']
    size, cut = Dimensions.of(design), hardware.cut_lengths(design)
    titanium = f'Ti-6Al-4V {frame["titanium_mm"]:g} mm, one sheet'
    under = round(frame['carbon_under_mm'] / frame['ply_mm'])
    over = round(frame['carbon_mm'] / frame['ply_mm']) - under
    hole, film = f'{2 * size.hole_r:g}', 'UHMW-PE or PTFE film'
    spacer = size.to_cover - size.link[1] - 2 * axis['play_mm']
    return [
        ('Thigh frame', 1, titanium, 'waterjet; drill through the jig; bend on the mould', f'{name}_blank_thigh'),
        ('Shank frame', 1, titanium, 'waterjet; drill through the jig, countersink for the rivets; bend on the mould',
         f'{name}_blank_shank'),
        ('Link', 4, titanium, f'waterjet; drill as a stack, ream to {hole} mm', f'{name}_link'),
        ('Cup', 2, f'stainless 1.4301, {cover["cup_mm"]:g} mm', 'laser with 5 mm holes; tap M6; round the edge',
         f'{name}_cup'),
        ('Cover', 2, 'PETG, solid', 'print flat side down', f'print/{name}_hinge_cover_*.stl'),
        ('Bolt M6x16 ISO 7380', 4, 'A2-70', f'buy; shorten to {cut["bolt"]:.1f} mm; thread locker, 2.5 N m', ''),
        (f'Rivet: 6 mm rod, {cut["rivet"]:.1f} mm', 4, 'A2 (1.4301), annealed', 'saw off; upset into both countersinks', ''),
        ('Steel washer 6x12x1 DIN 988', 4, 'A2', f'buy; countersink {size.cap_sink:g} x 45 deg', ''),
        (f'Tube 8x1, {cut["rivet_tube"]:.2f} mm', 4, 'A2', 'saw off, square ends; around the rivets', ''),
        (f'Tube 8x1, {cut["outer_tube"]:.2f} mm', 4, 'A2', 'saw off, square ends; ear to bolt head', ''),
        (f'Tube 8x1, {cut["inner_tube"]:.2f} mm', 4, 'A2', 'saw off, square ends; ear to cup', ''),
        (f'Washer {axis["washer_d_mm"]:g}/{hole} x {axis["washer_mm"]:g}', 8, film, 'punch; between ear and link', ''),
        (f'Washer {2 * size.cap_r:g}/{hole} x {axis["washer_mm"]:g}', 4, film, 'punch; under the steel washer', ''),
        (f'Spacer {2 * size.cap_r:g}/{hole} x {spacer:.2f}', 4, 'POM or PA', 'print or punch; between link and cover', ''),
        (f'Pad, {" / ".join(f"{t:g}" for t in design.params["pad"]["series_mm"])} mm', 8,
         'TPU 85A, 15-20 % infill, or foam', 'print; left and right are mirrored', f'print/{name}_pad_*.stl'),
        ('Hook-and-loop tape', 2, f'{design.params["pad"]["fastener_mm"]:g} mm, self-adhesive', 'cut to the pad pocket', ''),
        ('Thigh and shank cuff', 2, f'carbon {frame["cloth_g_m2"]:g} g/m2, epoxy',
         f'on the mould: {under} plies under the titanium, {over} over it; vacuum', f'{name}_carbon_*.step'),
        ('Lining', 2, f'EVA or PE foam {frame["lining"]["sheet_mm"]:g} mm, 25-35 Shore A',
         'cut by the pattern, glue in', f'{name}_lining_A4.pdf'),
        ('Drill jig', 1, 'steel 5 mm', 'cut together with the titanium; ream to 6 mm', f'{name}_drill_jig.dxf')]


def save_tables(design, blanks, folder):
    with open(folder / f'{design.name}_bend_table.csv', 'w', newline='', encoding='utf-8') as file:
        table = csv.writer(file)
        table.writerow(['part', 'station, mm', 'finished radius at mid thickness, mm (negative: towards the leg)',
                        f'bend to radius, mm (springback, yield {TITANIUM_YIELD:g} MPa)', 'twist from the start, deg'])
        for blank in blanks.values():
            for s in blank.stations:
                table.writerow([blank.title, s['s'], s['radius'] or 'straight', s['tool_radius'] or '', s['twist']])
    with open(folder / f'{design.name}_parts_list.csv', 'w', newline='', encoding='utf-8') as file:
        table = csv.writer(file)
        table.writerow(['no', 'part', 'pcs', 'material', 'how to make it', 'file'])
        table.writerows((i, *row) for i, row in enumerate(parts_list(design), 1))


def run(design):
    hinge, assembly, folder = Hinge.load(design), Assembly.load(design), design.production
    blanks = {name: frame_blank(design, hinge, name, assembly.cuffs[name]) for name in CUFFS}
    report, thickness = {}, design.frame['titanium_mm']
    for name, blank in blanks.items():
        x0, y0, x1, y1 = blank.finished.bounds
        volume = blank.finished.area * thickness
        bent = assembly.select(kind='titanium', moves_with=name)[0].mesh.volume
        assert abs(volume / bent - 1) < .01, f'{name}: the blank and the bent part differ in volume'
        report[name] = dict(size_mm=[round(x1 - x0, 1), round(y1 - y0, 1)],
                            mass_g=round(volume * DENSITY['titanium'], 1), volume_to_bent=round(volume / bent, 4))
        print(f'{blank.title}: blank {x1 - x0:.0f} x {y1 - y0:.0f} mm, {report[name]["mass_g"]} g, '
              f'volume {volume / bent:.4f} of the bent part')
    parts, bounds, placed = save_cutting_files(design, hinge, blanks, folder)
    save_tables(design, blanks, folder)
    lining.save_files(design, {name: assembly.cuffs[name]['lining'] for name in CUFFS}, folder)
    drawings.cutting_sheet(design, hinge, blanks, parts, bounds, placed, folder / f'{design.name}_cutting_sheet.png')
    drawings.hinge_section(design, assembly, folder / f'{design.name}_hinge_section.png')
    report['sheet_mm'] = [round(bounds[2] - bounds[0]), round(bounds[3] - bounds[1])]
    report['sheet_kg_per_set'] = sheet_per_set(parts, thickness)
    (folder / f'{design.name}_sheet.json').write_text(json.dumps(
        dict(sheet_mm=report['sheet_mm'], kg_per_set=report['sheet_kg_per_set'])))
    return dict(blanks=report)

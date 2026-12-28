"""What a brace costs and what a two-person workshop would earn with it.

Quantities come from the build: cutting length and holes from the DXF files, titanium from the
nested sheet, carbon area and mould volume from the model. Prices and hours are ranges in
data/prices.json. Every number is the median of 4000 random sets of prices, with the 10th and 90th
percentile next to it, so the uncertainty of the inputs stays visible.

This is an estimate: there are no quotations yet, and demand has not been tested.
"""
import json
import math

import ezdxf
import numpy as np

from .config import CUFFS, DATA, DENSITY
from .profiles import polyline_measure

DRAWS = 4000
BATCHES = (1, 10, 50)
CUTTING_MM_MIN, PIERCE_MIN = 150., .3            # waterjet in 2 mm titanium, estimate
CARBON_CM = .24                                  # cuff thickness
CLOTH_WASTE = 1.8                                # cloth bought : cloth in the part
RESIN_PER_CLOTH = 1.2                            # by weight, resin left in the bag included
PRINT_KG_HOUR = .045
FOAM_SHEET_MM = 1050
COMMON_SHEET_USE = .35                           # share of the sheet used before nesting

# Design changes that lowered the cost, in the order they were made.
MEASURES = ('titanium nested on the sheet', 'PETG mould with thin walls', '420 g/m2 cloth instead of 210',
            'washers from film instead of PEEK', 'steel cup instead of titanium', 'printed cover instead of carbon')


def quantities(design):
    """What one brace needs."""
    report = json.loads(design.report_file.read_text())
    folder = design.production

    def cut(name):
        length = pieces = 0
        for item in ezdxf.readfile(folder / f'{design.name}_{name}.dxf').modelspace():
            if item.dxf.layer != 'CUT':
                continue
            pieces += 1
            if item.dxftype() == 'CIRCLE':
                length += 2 * math.pi * item.dxf.radius
            else:
                length += polyline_measure([(p[0], p[1], p[4]) for p in item.get_points()])[0]
        return dict(length=length, pieces=pieces)

    lining = [report[name]['lining']['sheet_mm'] for name in CUFFS]
    across = FOAM_SHEET_MM // (sum(width for _, width in lining) + 10)
    along = FOAM_SHEET_MM // (max(length for length, _ in lining) + 5)
    volume = {name: report['blanks'][name]['mass_g'] for name in CUFFS}
    link_g = report['titanium_g'] - sum(report[name]['frame_g'] for name in CUFFS)
    return dict(titanium_cuts=[cut(f'blank_{name}') for name in CUFFS] + [cut('link')] * 4, cup_cut=cut('cup'),
                sheet_kg={int(k): v for k, v in report['blanks']['sheet_kg_per_set'].items()},
                titanium_kg=(sum(volume.values()) + link_g) / 1000, hinge_cm2=report['hinge']['hinge_cm2'],
                carbon_cm2=sum(report[name]['carbon_cm3'] for name in CUFFS) / CARBON_CM,
                mould_cm3=sum(p['cm3'] for name in CUFFS for p in report['mould'][name]['parts'].values()),
                cover_kg=report['covers_g'] / 1000, linings_per_sheet=int(across * along))


class Prices:
    """Random sets of prices and hours. The same draws are used for every batch and variant."""

    def __init__(self):
        self.data = json.loads((DATA / 'prices.json').read_text(encoding='utf-8'))
        rng = np.random.default_rng(1)

        def draw(low_typical_high):
            return rng.triangular(*low_typical_high, DRAWS)

        self.p = {name: draw(item['range']) for name, item in self.data['prices'].items()}
        self.hours = {task: {int(n): draw(v) for n, v in by_batch.items()}
                      for task, by_batch in self.data['hours_per_brace'].items() if task != 'note'}
        self.scrap = {int(n): draw(v) for n, v in self.data['scrap_share'].items()}
        self.tools = {name: draw(v) for name, v in self.data['tools'].items() if isinstance(v, list)}


def bill(prices, q, batch, measures=MEASURES):
    """Money paid to others for one brace, by item. `measures` are the cost reductions applied."""
    p = prices.p
    nested, thin_mould, thick_cloth, film, steel_cup, printed_cover = (m in measures for m in MEASURES)
    cup_kg = q['hinge_cm2'] * 100 * 2 * DENSITY['titanium'] / 1000

    def waterjet(parts):
        minutes = sum(c['length'] / CUTTING_MM_MIN + c['pieces'] * PIERCE_MIN for c in parts)
        return p['waterjet_hour'] / 60 * minutes

    if nested:
        sheet_kg = q['sheet_kg'][batch]                       # the cups fit into the offcuts
    else:
        sheet_kg = (q['titanium_kg'] + (0 if steel_cup else 2 * cup_kg)) / COMMON_SHEET_USE
    cutting = waterjet(q['titanium_cuts'] + ([] if steel_cup else [q['cup_cut']] * 2)) + p['waterjet_order'] / batch
    if steel_cup:
        steel_kg = 2 * cup_kg * DENSITY['steel'] / DENSITY['titanium']
        cutting = (cutting + 2 * q['cup_cut']['length'] / 1000 * p['laser_metre'] + p['laser_order'] / batch
                   + steel_kg * p['stainless_kg'])

    # Ten plies of 210 g/m2 or five of 420; a carbon cover took six more plies.
    plies_m2 = 10 * q['carbon_cm2'] / 1e4 * CLOTH_WASTE
    plies_m2 += 0 if printed_cover else 6 * 2 * q['hinge_cm2'] / 1e4 * 1.4
    cloth = p['cloth_420_m2'] / 2 if thick_cloth else p['cloth_210_m2']
    carbon = plies_m2 * (cloth + .21 * RESIN_PER_CLOTH * p['epoxy_kg']) + p['vacuum_consumables']

    mould_kg, printing = q['mould_cm3'] * DENSITY['petg'], p['printer_hour'] / PRINT_KG_HOUR
    mould = (mould_kg * p['mould_fill'] * (p['petg_kg'] + printing) if thin_mould
             else mould_kg * (p['mould_filament_kg'] + printing))
    small = p['bolts_tubes'] * (2 if batch == 1 else 1) + (p['film_sheet'] if film else p['peek_sheet']) / min(batch, 40)
    small = small + (q['cover_kg'] * (p['petg_kg'] + printing) if printed_cover else 0)
    small = small + p['drill_jig'] / batch * (.3 if steel_cup else 1)      # cut in the same order as the cups
    return {'cutting': cutting,
            'titanium sheet': p['titanium_sheet_kg'] * np.maximum(sheet_kg, p['titanium_min_kg'] / batch),
            'carbon, resin, film': carbon, 'straps, pads': p['straps_pads'], 'printed mould': mould,
            'bolts, tubes, covers': small,
            'foam lining': p['lining_sheet'] * max(1 / batch, 1 / q['linings_per_sheet']) + p['lining_tape']}


def middle(values, step=1):
    return int(round(float(np.median(values)) / step) * step)


def spread(values):
    """[median, 10th, 90th percentile]."""
    return [int(round(float(v))) for v in np.percentile(values, (50, 10, 90))]


def workshop(prices, cost, hours, orders=range(13)):
    """Monthly result of a two-person workshop before income tax, by price and number of orders."""
    data = prices.data
    fixed = sum(v for v in data['workshop_month'].values() if not isinstance(v, str))
    out = dict(fixed_costs=fixed, hours_per_brace=round(hours, 1), by_price={})
    for price in data['sale']['net_prices']:
        left = price * (1 - data['sale']['cost_share']) - cost
        out['by_price'][price] = dict(left_per_brace=round(left), break_even_orders=math.ceil(fixed / left),
                                      month={n: round(n * left - fixed) for n in orders})
    return out


def run(design):
    prices, q = Prices(), quantities(design)
    batches, own_hour = {}, prices.p['own_hour']
    for batch in BATCHES:
        items = bill(prices, q, batch)
        scrap = prices.scrap[batch]
        cash = sum(items.values()) * (1 + scrap)
        hours = sum(by_batch[batch] for by_batch in prices.hours.values())
        steps = {'before': middle(sum(bill(prices, q, batch, ()).values()) * (1 + scrap))}
        for i, name in enumerate(MEASURES, 1):
            steps[name] = middle(sum(bill(prices, q, batch, MEASURES[:i]).values()) * (1 + scrap))
        batches[batch] = dict(
            cash=spread(cash), items={k: middle(v) for k, v in items.items()} | {'scrap': middle(cash - sum(items.values()))},
            hours=round(float(np.median(hours)), 1), cash_and_own_hours=spread(cash + hours * own_hour * (1 + scrap)),
            cost_reduction=steps)
    tools = spread(sum(prices.tools.values()))
    report = dict(about='EUR without VAT; [median, 10 %, 90 %]; an estimate, no quotations and no market test yet',
                  tools_once=tools, tools={k: middle(v, 5) for k, v in prices.tools.items()}, per_brace=batches,
                  workshop=workshop(prices, batches[10]['cash'][0], batches[10]['hours']))
    (design.source / 'economics.json').write_text(json.dumps(report, indent=1) + '\n')
    for batch, r in batches.items():
        print(f'batch of {batch}: {r["cash"][0]} EUR per brace ({r["cash"][1]}-{r["cash"][2]}), {r["hours"]} own hours')
    return report

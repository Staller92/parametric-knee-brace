"""Charts of the economics page, drawn from designs/<design>/economics.json.

  python render/charts.py            writes docs/images/cost-items.png, full-cost.png, workshop.png
"""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DESIGN = os.environ.get('DESIGN', 'kh-s17')
TARGET = ROOT / 'docs' / 'images'
INK, MUTED, GRID = '#1f2933', '#5f6b7a', '#e3e7ec'
BLUE, PALE = '#2f6db5', '#b9cfe8'
TINTS = ('#8fb4dc', '#4a86c5', '#1d4e89')             # the same hue, darker for a higher price


def figure(width, height, title, subtitle):
    fig, ax = plt.subplots(figsize=(width, height), dpi=160)
    fig.text(.02, .97, title, fontsize=12.5, weight='bold', color=INK, va='top')
    fig.text(.02, .97 - .34 / height, subtitle, fontsize=9, color=MUTED, va='top')
    for side in ('top', 'right', 'left', 'bottom'):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=0, colors=MUTED, labelsize=9)
    return fig, ax


def save(fig, name):
    fig.savefig(TARGET / name, facecolor='white')
    plt.close(fig)


def cost_items(data):
    row = data['per_brace']['10']
    items = sorted(row['items'].items(), key=lambda kv: kv[1])
    cash, low, high = row['cash']
    fig, ax = figure(7.6, 3.9, f'Materials and services for one brace: about €{cash}',
                     f'batch of 10, without VAT and own hours; likely range €{low}–{high}')
    ax.barh([name for name, _ in items], [value for _, value in items], height=.56, color=BLUE)
    for i, (_, value) in enumerate(items):
        ax.text(value + 1, i, f'€{value}', va='center', fontsize=9, color=INK)
    ax.set_xticks([])
    ax.tick_params(axis='y', colors=INK)
    fig.subplots_adjust(left=.235, right=.95, top=.82, bottom=.03)
    save(fig, 'cost-items.png')


def full_cost(data, market):
    """What a brace costs when own hours are paid, against the price of comparable braces."""
    fig, ax = figure(7.6, 3.3, 'Own hours decide: only a batch of 50 fits the market price',
                     '€ per brace without VAT; own hours at €35')
    low, high = market
    for i, batch in enumerate(('50', '10', '1')):
        row = data['per_brace'][batch]
        cash, full = row['cash'][0], row['cash_and_own_hours'][0]
        ax.barh(i, cash, height=.5, color=BLUE)
        ax.barh(i, full - cash - 8, left=cash + 8, height=.5, color=PALE)
        ax.text(cash / 2, i, f'€{cash}', ha='center', va='center', fontsize=9, color='white')
        ax.text(full + 20, i, f'€{full:,}', va='center', fontsize=9, color=INK)
        ax.text((cash + full) / 2, i, f'{row["hours"]:.0f} h', ha='center', va='center', fontsize=9, color=INK)
    ax.axvspan(low, high, color='#f2c14e', alpha=.32, lw=0, zorder=0)
    ax.text((low + high) / 2, 2.62, f'market price €{low}–{high}', ha='center', fontsize=9, color=INK)
    ax.set_yticks(range(3), ['batch of 50', 'batch of 10', 'single brace'])
    ax.tick_params(axis='y', colors=INK)
    ax.set_xticks([])
    ax.set_xlim(0, 2700)
    ax.set_ylim(-.45, 2.85)
    for x, color, text in ((.17, BLUE, 'materials and services'), (.45, PALE, 'own work')):
        fig.patches.append(plt.Rectangle((x, .055), .018, .04, transform=fig.transFigure, color=color))
        fig.text(x + .027, .075, text, fontsize=9, color=INK, va='center')
    fig.subplots_adjust(left=.16, right=.98, top=.82, bottom=.14)
    save(fig, 'full-cost.png')


def workshop(data):
    shop = data['workshop']
    fig, ax = figure(7.6, 4.1, 'Monthly result of a two-person workshop',
                     f'before income tax and pay for own work; fixed costs €{shop["fixed_costs"]:,} a month')
    ax.axhline(0, color=MUTED, lw=1)
    for color, (price, row) in zip(TINTS, shop['by_price'].items()):
        orders, money = zip(*((int(n), value) for n, value in row['month'].items()))
        ax.plot(orders, money, color=color, lw=2)
        first = row['break_even_orders']
        ax.plot(first, row['month'][str(first)], 'o', ms=7, color=color, mec='white', mew=1.5)
        ax.text(orders[-1] + .2, money[-1], f'€{price} per brace', va='center', fontsize=9, color=INK)
    ax.text(5.6, -1330, 'dots: fewest orders without a loss', fontsize=9, color=MUTED)
    ax.set_xlim(0, 12)
    ax.set_xticks(range(0, 13, 2))
    ax.set_xlabel('braces sold per month', fontsize=9, color=MUTED)
    ax.set_yticks(range(-2000, 5001, 1000), [f'{"−" if v < 0 else ""}€{abs(v):,}' for v in range(-2000, 5001, 1000)])
    ax.grid(axis='y', color=GRID, lw=.8)
    ax.set_axisbelow(True)
    fig.subplots_adjust(left=.095, right=.82, top=.83, bottom=.12)
    save(fig, 'workshop.png')


if __name__ == '__main__':
    results = json.loads((ROOT / 'designs' / DESIGN / 'economics.json').read_text())
    prices = json.loads((ROOT / 'data' / 'prices.json').read_text())['sale']['net_prices']
    TARGET.mkdir(parents=True, exist_ok=True)
    cost_items(results)
    full_cost(results, (prices[0], prices[-1]))
    workshop(results)

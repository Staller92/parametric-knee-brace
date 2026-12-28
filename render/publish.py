"""Prepare the renders for the documentation: labels, JPEG files and the animation.

  python render/publish.py          reads build/<design>/render/, writes docs/images/
"""
import json
import math
import os
import shutil
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
DESIGN = os.environ.get('DESIGN', 'kh-s17')
BUILD = ROOT / 'build' / DESIGN
SOURCE, TARGET = BUILD / 'render', ROOT / 'docs' / 'images'
INK, LINE = (32, 36, 42), (110, 118, 128)


def font(size):
    from matplotlib import font_manager                       # DejaVu Sans is shipped with matplotlib
    return ImageFont.truetype(font_manager.findfont('DejaVu Sans'), size)


def save_jpeg(image, name):
    image.convert('RGB').save(TARGET / f'{name}.jpg', quality=88, optimize=True, progressive=True)


def spread_out(centres, widths, gap):
    """Move label centres apart until the texts no longer touch; the order stays."""
    centres = list(centres)
    for _ in range(200):
        for i in range(len(centres) - 1):
            overlap = (widths[i] + widths[i + 1]) / 2 + gap - (centres[i + 1] - centres[i])
            if overlap > 0:
                centres[i] -= overlap / 2
                centres[i + 1] += overlap / 2
    return centres


def label_exploded():
    """Names in two rows, above and below the parts, with a thin line to each part."""
    image = Image.open(SOURCE / 'exploded.png').convert('RGB')
    width, height = image.size
    draw, text = ImageDraw.Draw(image), font(round(width / 68))
    rows = dict(above=('Pad', 'Thigh frame', 'Steel tube', 'Printed cover', 'M6 bolt'),
                below=('Steel cup', 'Link', 'Shank frame', 'Rivet'))
    found = {}
    for item in json.loads((SOURCE / 'exploded.json').read_text()):
        found.setdefault(item['text'], (item['x'] * width, item['y'] * height))
    for row, names in rows.items():
        names = sorted(names, key=lambda name: found[name][0])
        y, direction = (height * .06, 1) if row == 'above' else (height * .94, -1)
        places = spread_out([found[n][0] for n in names], [draw.textlength(n, font=text) for n in names], width / 45)
        for name, x in zip(names, places):
            anchor, r = found[name], width / 420
            draw.line([(x, y + direction * width / 60), anchor], fill=LINE, width=max(1, width // 900))
            draw.ellipse([anchor[0] - r, anchor[1] - r, anchor[0] + r, anchor[1] + r], fill=INK)
            draw.text((x, y), name, font=text, fill=INK, anchor='mm')
    save_jpeg(image, 'hinge-exploded')


def animate():
    """There and back again: the frames in reverse make the way back."""
    model = json.loads((BUILD / 'viewer' / 'model.json').read_text())
    frames, files = [], sorted(SOURCE.glob('flexion_*.png'))
    for i, path in enumerate(files):
        frame = Image.open(path).convert('RGB')
        flexion = model['max_flexion_deg'] * (1 - math.cos(math.pi * i / (len(files) - 1))) / 2
        ImageDraw.Draw(frame).text((frame.width * .05, frame.height * .06), f'{flexion:.0f}°',
                                   font=font(frame.width // 14), fill=INK, anchor='lm')
        frames.append(frame.quantize(128, dither=Image.Dither.FLOYDSTEINBERG))
    loop = frames + frames[-2:0:-1]
    durations = [600 if i in (0, len(frames) - 1) else 60 for i in range(len(loop))]
    loop[0].save(TARGET / 'flexion.gif', save_all=True, append_images=loop[1:], duration=durations, loop=0, optimize=True)


def main():
    TARGET.mkdir(parents=True, exist_ok=True)
    for source, name in dict(hero='hero', hinge='hinge', layers='layers', mould='mould').items():
        if (SOURCE / f'{source}.png').exists():
            save_jpeg(Image.open(SOURCE / f'{source}.png'), name)
    if (SOURCE / 'exploded.png').exists():
        label_exploded()
    if (SOURCE / 'flexion_00.png').exists():
        animate()
    for drawing in ('cutting_sheet', 'hinge_section', 'lining'):
        source = next(BUILD.glob(f'production/*_{drawing}.png'))
        shutil.copy(source, TARGET / f'{drawing.replace("_", "-")}.png')
    print(', '.join(sorted(path.name for path in TARGET.iterdir())))


if __name__ == '__main__':
    main()

"""Command line: python -m kneebrace <command> [design]

  build       model, checks, moulds, print files and the production package (about two minutes)
  strength    finite element check of the frames; needs a build and FreeCAD
  economics   cost of a brace and of a small workshop; needs a build
  view        open the 3D viewer in the browser; needs a build
  release     copy the files a workshop needs to release/<design>; needs a build
"""
import argparse
import functools
import http.server
import shutil
import sys
import webbrowser

from . import economics, pipeline
from .config import DEFAULT_DESIGN, ROOT, Design, available_designs
from .strength import hinge_loads

PORT = 8766


def view(design):
    if not (design.out / 'viewer' / 'model.json').exists():
        raise SystemExit('no model yet, run: python -m kneebrace build')
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=ROOT)
    url = f'http://localhost:{PORT}/viewer/?design={design.id}'
    with http.server.ThreadingHTTPServer(('localhost', PORT), handler) as server:
        print(f'{url}  (Ctrl+C to stop)')
        webbrowser.open(url)
        server.serve_forever()


def release(design):
    """Everything except the moulds and the cuffs, which are large and belong to one leg."""
    target = ROOT / 'release' / design.id
    shutil.rmtree(target, ignore_errors=True)
    target.mkdir(parents=True)
    files = [path for path in design.production.iterdir() if path.suffix in ('.dxf', '.step', '.csv', '.pdf', '.png')]
    files += [design.cad / f'{design.name}_{part}.step' for part in ('bolt_M6', 'cover', 'rivet', 'rivet_cap')]
    files += design.out.glob('*.FCStd')                       # from cad/build_assembly.py
    for path in sorted(files):
        shutil.copy2(path, target)
    print(f'{len(files)} files -> {target.relative_to(ROOT)}')


def main():
    parser = argparse.ArgumentParser(prog='python -m kneebrace', description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('command', choices=('build', 'strength', 'economics', 'view', 'release'))
    parser.add_argument('design', nargs='?', default=DEFAULT_DESIGN, choices=available_designs())
    options = parser.parse_args()
    commands = dict(build=pipeline.build, strength=hinge_loads.run, economics=economics.run, view=view,
                    release=release)
    result = commands[options.command](Design(options.design))
    return result if isinstance(result, int) else 0


if __name__ == '__main__':
    sys.exit(main())

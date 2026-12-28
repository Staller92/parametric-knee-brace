# Architecture

One parameter file goes in, one build folder comes out. Nothing in `build/` is edited by hand, and nothing in the code
depends on a particular design.

```
data/           leg scan, prices
designs/        one folder per design: design.json (input), report.json, strength.json, economics.json (saved results)
kneebrace/      the package
viewer/         3D viewer, plain JavaScript with three.js
cad/            FreeCAD: assembly with a flexion property, exact interference check
render/         Blender scenes and charts for the documentation
release/        files of the released design for a workshop
tests/          unit tests
```

## Pipeline

| Step | Module | Result |
|---|---|---|
| 1 | `kinematics`, `hinge` | four-bar motion; ears, stop, links and cover that never touch during it |
| 2 | `leg`, `skin`, `surfaces` | scan → smooth skin surface in unrolled coordinates |
| 3 | `curves`, `cuff` | outlines as tangent arcs; titanium band, carbon and foam as offset layers |
| 4 | `hardware`, `pads`, `lining` | fasteners, pads and the flat pattern of the lining |
| 5 | `assembly` | all parts in one model; export to the viewer and to FreeCAD |
| 6 | `checks`, `mould`, `production`, `printing` | run in parallel on the finished model |

Steps 3 and 6 use several processes. A failed check does not stop the others, so one run shows all problems at once.

`strength`, `economics` and `drawings` read the results and can be changed without touching the geometry.

## Coordinates

- **Hinge frame:** x points back, y up, the origin is the centre of the knee. Outlines of the hinge live here.
- **Brace frame:** the same axes with a shifted origin, and z across the leg. z− is the inner side of this left leg, z+ the outer side.
- **Link frame:** the origin is the pivot on the shank, x points to the pivot on the thigh.
- **Unrolled skin:** u runs around the leg, v is the height. Cuff outlines are drawn here and wrapped back.

The thigh stands still, the shank moves. Parts are modelled at model angle 0; knee flexion = model angle + 37°.

## A new design

1. Copy `designs/kh-s17` to a new folder and change `design.json`. Its `notes` explain the fields.
2. Run `python -m kneebrace build <name>`, fix what the checks report, look at the model with `python -m kneebrace view <name>`.
3. Run `strength` and `economics`.

A different leg needs a new scan in `data/leg`, the knee centre and the axis of the thigh in the `leg` section, and the
direction of the unrolling axes in `frame`. These are still set by hand; automating them is the next step towards a tool for any leg.

## CAD assembly, renders, released files

```bash
freecadcmd cad/build_assembly.py                         # build/kh-s17/KH-S17.FCStd
FLEXION=0,90 freecadcmd cad/check_interference.py
blender -b --factory-startup -P render/scene.py -- hero 96 2000     # also hinge, exploded, layers, mould, flexion
python render/publish.py && python render/charts.py      # docs/images
python -m kneebrace release                              # release/kh-s17
```

`freecadcmd` and `blender` are inside the application bundles on macOS.

## Design choices in the code

- **Surfaces, not meshes.** The skin is a smooth function over the unrolled leg. Every layer is an offset of it, and
  the solids are closed shells of spline faces, so STEP files stay usable.
- **Arcs by optimisation.** `curves.arc_loop` minimises the sum of curvature jumps in a linear program. Its solution has piecewise
  constant curvature, which is a chain of arcs and lines.
- **Ranges, not single prices.** The cost model draws random sets of prices, and the same draws are used for each variant, so that
  differences between variants are not noise.
- **Results in git.** `report.json` is written only after a build without errors.

# Parametric knee brace

A design system that turns a 3D scan of a leg into a custom knee brace: titanium frames, carbon cuffs, a compact four-bar
hinge, and the files a workshop needs to make them.

![Two poses of the brace](docs/images/hero.jpg)

*Visualisation of a digital prototype. No brace has been built or worn yet, see [Limits](#limits).*

One command builds everything from one [parameter file](designs/kh-s17/design.json) in about two minutes: geometry,
motion checks, cutting files, bending table, lay-up mould, print files, parts list and an interactive 3D model.

|  |  |
|---|---|
| Knee flexion | 0–135° |
| Hinge | four-bar, 43 mm wide at rest, 45–49 mm in motion |
| Mass | about 400 g: carbon 197, titanium 103, steel 81, covers 17 (without lining, pads and straps) |
| Strength, computed | first yield at 21.8 N·m per side against hyperextension, 610 N sideways |
| Purchased cost, estimated | €312 per brace in a batch of 10, €729 for a single one |

## How it bends

![Flexion from 0 to 135 degrees](docs/images/flexion.gif)

A knee does not turn about a fixed axis, so the hinge has four pivots and its centre of rotation moves during flexion.
Two links cross over a pair of flat ears; the ears meet at full extension and form the stop. A steel cup on the leg side
and a printed cover outside do not move relative to the thigh: nothing sweeps over the skin or clothing at the pad.

![Exploded view of the hinge](docs/images/hinge-exploded.jpg)

## From scan to workshop

```mermaid
flowchart LR
    scan[Leg scan] --> skin[Skin surface]
    params[design.json] --> hinge[Hinge kinematics<br>and outlines]
    skin --> cuffs[Titanium, carbon<br>and foam layers]
    hinge --> cuffs
    cuffs --> checks[Motion, fastener<br>and gap checks]
    checks --> files[DXF, STEP, STL<br>bending table, parts list]
    checks --> viewer[3D viewer<br>and FreeCAD]
    files --> money[Cost model]
```

The titanium frame is the skeleton. It lies between carbon plies, so there are no fasteners in the carbon.

![Frame, carbon, lining](docs/images/layers.jpg)

What the system decides by calculation, not by hand:

- **Outlines** are redrawn as chains of tangent arcs with a minimum radius by a linear program, so a laser gets true arcs
  and the edges look clean.
- **Frames** are cut flat and bent. The flat blank comes from the middle surface of the bent part; its volume agrees with
  the bent one within 0.05 %.
- **Lining** patterns are flattened with an as-rigid-as-possible solver; the foam stretches by 2 % at most over 95 % of the area.
- **Moulds** are split into three parts, and the program looks for a way to pull each part out of the finished cuff.
- **Checks** stop the build: collisions over the whole range of motion, a hole for every fastener, clearance at the skin,
  watertight meshes, DXF area against the part.

## Results

| Page | What is inside |
|---|---|
| [Design](docs/design.md) | mechanism, layers, and how four variants led to this one |
| [Manufacturing](docs/manufacturing.md) | parts, tools and assembly steps for a workshop without an autoclave |
| [Economics](docs/economics.md) | cost of a brace, market prices, what a two-person workshop would earn |
| [Validation](docs/validation.md) | what was checked and how, mistakes the checks caught, what is still unknown |
| [Architecture](docs/architecture.md) | modules, coordinate frames, how to start a new design |
| [Released files](release/kh-s17) | DXF, STEP, drawings, lining pattern, parts list, FreeCAD assembly |

The economics are part of the design. Nesting the titanium, a thin-walled mould, heavier cloth and film washers cut the
purchased cost of a brace from €436 to €312 in a batch of 10. The same model gives the uncomfortable answer too: with own
hours paid at €35, a brace costs about €1,140 while comparable ones sell for €730–990 net. Labour, not titanium, is what has to shrink.

![Cost with own hours against the market price](docs/images/full-cost.png)

## Run it

Python 3.12. FreeCAD and Blender are needed only for the strength check, the CAD assembly and the renders.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python -m kneebrace build        # geometry, checks and production files -> build/kh-s17/
python -m kneebrace view         # 3D viewer in the browser
python -m kneebrace economics    # cost model
python -m kneebrace strength     # finite elements, needs FreeCAD with CalculiX
python -m unittest               # tests
```

![The viewer](docs/images/viewer.jpg)

## Limits

This is an engineering study, not a medical device and not protective equipment.

- Nothing has been manufactured. Titanium and hardware are checked by calculation; carbon, bonding, fatigue and wear are not.
- The position of the hinge on the knee is not confirmed. A single scan suggests that it should sit about 1 cm further forward,
  give or take 6–7 mm; scans at several angles are needed.
- Loads in real sport are unknown. A qualified engineer has to review the drawings before anyone makes or wears the brace.
- Prices are estimates without quotations, and demand has not been tested.

## Credits

The layout started from a 3D scan of a commercial custom brace that served as a benchmark: the cuff outlines and the
approximate place of the hinge follow it. The construction, the code and the production method are this project's own.
[Details](docs/design.md#what-comes-from-the-reference).

The leg scan belongs to the author of the project. The viewer uses [three.js](https://threejs.org) (MIT).
The project was developed in dialogue with Claude: the author set the goals, judged each version by eye and made the decisions,
the model wrote code and calculations.

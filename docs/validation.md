# Validation

`python -m kneebrace build` runs every check below and fails if one of them does. The resulting numbers are stored in
[report.json](../designs/kh-s17/report.json), so a change of the design shows up as a change of numbers in git.

## Checks in the build

| Question | How it is checked | Result |
|---|---|---|
| Does anything collide? | signed distances between meshes over 0–135°, each part against each other | no contact; the smallest gap is 0.3 mm, between links and hinge plates |
| Do the cuffs meet when the knee is bent? | gap between the cuffs with lining, every 2° | 74 mm at 0°, 58 at 90°, about 1 at 135° |
| Does every fastener have its hole? | points along each bolt, rivet and tube must not lie inside another part, at 0, 60 and 135° | 24 of 24 pass |
| Does metal touch the skin? | distance from hinge and frames to the scanned leg | at least 0.5 mm beside the knee |
| Can the cuff leave the mould? | each mould part is moved out step by step | smallest gap 0.26 mm |
| Is the flat blank right? | volume and length against the bent part | 0.9996 and 1.0004 of the volume |
| Is the DXF the same shape as the part? | area computed by the rules of the DXF format | within 0.3 % |

Two more tools work outside of the build. `cad/check_interference.py` repeats the collision check in FreeCAD with exact solids:
52 solids, no collisions at 0, 60, 90 and 135°. `python -m unittest` covers the kinematics, the outline and DXF code,
the hardware and the cost model.

## Strength

`python -m kneebrace strength` meshes the four ends of the frames, loads them with the forces of the stop and links and solves them in
CalculiX. Hardware is checked by formulas for shear, bearing and bending.

| Part | First yield at the stop, N·m per side |
|---|---|
| Frame | 21.8 |
| Rivet | 26.7 |
| Bolt | 32.1 |
| Link | 88 |
| Stop face | 107 |

The frame bends before anything breaks, as it should. Sideways, a frame yields at about 610 N.

These are the limits of the brace itself. They do not tell which injury it could prevent, and no such claim is made.

## Mistakes the checks caught

The most useful part of the project was the list of wrong conclusions. Some of them:

- **Mirrored arcs in the DXF.** The sign of arcs was reversed, so every rounded corner would have been cut inwards. The STEP
  files, drawings and masses were right, which is why nothing else noticed. The DXF is now read back and compared, and there is a unit test.
- **Pins without holes.** One plate had no hole for a screw that was clearly drawn through it. The author saw it in the viewer; now the build looks for it.
- **"Closed" meshes with openings.** Print files are now made from the solids, and the build stops at a mesh that is not watertight.
- **The wrong ruler.** Variants were ranked for days by their error against a knee model measured from a wrong origin. From the right
  origin the order was reversed.
- **Rivets before carbon.** The first assembly order was impossible: the links would have kept the ear away from the mould.
- **A copied strength number.** The first figure for KH-S17 was taken from its predecessor. The model of the real part gave 22 N·m instead of 25.5.
- **Small things found while this repository was being prepared:** a square hole would have been taken for a round one, and the
  gap between the cuffs "at 135°" was in fact measured at 134°. The last degree takes away more than a millimetre.

## What is not known

- **Position of the hinge.** One scan of a bent leg suggests that the hinge should sit about 1 cm further forward, with an uncertainty
  of 6–7 mm. It takes scans of the leg with skin marks at 0, 45 and 90° to settle this. In a simulation of 400 virtual legs that
  method found the place within 2 mm for half of them, against 9 mm for a side video.
- **The leg in motion.** The leg was scanned once, at about 78° of flexion. Other angles are reconstructed, and the skin around the knee is an approximation.
- **Carbon, adhesive, fatigue, wear and play** have not been calculated or tested. The rivet joint needs a sample first.
- **Loads** during sport. The strength above has no requirement to compare with.
- **The printed cover** is soft: 100 N in its middle press it in by 2 mm, and it touches the links at about 76 N.
- **A flexible sleeve** over the hinge is needed. The gaps between shank and hinge close during flexion and could pinch skin or cloth.

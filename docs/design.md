# Design

## The idea

Two titanium horseshoes run around the front of the knee, one on the thigh and one on the shank. Compact hinges join their
ends. Carbon cuffs are laid up around the horseshoes and spread the load over the leg. There are no straight side bars.

Priorities, in this order: comfort and fit; nothing sticks out; small size, first of all the front-to-back width of the
hinge in motion; flat metal parts that any cutting shop can make.

## Hinge

![Section of the hinge](images/hinge-section.png)

Pivots S1 and S2 are on the shank, T1 and T2 on the thigh. Link A joins S1 and T1 on the leg side of the ears, link B joins
S2 and T2 on the outer side. Both links are 26.90 mm long, so one part number serves all four places.

| | |
|---|---|
| Range | 0–135° of knee flexion |
| Smallest sine of the angle between the links | 0.90 (below 0.5 the forces in the links grow quickly) |
| Stop | 7.0 mm wide face between the ears, 9.6 mm from the centre of rotation |
| Thickness | 16.5 mm with cup and cover |
| Shank pivots | rivets from 6 mm rod, links turn on steel tubes |
| Thigh pivots | M6 bolts from the outside into the threaded cup |

**Why four pivots.** During flexion the femur rolls and slides back on the tibia, so the axis of the knee moves. A four-bar
hinge moves its centre of rotation as well. This is not a claim that it is better than one axis in every case: in our
calculations the *position* of the hinge matters more than its type. A hinge placed 5 mm off the right spot causes an
error of 8–12 mm at the cuffs, whatever the mechanism.

**Why the cup is steel and the cover is printed.** A 3 mm PETG plate would bend 5 mm under 100 N at its edge and would not hold a
thread; 2 mm of steel bend 0.17 mm. The cover carries much less, so it can be plastic with the bolt heads recessed.
Stainless frames would be heavier and yield earlier, so frames stay titanium. The links are cut from the empty space
inside the horseshoes and cost no extra sheet.

## Cuffs

From the leg outwards: 5 mm foam, two plies of 420 g/m² carbon, 2 mm titanium, three more plies. The wall is 2.4 mm where
there is no titanium. The frame has windows, so the plies bond through it, and there are no bolts or rivets in the carbon.

![Close-up of the hinge](images/hinge.jpg)

## How it got here

![Four variants](images/evolution.jpg)

| | KH-S12 | KH-S15 | KH-S16 | **KH-S17** |
|---|---|---|---|---|
| Idea | layout of the reference brace | mechanism built around one adjustable pad | closed by fixed plates on both sides | the same motion, simple to make |
| Hinge width at rest, mm | 43 | 47 | 43 | **43** |
| Width in motion, thigh / shank, mm | 68 / 54 | 60 / 55 | 45 / 49 | **45 / 49** |
| Across both hinges, mm | – | 141 | 145 | **159** |
| Titanium, g | 136 | 133 | 144 | **103** |
| First yield at the stop, N·m per side | 35 | 21 | 25 | **22** |
| Purchased cost, batch of 10 | – | €750 | €820 | **€312** |

- **KH-S12** reproduced the layout of the reference. It showed that a link sweeping outside makes the hinge 25 mm wider in motion.
- **KH-S15** moved the pivots so that the pad sits still on one axis. The pad could be adjusted with a hex key, at the price
  of many small turned parts.
- **KH-S16** put the links between two fixed plates. Nothing moves at the surface, and the width in motion fell by a quarter.
  The pad became a choice of four thicknesses instead of a mechanism.
- **KH-S17** keeps that motion and removes what was hard to make: turned pins became rivets, tubes and standard bolts, the
  carbon lost its screws, the cup became steel and the cover plastic. It costs less than half and is 14 mm wider across the knee.

About twenty other variants, among them geared, sliding, lattice and honeycomb versions, were tried earlier and dropped.
Their code is not part of this repository.

## What comes from the reference

A commercial custom brace was 3D scanned as a benchmark. From it come the outlines of the cuffs, which stay within about
2.5 mm of the traced contour, and the approximate position of the hinge and pads on the leg. The scan of that brace is not
published here. Pivot positions, closed hinge, layers, hardware, moulds and all production files were developed in this project.
Anyone who wants to sell a brace based on this work should first draw their own outlines and check design rights and patents.

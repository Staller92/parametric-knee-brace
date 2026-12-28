# Manufacturing

The brace is designed for a small workshop: flat metal is cut by a shop, everything else is done with a 3D printer, a
vacuum pump and hand tools. No autoclave and no oven. The process has not been tried yet; begin with one hinge without carbon.

![Cutting sheet](images/cutting-sheet.png)

## Parts of one brace

| Part | Pcs | Material | How it is made |
|---|---|---|---|
| Thigh and shank frame | 2 | Ti-6Al-4V sheet, 2 mm | waterjet, drill by the jig, bend |
| Link | 4 | same sheet | waterjet, drill as a stack, ream to 8.1 mm |
| Cup | 2 | stainless 1.4301, 2 mm | laser, two M6 threads |
| Cover | 2 | PETG | 3D print |
| Bolt M6×16 ISO 7380 | 4 | A2-70 | buy, shorten to 13.2 mm |
| Rivet, 6 mm rod | 4 | A2, annealed | saw off 6.2 mm, upset into the countersinks |
| Tube 8×1 | 12 pieces | A2 | saw off; the links turn on it |
| Washers and spacers | 20 | steel, PTFE or UHMW-PE film, POM | buy or punch |
| Cuffs | 2 | carbon 420 g/m², epoxy | hand lay-up under vacuum |
| Lining, pads | 2 + 2 | EVA or PE foam 5 mm; TPU | cut by the pattern; print |

The [released files](../release/kh-s17) contain a complete list, a DXF for every flat part, one DXF with the whole nested
sheet (262 × 162 mm for one brace), and STEP solids for quotations.

Holes in the titanium are cut as 3 mm marks only and drilled through a steel jig. The distance between pivots matters
more than the outline, so the cutting itself may be rough.

## Mould

![Mould](images/mould.jpg)

Each mould is printed from PETG in three parts. The cuff curves around the leg, so a one-piece mould could not
be removed: the wedge comes out first, then the sides move inwards. Shallow lines on the surface show where to trim. The
ears of the frame are bolted to the mould through their pivot holes, which puts both hinges in their exact place during the lay-up.

## Assembly

1. Drill the frames through the jig. Bend them following the table, which allows for springback, and compare with the
   mould. Sand and degrease the bonding area.
2. Lay two plies on the mould, bolt the frame on, lay three plies over it. Cure under vacuum at room temperature.
3. Take the mould apart and trim the cuff along the lines.
4. Set the rivets on the shank with two links on each side. This has to wait for the carbon, because the links would keep the ear
   away from the mould.
5. Put the thigh ears between the links. Turn the bolts from the outside into the cup: thread locker, 2.5 N·m.
6. Bend from 0 to 135° and back. File the stop faces, which have 0.5 mm of stock, until both sides touch at the same time.
7. Glue the lining in and attach the pads with hook-and-loop tape. Pads are 7, 9, 11 or 13 mm thick.

Four bolts separate thigh from shank. The links come off the shank only by drilling out a rivet.

## Lining

![Lining pattern](images/lining.png)

The foam is cut flat and glued in without heating. It has to stretch by 1.6–2.0 % over 95 % of the area and by 6.5 % at
the worst point. Near the hinges the shank narrows and leaves more than 6.5 mm to the skin; a second layer goes
there. The pattern is printed at full size on A4 sheets with a 100 mm control line.

## Weak points

- The frames twist by 35° (thigh) and 41° (shank) along their length, and this alloy springs back a lot. Bending by hand needs practice blanks.
- Upsetting a stainless rivet by hand next to a finished carbon part needs an anvil and a trial.
- At 135° the carbon of the two cuffs comes within 1.9 mm. The rear edge should be trimmed after the first fitting.
- The strap slots are there, the straps themselves are not designed.

# Economics

All amounts are euros without VAT. They are estimates: no workshop has quoted yet, no brace has been made, and demand has not
been tested. Quantities (cutting length, sheet area, carbon, plastic) come from the 3D model; prices and hours are ranges with
sources in [data/prices.json](../data/prices.json). `python -m kneebrace economics` draws 4,000 random sets from these ranges
and reports the median with the 10th and 90th percentiles. The result is stored in
[economics.json](../designs/kh-s17/economics.json).

## Materials and services

![Cost by item](images/cost-items.png)

| Per brace | Single | Batch of 10 | Batch of 50 |
|---|---|---|---|
| Materials and services | €729 (596–922) | €312 (271–362) | €285 (248–330) |
| Own work | 36 h | 20 h | 14 h |
| Total with own work at €35 per hour | €2,451 | €1,144 | €843 |

A single brace is expensive because the order minimums of the titanium supplier and the cutting shops fall on one piece.

## What lowered the cost

Each row includes the ones above it, batch of 10:

| Change | Cost after it |
|---|---|
| Starting point | €436 |
| Parts nested on the sheet, links inside the horseshoes | €407 |
| Mould from PETG with thin walls instead of a solid one | €348 |
| 420 g/m² cloth: five plies instead of ten, same thickness | €336 |
| Washers punched from film instead of PEEK sheet | €323 |
| Steel cup instead of titanium | €312 |
| Printed cover instead of carbon | €312 |

Two of these rows are less than they seem. A part of the saving on the sheet and the mould is a better estimate, not a
better design. The steel cup saves only €11, because the titanium one was cut from leftover sheet anyway.

## Price

| Brace | Price |
|---|---|
| [Yami Custom](https://yami-brace.com/sports/motocross_enduro/), titanium and carbon, from a 3D scan | €1,800 a pair |
| [Brace2Race Enduro Extreme](https://brace2race.com/mx/enduro-extreme.html), custom | €990 each, €1,980 a pair |

The pages do not say whether VAT is included. The net market price is therefore somewhere between €730 (€900 with 23 % VAT) and €990.

![Cost with own work against the market price](images/full-cost.png)

**This is the main finding.** Purchased parts take less than half of the price, but 20 hours of work per brace do not fit into
it. At these hours the project can feed its makers as self-employment; it does not carry hired labour. Titanium for free,
cut for free, would only bring the total down to about €980, the top of the market range. Fewer hours would do more: a printed cuff instead of hand lay-up might remove about 40 % of the work, but
the strength of such a cuff has not been calculated.

## A two-person workshop

Tools are bought once for about €1,800: printer, vacuum pump, drill press, hand tools and protection. Fixed costs are
€2,030 a month in Poland: social security for two 1,127, rent 406, advertising 282, accounting and insurance 181, website 34.
Card fees, delivery and warranty take 10 % of the price.

![Monthly result](images/workshop.png)

| Net price | Left per brace | Orders to break even | Month with 10 orders |
|---|---|---|---|
| €730 | €345 | 6 | €1,420 |
| €860 | €462 | 5 | €2,590 |
| €990 | €579 | 4 | €3,760 |

The last column is before income tax and is the pay of both people. Ten braces a month are about 195 hours of work.

Not included: certification, liability insurance for medical or protective equipment, laboratory tests, and the time to find customers.
A cautious first step is a plastic mock-up and one metal hinge, before any stock of titanium.

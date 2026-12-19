# gravity

The calculations behind the strength of gravity (Section 12.7) and the three families (Section 12.9, item 5).

Version 3.20 takes gravity's strength from the build. Versions 3.12 to 3.19.1 took it from a count of the plexus's kinds of wave; `families.py` shows why that count could not stand. No measured outcome moved with the change.

## Running

From inside this folder, one command per line (`python` or `py` may stand in for `python3` on Windows):

```bash
python3 gravity_from_build.py    # under a minute
python3 share_and_energy.py      # a few seconds
python3 families.py              # a few seconds
python3 dent_reads.py            # at once
```

They need `numpy`, `scipy` and `mpmath` (`pip install mpmath`), and print their results.

## The scripts

**`gravity_from_build.py`** takes the paper's rules as they are worded and nothing else: each part of the energy uses its share of the capacity at its own distance, the shares add to first order, the share turns travel, the settled Ocean falls at the square root of the share, and everything built runs at the one speed.
- Outside a mass: the Earth's 9.82 m/s² and 11.2 km/s, the Moon's 2.70 × 10⁻³ m/s², Mercury's 42.98 seconds of arc a century, light's 1.75 at the Sun, and a black hole's closed orbit of light and shadow.
- Inside a mass: every part of an even ball of the Earth's mass is added at its own distance. The lean comes out as the energy within alone gives it. What lies all round farther out adds the same share everywhere within, and leans nowhere.
- Several bodies off one line, and an Ocean the same at every place (the expansion rate of Section 11.9).
- Where adding stops being exact: 0.1 percent at a share of 0.01, 5 percent at 0.3. There the frame law (Section 12.9) takes over.

Put in, not derived: the capacity, read from the measured G, and that the falling Ocean's own rulers are as they are far from any mass.

**`share_and_energy.py`** reads the share as a fetching time over a crossing time; shows that an even ball falling together stays even only if the lean goes as the energy within; and that the pace divides in squares (Mercury 42.98) and is not simply subtracted (35.82).

**`families.py`** sums the waves of 3.19.1's Equation (41) with its source's own stop: the size and the weights are as printed and the sign is the other way round. Then the two reasons for exactly three families that do not use the count.

**`dent_reads.py`** runs the paper's formulas for dents from the electron's energy to 350 Planck energies. Nothing measured reads the dent closely: a dent ten times smaller or larger moves the slope by less than 0.001. One at the electron's energy would give 0.942, far from what is measured.

## What they do not show

Why the one rate of fetching has the value it has; how a body's builds read a record across the body; and why the plexus's own waves are not counted in the share. All are open (Section 13.2).

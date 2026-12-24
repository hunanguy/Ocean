# electron

The calculations behind the electron and light (Section 12.11) and the rebuild of one electron (Appendix D): the electron's magnet, light off light, and the size of the electron's loan.

There is no empty space, so what other work puts down to empty space round the electron must come here from the electron's own rebuild. The electron's build lays light down, that light is made by a second build, its own, and the electron takes it up again before it leaves. The loan covers what the two builds need beyond what the electron carries.

## Running

From inside this folder, one command per line (`python` or `py` may stand in for `python3` on Windows):

```bash
python3 two_laws_alone.py              # a few seconds
python3 light_once.py                  # under a minute
python3 light_opens_into_a_pair.py     # about a minute
python3 light_twice.py                 # about a minute
python3 every_depth.py                 # at once
python3 electron_loan.py               # under a minute
python3 light_off_light.py             # about a minute; writes light_off_light.json
python3 one_electron_numbers.py        # at once
```

They need `numpy` (2.0 or later), `scipy`, `pandas`, `mpmath` and `python-flint` (`pip install mpmath python-flint`), and print their results. `results.txt` holds what they printed for this release. The math check reads `light_off_light.json`.

## The scripts

**`two_laws_alone.py`** takes the paper's law for the electron and its law for light and nothing else. The electron's magnet turns at exactly the rate at which the electron circles: g/2 = 1.

**`light_once.py`** builds the electron's waves and light's two sideways waves from those laws, and lays light down once. The magnet comes to 1.001 161 410.

**`light_opens_into_a_pair.py`** adds light opening into a build and a reclaiming of the electron's kind, and closing again.

**`light_twice.py`** lays light down twice, one light inside the other and the two crossed, in exact fractions. With light once and light opening into a pair, the magnet comes to 1.001 159 637.

**`every_depth.py`** goes on to light laid down three, four and five times, and gives the finished number:

| Strength of charge from | Calculated g/2 | Measured g/2 | Apart by |
|---|---|---|---|
| rubidium's recoil (Morel 2020) | 1.001 159 652 180 20(9) | 1.001 159 652 180 59(13) | 2.4 combined errors |
| cesium's recoil (Parker 2018) | 1.001 159 652 181 55(23) | 1.001 159 652 180 59(13) | 3.6 combined errors, on the other side |

The two recoil measurements disagree with each other by more than either result misses.

**`electron_loan.py`** gives the electron's loan: about 95 keV, 0.19 of its own energy. It is finite only because light's waves stop at the dent's width. A dent that cost ten times less or ten times more would give 91 or 99 keV.

**`light_off_light.py`** works two lights meeting through a build and a reclaiming of each charged kind, in exact fractions, checks the closed form against it, and then sets it beside what was measured when lead nuclei pass each other:

| Measurement | Calculated | Measured | Apart by |
|---|---|---|---|
| ATLAS 2019 | 51 nb | 78 ± 15 nb | 1.8 errors |
| ATLAS 2021, which takes in the data of ATLAS 2019 | 79 nb | 120 ± 22 nb | 1.9 errors |
| CMS 2025 | 95 nb | 107 ± 27 nb | 0.4 errors |

The same light making electron pairs, in CMS's cuts, gives 296 microbarns before the pair gives off light of its own; CMS measured 263.5 ± 17.8, and the calculations it compares with give 293 and 297 before that, and 265 for one of them after.

**`one_electron_numbers.py`** gives the small numbers of Section 12.11 and Appendix D: how often the electron is rebuilt, by whose clock, and how little anything else in the framework reaches its magnet.

## What is ours and what is taken

- **Taken from measurement:** the strength of charge (one measurement, the recoil of rubidium atoms), the electron's energy, the energies of the other charged kinds (the muon's and tau's give 2.75 × 10⁻¹² of the magnet, through light opening into pairs of their kinds), the charge shape of the lead nucleus, and the strong carriers' share of the magnet, 1.693(12) × 10⁻¹².
- **Worked here from the paper's two laws:** light laid down once, light opening into a pair of the electron's kind, light laid down twice, and light off light. Each equals the published value.
- **Taken from other work:** the sums for light laid down three, four and five times, the heavier kinds' part at two, and the weak carriers' share. They are used because the step is the same however many times light is laid down: there is one kind of build (Section 12.1), and the two laws and the step are the ones those sums were made for.
- **Left out of light off light:** the weak carriers, and corrections of one to three percent.
- **One form taken from other work in the loan:** light's in-between is summed over all four directions. It changes the loan by about one percent.

## What they do not show

The laying down and taking up of light inside the rebuild is a candidate, and these measurements are its test. Both results equal quantum electrodynamics', because the laws and the step are the same, so they cannot tell the two apart. Screening against its measured strength and the Casimir force are not worked here; they are open (Section 13.2).

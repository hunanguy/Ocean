# plexus

The calculations behind the plexus's waves in Sections 12.7 and 12.9 of the paper: which sea of waves looks the same to every traveler and at every place, what its stop at the dent's width does to a traveler, and whether the waves are healthy (no negative energy, no imaginary speed). The sea is answered three ways and the frame law's waves twice, so that no result rests on one method.

## Running

From inside this folder, one command per line (PowerShell, the Windows command prompt or a Unix shell; `python` or `py` may stand in for `python3` on Windows):

```bash
python3 plexus_sea_spectrum.py   # a few seconds; writes plexus_sea_traveler.csv, plexus_sea_rays.csv, plexus_sea_places.csv
python3 plexus_sea_recheck.py    # under a minute; writes recheck_travelers_field.csv, recheck_travelers_packets.csv, recheck_places_wave.csv
python3 plexus_sea_audit.py      # a few seconds; prints its tables
python3 plexus_health.py         # a few seconds; prints its tables
python3 frame_health_check.py    # a few seconds; also writes frame_health_check_results.txt
```

They need `numpy`, and the first three `pandas`; `plexus_sea_spectrum.py` also needs `scipy`. Units: the one speed is 1, and G M = 1 where a mass enters. Each script names, in its first lines, the author's working record it was written for; those records are not in the repository, and what the paper takes from these calculations is stated in Section 12.9.

## The scripts

**`plexus_sea_spectrum.py`** (the first run).
Part 1 moves wave packets one by one into a traveler's frame, with no law for the intensity put in, and reads the energy arriving from ahead, from the side and from behind, at speeds 0.1, 0.5 and 0.9, for seas whose energy per wave goes as the frequency to the power 0, 1 and 2, a sea with a ripple in its spectrum, a thermal sea, and a sea cut off at a fixed frequency.
Part 2 sends rays through the paper's geometry outside a resting mass (Eq. 35), checks that each keeps its frequency as seen from afar and its share of phase space, and reads the sea on the spot at places from the Earth's surface to a share of 0.99.

**`plexus_sea_recheck.py`** (the same questions by other methods).
A sums waves of a field on a grid, with no packets and no random numbers, and checks the change of variables behind the result at 2000 random points.
B repeats the packets with a new seed.
C lets a wave fall through the geometry of Eq. (35), with no rays, and reads its energy and frequency as it falls.

**`plexus_sea_audit.py`** (an independent re-derivation from the paper's statements).
A is the traveler result in closed form.
B stops the proportional sea at one frequency in the place's own rest frame (Section 2.2) and lets a traveler take in energy only at its own frequency (Section 9.3, (3)).
C tests the condition at places, e(Uω)/U = e(ω) for every clock rate U.
D redoes the arithmetic for a grain at the dent's width in Section 12.9, item 7.
E checks one earlier reading of the stop against a single frequency.
F lets a wave fall through Eq. (35) again, written afresh on a finer grid.

**`plexus_health.py`** (the waves' health, Section 12.7).
A takes the frame law of Section 12.9, item 1 (coefficients 1/4 : 1/2 : −1), to first order: which changes of the frame cost nothing, every wave that two sources can exchange, and the sign of each wave's energy, read against whether two masses at rest attract.
B does the same for light's law built from the twist only.
C takes half-angle waves forward and backward (builds and reclaimings), and counts their energy over every way of filling a set of levels, with and without exclusion of like by like.
D is the algebra for the sign of the sea's constant.

**`frame_health_check.py`** (part A again, written separately from the brief alone). It also searches the complex frequency plane for any other wave, and repeats the count for the ratio 1/4 : 1/2 : −1/2 for comparison.

## What they show

- **Travelers.** Only a sea whose energy per wave is in proportion to its frequency looks the same in every direction to a traveler at any speed. At speed 0.5 the energy arriving from ahead, from the side and from behind, over its mean, is exactly 1, 1, 1 for that sea (audit A); 1.82, 0.91, 0.61 when the energy per wave does not depend on the frequency; and 0.50, 1.00, 1.50 when it goes as the frequency squared. The packets and the field grid agree within their sampling.
- **Places.** The same sea, and only it, reads the same on the spot at every place, whatever the clock rate there (audit C; spectrum, Part 2b). The rays keep their far frequency and their phase space, and a falling wave keeps its energy as seen from afar (to 3 × 10⁻⁸ in audit F); its energy per frequency on the spot matches the far value to within half a percent down to a share of 0.83 (audit F). The small remainder shrinks as the wave is made shorter (recheck C, with a longer wave, against audit F).
- **The stop at the dent's width.** A traveler feels no push from the stopped sea until its own frequency comes within one Doppler shift of the stop (at most 4 × 10⁻¹⁷ in audit B); only above that is there a small push against its travel. A traveler's frequencies lie far below the dent's, so the stop is the same for every traveler.
- **One earlier reading corrected.** A push of −0.005 at speed 0.1 read from the first run's band of frequencies near the stop comes from the band reaching past the point where the sea first turns lopsided; at a single frequency the push there is 0 (audit E). At speed 0.5 the push is real (−0.461).
- **The grain.** If the dent's width shows as a grain whose effect reaches down to the energies patterns carry (not derived), then with the dent at 4.27 × 10²⁸ eV a grain linear in energy must have a coefficient below 0.427, and a quadratic grain passes the gamma-ray bound (LHAASO 2024) by a factor of about 6 × 10⁷ and the cosmic-ray bound (Auger 2022) by about 1.35 in energy (audit D). That last margin holds only if the grain makes matter slower than light, and lies within the dent's own order-one uncertainty; at the dent's strength, a grain that made matter faster than light would make protons near 10²⁰ eV radiate light, against the bound the paper cites in Section 11.4.

- **Health.** Under the frame law, 10 of the frame's 16 directions cost nothing (4 relabellings of places and 6 turns of the frame), and the only wave two sources can exchange is the pair of stretch-and-squeeze waves, at the one speed: no imaginary speed and no other wave. With the strength that makes two masses attract, both carry positive energy; with the opposite strength the masses repel and both waves carry negative energy. Light's two waves carry positive energy exactly when like charges repel. Half-angle waves cost positive energy, built or reclaimed, only with exclusion; without it the energy falls without bound. A negative sea's constant beside any positive-energy wave would let pairs of waves form from nothing at every frequency. For the ratio 1/4 : 1/2 : −1/2 two masses at rest feel no force, and there is a negative-energy wave whichever sign is taken.

In the field grid at the slowest speed every sea departs from 1 by about half a percent, the same for all of them; that is the grid's frequency band, not the sea.

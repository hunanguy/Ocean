# peaks/beginning — the new beat (Section 5.3)

`fast_expansion.py` computes the fast expansion that follows a beat's first builds, its end, and the slope of the density differences. Run: `python fast_expansion.py` (numpy, scipy; a few seconds).

What it does, in the paper's terms:

1. The build holds the Ocean's amount at the top of its potential, λv⁴/4 = ε_c per volume, and that energy counts in the share of the Ocean's capacity (Equation 39). Near the limit the expansion answers to the part of the capacity not yet drawn, x: H² = H_c² x(1 − x). The flow pressing on the dent, as a pressure, draws on x at dx/dN = −Γ √(x(1 − x)), with Γ the press's strength against the limit's rate H_c. The share reaches one after a finite growth, and the slope is n_s − 1 = −2/(factors of e left).
2. The reference size of the measured spectrum, 0.05 per Mpc, was one dent wide 62.8 factors of e before the light (the dent 3.5 Planck energies; the light at the limit's temperature, 5.5 × 10²⁷ eV, with 106.75 kinds of wave counted; its heat kept since).
3. At the end the amount returns from the top to v and its energy is built into light at one rebuild per rhythm (1/2π of the limit's rate). The light is not all made at once: half of it is made only once the Ocean has grown by about three more factors of e, and it starts cooler for that. Together these take about two factors of e off the count: 60.8, slope 0.967. Faster building of the light lowers it (0.966 at the limit's rate, 0.963 at three times it).
4. Against measurement: 0.5 to 1.0 standard deviations from the six readings of the spectrum with the Ocean's own light, neutrinos, matter and departures (`../spectrum`, 0.9685 to 0.9702 ± 0.0030); 0.5 from Planck 2018's 0.9649 ± 0.0042; change with size −5 × 10⁻⁴ per factor of e, 0.6 from Planck's −0.0045 ± 0.0067.
5. Holding the limit at the top fixes the settled amount: v² = 3/(2πG), 0.69 of the Planck energy.
6. The size, 2.1 × 10⁻⁹, needs the press's strength Γ ≈ 3 × 10⁻⁸ of the limit's rate. Not derived.

The math check (`checks/check_ocean_math.py`, "§5.3, the fast expansion") reruns this script against the paper's numbers.

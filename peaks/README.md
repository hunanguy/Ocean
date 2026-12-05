# peaks — the expansion rate today from the Ocean's own light, neutrinos, matter and departures

Backs Section 5.1, "The expansion rate today", and the acoustic-peaks item of Section 13.1 (v3.17).

## What is in the paper

`expansion_rate.py` computes the expansion rate today two ways, for each of the six shortfall fits in `../expansion/results.json` (three supernova samples, two thinning rules), and writes `results.json`. `checks/check_ocean_math.py` recomputes it live.

1. **The peaks' spacing.** θ* = r_s / D_M.
   - r_s: the distance sound travels in the light and the first matter before the light is set free.
   - D_M: the distance the light has travelled since, through the Ocean's own expansion history (`../expansion/model.py`).
   - Solved for the expansion rate that gives the measured 100θ* = 1.0411 (Planck 2018 VI).
   - Result: **66.4 to 67.4 km/s/Mpc**.
2. **DESI's distances.** DESI DR2 gives distances in units of the sound distance r_d.
   - With r_d = 1.0184 × r_s(z*) (the ratio of the two sound distances from full recombination physics, Planck 2018 VI Table 2), the Ocean's own sound distance turns DESI's scale into the expansion rate.
   - Result: **66.5 to 67.7**.

At those values the departures carry **5.22 to 5.25 times** the energy of ordinary matter (ω_d 0.117 to 0.118).

### Inputs (all measured; nothing fitted here)

| Input | Value | Source |
|---|---|---|
| Light | 2.7255 K, ω_γ = 2.4728 × 10⁻⁵ | FIRAS |
| Light with three kinds of neutrino | ω_r = 4.15 × 10⁻⁵ | |
| Ordinary matter | ω_b = 0.0224, from the light elements alone (η = 6.148 × 10⁻¹⁰) | Fields et al. 2020 |
| Gathered share and settled Ocean today | the six shortfall fits | `../expansion/results.json` |
| Departures | gathered minus ordinary matter | |
| Release redshift z* | hydrogen-recombination fit | Hu & Sugiyama 1996 |
| 100θ* | 1.0411 ± 0.0003 | Planck 2018 VI |
| DESI DR2 distances | | read through `../expansion/model.py` |

**Self-check:** with Planck's own h = 0.674 and Ω_m = 0.315 the script gives r_s(z*) = 144.4 Mpc, as Planck does.

The DESI route depends on the r_d/r_s ratio and not on a drag-epoch formula: the Eisenstein–Hu formula runs about 2.5% long against full recombination codes, and gave 63 to 64 when used (withdrawn).

Usage: `python3 expansion_rate.py` (needs numpy, scipy; under a second).

`departures_two_readings.py`: the amount of departures read by the expansion fits (profiled, with its own uncertainty) against the amount the peaks' heights want; needs the supernova data.

`spectrum/`: the full spectrum (the peaks' heights) with CAMB or CLASS; see its README.

`beginning/`: the new beat (Section 5.3): the fast expansion, its end, and the slope of the density differences, 0.967; see its README.

## working/ — not in the paper

Scripts behind the 3.17 working list on the acoustic-peaks item. They test candidates; none is a result the paper states.

| Script | What it computes |
|---|---|
| `content_from_distances.py` | Departures against ordinary matter from the shortfall fits and the light elements, at 70 and 73 (5.7 to 6.5). Superseded by the self-consistent value above. |
| `h0_67_numbers.py` | Every H₀-dependent number of §6 and §12.7, at 70–73 and at the Ocean's own value. |
| `first_build_shares.py` | At the first builds: the settled Ocean, the departures and matter against the light. |
| `departures_vs_light.py` | Departures in the measured amount against the light's energy, at epochs of the hot early beat. |
| `drive_budget.py`, `drive_with_light.py`, `early_flow_needed.py` | Whether the flow → dynamo → plexus chain, at today's drive rate, could make the departures before the light is set free: short by a factor of 10³ to 10⁹. |
| `nozzle_law.py`, `nozzle_n.py` | The dent as a nozzle: power ∝ flow^n. n ≈ 2.55 to 2.58 gives the measured amount, made almost all before matter–light equality. |
| `pressing_law.py` | Drive ∝ (what presses on the dent)^p. p ≈ 1.26 to 1.27. A target for the dent law, not derived. |
| `early_extra.py` | How much extra early energy would put the peaks' spacing at 70–73: 5 to 10% from z = 10,000. |
| `local_h0_bias.py` | Whether the shortfall makes the nearby reading high: +0.8 to +1.5%, too little for 73. |
| `eq39_departure.py` | Eq. 39 on a uniform expanding Ocean: a departure is energy C/a³ with no pressure. Needs sympy. |

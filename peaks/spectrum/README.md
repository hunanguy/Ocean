# peaks/spectrum — the background's full spectrum with the Ocean's own light, neutrinos, matter and departures

Computes the peaks' **heights**, which `../expansion_rate.py` (spacing only) cannot. This is the open part of the acoustic-peaks item (§13.2): the Ocean's own light, neutrinos, matter and departures, with departures at about 5.2 times the ordinary matter, against the measured temperature and polarization spectra.

Status: written 30 Nov 2026; first run with CAMB on Windows by Keith, 30 Nov 16:01. It runs with either standard spectrum code: **CAMB**, which installs on Windows with pip, or **CLASS** (Linux and Mac). The plumbing of both paths was tested with stand-ins; the CAMB path has since run (see the working list).

## Set up on Windows (once)

In PowerShell, at the root of the Ocean repository (where `peaks\` is):

```
py -m pip install numpy scipy matplotlib camb
git clone https://github.com/heatherprince/planck-lite-py peaks\spectrum\planck-lite-py
```

Without git: on https://github.com/heatherprince/planck-lite-py choose Code → Download ZIP, extract it into `peaks\spectrum\`, and rename the extracted folder to `planck-lite-py`. It must contain `planck_lite_py.py` and a `data` folder.

`planck-lite-py` carries Planck 2018's binned high-ℓ likelihood (plik_lite: TT, TE, EE at ℓ ≥ 30, with the covariance between bins).

On Linux or Mac, CLASS can be used instead: `pip install classy` (version 3.2 or later), then add `--code class`.

For the plot only, put the measured binned spectra beside `spectrum.py`. They are in the Planck Legacy Archive, mirrored at https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/:
- `COM_PowerSpect_CMB-TT-binned_R3.01.txt`
- `COM_PowerSpect_CMB-TE-binned_R3.02.txt`
- `COM_PowerSpect_CMB-EE-binned_R3.02.txt`

## Run

```
cd peaks\spectrum
py spectrum.py --quick      # one shortfall fit, a few minutes
py spectrum.py              # all six, about half an hour
py spectrum.py --quick --heights   # also: how much departure the peaks' heights alone want (about 10 more min)
```

It uses CAMB if installed, else CLASS; `--code camb` or `--code class` chooses. Output: `spectrum_results.json` and `spectrum.png`; send both, with what it printed.

## What it does

### Inputs (all measured)

| Input | Value | Source |
|---|---|---|
| Light | 2.7255 K | FIRAS |
| Three kinds of neutrino | massless, N_eff 3.044 | |
| Helium | Y_p 0.245 | Aver et al. 2021: 0.2453 ± 0.0034 |
| Ordinary matter | ω_b 0.0224, from the light elements alone | Fields et al. 2020 |
| Peaks' spacing | 100θ* = 1.0411 | Planck 2018 VI |
| Reionization | τ = 0.0506 ± 0.0086, from large-scale polarization alone, held at 0.0506 | Planck 2018 VI, lowE |

### Departures

Pressureless, not scattering light, falling freely, and following the same density differences as everything else:
- Eq. 39 of v3.16: a departure is energy C/a³ with no pressure; it falls freely.
- Conditions 3 and 4 on the working list: not dragged by light; adiabatic.

In both codes that is the cold-dark-matter slot (`omega_cdm` in CLASS, `omch2` in CAMB). The slot is used only as a numerical carrier for those properties; nothing of the standard account's dark matter is assumed.

Their amount is not set by hand: ω_d = Ω_g h² − ω_b, where Ω_g is the gathered share from each shortfall fit (`../../expansion/results.json`).

### Two steps per shortfall fit

**A. The Ocean's expansion rate today and its departures.**
- The code (CAMB or CLASS) supplies the release redshift z* and the sound distance r_s, from full recombination physics.
- The distance the light has travelled since, D_M, comes from the Ocean's own expansion history (`../../expansion/model.py`).
- The script solves for h such that 100 r_s/D_M = 1.0411.
- Expected: about 67, with departures about 5.2 × matter, as `../expansion_rate.py` finds with the simpler recombination formula.

**B. The spectrum.**
- The code runs with ω_b and ω_d from step A.
- Late on, the settled Ocean is at its default, a fixed energy per volume (w = −1), which is exactly the code's cosmological constant. That holds until the shortfall's onset (z 0.10–0.23).
- The shortfall changes only D_M. So the code's h is set to put its own 100θ* at 1.0411, and the peaks fall where the Ocean puts them. That h is a numerical device and is not reported.
- What this leaves out: the late-time ISW effect at ℓ < 30, the only place the shortfall would show in the spectrum. The likelihood used starts at ℓ = 30.

### Left free

The size and tilt of the density differences (A_s, n_s), because the Ocean does not yet derive them.
- A_s is fitted by a one-dimensional scan, since the spectrum scales with it apart from lensing's small share.
- n_s is fitted by a one-dimensional minimization.

### Pipeline check

The standard account's own best fit (Planck 2018 VI, TT,TE,EE+lowE+lensing: ω_b 0.02237, ω_c 0.1200) is run through the same code. Its χ² should come out comparable to the number of binned data points (several hundred); far larger means a fault in the code.
- If it does not, look at units first: planck-lite-py takes D_ℓ in μK² from ℓ = 0.
- This is a check of the code. It is not a target for the Ocean.

## What the result means

The Ocean's spectrum χ² is compared with the reference χ² on the same data and code.
- **Close (within a few):** the Ocean's own light, neutrinos, matter and departures give the measured heights as well as the standard account does, with its departures derived from its own expansion fits rather than fitted to the spectrum.
- **Markedly worse:** the heights rule against departures at 5.2 × matter made everywhere alike before the light's release. Where in ℓ the misfit lies says why: the first-to-second peak ratio follows ordinary matter, the third peak follows the departures.

With `--heights` the script also holds ordinary matter at the light elements' 0.0224 and the spacing at the measured value, steps the departures across a range (A_s and n_s refitted at each), and reads the amount the heights want, with its uncertainty, beside the amount the Ocean's expansion fits give. This is the heights' own reading in the Ocean's terms; nothing of the standard account's fit enters it.

`spectrum_results.json` also lists the first three TT peaks (position and height) and the ratios of the second and third peaks to the first, for the Ocean and for the reference.

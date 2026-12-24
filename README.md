# Ocean

**Scalar–Tensor Hydrodynamics: Gravity as the Response of a Vacuum Medium — A Modified Gravity Framework for Vacuum Viscosity and Cyclic Vacuum Cosmology**

A theoretical proposal built on one premise: there is no empty space. The vacuum is a single continuous medium, called here the Ocean, with no edges and no outside. What we call matter is the Ocean's own energy gathered and circulating in place; light is a ripple in the same medium; and gravity is proposed to be the medium's response to concentrated energy. The Ocean has one speed, at which every disturbance travels. It rebuilds every pattern continuously, and gravity is the uneven making of time by that rebuild, slower where there is more to rebuild. No speed is fixed: the measured speed of light is that local speed as read by rulers and clocks made of the same Ocean. Einstein's equations are kept as the correct description of that response, with the Ocean offered as the reason they hold.

From that premise the paper asks whether dark matter and dark energy are two substances or two behaviors of one medium. Standard cosmology accounts for roughly ninety-five percent of the contents of the observable universe with two quantities that fit the data without being derived from anything. This document asks whether both might have a common origin in the dynamics of the Ocean.

**This is a proposal, not an established theory.** The paper states its own falsification conditions explicitly and carries an itemized research program. What could end the framework outright is listed first among its open items.

---

## Contents

| File | Description |
|---|---|
| `Ocean_Scalar_Tensor_Hydrodynamics_v3_21.pdf` | The paper. 107 pages, including a non-technical preface, a glossary, Appendices A to D and a bibliography. Document digest `114b-5e28-5e0b`. |
| `Ocean_Appendix_A_Spinning_Black_Hole_v3_21.pdf` | Appendix A on its own: the rebuild of a spinning black hole (Sagittarius A*), 5 pages. Built from the same text as the paper's Appendix A, and carrying that part's token, `49ff3a`. |
| `Ocean_Scalar_Tensor_Hydrodynamics_v3_21.manifest.txt` | The reading manifest, written by the build: every part of the paper with its checksum token and the document digest. |
| `build_ocean_formalism.py` | Generates the LaTeX source of the paper and of the standalone Appendix A, and compiles both. The source of truth. |
| `.zenodo.json` | Deposit metadata consumed by the Zenodo–GitHub integration. |
| `CITATION.cff` | Citation metadata for GitHub's *Cite this repository* widget. |
| `checks/` | `check_ocean_math.py`, a consistency and accuracy check of the paper's mathematics, with three helper modules it imports (run it from inside `checks/`), and `report.md`, its report on this release. |
| `sparc/` | The eddy fitted to 153 real galaxies one by one (SPARC), with the data tables, the fits, the results the paper and the checks read, and the scripts that draw Figures 1 and 2. See `sparc/README.md`. |
| `milky-way/` | The eddy fitted to the real Milky Way's stars and gas, rotation curve and vertical motions, on the same footing as cold dark matter and a contribution parallel to the baryons' own turning; draws Figure 3. See `milky-way/README.md`. |
| `expansion/` | The settled Ocean's slow thinning fitted to DESI's second-release distances and three supernova samples. The supernova data are fetched with git, as its README says. See `expansion/README.md`. |
| `peaks/` | The expansion rate today from the Ocean's own light, neutrinos, matter and departures (the peaks' spacing and DESI's distances with the Ocean's sound distance), the microwave background's full spectrum with CAMB or CLASS (`peaks/spectrum/`), the amount of departures read from the measured distances and from the peaks' heights, and the new beat: the fast expansion, its end and the slope of the density differences (`peaks/beginning/`). See `peaks/README.md`. |
| `clusters/` | Where galaxies crowd: each galaxy's own eddy against the hot gas at Coma, A1367, A2199, A1795, A2029 and A2147, against the bending of light measured in Coma (which sets the lean at which an eddy hands back), and against the bending of light where two crowds have passed through each other (the Bullet Cluster, Abell 520), with the member lists used. See `clusters/README.md`. |
| `flows/` | The 2MRS and Cosmicflows-4 tables; `flows/laniakea/`, the Ocean's load map: Laniakea's watershed, where eddies hand back, and the tests for rivers. See `flows/laniakea/README.md`. |
| `lensing/` | The eddy's reach from the stacked lensing of isolated galaxies (Mistele et al. 2024). See `lensing/README.md`. |
| `plexus/` | The calculations behind the plexus's waves (Sections 12.7 and 12.9): which sea of waves looks the same to every traveler and at every place, where its stop at the dent's width leaves a traveler, and the waves' health. See `plexus/README.md`. |
| `gravity/` | The calculations behind the strength of gravity (Section 12.7) and the three families (Section 12.9, item 5): the paper's numbers from the build's own rules, outside and inside a mass; why the share is in proportion to the energy; what reads the dent's size. See `gravity/README.md`. |
| `electron/` | The calculations behind the electron and light (Section 12.11) and the rebuild of one electron (Appendix D): the electron's magnet from the plexus law's two laws, light off light, and the size of the electron's loan. See `electron/README.md`. |
| `validation-3.21.md` | The outside reading of 3.21 before release, and how each finding was handled. |
| `references/` | Verification notes, one per paper read: what each cited source supports, and where the paper's wording was corrected against it. Full texts are not stored. |

The `.tex` files are **generated**, not stored. They are produced by the build script and excluded by `.gitignore` to keep diffs meaningful. If you would rather ship the LaTeX source in the archive, remove the first non-comment line of `.gitignore` and commit it.

## Building

Requires Python 3.8+ and `pdflatex` on `PATH` (TeX Live or MiKTeX), with the `pgf` package (TikZ) for Figure 4. Figures 1 to 3 are read from `sparc/figures/` and `milky-way/figures/`, so build from the repository's root folder.

```bash
python3 build_ocean_formalism.py                 # writes the paper and the standalone Appendix A (.tex and .pdf)
python3 build_ocean_formalism.py --outdir build  # write elsewhere
python3 build_ocean_formalism.py --no-pdf        # emit the paper's .tex only
python3 build_ocean_formalism.py --keep-aux      # retain .aux/.log for debugging
```

The script runs `pdflatex` three times so that cross-references and page breaks settle. It then writes the standalone Appendix A from the same text as the paper's appendix, filling in its section and equation numbers from the compiled paper, and compiles it.

### Font dependency

The preamble uses `mathptmx` (Times) rather than `lmodern`, because `lmodern` is absent from some minimal TeX Live installations and its absence triggers a Type 3 bitmap fallback. A consequence is that `mathptmx` leaves `\hbar` undefined, so the preamble restores it explicitly:

```latex
\DeclareRobustCommand{\hbar}{{\mathchar'26\mkern-9mu h}}
```

On a full TeX Live installation you can substitute `newtxtext`/`newtxmath` and remove that line.

## Reading completeness

Every part of the paper carries a checksum token: the first six hex digits of the SHA-256 of its LaTeX source. Each page footer gives the page, the page count and the part with its token; each part ends with a line giving its token; and the last page is a reading manifest listing every part, its first page and its token, followed by a document digest and the words "End of document". The standalone Appendix A carries the token of the paper's Appendix A part in its footers, title block and closing line, since it is built from the same text. A reader, human or automated, has read the whole paper when it reaches that line, and a summary or review that cannot give the digest was made from an incomplete reading. The digest for 3.21 is `114b-5e28-5e0b`. It is also written to the PDF's subject metadata and to the `.manifest.txt` file.

## Checking the mathematics

```bash
cd checks
python3 check_ocean_math.py --build ../build_ocean_formalism.py --report report.md
```

Requires `numpy` and `scipy`. The script re-derives the paper's equations numerically (equations of motion from the action, the disturbance equation from the expanded Lagrangian, the strong-field geometry), recomputes its numerical statements from CODATA 2018 constants, re-runs the frame-dragging simulations, reads the results of the analyses (`sparc/results/`, `milky-way/best_fits.json`, `expansion/results.json`, `electron/light_off_light.json`, and in `peaks/` the stored spectrum and the two readings of the departures, which need CAMB and the supernova data) and recomputes the expansion rate today (`peaks/expansion_rate.py`) and the fast expansion and its slope (`peaks/beginning/fast_expansion.py`) live, and checks the paper's numbers against them, and checks references, citations and symbols for consistency. Each check is tied to a phrase of the paper's own LaTeX, so a change of wording or number that the check no longer matches makes it fail rather than pass silently. Outcomes are PASS, NOTE (agrees with a caveat, or cannot be decided from the text) and FAIL; the script exits with status 1 on any failure. For 3.21: 116 checks, 115 pass, 1 note, 0 fail.

## Running the analyses

Each folder has a README with its data, its method and its results, and each runs from inside its own folder. The commands below are one per line, so they work in PowerShell, the Windows command prompt and a Unix shell; on Windows, `python` or `py` may stand in for `python3`. They need `numpy`, `scipy` and, for the figures, `matplotlib`; fetching the data needs `git`.

### 1. Download the supernova data first

The SPARC tables (`sparc/data/`) and the Milky Way data (`milky-way/`) are in the repository. The three supernova samples the expansion fit uses are not: download them before running it, by following the steps in [`expansion/README.md`](expansion/README.md) (section "Data"). They go into `expansion/data/`, which git ignores, about 90 MB in all. Without them `expansion/fit.py` fits DESI's distances alone and writes `results_partial.json`, leaving `results.json` (the published results, which the math check reads) as it is.

### 2. Run them

From the repository's root folder:

```bash
cd sparc
python3 sparc_fit.py          # a few minutes; uses every processor core; rewrites results/profiles.npz
python3 sparc_report.py
python3 sparc_pushback.py
cd ..

cd milky-way
python3 mw_report.py          # reads the saved fits in seconds; refitting takes longer (see its README)
cd ..

cd expansion
python3 fit.py                # after step 1
cd ..

cd peaks
python3 expansion_rate.py     # under a second
python3 departures_two_readings.py   # after step 1; a few minutes
cd spectrum
python3 spectrum.py --quick   # needs CAMB (pip install camb) or CLASS, and planck-lite-py; see its README
cd ..
cd beginning
python3 fast_expansion.py     # a few seconds
cd ../..
```

Then rerun the math check (above) to confirm the paper's numbers against your results.

## Structure of the paper

1. **Preface** — non-technical, after a reader's note on how to confirm a complete reading. The premise (no empty space; an Ocean without edges or outside; one speed for every disturbance, and no fixed speed; gravity as the medium's response), the motivating problem, where the standard account's numbers come from, the General Relativity / quantum field theory disagreement over the vacuum, what a medium can do, black holes, the new beat, the revisions the framework has undergone, and what would end the framework as written.
2. **Conventions and glossary** — fixed meanings for the Ocean, its amount and phase, the settled Ocean, flow, travel, the carrying speed, light, the gas of light, the turn, the normal fluid, the first builds, the first flow, the fast expansion and the hot early beat, valve and resonator, matter, energy, the rebuild with building and reclaiming, the books, the joining field, the plexus, the dynamo, the Ocean's capacity and grip, the flow's energy, gravity, the load, the Ocean's rivers, the eddy and the pushback; then the Heartbeat, a beat and the observable universe. A key gives the status tags used in the body.
3. **§1–§4** — the field equation and its status as the effective description of the medium; tensor definitions, including the complex field Φ = ρe^{iθ} with the re-made state, the viscous stress (kept, but carrying nothing in the settled Ocean) and the refractive account of gravity; the equations of motion; the Ocean interpretation.
4. **§5** — the Heartbeat cosmology. Within the present beat: expansion as divergence rather than transport; the settled Ocean holding the expansion steady while what is gathered drives its flow, and thinning once that drive falls short, fitted directly to the measured distances (DESI's second release with Pantheon+, DES-SN5YR and DES-Dovekie) and about as good as DESI's own two-number formula with one number fewer and no crossing of w = −1; the microwave background as the light built when the fast expansion ends, set free once the expansion had cooled it to about 3000 K. The expansion rate today from the Ocean's own light, neutrinos, matter and departures, about 67 km/s/Mpc, from the distance sound traveled before the light was set free; with it the microwave background's spectrum puts the peaks where they are measured, in place and in height. Across beats: at a beat's end the reclaiming carries the Ocean; between beats it is first a gas of light and then a normal fluid, the same everywhere; the build makes the Ocean out of the normal fluid all at once. The new beat (§5.3): the first builds put the beat's energy into the plexus, and the builds that follow build more Ocean, its amount held at the top of its potential, through a fast expansion that ends by itself when the Ocean's capacity is fully drawn; it is not inflation. The slope of the density differences from which the peaks grow comes out at 0.967, with no number chosen for it; when the fast expansion ends, the energy held is built into light, the microwave background, with matter made beside it.
5. **§6** — galactic dynamics. A galaxy and its eddy are one region of the Ocean; the eddy acts through the load the build carries in it. At each distance the eddy answers to the galaxy's own turning there and is built only from the Ocean the galaxy's own loans leave free, with one limit for every galaxy (Eq. 15). Fitted to 153 SPARC galaxies one by one, it does nearly as well as the measured radial acceleration relation (Figures 1 and 2). Fitted to the real Milky Way's stars and gas, rotation curve and vertical motions, on the same data and in the same way as the test that ruled out superfluid dark matter, it does as well as the standard dark-matter account (Figure 3). The limit belongs to the loans and does not follow the expansion; the eddy's beginning (one of the Ocean's rivers), its edge and its center. The expansion rate used here is the Ocean's own (§5.1). Where galaxies crowd, each keeps its own eddy, which among neighbors carries the same load in less room. An eddy reaching to where its turning falls to its river's lean carries a fixed multiple of its galaxy's stars and gas (Eq. 17); the lean read from Coma's bending of light also meets the bending of light round isolated galaxies, the Milky Way's escape speed and the sum over all galaxies. What astronomers call a cluster of galaxies is neither a pattern the Ocean makes nor a pattern of its patterns: in Coma the bending of light follows the galaxies' own eddies, not one eddy round the whole crowd, and in the Bullet Cluster it follows the galaxies, not the hot gas.
6. **§7** — matter and its threshold. The partition is by kind of wave: a kind with a lowest energy can be held in place as matter, a kind without one cannot. The electron's 0.511 MeV is the lowest energy of its own kind of wave, set by the field the dynamo sustains.
7. **§8–§9** — limiting regimes; black holes (no accumulation, stripping as the no-hair theorem, Hawking radiation, recycling rather than draining) and a traveler falling in, also in the rebuild's terms; conservation conditions, nothing is destroyed, and where a wave's energy goes.
8. **§10** — relation to existing work: what is inherited and what is not, and the known deficiencies against current practice and measurement.
9. **§11** — one speed and the split, with Figure 4, how a pattern's one speed is shared between its travel and its own rhythm; the first-order law, which one speed and preservation fix uniquely; the current through time; the strong field and the point of no return; frame dragging; beyond first order, rulers that stretch by direction, so a spinning hole's outside is General Relativity's; travel below the one speed leaves no wake; the edge, the inside and the core, where the Ocean's grip stops a collapse and turns it.
10. **§12** — the rebuild and the law: building and reclaiming, time made in the build, the rebuild of the Earth, antimatter as the reclaiming, the beat's turn, what a build knows, the law and its rules, the phase in the build's terms, the strength of gravity from the build, the family the rebuild allows, the plexus law with its seven tests, and the electron and light (§12.11): the electron's magnet and light off light worked from that law and set beside their measurements.
11. **§13–§16** — §13, everything open in one list: what would kill it first (§13.1), then everything else (§13.2); §14, the research program; §15, the predictions, each with its test, what settles it and what would show it wrong; §16, a summary.
12. **Appendix A** — the rebuild of a spinning black hole: Sagittarius A* taken through the same steps as the Earth's rebuild, a table comparing the two regimes, and what the account settles and leaves open. Also issued as a standalone PDF.
13. **Appendix B** — the rebuild of the Milky Way's eddy, which carries the Earth and has the black hole at its center, with a table comparing the Earth, Sagittarius A* and the eddy.
14. **Appendix C** — the rebuild across a change of beat: the end of a beat, the bottom, the turn and the new beat, step by step (the normal fluid; the first builds, which put the beat's energy into the plexus; the first flow; the fast expansion and its end, when the light and the matter beside it are built), with what it settles and what it leaves open.
15. **Appendix D** — the rebuild of one electron, the smallest: an electron alone and at rest in an even magnetic field, step by step, with the light laid down and taken up in its rebuild, its loan, what it does near a neutron star, near the one speed and at a black hole's edge, and what the account settles and leaves open.

## Known open problems

Stated in the paper (§13), repeated here so that they are visible before reading.

**What would kill it** (§13.1). The Ocean must give every hard measurement science already has, and any one it misses ends it. The list holds what could end the framework outright and can be worked on now. Two items are on it; the first is the next to be worked:

- **The light elements.** The deuterium and helium the Ocean's own expansion leaves in the first minutes, computed from its own expansion history and set against their measured amounts.

- **The scale gap.** How much Ocean can be lent at a place, set by the flow's energy through the plexus, which sets the limit g† ≈ 1.2 × 10⁻¹⁰ m s⁻²; how the Ocean's law makes and holds an eddy, and what sets its size.

**What else is open** (§13.2): the acoustic peaks (with the Ocean's own expansion the spectrum puts the peaks where they are measured and the slope is derived; open are how much the departures carry, the size of the density differences through the press's strength, where the fast expansion starts, and writing the rule of the build into the law); how a record is read; why the plexus's own waves are not counted in the share; which waves the plexus carries; the amount of matter made beside the light when the fast expansion ends; why the flow's energy has the size it has, and how the drive from what is gathered falls short and deepens into a beat's end; the eddy's limit (how the tie-up compounds inward, why an eddy among neighbors carries the same load in less room, how a round eddy answers to the sphere's average, the core's load per area, the eddy's shape far out, the black-hole threshold); the eddy's beginning (what a river carries, how far bound matter bends it, where the swirl hands back, and so the lean of the river an eddy hands back to where galaxies crowd most densely; whether a star cluster has an eddy of its own; how long a small galaxy keeps its own eddy inside a larger one; what decides whether two large eddies that meet pass through each other, collide or merge); the eddy's reach in the bending of light (whether one lean read at a place serves wherever galaxies crowd, and why it has its value); where rivers run (Laniakea's basin as a candidate; how rivers form, where they run, and how much load their builds give where galaxies are few, as Abell 520 would need); what the eddy has not been tested on (ellipticals and dwarf spheroidals, the early disks galaxy by galaxy, the growth of the large-scale web); the plexus law's open items, among them the scale the neutrinos' masses need and the joining field's size far below the dent; the plexus's waves' health (it rests on gravity attracting, like charges repelling and like half-angle waves excluding each other; exclusion for patterns with no strong books, the other carriers' signs and the joining field's own ripple are not yet given); departures (what keeps their energy positive, and what they do where the settled Ocean's fall lines meet); energy's books across expansion, including what holds the amount at the top through the fast expansion; a black hole's capacity for state; the weakening of charge with distance against its measured strength; the Casimir force from the plexus's own waves; the settled Ocean's pressure (it holds w = −1 and can only rise above it as the supply runs down; a confirmed crossing of w = −1 would show the framework as written is wrong, and later DESI releases, with the microwave background and supernovae, settle it); the beat's constant; antimatter's charge; focusing states; the nearby expansion rate (nearby distances read it higher than the sound distance gives); inside a spinning hole; a black hole's core; the couplings in C; and the turn (whether it is free of instabilities, how the gas of light loosens, at what temperature it becomes the normal fluid, how evenly that forms). Under matter and its threshold: each kind's lowest energy; the scale hierarchy and its twin; the relation to the Standard Model; the size and spin of the localized excitation; the conserved sense shared across kinds.

**The predictions** (§15): no long-wavelength gravitational waves from the beat's first stages; neutrinoless double-beta decay must occur (if the neutrino masses are shown to be in the inverted ordering and the next generation of searches does not see it, the framework fails with the account of the families); no light sterile neutrino.

## Citing

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.23142440-blue)](https://doi.org/10.5281/zenodo.23142440)

Please cite the archived release rather than the repository.

- **All versions** — `10.5281/zenodo.23142440`. Resolves to the latest release. Use this when citing the work as an evolving artifact. Each version's own DOI is listed on the Zenodo record.

> Hays, K. (2026). *Scalar–Tensor Hydrodynamics: Gravity as the Response of a Vacuum Medium. A Modified Gravity Framework for Vacuum Viscosity and Cyclic Vacuum Cosmology* (Version 3.21) [Preprint]. Zenodo. <https://doi.org/10.5281/zenodo.23142440>

## License

Dual-licensed, because the repository holds both a document and a program.

- **The written work** — the paper, its generated LaTeX source, and the prose embedded in the build script — is licensed **CC BY 4.0**. See [`LICENSE`](LICENSE).
- **The code** — `build_ocean_formalism.py` as a program, and the scripts in `checks/`, `sparc/`, `milky-way/`, `expansion/`, `peaks/`, `clusters/`, `flows/`, `lensing/`, `plexus/`, `gravity/` and `electron/` — is licensed **MIT**. See [`LICENSE-CODE`](LICENSE-CODE).
- **Published data** included for the analyses remain their authors': the SPARC tables in `sparc/data/` (Lelli, McGaugh & Schombert 2016), the DESI DR2 distances in `expansion/model.py`, the Milky Way measurements in `milky-way/` (Eilers et al. 2019; Bovy & Rix 2013; Lisanti et al. 2023, Fig. A1), the member lists in `clusters/members/` (SDSS; Barrena et al. 2002; Girardi et al. 2008; members drawn from the CANUCS Bullet Cluster catalogue of Rihtaršič et al. 2026, CC BY 4.0), the 2MRS and Cosmicflows-4 tables in `flows/`, and Mistele et al. 2024's Table 1 in `lensing/`. Cite the sources if you use them.

© 2026 Keith Hays

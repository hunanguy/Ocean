# v3.19.1 validation report

**Read by:** an independent reviewer (Claude, Anthropic, model Fable 5.2) that had not seen the work being produced, run by the author once, on 10 December 2026, on the release candidate. The reviewer reported only. The changes below were made afterward from its report, with the author's decisions on the points that were his to make. The author chose not to run a second reading. The reviewer's findings are summarized here, with quoted passages in its own words.

**Method.** A complete reading of the PDF, as page images in order, checking every part's end line against the reading manifest. Numbers were recomputed in code (Python, NumPy, SciPy, SymPy) from the paper's own inputs and CODATA constants. The reviewer had the PDF only: not the build script, the check suite, the analyses or their data. It opened outside sources only for the citation spot-checks.

**Reading:** digest `5df9-bf12-9614` (101 pages, 23 parts), all 23 tokens seen.
**Released digest:** `ec5e-9566-f775` (102 pages, 23 parts), after the fixes below. The check suite gives 114 checks: 113 pass, 1 note, 0 fail.

This is the first independent reading of the changes made in 3.19, which was not released, and of those made in 3.19.1.

## Verdict (the reviewer)

"Version 3.19.1 is not ready to release as it stands: two findings must be fixed, both in §12.9 item 7." The rest "mostly holds": "The mathematics of 'Health' checks out: the frame law to first order has exactly two waves at the one speed, and their energy is positive exactly when masses attract; light's law behaves the same way against like charges." The kill list is the same four items in the same order in the preface, §13.1 and §14. Every number recomputed agrees except the grain's margin and a few rounding slips. Counts: 2 must fix, 19 should fix, 19 notes.

## Findings and how they were handled

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| A1, E1 (must fix) | §12.9 item 7 | The grain's cosmic-ray margin of "about 1.35" holds only with the dent at exactly 3.5 Planck energies, lies inside the dent's own order-one uncertainty, and for a grain that makes matter faster than light is contradicted by the bound the paper cites in §11.4; neither bound behind the grain is cited. | Fixed. Confirmed in full: at the dent's strength, a grain growing with the square of energy that made matter faster than light would make protons near 10²⁰ eV radiate light, about 5 × 10⁵ times the §11.4 bound. The grain now has a paragraph of its own, about the region near the dent where nothing reaches, kept apart from the stop (author's ruling). Whether its effect reaches down to the energies patterns carry is not derived; if it does, the faster sign at the dent's strength is excluded and the slower one passes, by about 6 × 10⁷ for light and about 1.4 for cosmic rays, within the dent's uncertainty. LHAASO 2024 and the Pierre Auger Collaboration 2022 cited. |
| A2 | §12.9 item 7 | The band near the stop lies on either side of it and is thin only for slow travelers. | Fixed; the hundred million is stated in the place's rest frame. |
| A3 | §12.9 item 7 | The step to the proportion rested on the wrong premise. | Fixed: one rule ties energy to frequency at every place, because the waves built at a place are the waves that arrive there. |
| A4 | §7.3, §9.1, §12.7 | The phase's carrying speed, L,X/K, against L,X vanishing in the settled Ocean. | Fixed: §7.3's table and §9.1's conditions are for a kind that carries a wave. |
| A5 | §14 | λ is fixed by the paper's own relations, 8π²/3 ≈ 26. | Fixed: stated, at one loop; what remains is the count's factors of order one. |
| A6 | §6, §11.8, §12.7 | Small numerical slips. | §11.8's "a thousandth" fixed. c₀H₀/2π not changed: 1.03 is right for the Ocean's own rate, 66.4 to 67.7. The others are rounding or correlated ranges. |
| B1 | §13.1, §13.2 | By §13.1's own rule, exclusion for the elementary builds and the carriers' sign could belong on the kill list. | Not changed as asked (author's ruling): both hold in what is measured, so what is open is deriving them; §13.2 now says that a plexus law that forced the opposite would end the framework. |
| B2 | §9.2, glossary | Positive energy stated without condition. | Fixed: on the conditions of §12.7 (Health), with departures' energy open. |
| B3 | Preface, §12.7, §14 | "None" against the joining field's unchecked ripple and the borrowed carriers' sign. | Fixed in all three. |
| B4 | §12.7, §12.9, §13.2 | Which patterns exclusion covers. | Fixed: given for a knot of the plexus's orientation, which other work reads as a proton or a neutron; for the builds themselves it is open. |
| B5 | Glossary, §3, §7.4, §11.1, §11.3, §12.7 | The Ocean's ripple and the plexus's waves mixed in places; where light sits in Equation (1). | The small parts fixed (§3, §11.1, §12.7 within a beat). Where light sits in Equation (1) is held for the next version. |
| B6 | §14, glossary | "The dynamo must make up … new Ocean"; "the field the dynamo sustains". | Fixed: the builds make the new Ocean with energy the dynamo supplies; the glossary says once that the dynamo's energy holds the joining field at its size. |
| B7 | Glossary, §12.7, §12.9 | Whether the dent's width is a grain. | Fixed (author's ruling): the Ocean's own part has no grain; the plexus's waves stop at the dent's width, the only grain there could be. |
| B9, B11 | §12.9, Appendix C | No pointer to the plexus folder; Appendix C "settles" what §5 marks as candidates. | Fixed. |
| B8, B10, B12 | §13.2, appendices | Repeats in §13.2; appendix details not in the body (all right); consistency checks that pass. | Notes; not changed. |
| C1 | §12.9 item 7 | The sea that drags nothing is a known result, unattributed. | Fixed (author's ruling): other work, which sees only the plexus's waves, knows it as the zero-point sea of stochastic electrodynamics, energy per wave ħ/2 times its frequency (Boyer 2019); the Ocean's own lack of drag is kept separate, since nothing in it is dissipated. §13.2 names the proportion as what other work calls ħ/2. |
| C2, C3 | §12.9 items 5, 6 | Skyrme's knot and Witten's result; Kobayashi and Maskawa. | Fixed: attributed, with Bär and Wiese 2001 (read) for Skyrme and Witten, and Kobayashi and Maskawa 1973. |
| C4, C6 | §12.7, §12.9, glossary | Spin and exclusion, and the carriers' sign, unmarked in Health; 246.22 GeV called measured. | Fixed: marked; 246.22 GeV is the standard model's value from the measured rate of the muon's decay. |
| C5, C7 | Various | Attributions present; fitted inputs marked. | Notes; the grain's bounds are now cited. |
| D1, D2 | §13.2, glossary | "Particle" unmarked; ghost, imaginary speed, half-angle wave, like excludes like and the stop undefined. | Fixed: marked; glossary entries Ghost, Imaginary speed, Half-angle wave, Exclusion, The stop. |
| D3–D5 | §12.7, §2.5 | Register; "Nothing pulls"; rules met. | Notes; "Nothing pulls" is a denial and stays. |
| E2 | §13.2 | 2.4 × 10¹⁴ GeV not in the cited review. | Fixed: computed here at one loop from the measured couplings. |
| E3, E4 | References | Spot checks; order of first citation. | Notes; five sources added, in order. |
| F1, F2 | §13, §2.2, §12.7 | §13's end line cut off from §13; "Section 11.1" for the cosmic-ray bounds. | F1 resolved by the new layout; F2 fixed (Section 11.4). |
| F3–F5 | §12.7, Appendix A, p. 5 | Small layout notes. | Notes; not changed. |

## Held for the next version

Where light, as a wave carried above the plexus's running, sits in Equation (1) (B5).

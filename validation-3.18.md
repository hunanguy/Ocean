# v3.18 validation report

**Read by:** an independent reviewer (Claude, Anthropic) that had not seen the work being produced, run by the author twice: on 6 December 2026 on the first candidate, and again the same evening on the version corrected from that reading. The reviewer reported only. The changes below were made afterward from its reports, with the author's decisions on the points that were his to make. The author then read the whole corrected paper himself. The reviewer's findings are summarized here, with quoted passages in its own words.

**Method (both readings).** A complete reading of the PDF, checking every part's end line and every page footer against the reading manifest. Numbers were recomputed in code from the paper's own inputs and physical constants. The reviewer had the PDF only: not the build script, the check suite, the analyses or their data. It opened outside sources only for the citation spot-checks.

**First reading:** digest `e2bb-4bbf-3808` (99 pages, 23 parts), all 23 tokens seen.
**Second reading:** digest `c1ce-41e4-3001` (100 pages, 23 parts), all 23 tokens seen.
**Released digest:** `fa83-0987-72d1` (100 pages, 23 parts), after the fixes below and the author's own read. The check suite gives 114 checks: 113 pass, 1 note, 0 fail.

## First reading

**Verdict (the reviewer).** The arithmetic is sound (96 values recomputed; three small disagreements); the three lists of what would kill the framework match; the clusters result is stated more firmly than the paper supports. Two findings were marked must fix.

**The author's own finding.** Before acting on the report the author noted that the new clusters text had "no math at all to support the cluster change". This became the largest change: Section 6's "Where galaxies crowd" now derives the result from Equation (15) as a new Equation (17), with Coma's numbers, tagged [Candidate].

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| A1 | §6 | "About 2 Mpc" should be about 3 Mpc. | Not changed: the comparison uses the source's points from 0.08 to 1.85 Mpc. |
| A2 (must fix) | §6 | No numbers for the Coma comparison. | Fixed by Equation (17) and Coma's numbers (above). |
| A3–A7 | §6, §11.8, §5.3 | Smaller numbers: a range end, the size of a small term, the slope's three readings, the Milky Way's bulge, a trend not stated. | A4, A5, A6 fixed; A3 not changed (1.03 is right for the Ocean's own rate, 66.4 to 67.7); A7 not changed (a fit statistic, which stays in the analyses). |
| B1 (must fix) | §13.1 | The clusters item left the kill list on a result resting on items listed as open. | Not changed as asked: the item was whether a crowd of galaxies is a pattern the Ocean makes, which the measurements test; what the eddies carry there is a question of the eddy's size, already on the kill list. A way for the account to fail is stated in §14 (second reading, B3). |
| B2, B3, B8 | §6, §13.2, Appendix B | Where the load sits in less room; Abell 520 missing from §13; Appendix B's wording. | Fixed. |
| B4 | Abstract, preface | They say more than §6 tested. | Fixed: they name Coma and the Bullet Cluster, and say the measurements of Abell 520 disagree. |
| B5 | §14 | What a confirmed concentration in Abell 520 would mean. | An open item on rivers added to §13.2 ("Where rivers run"), with Laniakea's basin as a candidate. |
| B6 | §6 | "Not already in an eddy" has no stated level; the Milky Way's satellites sit inside its eddy. | Fixed by the author's ruling: a river bends its builds only round bound matter in no eddy, such as stars held in orbit about one another in open space; a small galaxy inside a larger eddy keeps its own eddy for a time until tides tear it apart; wide pairs of stars within a galaxy's eddy have none of their own; whether a star cluster has one is open. |
| B7 | §6 | Whether the hot gas counts in a galaxy's eddy. | Fixed by the author's ruling, from the data: gas held in a galaxy counts in its eddy, as its stars do (refitting the 153 galaxies without it triples the misfit of the gas-rich half); the hot gas between crowded galaxies is load in its own right and sets no eddy's strength (counted in the eddies, it would give Coma 9 to 16 times its measured bending of light). |
| B9, B10 | Preface, §5.1, §6 | "Clusters" in the paper's own voice; the new dent bullet against its list's introduction. | Fixed; the dent bullet now states the dent's place at the center of the account. |
| D1–D3, D6 | Glossary, §6, §13.2, §14 | Undefined terms. | Glossary entries added: wide current, bound matter, handing back, where galaxies crowd. |
| E1 | References | Okabe et al.'s title shortened. | Fixed. |
| B11–B14, C2, C3, D5 | Various | Notes in text this version had not changed. | Fixed: the departures' amount listed once; builds the only things that build; rulers and clocks rather than "space stretched"; borrowed reasoning marked; the reference-basis note and §8.2's "living section" removed. |
| D4 | Epigraph | "Universe". | Not changed: the epigraph is the author's. Later readings are told to leave it. |

## Second reading

**Verdict (the reviewer).** "The arithmetic of the new text is sound. Equation (17) follows from Equation (15), the ratio r a/V_c² is right, and Coma's stated numbers recompute to within rounding." 66 of 68 recomputed claims agree outright; two ranges were slightly off at one end. The kill list matches across the preface, §13.1 and §14, and "no passage treats a cluster as a pattern or a kill item". Two findings were marked must fix.

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| E1 (must fix) | §6 | The isolated galaxies' lensing source "reports no end" to their flat curves; the paper read a bound as an end. | Confirmed by refitting the source's table: an end where the turning falls to 1.2 × 10⁻¹² m s⁻² fits barely better than none, and an end above about 2 × 10⁻¹² is excluded. §6 now reads the lean from Coma's measured bending of light (1.5 to 1.8 × 10⁻¹²) and checks it against the isolated galaxies as a bound. |
| A1 (must fix) | §6, Appendix B | One eddy, two ends: the Milky Way's edge at 100 to 230 kpc from the escape speed, against Equation (17)'s reach. | Confirmed; the cause was the paper's reading of the measurement. Its authors define the escape speed as the speed to reach a boundary about 400 to 500 kpc out, about halfway to Andromeda, not to escape to infinity. Read so, the model Milky Way gives 524 to 538 km/s against the measured 528, with Equation (17)'s reach. "The eddy's edge" and Appendix B are rewritten. |
| A2, A4 | §6, §11.8 | What the Coma comparison counts; small rounding. | Fixed: the stars, the hot gas and each eddy in its room, the part of the place nearer to its galaxy than to any other member; 660 km/s; below 10⁻²⁰. |
| A3 | §6 | Two cross-checks of the multiple g†/a not made. | (i) Made: summed over all galaxies, eddies carrying 70 to 80 times their stars and gas carry 5.1 to 6.1 times all ordinary matter (stars, remnants and cold gas in galaxies are 7.7 percent of it, Fukugita & Peebles 2004), against 5.3 for all departures; stated in §6. (ii) Not taken: the Local Group's timing mass is a construction of the standard account, not a measurement. |
| B1, B4 | §13.2 | The open list reports results and a candidate the body does not; near-duplicates. | Fixed. |
| B2 | Abstract | Coma's test misdescribed as eddies against hot gas. | Fixed: each result with its own contrast. |
| B3 | §14 | No stated way for the account of crowds to fail. | Fixed: it fails if no one lean lets the galaxies' own eddies give the measured bending of light across a place where they crowd, or if load is measured where there are no galaxies and no river's builds can give it. |
| B5–B9 | §6, §13.2, Appendix C, glossary, preface | The star-cluster question not in §6; beyond an eddy's edge; eddies that meet; between beats; the preface list's introduction. | Fixed. |
| C1–C3 | §6, §13.2 | Coma's member catalogue and the color-to-mass rule uncited; the isolated galaxies' and Laniakea's readings unmarked as their sources'. | Fixed: York et al. 2000 and Taylor et al. 2011 cited, with the spread between rules; the sources' readings marked. |
| D1, D2 | §6, glossary | "Room" undefined; "baryonic content". | Fixed. |
| B10, E2 note | Various | Notes in unchanged text; Okabe et al.'s cut-off radii for Coma's galaxies as a test. | Held for the next version. |

## The author's read

Three further fixes: the glossary's "Wide current" and §6's layers sentence no longer let a galaxy sit in a river with no eddy, which the rule for rivers forbids; Figure 1's caption reworded; and the glossary's "The normal fluid" now says it is not the normal part of a superfluid flowing beside it (the point the 3.17 reading had raised as C5).

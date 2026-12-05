# v3.17 validation report

**Read by:** an independent reviewer (Claude, Anthropic) that had not seen the work being produced, run by the author on 4 December 2026. The reviewer reported only. The changes below were made afterward from its report, with the author's decisions on the points that were his to make. Its findings are summarized here, with quoted passages in its own words.

**Method.** A complete reading of the 96-page PDF (23 parts), checking every part's end line and every page footer against the reading manifest. Every number the paper gives was recomputed in Python, independently, from CODATA constants and the paper's own stated inputs. Citation order, restricted words, footers and page breaks were checked by program on the PDF's text layer. The reviewer had the PDF only. It did not have the build script, the check suite or the analyses' data, so it recomputed instead of running them, and opened outside sources only for the citation spot-checks.

**Digest read:** `a349-bfec-ee2d` (96 pages, 23 parts). The reviewer saw all 23 part tokens, and each matches that build's manifest.

**Released digest:** `4aaf-abbd-4599` (97 pages, 23 parts), after the fixes below. No result changed. The check suite on the released text gives 112 checks: 111 pass, 1 note, 0 fail.

## Verdict (the reviewer)

The reviewer recomputed 81 rows of numbers: 68 agree outright, 3 agree at an expansion rate of 67 but not across the whole stated range, 8 agree in part or need an input the paper does not state, and 2 could not be reproduced. "The arithmetic of §5.3 holds wherever its inputs are stated." "Outside §5.3 the paper's numbers recompute cleanly, including the whole model Milky Way." All 120 citations resolve in order of first citation, and the layout is clean. Three findings were marked must fix, all in or about §5.3. The reviewer's verdict was that the version was not ready for release until those were fixed.

## Findings and how each was handled

The reviewer marked each finding must fix, should fix or note.

### Mathematics and numbers

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| A1 (must fix) | §5.3 | 62.8 and 60.8 are attached to the wrong events. | Confirmed. 62.8 factors of e are counted back to the light, and 60.8 back to the end of the fast expansion, which is what the slope uses. The labels are corrected; the numbers and the slope stand. |
| A2 (must fix) | Glossary, §5.2, §5.3 | If every volume at the top holds λv⁴/4 = εc, nothing is left undrawn and nothing expands. | Confirmed as wording. The part of the Ocean held at the top grows until the capacity is fully drawn, at the end. §5.3 and the glossary now say so. |
| A3 | §5.3, glossary, §2.2 | The top of the potential is where the amount is zero, where the phase and the flow have no value. | Confirmed. Held at the top, the amount is a small fraction of v, not zero, so the phase keeps its value and turns; §5.3 now says so. The builds build more Ocean, its amount held at the top. |
| A4 | §5.3 | 5.5 × 10²⁷ eV and 62.8 rest on inputs not stated: the kinds of wave sharing the heat (the reviewer needed 106.75), the size convention and the heat-kept rule. | Partly. The kinds are the Ocean's own (§12.8), and §5.3 now points there. The size convention and the heat-kept rule stay in the peaks folder. |
| A5 | §5.3 | The relation between the strength and the expansion rate, on which the slope rests, is not given. | Confirmed. §5.3 now states it, tagged [Candidate]: a place's clock is set behind by one turn of the light's rhythm, and the strength is about 2400 (H/H_c)². Why one turn is listed as open. |
| A6 | §5.3 | Γ of about 3 × 10⁻⁸ cannot be reproduced; it needs a coefficient of about 2,500 that is not given. | Confirmed by the same relation (about 2,400). |
| A7 | §5.3 | The slope 0.963 at three times the limit's rate rests on an integration not shown, and the reviewer's own toy moved the other way. | The comparison is removed. |
| A8 | Glossary | "Held near its capacity, the Ocean grows fast" reads as if nearness makes it fast. | Not changed; the growth is fast in absolute terms. |
| A9 | §5.3 | "About sixty-five factors of e" for the largest size; 66 to 67 by the paper's inputs. | Fixed: about sixty-seven. |
| A10 | §6, §12.7 | Three ranges match an expansion rate of 67, not the whole 66 to 68. | Not changed; §6 states that it takes the rate as about 67. |
| A11 | Glossary | The capacity c₀⁴/2G is an energy per length, not a rate. | Held for the next version; the wording appears in several sections. |

### Internal consistency

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| B1 | Glossary, §5.2 | The density differences placed where "the Ocean was built a little earlier or later". | Not changed; the light and the matter at a place whose fast expansion ends later are built later. |
| B2 | §5.3 | "Each size's difference is laid down" names no agent. | Fixed: laid down by the build. |
| B3 | §2.5, §14, Appendix A | Space and pairs stretched in the paper's own voice. | Appendix A's "pair-stretching" is now "the pairs at the point of no return". §2.5 and §14 speak of what the geometry must do, and are kept. |
| B4 | §5.3 | Whether the beat's energy counts in the share while in the plexus, and what supplies the amount held at the top through the fast expansion. | Listed as open in §13.2 (energy's books across expansion). |
| B5 | Abstract, §5.3, Appendix C | Candidates stated as settled. | Not changed beyond A5: the slope's dependence on the candidate rule and press is now visible in §5.3. |
| B6 | §12.7 and others | "Nothing feels drag" is unconditional in the body and open in §13.1. | Not changed; the condition is stated in §11.8 and §13.1. |
| B7 | §7.6, §13.2 | Point-like response asserted and also open. | Not changed; two different claims (whole-unit exchange at a point, and structure below 10⁻¹⁸ m). |
| B8 | §8.1 | "Hawking radiation returns the rest", against §11.9's flow-through return. | Fixed: the rest returns over immense times, by a route still open. |
| B9 | Preface | The second revision's reading of matter by size, in the present voice. | Fixed: the bullet gives the partition by kind of wave. |
| B10 | §13 | Items open elsewhere and missing from §13. | Fixed: a black hole's capacity for state, the light elements, the beat's constant, antimatter's charge and focusing states added to §13.2, and the one-turn shift added to the peaks item. |
| B11 | §15 | Two definite outcomes not listed as predictions. | Not changed; neither is distinct from the standard account's expectation. |
| B12 | Appendix B | A cited fact about the Milky Way's bulge not in the body. | Removed. |
| B14 | Preface | "The rest has not" omits the peaks. | Fixed: the peaks added. |
| B13, B15–B20 | Various | Notes on wording, order and appendix details. | Not changed; none contradicts the body. The dynamo through the fast expansion (B16) and what "held" excludes (B17) are held for the next version. |
| B21 | §5.3 | "The six expansion fits" not named. | Fixed: three supernova samples, each with two readings of the settled Ocean's thinning. |

### Borrowed reasoning and borrowed numbers

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| C1 (must fix) | §5.3, preface | §5.3 never says the fast expansion is not inflation. | Fixed: §5.3 says it is not inflation and how it differs, and the preface's "The new beat" says so too. Not adopted: noting that the slope formula has the same form as inflation models'. |
| C2 | §5.3 | Standard-cosmology steps unmarked; the second-order trace has no source. | Partly. Keeping the heat and the reference size need no marking. A source for the second-order trace is held for the next version. |
| C3 | §5.3, §5.1 | The strength 2.1 × 10⁻⁹ is the standard account's fit, called measured. | Fixed: the strength is the spectrum's own reading with the Ocean's expansion (2.07 × 10⁻⁹), stated in §5.1. |
| C4 | §12.9 | Particle-physics results unattributed; three bounds uncited. | Held for the next version, with the sources to be read first. |
| C5 | Glossary | "The normal fluid" is the two-fluid model's term. | Not changed; the glossary says what "normal" means here. |

### The paper's own rules

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| D1 | Preface | "Still" outside the revision account. | Fixed. |
| D2 | References | "Reference basis" refers to an earlier version. | Held for the next version. |
| D3 | §5.3, §6, §13 | "The limit" in two senses; missing glossary entries. | Held for the next version. |
| D4, D7 | Epigraph, subtitle | "Universe" in the epigraph; the subtitle names vacuum viscosity. | Not changed: the epigraph is the author's, and the subtitle is fixed by the archive record. |
| D5, D6, D8 | Appendix A, symbols, §5.3 | Other frameworks' names, symbols with two uses, unnumbered equations. | Held for the next version. |

The reviewer reported every other restricted-word rule as holding everywhere it searched.

### Citations and layout

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| E1 | [61] | The title may not be the page's. | Confirmed correct: it is the write-up's title. |
| E2 | [12] | 6.148 ± 0.191 not confirmed. | Confirmed against the source. |
| E3 | [21] | Cited for more than it shows. | Fixed: "as in [21]". |
| E4 | [1], [10], [11], [91] | Journal references missing. | Fixed, each checked against the source. |
| F1–F5 | Layout | Cosmetic notes; every named layout check passes. | Not changed. |

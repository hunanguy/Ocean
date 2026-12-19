# v3.20 validation report

Two outside readings were made before release, both on 19 December 2026. The first was of the draft, and its findings were worked into the paper. The second was of the finished paper, the one released here, to see whether it is read correctly from its own pages; nothing in the paper was changed after it.

# First reading: the draft

**Read by:** an outside reviewer (Claude, Anthropic, model Fable) that did not write the version, on 19 December 2026, on the draft as it stood that morning. The reviewer reported only. The changes below were made afterward, with the author's decision on each. The findings are summarized here, with quoted passages in the reviewer's own words.

**How independent it was.** The reviewer read the draft twice. Its first pass "used no notes, earlier versions or past chats". Before the second pass, at the author's request, it read "excerpts of earlier reviews of other drafts and a short saved note about the project", and one finding (F2) "was corrected partly because of them". The report summarized here is from that second pass, so it is not a fully independent reading. The changes made after it have been checked by the build and the math check, and were in the paper the second reading had.

**Method.** A complete reading of the PDF, checking the digest and every part's token. Numbers were recomputed from the page. The reviewer had the PDF only: not the build script, the check suite, the analyses or their data. It opened five of the sources, in their arXiv versions.

**Reading:** digest `70b4-de84-ef4e` (102 pages, 23 parts), all 23 tokens seen.
**Released digest:** `a23a-0735-a7a0` (102 pages, 23 parts), after the changes below. The check suite gives 113 checks: 112 pass, 1 note, 0 fail.

## Verdict (the reviewer)

"The arithmetic is very good: nearly every number that can be recomputed from the page agrees." Equation (41) as worded "fails inside spread-out energy", because two readings of "share" were in use (F1); one sentence still had the dent setting G (F3); and the Pierre Auger limit was cited for the sign its source did not test (F5). Three must fix, fourteen should fix, ten notes; two findings (F7, F25) the reviewer withdrew.

## Findings and how they were handled

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| F1 (must fix) | §12.7, §6, Appendix B | Read as worded, with all the energy within a distance put at that distance, Equation (41) leans the wrong way inside a mass. | Fixed, in the words; the numbers had always been worked the right way. Each part of the energy counts at its own distance and, to first order, the shares add. The reviewer thought this could not carry the even-ball argument; it does, since what lies all round farther out adds the same share everywhere within and leans nowhere. The math check now tests Equation (41) inside a mass. §12.7 also says that a share away from the energy is read from the record that has spread there, and §13.2 that how a record is read is open. |
| F2 | §5.3, §11.9 | The end of the fast expansion and its slope seem to be counted on two clocks. | Not changed. The finding applies the clock of a whole mass at a distance to the share of a dent-wide region, which slows no clock (§11.9). §11.9 now tells the two shares apart in so many words. What lets the amount go at the end belongs to the rule of the build, open in §13.2. |
| F3 (must fix) | §5.1 | One sentence still had the dent setting G. | Fixed. |
| F4 | §9.3, §12.7 | "The Ocean's own energy does not gravitate" beside the flow's energy being counted. | Not changed. To gravitate is to lean, and an even Ocean leans nowhere. |
| F5 (must fix) | §12.9 item 7 | The cosmic-ray limit was cited for matter slower than light; its source tested only faster. | Confirmed, and the passage is gone. Looking for where it came from showed that nothing in the Ocean gives a grain: the stop at the dent's width changes no speed, and a speed that changed with energy would read differently ahead than behind, at every energy. The paper now says the Ocean has no grain. The Auger paper is no longer cited. |
| F6 | §12.7 | Why the plexus's running is not counted in the share needs a reason of its own. | Stated as open in §13.2. New glossary entry, The plexus's own waves, also called the plexus's running. |
| F8 | §12.9 item 5, abstract | A heavy fourth neutrino is a way out of "exactly three families". | Fixed. Measurements of the Higgs particle close it: with one joining field, a fourth family of the ordinary kind is excluded at 5.3 standard deviations (Eberhardt et al. 2012, added). |
| F9 | Glossary, §12.1, §12.7 | Three answers to what supplies a build. | Not changed; as the reviewer says, §12.1 joins them. |
| F10, F14 | §11.9, abstract | Wordings that could mix the dent's share with the horizon's. | §11.9 now tells them apart; the abstract not changed. |
| F11 | §5.3 | The density differences may run the other way. | Not changed. The finding puts the difference into the share's equation, and §5.3 says the difference is not built into the load. Its sign enters no result. |
| F12 | §5.3, §13.2 | Where the energy that keeps the amount up is held during the fast expansion. | Not changed. The finding takes the energy waiting in the plexus to count in the share, which the paper does not say; its form there is open in §13.2. |
| F13 | §12.7 | The even-ball argument leaves premises unsaid. | Partly: that the energy farther out leans nowhere is now said. |
| F15, F18 | §6, §12.7 | What can be lent against what is on loan; where the Earth's loan sits. | Not changed. They belong with the scale gap, which is on the list of what would end the framework. |
| F16 | Glossary, §5.1, §5.3 | Which energy becomes light is named in slightly different words. | Note; not changed. |
| F17 | Glossary | Share, loan, the dent and lean have no entries of their own. | Not changed, apart from the new entry under F6. |
| F19 | §13.1, §13.2 | The waves' health could belong on the list of what would end the framework. | Not changed; the author ruled on this for 3.19.1. |
| F20, F21, F26, F27, F29 | Various | Notes on wording and rounding. | Not changed. |
| F22 | §5.3 | The rate at which the amount returns to v. | Not changed. The paper gives the rate, and its script gives the 60.8. |
| F23 | §6 | "70 to 80 times" does not match the 5.1 to 6.1 beside it. | Fixed: 67 to 80. |
| F24 | §10.2 | Sakharov's method is listed as inherited and no longer used. | Fixed: taken out, with its reference. |
| F28 | §9.3 | How the books are kept when load becomes the plexus's running. | Open; not changed. |

## The author's own change after the reading

**What a black hole takes in.** What flows through a black hole's core is the state. Its energy and its state leave at its edge, as Hawking radiation. The random walk by which the paper had the flow itself return is gone, with the two times that came from it (§8.2, §11.9, §11.10, §14, Appendices A and C). Nothing else used those times.

No measured outcome of the paper moved with any of these changes.

# Second reading: the finished paper

**Read by:** an outside reviewer (Claude, Anthropic, model Fable), in a new chat, on 19 December 2026. The reviewer reported only.

**How independent it was.** It had none of the earlier reports, notes or chats. It reports that one line of a memory index reached it, naming the paper at version 3.16 and the author's "stated purpose and stance", and that it did not open the file.

**Method.** The reviewer first answered sixteen questions on what the paper says, quoting the page for each and naming anything it brought in from other physics. Only then did it look for faults. It was given no explanation of the paper's terms. It read all 102 pages as extracted text and looked at eight of them as page images, recomputed the numbers, and opened the six sources cited in §12.9, items 5 and 7, most of them as automatic summaries and one as an abstract only.

**Reading:** digest `a23a-0735-a7a0` (102 pages, 23 parts), all 23 tokens copied correctly. This is the released digest.

**Verdict (the reviewer).** "The paper can be read correctly from its own pages". Every number it recomputed agrees with the paper. It names four it could not rebuild from the page: the two factors of e taken off the count and the second-order trace in §5.3, the hundredfold for departures that thinned (§5.3), and the 2.9 GM/c₀² of §11.6. Its sixteen answers were checked against the paper, and all sixteen are right.

## Findings

Four, all about the paper's words. The author chose to change nothing in the paper for them before release.

| Finding | Where | What the reviewer found | Assessment |
|---|---|---|---|
| 1 (must fix) | §13.1, §15, §16, preface | §13.1 says that anything found that could end the framework joins its list. §15 says the framework would fail if its prediction of neutrinoless double-beta decay fails, and §13.2 that a plexus law forcing the opposite of the waves' health would end it. Neither is on the list. | Right about the words. The list holds what is open and can be worked on now; what waits on others' experiments is a prediction, and §15 says which would end the framework. §13.1 does not state that rule. The item in §13.2 was ruled on for 3.19.1. |
| 2 (must fix) | §8.1, preface | "Most of the return happens outside the horizon and early" does not follow from the paper's own figures. | Right. Those figures give about 6 to 43 percent returned early. Nothing else in the paper uses the sentence. |
| 3 (should fix) | §13, §10.5 | §13 says it gathers everything the framework leaves open. The general derivation of Equation (1), writing out the one-speed law, the rule of the grip and the Ocean's flatness are left open elsewhere. | Right by the letter. §13's next sentences send the reader to §14, which has the first two and flatness; the grip's rule is in Appendix A. |
| 4 (must fix by the letter, small) | §12.9 item 5 | "The field's particle" is not marked as other work's term, as the Conventions ask. | Right by the letter. |

**Where the text nearly misled the reviewer.** It listed fifteen places where it first read the paper one way and then corrected itself from the paper. In one it needed help from outside: §2.2 has the phase turning faster "wherever clocks run slow" and calls that turning the place's clock, and which clock is meant is explained only in §8.1 and §11.9.

**Open.** Findings 1 to 4 and the sentence in §2.2.

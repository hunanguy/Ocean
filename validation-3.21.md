# v3.21 validation report

One outside reading was made before release, on 24 December 2026, of the finished paper. Its findings were then worked into the paper. The paper as released was not read again from outside; the changes made after the reading are listed below, and were checked by the build, by the math check, and by a comparison of the two texts.

**Read by:** an outside reviewer (Claude, Anthropic, model Fable) that did not write the version, in a chat of its own. The reviewer reported only. The changes were made afterward, with the author's decision on each. The findings are summarized here, with quoted passages in the reviewer's own words.

**How independent it was.** It had none of the earlier reports, notes or chats. It reports that one line of a memory index reached it, naming the paper at version 3.16 and saying that a note records the author's purpose and stance, and that it did not open the note.

**Method.** The reviewer read the PDF from page 1 to "End of document", then answered sixteen questions on what the paper says, quoting the page for each and naming anything it brought in from other physics. Only then did it look for faults. It recomputed the numbers of Section 12.11 and Appendix D and many others, and then recomputed 122 quantities a second time as a check on itself; the two passes agree to within one percent. It opened the eight sources cited for the electron and light, as abstracts, quoted excerpts or automatic summaries, not as full texts.

**Reading:** digest `6aff-3b6a-38f2` (107 pages, 24 parts), all 24 tokens copied correctly.
**Released digest:** `114b-5e28-5e0b` (107 pages, 24 parts), after the changes below. The check suite gives 116 checks, 115 pass, 1 note, 0 fail.

## Verdict (the reviewer)

"The paper can be read correctly from its own pages". Its sixteen answers were checked against the paper, and all sixteen are right. Every number it recomputed agrees with the paper, some only in order of size, and one could not be confirmed (the effect of the waves' stop on the magnet, below). All eight sources support their sentences.

## Findings and how they were handled

| Finding | Where | What the reviewer found | Handled |
|---|---|---|---|
| 1 (must fix) | Preface, Appendix D | Both credit the whole calculated magnet to the electron and light. Section 12.11 adds a part from the strong and weak carriers that is 13 times the measurement's error. | Fixed in both places. |
| 2 (should fix) | §12.11, Appendix D | The sum contains pairs of the muon's and tau's kinds, and the text names only the electron's. | Fixed. Their part, 2.75 × 10⁻¹², 21 times the measurement's error, is now given, with where it comes from. The math check tests it. |
| 3 (should fix) | §12.11 | "How much light is already laid down is not on that list" does not follow: Section 12.6 lists "the waves present" and the loan. The conclusion, that the step is the same every time, stands because there is one kind of build. | Fixed. The paper now gives that reason, in Section 12.11 and in the preface. No number depends on it. |
| 4 (should fix) | §13.1 | The rule that opens the list does not sort the open items as the paper sorts them: the health of the plexus's waves and the settled Ocean's pressure are kept in Section 13.2, and the paper does not say why the light elements are not on the list. | Fixed. The rule now says that what is otherwise solved and only remains to be derived is in Section 13.2, and that what waits on others' measurements is there or among the predictions. The light elements are now at the head of the list. |
| 5 (should fix, minor) | §12.11 | "A dent ten times smaller" could mean its width or its cost, which move the loan opposite ways. | Fixed: it is the cost. |

## Changed from the reviewer's tables and notes

- **The waves' stop and the magnet (§12.11).** The paper gave "less than 10⁻⁴⁹"; the reviewer found 1 to 3 × 10⁻⁴⁹, by how the waves are stopped. Worked again, it is 3 × 10⁻⁵⁰ for one way of stopping them and 1.1 × 10⁻⁴⁹ for another. The paper now says less than 10⁻⁴⁸.
- **The electron's own share (Appendix D, step 7).** "About 10⁻⁴⁵" is now "about 3.5 × 10⁻⁴⁵".
- **The loan of an electron at rest (Appendix D, step 6).** It was returned "as the electron moves on"; now it is simply returned.
- **The plexus's own waves (§12.11).** The paper did not say why they add nothing further to the magnet. It now says that they are the state the one build makes at the place, and are counted once.

No calculated result of the paper moved with any of these changes.

## What the reviewer could not check

It had the PDF only: not the build script, the check suite, the analyses or their data. It confirmed that light laid down once, light opening into a pair and light laid down twice give the published values, but could not see that they were worked from the framework's laws; that work is in `electron/`. It did not recompute the two light-off-light results, 79 and 95 nanobarns, which are also there. It could not open the correction published to ATLAS 2021 (JHEP 11 (2021) 050); looked up afterward, it concerns one figure's label and does not affect the results.

## Open

Two notes of the reviewer's on where the text nearly misled it are left as they are: "share" is used for a whole mass's share and for a dent-wide region's, which Section 11.9 tells apart; and "the limit" means the capacity's in Section 5.3 and the eddy's in Section 6.

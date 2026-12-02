# OpenAI 2026 — finite-time blowup for the forced 3D Navier–Stokes equations — verification note

**Citation.** OpenAI, "Finite time blowup for Navier–Stokes" (proof write-up, author line "OpenAI"), released with the announcement "On the Navier–Stokes Millennium Prize Problem", 8 September 2026, https://openai.com/index/navier-stokes-solution/ ; PDF at cdn.openai.com/pdf/32d9f210-8b73-45e0-91bc-82a30aef8a9a/navier-stokes.pdf ; Lean formalization github.com/openai/NavierStokesAndEuler. No arXiv number or journal. Read 1 December 2026: the announcement page and the first fifth of the PDF (title, author line, Theorem 1.1).

**Cited in 3.17.** §9.1: "a finite-time blowup construction for the forced three-dimensional Navier–Stokes equations was announced in September 2026 \cite{openai2026ns}, with a proof checked in Lean, and, while it remains subject to independent verification …"; and later in §9.1, "the blowup construction cited above, which awaits independent verification". The preface's third revision refers to the same announcement without citing it.

**What it says that we use.** Theorem 1.1: for every viscosity ν > 0, the 3D incompressible Navier–Stokes equations on R³ have a solution starting from zero velocity, driven by a smooth force compactly supported in space and time, smooth on [0, 1), with bounded L² norm (finite energy) and L∞ norm unbounded as t → 1. A torus version is given (Corollary 10.6). The announcement says it settles statements C and D of the Clay formulation and that the Lean formalization was done internally. Neither the page nor the PDF's read part mentions outside peer review.

**Context.** Reported the same day (secondary sources only): Buckmaster and Alpöge posted Lean-verified blowup proofs for three closely related equations; a credit dispute followed. Not cited.

**Mismatches.** 3.16/3.17-rc said "constructions … were announced" with no citation; corrected to the one construction cited.

**Status.** Verified 1 December 2026 (announcement page; PDF's title page and main theorem).

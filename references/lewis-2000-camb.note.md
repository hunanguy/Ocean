# Lewis, Challinor and Lasenby 2000 (CAMB) — verification note

**Citation.** A. Lewis, A. Challinor and A. Lasenby, "Efficient Computation of Cosmic Microwave Background Anisotropies in Closed Friedmann–Robertson–Walker Models", Astrophys. J. 538, 473–476 (2000). DOI 10.1086/309179. arXiv:astro-ph/9911177 (v1 10 Nov 1999, v2 1 Jun 2000). Read 30 November 2026: the arXiv abstract page, the arXiv preprint, and the ADS and INSPIRE records. The journal reference (ApJ 538, 473–476, August 2000; bibcode 2000ApJ...538..473L) is confirmed by the arXiv page, ADS and INSPIRE. The arXiv title is "Efficient Computation of CMB anisotropies in closed FRW models"; the bibitem uses the published title.

**Cited in 3.17.** §5.1, Within the present beat (paragraph "The expansion rate today"): "Computed in full with the same content \cite{lewis2000}, the background's spectrum puts the peaks' heights where they are measured …"

**What it says that we use.** The paper describes a numerical code for the temperature and polarization anisotropies of the microwave background in open, flat and closed expanding models, built on the line-of-sight method. This code is CAMB, the standard public Boltzmann code; the paper is its standard citation. The INSPIRE record carries the authors' comment pointing to the F90 source code.

**Use.** The citation credits the tool, not a result. The peaks' heights in 3.17 come from Keith's CAMB runs of peaks/spectrum/spectrum.py (six fits, χ² 585.6 to 588.5 against 582.2 for the reference; peaks at ℓ 221, 536, 813; heights read 5.36 ± 0.05 times ordinary matter). Those numbers are ours and are recorded in peaks/spectrum/spectrum_results.json. Nothing in this paper is claimed beyond what the code does.

**Mismatches.** None.

**Status.** Verified 30 November 2026.

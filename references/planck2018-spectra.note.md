# Planck 2018 V (power spectra and likelihoods) — verification note

**Citation.** Planck Collaboration (N. Aghanim et al.), "Planck 2018 results. V. CMB power spectra and likelihoods", Astron. Astrophys. 641, A5 (2020), 92 pages, published online 11 September 2020. DOI 10.1051/0004-6361/201936386. arXiv:1907.12875. Open access. Read 30 November 2026: the arXiv abstract, the first part of the arXiv PDF (sections 1–3), and the A&A article page, which confirms volume 641, article A5.

**Cited in 3.17.** §5.1, Within the present beat (paragraph "The expansion rate today"): "… the background's spectrum puts the peaks' heights where they are measured \cite{planck2018spectra} when the departures carry $5.36 \pm 0.05$ times …"

**What it says that we use.**

1. It is the source of the legacy Planck 2018 power spectra and likelihoods: temperature and polarization at high multipoles (TT, TE, EE), built from cross-frequency spectra with smooth foreground and nuisance templates and a Gaussian likelihood. These are the measured heights the paper's sentence refers to.
2. Plik_lite, the compressed high-multipole likelihood our spectrum.py uses (through planck-lite-py), is one of the two alternative high-ℓ likelihoods presented beside the baseline Plik (§3, with its own subsection, 3.5.2). The part read does not reach that subsection's text, so the details of the compression are not taken from this paper.
3. The low-multipole 100×143 GHz EE cross-spectrum constrains the reionization optical depth τ to better than 15 percent. Our runs fix τ = 0.0506, the low-ℓ EE value.

**Use.** Sole support for "where they are measured" in the heights sentence. The heights reading itself (5.36 ± 0.05; distances 5.22 to 5.25; 1.3 to 1.6 standard deviations apart) is ours, from Keith's runs, recorded in peaks/spectrum/spectrum_results.json.

**Mismatches.** None. The §3.5.2 description of Plik_lite is still to read in full; nothing in the paper's text depends on it.

**Status.** Verified 30 November 2026, with the Plik_lite subsection marked to read.

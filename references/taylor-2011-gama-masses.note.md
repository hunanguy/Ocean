# Taylor et al. 2011, GAMA stellar mass estimates — verification note

**Citation.** E. N. Taylor, A. M. Hopkins et al. (35 authors), "Galaxy And Mass Assembly (GAMA): stellar mass estimates", Mon. Not. R. Astron. Soc. 418, 1587 (2011); arXiv:1108.0635; DOI 10.1111/j.1365-2966.2011.19536.x. Read 6 December 2026 via alphaXiv full text: abstract, §5.3 (the empirical colour relation), the IMF statement.

**What is used.** Equation (7): log M*/L_i = −0.68 + 0.70 (g − i); Equation (8): log M*/M☉ = −0.68 + 0.70 (g − i) − 0.4 M_i, with M_i the rest-frame absolute i magnitude (AB; the Sun's M_i = 4.58). Stated accuracy about 0.10 dex (1σ), "modulo uncertainties in the stellar population models used to derive these values". A Chabrier (2003) initial mass function.

**Use in the paper (v3.18, §6, "Where galaxies crowd").** The stars' masses of Coma's 808 SDSS members (`clusters/cluster_budget.py`: logT = 1.15 + 0.70 (g−i) − 0.4 M_i, the same relation with −0.68 + 0.4 × 4.58), raised by 1.4 as the isolated galaxies' lensing reading raises early types (Mistele et al. 2024, after Schombert & McGaugh 2014). Bell et al. 2003's colour rule gives masses about 40% higher; the paper states the spread.

**Borrowed.** Entirely: a stellar-population calibration with an assumed initial mass function, flagged in the paper as "a rule from other work".

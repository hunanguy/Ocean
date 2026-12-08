# Okabe, Futamase, Kajisawa & Kuroshima 2014 — Subaru weak-lensing survey of dark matter subhalos in the Coma cluster

ApJ 784, 90 (2014); arXiv:1304.2399 (v2, 3 Mar 2014). Read 27 Nov 2026 (abstract, §§3–6, Tables 4, 5, 7, Fig. 14; full text via alphaXiv). Distances in h⁻¹ units; converted here with h = 0.7 where stated.

**What they did.** 4 deg² Subaru/Suprime-Cam weak lensing of Coma. Mass maps give 32 shear-selected subhalos (peaks with spectroscopic members inside their truncation radii), masses measured model-independently as projected mass with the main cluster's smooth part subtracted; stacked distortion profiles in bins of mass and of cluster-centric radius; galaxy–galaxy lensing around 64 luminous members (L_i' > 10¹⁰ h⁻² L☉, 10′–80′ from the centre); the main cluster from the tangential profile out to 100′.

**Numbers used.**
- Subhalo masses 2–50 × 10¹² h⁻¹ M☉ (3–70 × 10¹² at h = 0.7).
- Stacked profiles are sharply truncated: a truncated NFW fits, a plain NFW is strongly disfavoured for the least and most massive bins. Truncation radii (TNFW; h⁻¹ kpc): by mass, 27 (21 subhalos below 4.6 × 10¹²), 73 (8 at 4.6–10 × 10¹²), 161 (3 above 10¹³); by projected cluster-centric radius, 35 (0–20′), 49 (20–40′), 65 (40–60′), 210 (60–80′). At h = 0.7 and 28 kpc/′: about 50, 70, 93 and 300 kpc at 0–0.56, 0.56–1.1, 1.1–1.7 and 1.7–2.2 Mpc. "The mean truncation radius increases as the projected radius from the cluster center increases." Masses, truncation radii and M/L all decrease toward the centre (their reading: tidal destruction).
- Luminous members (Table 7, 64 galaxies): mean mass 1.10 ± 0.40 × 10¹² h⁻¹ M☉ (1.6 ± 0.6 × 10¹² at h = 0.7) with mean truncation radius 61 (+8/−15) h⁻¹ kpc (87 kpc); the NFW alternative (M_vir 2.4 × 10¹² h⁻¹, r_vir 274 h⁻¹ kpc) is "unlikely" because three luminous galaxies would sit inside each other's virial radius.
- Mass fraction in the 32 subhalos: f_sub = 0.226 (+0.111/−0.085) of M_vir; within r200, 0.222 ± 0.077.
- Subhalo mass function slope α = 1.09 (+0.42/−0.32), which they match to cold dark matter's 0.9–1.0.
- The subhalos' surface number density follows the main cluster's total mass profile (concentrations 5.7 ± 4.5 against the mass's), where simulations predict subhalos less concentrated than the total; they call for further study.
- Main cluster: the subhalos carry 33% of the total distortion signal; S/N 13.3.
- No X-ray gas in the shear-selected subhalos except three in the core (ram-pressure stripping, by their account).

**Comparison with the carried eddies (`clusters/carried.py`, Coma, R_f 0.5–0.7 Mpc; nothing fitted).**
- The 32 most massive members' eddies hold 12% of the cluster's total; the 64 most massive 21%. Their 32 subhalos (often whole groups) hold 23 (+11/−9)%. Consistent.
- Compressed sizes (the room each eddy has): medians 142, 237, 317, 349 kpc in the same four radial bins, against their 50, 70, 93, 300 kpc. The same growth outward; ours 2–3 times larger inside 1 Mpc, matching outside. Theirs are truncation radii of a fitted profile, ours the cell radius, the room each eddy has; not the same quantity.
- Luminous members (revised 28 Nov 2026, Keith's ruling on the compressed eddy's profile: Eq. 15 inside the room, the rest at the boundary): the eddy of Eq. 15 within 87 kpc is 0.80 × 10¹² for the 64 most massive members (mean stars 1.1 × 10¹¹) and 0.97 × 10¹² for the 32 (1.5 × 10¹¹); with the stars, 0.9 to 1.1 × 10¹², against their 1.6 ± 0.6 × 10¹² within 87 kpc. Within about 1σ, now below rather than above. (The earlier figure, 2.5 × 10¹² within 87 kpc, scaled a 1/r² load into the cell, which would have made cluster members turn faster than field galaxies of the same stars; withdrawn.)
- Their subhalos following the total mass is what the Ocean's account requires: the total is the members' eddies.
- Not done: a fit of the compressed-eddy profile to their stacked distortion profiles (their Figs. 7, 8, 10). That is the §14 item.

**Borrowed.** Their distances (h); the truncated NFW as the fitting form for the sizes; the tidal reading of the trends is theirs and not used.

**Use.** 3.17: Appendix D step 7 and "what remains open"; §13.2 and §14 Galaxy clusters entries.

## The main cluster's measured profile (read 6 Dec 2026, §5, Tables 8–9, Figs. 11–12; arXiv PDF v2)

**What is measured, and what is fitted.**
- Measured: the tangential distortion g₊ from 1′ to 100′ about NGC 4874 (their subhalo 21, the cD galaxy), Fig. 11; and the ζ_c projected-mass profile, Fig. 12: M_ζc(<θ) = π(D_l θ)² Σ_cr [Σ̄(<θ) − Σ̄(70′–90′)], cumulative, with a correction for lensing by structure behind the cluster. The points are given only in the figures; no table of points and no covariance matrix is published.
- Fitted (theirs): single NFW to g₊ from 13′ to 64′ (about 0.26–1.3 h⁻¹ Mpc), and to the ζ_c profile with its covariance (Table 8: M200c 6.23 and 6.08 × 10¹⁴ h⁻¹ M☉). M200c is defined through critical density, a measure the standard account takes from the expansion; the NFW form is the standard account's halo. Neither is used in the Ocean's comparison from 6 Dec on.
- Inside about 12′ the signal is dominated by subhalos (the cD's above all); they choose the fitting range so that subhalo signals stay below 30% of the observed.
- A singular isothermal sphere as the smooth component is strongly disfavoured (χ² 59.3 for 11 degrees of freedom).
- With the large-scale-structure error covariance the signal-to-noise falls from 13.3 to about 7.5 and the mass errors grow by about 40–80%.

**Fig. 12 points**, read from the PDF's vector paths (`clusters/okabe_fig12.py`; axes calibrated on the ticks, so the reading carries no eye error): θ (arcmin), M_ζc (10¹⁴ h⁻¹ M☉), error:
3.00 0.140 0.026; 3.82 0.200 0.037; 4.87 0.278 0.050; 6.21 0.460 0.065; 7.91 0.686 0.083; 10.08 0.900 0.109; 12.84 1.385 0.152; 16.36 1.894 0.219; 20.84 2.576 0.327; 26.56 3.128 0.499; 33.84 4.152 0.775; 43.12 5.010 1.222; 54.94 5.923 1.937; 70.00 7.530 3.082.
At the CF4 distance used for Coma (angular-diameter 90.8 Mpc) these are 0.08–1.85 Mpc and 0.19–10.1 × 10¹⁴ M☉ (masses × 1.343 from their h⁻¹ units: ÷ 0.7, × 0.939 for the distance).

**Borrowed.** Their source redshifts and Σ_cr; their distance (the standard account's distance formula at z 0.0236; under 1% from cz/H at this redshift); their correction for structure behind the cluster.

**Use.** v3.18 clusters item: `clusters/coma_lensing.py` (6 Dec version), record `claude/v3.18-rule2.md`.

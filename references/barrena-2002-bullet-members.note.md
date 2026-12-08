# Barrena, Biviano, Ramella, Falco & Seitz 2002, "The dynamical status of the cluster of galaxies 1E0657-56"

A&A (2002); arXiv:astro-ph/0202323v1 (18 Feb 2002). Read 6 Dec 2026 via alphaXiv (abstract, §§1–2, 3.1–3.5, Tables 1–2, Figs. 1–5, 8–9 captions); the PDF pages between were not returned. Journal volume and page not confirmed from a read source; cited by arXiv number. Their distances: h 0.7, Ωm 0.3 (1′ = 0.26 Mpc).

**Data.**
- Spectra: ESO NTT/EMMI multi-object, January 2000, 129 targets, 104 redshifts (0.0484–0.4827, mean error 0.0003), plus 16 from Tucker et al. 1998 at lower resolution.
- Photometry: VLT/FORS1 B, R, I over a 6′ × 6′ field centred on 06:58:29 −55:57:22, complete to B 24, R 23.5, I 21.5 (SExtractor); rough visual morphologies.
- Spectroscopic completeness: 65% to I = 19, 45% to I = 20, inside an elongated region of 20 arcmin² round the main body.
- Members: cz 85000–92500 km/s from the velocity-distance diagram, **78 galaxies, Table 1** (position to 1 s in RA and 1″ in Dec; B, B−R, B−I; cz and error; EW Hδ and [O II]; early or late). Six have no photometry; the last 11 come from Tucker et al. 1998. Copied to the repository as `clusters/members/bullet_members_barrena2002.csv`.

**Results used.**
- The main cluster: mean cz 88777 ± 63 km/s, velocity dispersion 1201 (+100/−92) km/s.
- A subcluster 0.7 Mpc west: 7 galaxies assigned by their KMM partition (not marked in Table 1), offset 616 ± 80 km/s, dispersion 212 (+67/−52) km/s.
- Luminosities (field-subtracted counts and the colour-magnitude band agree): main cluster L_R 1.00 × 10¹² L☉ (±14%) in a 5.4 arcmin² region excluding the subcluster (Schechter M*_R −23.01 ± 0.13, α −1.23 ± 0.10, integrated −24 to −14); subcluster L_R 0.2 × 10¹² in 1.3 arcmin², from the observed counts (few faint galaxies).
- The subcluster's galaxies are on the cluster's red sequence; its magnitude distribution is Gaussian-like, unlike the main cluster's.

**Borrowed, and not used.** Their virial masses, the surface-pressure correction, the NFW extrapolation to r200, mass-to-light ratios, and the two-body model (the standard account's dynamics and expansion age). Their reading that the subcluster may be the stripped remnant core of a larger cluster is theirs.

**Use.** v3.18 clusters item, the Bullet Cluster: `clusters/bullet_eddies.py`, record `claude/v3.18-bullet.md`.

# Mistele, McGaugh, Lelli, Schombert & Li 2024: Indefinitely flat circular velocities from weak lensing

ApJL 969, L3 (2024); arXiv:2406.09685. DOI 10.3847/2041-8213/ad54b0. Read in full on 25 Nov 2026, from the arXiv v1 text via alphaXiv.

**Data.**
- Lenses: KiDS-bright (photometric redshifts). Sources: KiDS-1000 SOM-gold.
- Distances: H0 = 73, flat FLRW with Ωm = 0.2793.
- Four baryonic-mass bins with edges log Mb = 9.0, 10.5, 10.8, 11.1, 11.5. Galaxies are split into late types (LTG) and early types (ETG) by colour, u − r ≷ 2.5.
- Stellar masses come from star-population models: Brouwer 2021 for LTGs; ETGs ×1.4 (Schombert & McGaugh 2014).
- Gas is added from scaling relations, not measured: hot coronae for ETGs (Chae 2021); atomic plus molecular gas for LTGs.

**Isolation.**
- A lens is kept if no neighbour with more than 10% of its stellar mass lies within a 3D distance of 4 Mpc/h70. This is stricter than Brouwer 2021's 3 Mpc, which proved insufficient for ETGs.
- The criterion uses photometric redshifts.
- Brouwer's weaker criterion was shown reliable to about 300 kpc using ΛCDM simulations. Here the results "do not change out to ~1 Mpc for any sensible choice". So 300 kpc is the conservative bound and about 1 Mpc probably holds.
- Isolated lenses: 8%, 18%, 30%, 42% of LTGs and 9%, 14%, 22% of ETGs by bin; about 75,000 LTGs and 50,000 ETGs in all.
- Cross-check: about 14,000 GAMA lenses with spectroscopic redshifts give the same result. They show a slightly stronger, not significant, decline beyond about 500 kpc.

**Method.**
- Stacked tangential shear, read as the excess surface density ΔΣ(R).
- Deprojected to the radial acceleration by their geometric formula, g_obs(R) = GM(R)/R² = 4G ∫₀^{π/2} dθ ΔΣ(R/sin θ). It assumes only that the load is round, with no halo model.
- The circular speed is Vc = √(R g_obs), stacked as √⟨Vc²⟩.
- 15 logarithmic radial bins, from about 30 kpc to 3 Mpc.
- Systematic errors (interpolation and extrapolation of ΔΣ) matter only near 1 Mpc and beyond.

**Result.**
- Vc is flat out to about 1 Mpc in every mass bin, for both LTGs and ETGs, with no Keplerian decline. Beyond 1 Mpc a decline is possible in some bins; it is uncertain because of systematics and isolation.
- The flat speeds follow the kinematic baryonic Tully–Fisher relation (Lelli 2019).
- Table 2 (Mb,eff, V_flat over 50–300 kpc and over 50–1000 kpc):

  | Sample | log Mb,eff | V_flat, 50–300 kpc | V_flat, 50–1000 kpc |
  |---|---|---|---|
  | All | 10.10 | 137.3 ± 11.5 | 135.8 ± 9.6 |
  | All | 10.66 | 182.1 ± 10.8 | 175.3 ± 9.3 |
  | All | 10.96 | 204.7 ± 8.2 | 211.0 ± 6.6 |
  | All | 11.29 | 260.2 ± 6.2 | 259.4 ± 5.1 |
  | LTG | 10.08 | 137.4 | 131.8 |
  | LTG | 10.66 | 180.1 | 169.4 |
  | LTG | 10.95 | 200.5 | 197.5 |
  | LTG | 11.23 | 236.1 | — |
  | ETG | 10.68 | 197.4 | — |
  | ETG | 10.97 | 211.0 | — |
  | ETG | 11.30 | 266.5 | — |

  Rows marked — were cut off in the text extraction; read them from the published table.
- The NFW comparison is theirs: standard halos decline, which is a tension in the low-mass bins already inside 300 kpc. Not used here.
- Neighbours (the "two-halo term") are shown as a qualitative band only.

**Borrowed steps.**
- Distances (H0 = 73, standard cosmology).
- Stellar masses from star-population models; gas from scaling relations.
- Photometric redshifts in the isolation cut.
- The ΛCDM-simulation basis for the conservative 300 kpc bound.
- The deprojection assumes the load is round.

**Data available.**
- Table 1 is published in full in machine-readable form on the journal page: Vc(R) for each bin, for All, LTG and ETG, with statistical and systematic errors.
- Covariance matrices are available on request from the authors.

**First Ocean check (25 Nov 2026, from Table 2 only, rough).**
- Eq. (15)'s V = (G Mb g†)^{1/4} gives 119, 164, 195, 236 km/s against the measured 137, 182, 205, 260. That is 5–13% low, within about 0.1–0.2 dex of mass. Their stated M/L systematic is 0.1 dex; neighbours would also raise the measured value.
- Edge: the measured ratio V_flat(50–1000)/V_flat(50–300) is 0.96–1.03. An eddy with its edge at Re would give about 0.88 at 300 kpc, 0.95 at 500 kpc and 0.98 at 700 kpc. This assumes equal weights per bin, and the two averages share their inner bins.
- So the stack disfavours edges inside about 400–500 kpc, provisionally. The real test needs the full Table 1.

"""The Bullet Cluster's galaxies from the JWST/HST photometric catalogue (v3.18 working file; not in the paper).

Source: CANUCS Bullet Cluster data release (GO 4598; Rihtarsic et al. 2026, A&A 710, A207, arXiv:2601.22245),
hlsp_canucs_jwst-hst_multi_bullet-clu_multi_v1_photometry-cat.fits (CC BY 4.0; Keith downloaded it from canfar.net,
6 Dec 2026). 20,138 sources over the NIRCam field (about 1.7 x 1.1 Mpc at the Bullet). Total (Kron) fluxes in nJy;
EAZY photometric redshifts (Z_ML, Z160, Z840) and rest-frame fluxes; spectroscopic redshifts (Barrena 2002,
Richard 2021, Rihtarsic 2026's NIRSpec).

Members (my picks, flagged):
  spec   spectroscopic redshift within +-3000 km/s of z 0.296 (0.2835 < z < 0.3085), the window Barrena et al. used.
  bright galaxies the catalogue models as bright cluster galaxies (FLAG_BCG; their photometric redshifts are biased by
         that modelling and USE_PHOT is off) with no spectrum: kept if their F090W - F150W colour lies within 0.2 mag
         of the spectroscopic members' colour-magnitude line (about 2 sigma) and their 68% photometric-redshift interval
         overlaps 0.25-0.35.
  phot   USE_PHOT galaxies with no spectrum whose 68% photometric-redshift interval overlaps 0.28-0.32 (Rihtarsic et al.'s
         criterion), not point sources, brighter than the limit given (21.3 in F277W is Rihtarsic et al.'s cut; 23.0 is
         run as a variant reaching fainter galaxies, with more field galaxies let in).
Star masses (borrowed): Taylor et al. 2011's colour rule on rest-frame g - i, log M/L_i = -0.68 + 0.70 (g - i), carried
to F277W (rest-frame 2.14 micron, about Ks at this redshift), where mass follows light most closely (Rihtarsic et al.).
For each spectroscopic member with good photometry and a photometric redshift within 0.05 of 0.296, M/L in Ks is
Taylor's M/L_i times L_i/L_Ks, from EAZY's rest-frame g and i and the observed F277W (distance and (1+z) cancel in the
ratio; EAZY's rest-frame fluxes are on the scale of the 0.3" aperture fluxes, so the aperture F277W is used for the
ratio; Sun: i 4.53, Ks 5.08 AB). The median of those is used for every member. Masses here are Taylor x 1.0; the runs
scale them (Coma's scale is Taylor x 1.4).
Distance (borrowed): Clowe et al.'s 4.413 kpc per arcsec, as bullet_eddies.py.
Output: CSV of members (RA, Dec, x and y in kpc about Clowe's main-cluster BCG, west and north positive, F277W, z_spec,
class, M* Taylor x 1.0) and the stars in circles about the three brightest galaxies against Zhang et al. 2026's
canonical-IMF galaxy masses (Tables II-IV).
Usage: python3 bullet_members_canucs.py <catalogue.fits> <out.csv>
"""
import sys, os, importlib.util, numpy as np
from astropy.io import fits
here = os.path.dirname(os.path.abspath(__file__))
spec_ = importlib.util.spec_from_file_location("be", os.path.join(here, "bullet_eddies.py"))
be = importlib.util.module_from_spec(spec_); spec_.loader.exec_module(be)

ZLO, ZHI = 0.2835, 0.3085
MSUN_I, MSUN_K = 4.53, 5.08
# The three brightest galaxies (catalogue positions). "north" is Clowe et al.'s main-cluster BCG (06:58:35.3
# -55:56:56.3), the main crowd's northern cD; "south" is Bradac et al.'s southern cD (their offsets to the gas peak,
# 1.06' and 0.84', are 1.10' and 0.83' from it, against 0.71' and 0.34' from the northern one); "west" is the
# subcluster's BCG.
BCG_SRC = {"north": 7199001, "south": None, "west": 7199002}
ZHANG_GAL = {"south": [0.012, 0.012, 0.020, 0.031], "north": [0.008, 0.012, 0.016, 0.043], "west": [0.012, 0.013, 0.016, 0.023]}
ZHANG_FAINT = {"south": [0.002, 0.003, 0.004, 0.013], "north": [0.001, 0.002, 0.004, 0.011], "west": [0.002, 0.002, 0.004, 0.013]}
RAD = [80, 100, 150, 250]


def mag(d, b):
    f = d["FLUX_KRON_TOTAL_" + b]
    return np.where(f > 0, -2.5 * np.log10(np.clip(f, 1e-30, None)) + 31.4, np.nan)


def load(path):
    d = fits.open(path)[1].data
    x, y = be.sky(d["RA"], d["DEC"]); x = x / be.kpc; y = y / be.kpc
    m277 = mag(d, "F277W"); c = mag(d, "F090W") - mag(d, "F150W")
    zs = d["Z_SPEC"]; z16, z84 = d["Z160"], d["Z840"]
    spec = (zs > ZLO) & (zs < ZHI)
    good = np.isfinite(m277) & (m277 < 30)
    # colour-magnitude line of the spectroscopic members
    s = spec & good & (m277 < 21.3) & np.isfinite(c); p = np.polyfit(m277[s], c[s], 1)
    rs = np.abs(c - np.polyval(p, m277))
    bright = d["FLAG_BCG"] & ~(zs > 0) & (rs < 0.2) & (z16 < 0.35) & (z84 > 0.25) & good
    phot = d["USE_PHOT"].astype(bool) & ~(zs > 0) & (z16 < 0.32) & (z84 > 0.28) & ~d["FLAG_POINTSRC"].astype(bool) & good
    # M/L in Ks from Taylor's rule on members with clean rest-frame colours
    gi = -2.5 * np.log10(np.clip(d["RESTGS"], 1e-30, None) / np.clip(d["RESTIS"], 1e-30, None))
    fK = d["FLUX_APER03_F277W"]                      # EAZY's rest-frame fluxes are on the 0.3" aperture fluxes' scale
    LiLK = (d["RESTIS"] / fK) * 10 ** (0.4 * (MSUN_I - MSUN_K))
    ML = 10 ** (-0.68 + 0.70 * gi) * LiLK
    cal = spec & d["USE_PHOT"].astype(bool) & (np.abs(d["Z_ML"] - 0.296) < 0.05) & np.isfinite(ML) & (ML > 0) & (d["RESTIS"] > 0) & (d["RESTGS"] > 0) & (fK > 0)
    MLK = np.median(ML[cal])
    LK = 10 ** (-0.4 * (m277 - be.DM + 2.5 * np.log10(1 + be.Z) - MSUN_K))
    Ms = MLK * LK
    return dict(d=d, x=x, y=y, m277=m277, zs=zs, spec=spec & good, bright=bright, phot=phot, Ms=Ms, MLK=MLK, ML=ML[cal],
                gi=gi[cal], p=p)


def centres(C):
    d = C["d"]; out = {}
    for k, src in BCG_SRC.items():
        if src is not None:
            j = np.where(d["SOURCE"] == src)[0][0]
        else:                                                     # southern cD: the brightest member near (-103, -130) kpc
            r = np.hypot(C["x"] + 103, C["y"] + 130); j = np.argmin(np.where((r < 30) & np.isfinite(C["m277"]), C["m277"], 99))
        out[k] = (C["x"][j], C["y"][j], d["RA"][j], d["DEC"][j], C["m277"][j], C["zs"][j])
    return out


def main(path, out):
    C = load(path); B = centres(C)
    print(f"Taylor M/L in Ks from {len(C['ML'])} spectroscopic members: median {C['MLK']:.3f} (16-84% "
          f"{np.percentile(C['ML'],16):.3f}-{np.percentile(C['ML'],84):.3f}); their rest g - i median {np.median(C['gi']):.2f}")
    for k, v in B.items():
        print(f"  {k}: RA {v[2]:.5f} Dec {v[3]:.5f}, x {v[0]:.0f} y {v[1]:.0f} kpc, F277W {v[4]:.2f}, z {v[5]:.4f}")
    print(f"  north-south {np.hypot(B['north'][0]-B['south'][0], B['north'][1]-B['south'][1]):.0f} kpc; north-west "
          f"{np.hypot(B['north'][0]-B['west'][0], B['north'][1]-B['west'][1]):.0f}; south-west {np.hypot(B['south'][0]-B['west'][0], B['south'][1]-B['west'][1]):.0f}")
    for lim in (21.3, 23.0):
        sel = C["spec"] | C["bright"] | (C["phot"] & (C["m277"] < lim))
        print(f"\nmembers, photometric ones to F277W {lim}: {sel.sum()} (spectroscopic {C['spec'].sum()}, bright on the colour line "
              f"{C['bright'].sum()}, photometric {(C['phot'] & (C['m277'] < lim)).sum()}); stars {C['Ms'][sel].sum():.2e} Msun (Taylor x 1.0)")
        for k in B:
            r = np.hypot(C["x"] - B[k][0], C["y"] - B[k][1])
            ms = [C["Ms"][sel & (r < R)].sum() / 1e14 for R in RAD]
            ms_sp = [C["Ms"][(C["spec"] | C["bright"]) & (r < R)].sum() / 1e14 for R in RAD]
            print(f"  {k:5s} within 80/100/150/250 kpc: " + " ".join(f"{v:.3f}" for v in ms)
                  + "  | spec + bright only " + " ".join(f"{v:.3f}" for v in ms_sp)
                  + "  | Zhang galaxies " + " ".join(f"{v:.3f}" for v in ZHANG_GAL[k])
                  + "  + faint " + " ".join(f"{v:.3f}" for v in ZHANG_FAINT[k]))
        if lim == 23.0:
            cls = np.where(C["spec"], "spec", np.where(C["bright"], "bright", "phot"))
            with open(out, "w") as fh:
                fh.write("# Bullet Cluster members from the CANUCS photometric catalogue (bullet_members_canucs.py); x, y in kpc "
                         "about Clowe's main-cluster BCG (west, north); Ms Taylor x 1.0 in Msun\n")
                fh.write("source,ra,dec,x_kpc,y_kpc,m277,z_spec,cls,Ms\n")
                for j in np.where(sel)[0]:
                    fh.write(f"{C['d']['SOURCE'][j]},{C['d']['RA'][j]:.6f},{C['d']['DEC'][j]:.6f},{C['x'][j]:.1f},{C['y'][j]:.1f},"
                             f"{C['m277'][j]:.3f},{C['zs'][j]:.4f},{cls[j]},{C['Ms'][j]:.4e}\n")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

"""Okabe et al. 2014 (ApJ 784, 90; arXiv:1304.2399v2), Fig. 12: the zeta_c projected-mass profile of Coma's main
cluster, read from the PDF's vector paths (page 19), not by eye (v3.18 working file; not in the paper).
Axes calibrated on the tick marks: theta = 1' at x 367.48 pt, 93.45 pt per decade (10' at 460.93, 100' at 554.38);
M = 0.1e14 h^-1 Msun at y 536.70 pt, 81.22 pt per decade. Points are the diamonds' centres; errors the bars' ends.
The table is copied into coma_lensing.py (OKABE).
Usage: python3 okabe_fig12.py <1304.2399v2 PDF>   (needs PyMuPDF)
"""
import sys, pymupdf, numpy as np
pg = pymupdf.open(sys.argv[1])[18]
X1, XDEC = 367.48, 93.45      # theta = 1 arcmin at x = 367.48 pt; one decade = 93.45 pt
Y01, YDEC = 536.70, 81.22     # M = 0.1e14 h^-1 Msun at y = 536.70 pt; one decade = 81.22 pt
th = lambda x: 10 ** ((x - X1) / XDEC)
M = lambda y: 0.1 * 10 ** ((Y01 - y) / YDEC)
dia, bars = [], []
for d in pg.get_drawings():
    r = d["rect"]
    if not (360 < r.x0 < 556 and 300 < r.y0 < 540): continue
    it = d["items"]
    if len(it) == 4 and 3.5 < r.width < 4.5 and 3.5 < r.height < 4.5:
        dia.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    elif len(it) == 1 and it[0][0] == "l" and abs(r.x1 - r.x0) < 0.01 and r.height > 1.5 and d.get("fill") is None:
        bars.append((r.x0, r.y0, r.y1))
dia.sort()
print(" theta'   M_zc (1e14 h^-1)   -err   +err")
for x, y in dia:
    b = [bb for bb in bars if abs(bb[0] - x) < 0.3]
    if b:
        _, ytop, ybot = b[0]; lo, hi = M(ybot), M(ytop)
    else:
        lo = hi = np.nan
    print(f"{th(x):7.2f}  {M(y):8.3f}   {M(y)-lo:6.3f} {hi-M(y):6.3f}")

"""
The electron's magnet with light laid down up to five times, as deep as the measurement reaches (Section 12.11).
The coefficients of (alpha/pi)^n. Light laid down once, light opening into a pair and light laid down twice are worked in this
folder (light_once.py, light_opens_into_a_pair.py, light_twice.py). There is one kind of build (Section 12.1), so
the step is the same at every depth, and the published sums for the same two laws and the same step are used for three, four and
five times: three and four as gathered in CODATA 2022 (arXiv:2409.03787, Table XVIII), five from Volkov 2024 (arXiv:2404.00649),
5.891(61), with -0.004 for the heavier kinds. The strong carriers' share, 1.693(12)e-12, and the weak carriers', 0.0305e-12, are
CODATA 2022's; the first is read from measurements, not worked from the laws.
Needs mpmath. Run: python3 every_depth.py (at once)
"""
from mpmath import mp, mpf, pi, sqrt
mp.dps=30
meas,um=mpf('1.00115965218059'),mpf('1.3e-13')                                   # Fan et al. 2023
twice,pair=mpf('-0.3441663874383'),mpf(119)/36-pi**2/3
print('depth two: ours %.12f, published -0.328478965579'%float(twice+pair))
C=[mpf('0.5'),twice+pair+mpf('5.19738676e-7')+mpf('1.83790e-9'),mpf('1.181234017'),mpf('-1.91132213891'),mpf('5.891')-mpf('0.00382')]
rest=mpf('1.693e-12')+mpf('0.03053e-12')
for lab,ai,ui in (('rubidium recoil (Morel 2020)','137.035999206','1.1e-8'),('cesium recoil (Parker 2018)','137.035999046','2.7e-8')):
    x=1/mpf(ai)/pi; s=mpf(1); print(lab,'1/'+ai)
    for n,c in enumerate(C,1): s+=c*x**n; print('   after depth %d   g/2 = %s   minus measured %s'%(n,mp.nstr(s,16),mp.nstr(s-meas,3)))
    g=s+rest; e=sqrt(((s-1)*mpf(ui)/mpf(ai))**2+(mpf('0.061')*x**5)**2+mpf('1.2e-14')**2); d=g-meas; k=d/sqrt(e**2+um**2)
    print('   whole            g/2 = %s +- %s   minus measured %s, %s combined errors'%(mp.nstr(g,16),mp.nstr(e,2),mp.nstr(d,3),mp.nstr(k,2)))

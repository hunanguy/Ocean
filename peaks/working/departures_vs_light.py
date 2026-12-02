"""Departures in the measured amount (3.3-3.7 eV per quantum of light) against the light's
own energy, at epochs of the hot early beat. Light: mean energy 2.701 kT per quantum."""
k_eV = 8.617333e-5
for z, lab in ((1e9,'~0.2 MeV'),(2e6,'end of full thermalization'),(5e4,''),(3400,'matter=light'),(1090,'light set free')):
    T = 2.7255*(1+z); E = 2.701*k_eV*T
    print(f'z={z:>9.0f} T={T:9.3g} K  {lab:28s} departures/light = {3.3/E:.2e} - {3.7/E:.2e}')

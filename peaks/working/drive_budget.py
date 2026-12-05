"""Can the flow -> dynamo -> plexus chain supply the departures before the light is set free,
at the drive rate v3.16 measures (§5.1/§13.2: what is gathered drives about its own energy into
the plexus every 1.2-3.1 Gyr)?  Per unit of expanding volume, gathered energy is constant, so
the energy driven in by time t is (gathered) * t / T_drive."""
t_rec = 3.8e5          # years, light set free
for T in (1.2e9, 3.1e9):
    for label, gathered_over_matter in (('gathered = matter only', 1.0), ('gathered = matter + departures', 7.0)):
        driven = gathered_over_matter * t_rec / T       # in units of the matter's energy
        print(f'T_drive {T/1e9:.1f} Gyr, {label}: driven by release = {driven:.2e} x matter; '
              f'needed ~6 x matter; short by {6/driven:.0f}x')

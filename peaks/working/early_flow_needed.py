"""How hard the flow would have to run early. (a) At v3.16's minimum dynamo output, 3H times the
flow's energy per volume (§14), the energy delivered per unit of expanding volume up to the light's
release is eps_f * a_rec^3. (b) Departures needed then, against the flow's default energy."""
z_rec = 1090; a_rec = 1/(1+z_rec)
Om_d = (0.262, 0.275); settled = 0.69          # shares of the expansion today (paper's fits)
for d in Om_d:
    delivered_over_needed = settled * a_rec**3 / d
    dep_rec_over_flow = d * (1+z_rec)**3 / settled
    print(f'departures {d}: minimum output delivers {delivered_over_needed:.1e} of what is needed; '
          f'at release the departures are {dep_rec_over_flow:.1e} times the flow\'s default energy per volume')

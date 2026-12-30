#!/usr/bin/env python3
"""COSMO-023: reproducible rational constants, not a numerical spectrum."""
from fractions import Fraction as F
import json
from pathlib import Path

incidence = 1 + 4 * (4 - 1)
reset_energy = 4 * incidence
reset_probability = F(reset_energy, 1) / F(3, 4)
local_u = F(1, 512)
cap = local_u**2 / reset_probability
delta = F(1, 32)
a_floor = 3 * (1-delta)
u_ceiling = 3 * (1+delta)
b_floor = F(13, 4) * (1-delta)
q_floor = 1-8*local_u
mu2_ceiling = (4*local_u)**2
numerator = b_floor - 3 - 34*local_u - 52*local_u**2
residue = numerator / F(1, 4)
chi_floor = 2*residue/u_ceiling
chi_ceiling = F(8, 1)/a_floor
assert incidence == 13 and reset_energy == 52
assert reset_probability == F(208, 3) and cap == F(3, 54525952)
assert q_floor == F(63, 64) and mu2_ceiling == F(1, 16384)
assert numerator == F(5363, 65536) and residue == F(5363, 16384)
assert chi_floor == F(5363, 25344) and chi_ceiling == F(256, 93)
result = {key: {"rational": str(value), "decimal": float(value)}
          for key, value in dict(
              intersecting_plaquettes=incidence,
              local_energy_coefficient=reset_energy,
              local_probability_coefficient=reset_probability,
              extra_coupling_cap=cap, q_floor=q_floor,
              mu_squared_ceiling=mu2_ceiling, band_floor=a_floor,
              band_ceiling=u_ceiling, complement_floor=b_floor,
              residue_numerator_floor=numerator, residue_floor=residue,
              susceptibility_floor=chi_floor, susceptibility_ceiling=chi_ceiling).items()}
result["scope"] = ("Fixed-regulator COSMO-022 strong-coupling window intersected "
                   "with extra_coupling_cap; exact scalar arithmetic only.")
Path(__file__).with_name("residue_results.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))

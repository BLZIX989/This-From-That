import Mathlib

/-!
Exact rational regression values copied from the December 2026
Irreducible Spectral Distinction certificate.

These checks verify the arithmetic identities between the published
fractions. They do not independently verify the spectral moments' derivation
from the underlying Yang--Mills plaquette Hamiltonian.
-/

namespace ThisFromThat

 def plaquetteV : ℚ := 1184771294784 / 117132588573961
 def plaquetteBeta : ℚ := 2315093 / 10822781
 def plaquetteDefect : ℚ := 197461882464 / 33836522228693
 def plaquetteMinimaxError : ℚ := 98730941232 / 33836522228693

 theorem plaquette_exact_jensen_equality :
    plaquetteV / ((1 + plaquetteBeta) * (1 + 2 * plaquetteBeta)) =
      plaquetteDefect := by
  norm_num [plaquetteV, plaquetteBeta, plaquetteDefect]

 theorem plaquette_exact_minimax_error :
    plaquetteDefect / 2 = plaquetteMinimaxError := by
  norm_num [plaquetteDefect, plaquetteMinimaxError]

end ThisFromThat

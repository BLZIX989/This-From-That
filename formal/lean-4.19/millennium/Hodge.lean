import Mathlib

namespace TFT.Millennium.Hodge

-- Boundary of oriented triangle [a,b,c] = [b,c]-[a,c]+[a,b].
-- Applying boundary of edge [u,v]=v-u cancels exactly.
theorem boundary_squared (a b c : ℤ) : (c-b)-(c-a)+(b-a)=0 := by ring
theorem hodge_energy (a b : ℝ) : 0 ≤ a^2+b^2 := by positivity
#print axioms boundary_squared
#print axioms hodge_energy

end TFT.Millennium.Hodge

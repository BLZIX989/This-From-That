import Mathlib

namespace TFT.Millennium.BSD

-- Repackaging local point counts; not an assertion of analytic rank.
theorem local_trace_reconstruction (p N : ℤ) :
    p+1-(p+1-N)=N := by ring
theorem local_euler_factor (p a T : ℤ) :
    1-(p+1-a)*T+p*T^2 = 1-(p+1)*T+a*T+p*T^2 := by ring
#print axioms local_trace_reconstruction
#print axioms local_euler_factor

end TFT.Millennium.BSD

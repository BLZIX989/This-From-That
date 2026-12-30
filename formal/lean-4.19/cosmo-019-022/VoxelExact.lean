import Mathlib.Tactic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Real.Basic

/-!
# TFT-COSMO-019–021: exact algebraic certificate
The weights and stencil entries are inputs from the archived exact Haar/cluster computation.
Lean verifies the ensuing rational contractions, coefficient assembly, form arithmetic,
and metric-probe identities. This does not formalize the Haar integration algorithm itself.
-/
namespace TFT.COSMO.Exact

def inverseEnergy (w : List (ℚ × ℚ)) : ℚ :=
  -(w.map (fun p => p.2 / (p.1 - 3))).sum

def weightsS : List (ℚ × ℚ) := [((9 / 2), (8 / 3)), (6, (25 / 9)), (8, (243 / 49)), ((17 / 2), (676 / 147)), (9, (8836 / 3675)), (10, (361 / 98)), ((21 / 2), (72 / 49)), (11, (169 / 225)), (12, (1944 / 1225)), (15, (1 / 25))]
theorem inverse_S : inverseEnergy weightsS = (-120780061 / 20374200) := by
  norm_num [inverseEnergy, weightsS]

def weightsO : List (ℚ × ℚ) := [(8, (116 / 147)), ((17 / 2), (236 / 147)), (9, (4516 / 3675)), (10, (18 / 49)), ((21 / 2), (24 / 49)), (11, (1 / 25)), (12, (3112 / 3675)), (15, (1 / 25))]
theorem inverse_O : inverseEnergy weightsO = (-17822041 / 20374200) := by
  norm_num [inverseEnergy, weightsO]

def weightsE : List (ℚ × ℚ) := [(6, (1 / 36)), (8, (73 / 49)), ((17 / 2), (16 / 147)), (9, (2356 / 3675)), (10, (127 / 98)), (11, (169 / 225)), (12, (584 / 1225)), (15, (1 / 25))]
theorem inverse_E : inverseEnergy weightsE = (-15671431 / 20374200) := by
  norm_num [inverseEnergy, weightsE]

def fourthShift (r h d : ℚ) : ℚ := r - h * d - 163 / 1404

theorem Eg_electric_shift : (13 / 35 : ℚ) - 2 = -57 / 35 := by norm_num

theorem Eg_removed_weight : ((-57 / 35 : ℚ)^2) = 3249 / 1225 := by norm_num

theorem shift_S : fourthShift (inverseEnergy weightsS) (-67 / 35) (25441 / 11025) = (-2154448411 / 1324323000) := by
  rw [inverse_S]
  norm_num [fourthShift]

theorem shift_O : fourthShift (inverseEnergy weightsO) (-181 / 105) (8041 / 11025) = (117606403 / 441441000) := by
  rw [inverse_O]
  norm_num [fourthShift]

theorem shift_E : fourthShift (inverseEnergy weightsE) (-57 / 35) (6691 / 11025) = (19503917 / 189189000) := by
  rw [inverse_E]
  norm_num [fourthShift]

def cubeA (s o e : ℚ) := (s + 3 * o + 2 * e) / 6
def cubeB (s e : ℚ) := (s-e) / 6
def cubeC (s o e : ℚ) := (s-3*o+2*e) / 6

theorem cube_reconstruct (s o e : ℚ) :
    cubeA s o e + 4 * cubeB s e + cubeC s o e = s ∧
    cubeA s o e - cubeC s o e = o ∧
    cubeA s o e - 2 * cubeB s e + cubeC s o e = e := by
  unfold cubeA cubeB cubeC
  constructor
  · ring
  constructor <;> ring

theorem cube_a : cubeA (-2154448411 / 1324323000) (117606403 / 441441000) (19503917 / 189189000) = (-19593713 / 189189000) := by norm_num [cubeA]
theorem cube_b : cubeB (-2154448411 / 1324323000) (19503917 / 189189000) = (-178009 / 617400) := by norm_num [cubeB]
theorem cube_c : cubeC (-2154448411 / 1324323000) (117606403 / 441441000) (19503917 / 189189000) = (-17132 / 46305) := by norm_num [cubeC]


-- Multiplicity and squared-displacement aggregates of the archived stencil.
-- Each row is (coefficient, multiplicity, sum of squared center displacements).
def bulkRows : List (ℚ × ℚ × ℚ) := [((-17132 / 46305), 2, 2), ((-31649 / 113400), 8, 4), ((-649057373 / 3972969000), 1, 0), ((1 / 10290), 28, 72), ((1 / 5145), 4, 8), ((1 / 3430), 16, 24), ((14408 / 694575), 4, 4)]
def bulkSum : ℚ := (bulkRows.map (fun r => r.1 * r.2.1)).sum
def stiffness : ℚ := -(bulkRows.map (fun r => r.1 * r.2.2)).sum / 6

theorem bulk_row_sum : bulkSum = -12097402853 / 3972969000 := by
  norm_num [bulkSum, bulkRows]

theorem bulk_stiffness : stiffness = 2441857 / 8334900 := by
  norm_num [stiffness, bulkRows]

theorem surface_symmetric : (4 : ℚ) * (-53 / 216) - 10 / 27 = -73 / 54 := by
  norm_num

theorem surface_odd : (0 : ℚ) * (-53 / 216) + (-1) * (-10 / 27) = 10 / 27 := by
  norm_num

theorem surface_even : (-2 : ℚ) * (-53 / 216) - 10 / 27 = 13 / 108 := by
  norm_num

theorem form_constant :
    (14408 / 694575 : ℚ) + 44 * (1 / 3430) = 23318 / 694575 := by norm_num

theorem bulk_half_positive :
    (0 : ℚ) < 3 - (71/105) * (1/2)^2 - (12097402853/3972969000) * (1/2)^4 :=
  by norm_num

theorem path_bound (x y z : ℝ) : (x-z)^2 ≤ 2*((x-y)^2+(y-z)^2) := by
  nlinarith [sq_nonneg (x - 2*y + z)]

-- Linearizations at g=I. Coordinates 0,1,2 are diagonal, 3,4,5 are shear.
def coordinateProbe (v : Fin 6 → ℚ) : Fin 7 → ℚ :=
  ![v 0, v 1, v 2, v 1+v 2, v 0+v 2, v 0+v 1, v 0+v 1+v 2]

def diagonalProbe (v : Fin 6 → ℚ) : Fin 6 → ℚ :=
  ![v 0, v 1, v 2, v 0+v 1+2*v 3, v 0+v 2+2*v 4, v 1+v 2+2*v 5]

theorem coordinate_kernel (v : Fin 6 → ℚ) :
    coordinateProbe v = 0 ↔ v 0 = 0 ∧ v 1 = 0 ∧ v 2 = 0 := by
  constructor
  · intro h
    constructor
    · simpa [coordinateProbe] using congrFun h 0
    constructor
    · simpa [coordinateProbe] using congrFun h 1
    · simpa [coordinateProbe] using congrFun h 2
  · rintro ⟨h0,h1,h2⟩
    funext i
    fin_cases i <;> simp [coordinateProbe,h0,h1,h2]

theorem diagonal_injective : Function.Injective diagonalProbe := by
  intro v w h
  have h0 : v 0 = w 0 := by simpa [diagonalProbe] using congrFun h 0
  have h1 : v 1 = w 1 := by simpa [diagonalProbe] using congrFun h 1
  have h2 : v 2 = w 2 := by simpa [diagonalProbe] using congrFun h 2
  have h3 : v 0+v 1+2*v 3 = w 0+w 1+2*w 3 := by
    simpa [diagonalProbe] using congrFun h 3
  have h4 : v 0+v 2+2*v 4 = w 0+w 2+2*w 4 := by
    simpa [diagonalProbe] using congrFun h 4
  have h5 : v 1+v 2+2*v 5 = w 1+w 2+2*w 5 := by
    simpa [diagonalProbe] using congrFun h 5
  funext i
  fin_cases i
  · exact h0
  · exact h1
  · exact h2
  · change v 3 = w 3
    linarith
  · change v 4 = w 4
    linarith
  · change v 5 = w 5
    linarith

#print axioms inverse_S
#print axioms inverse_O
#print axioms inverse_E
#print axioms Eg_electric_shift
#print axioms Eg_removed_weight
#print axioms shift_S
#print axioms shift_O
#print axioms shift_E
#print axioms cube_reconstruct
#print axioms cube_a
#print axioms cube_b
#print axioms cube_c
#print axioms bulk_row_sum
#print axioms bulk_stiffness
#print axioms surface_symmetric
#print axioms surface_odd
#print axioms surface_even
#print axioms form_constant
#print axioms bulk_half_positive
#print axioms path_bound
#print axioms coordinate_kernel
#print axioms diagonal_injective

end TFT.COSMO.Exact

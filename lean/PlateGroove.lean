import Std

namespace PlateGroove

def upperPolyEven (c0 c2 c4 c6 c8 c10 y : Rat) : Rat :=
  c0 + y ^ 2 * (c2 + y ^ 2 * (c4 + y ^ 2 * (c6 + y ^ 2 * (c8 + y ^ 2 * c10))))

def momentEval (c0 c2 c4 c6 c8 c10 : Rat) : Rat :=
  c0 + c2 / 3 + c4 / 5 + c6 / 7 + c8 / 9 + c10 / 11

def clearedResidual (a p z S : Rat) : Rat :=
  let h := 1 - a * S
  let D := h ^ 3
  let c := 1 - 2 * a * S
  let d := (24 - 18 * p) / 20
  let Hp := (1 - 4 * a * S) * (1 - 2 * d * a + 3 * d * a * S) + (1 - 2 * a * S) * S * (3 * d * a)
  let d2D := 4 * S ^ 2 * (1 - S) * (6 * a ^ 2 * (1 - a * S)) + (4 * S - 6 * S ^ 2) * (-3 * a * (1 - a * S) ^ 2)
  let d2c := (4 * S - 6 * S ^ 2) * (-2 * a)
  4 * S * D * Hp + (p * d2D - d2c) * D * (1 + d * a * S) + z * ((2 * c - h) * D - c ^ 2) * (1 + d * a * S)

def Qpoly (a p S : Rat) : Rat :=
  (189 / 5) * S ^ 6 * a ^ 5 * p ^ 2 - (252 / 5) * S ^ 6 * a ^ 5 * p - (162 / 5) * S ^ 5 * a ^ 5 * p ^ 2 + (216 / 5) * S ^ 5 * a ^ 5 * p
  - (837 / 5) * S ^ 5 * a ^ 4 * p ^ 2 + (906 / 5) * S ^ 5 * a ^ 4 * p + (702 / 5) * S ^ 4 * a ^ 4 * p ^ 2 - (756 / 5) * S ^ 4 * a ^ 4 * p
  + (1458 / 5) * S ^ 4 * a ^ 3 * p ^ 2 - (1392 / 5) * S ^ 4 * a ^ 3 * p + (504 / 5) * S ^ 4 * a ^ 3
  - (5778 / 25) * S ^ 3 * a ^ 3 * p ^ 2 + (4758 / 25) * S ^ 3 * a ^ 3 * p - (1272 / 25) * S ^ 3 * a ^ 3
  - (1242 / 5) * S ^ 3 * a ^ 2 * p ^ 2 + (1251 / 5) * S ^ 3 * a ^ 2 * p - 296 * S ^ 3 * a ^ 2
  + (864 / 5) * S ^ 2 * a ^ 2 * p ^ 2 - 96 * S ^ 2 * a ^ 2 * p + (764 / 5) * S ^ 2 * a ^ 2
  + (513 / 5) * S ^ 2 * a * p ^ 2 - (672 / 5) * S ^ 2 * a * p + (1414 / 5) * S ^ 2 * a
  - (1458 / 25) * S * a * p ^ 2 + (528 / 25) * S * a * p - (3712 / 25) * S * a
  - (81 / 5) * S * p ^ 2 + (168 / 5) * S * p - 92 * S
  + (162 / 25) * p ^ 2 - (72 / 25) * p + 1208 / 25

def lowerPoly (S : Rat) : Rat :=
  3 / 500 + (583 / 125000) * S - (233709 / 25000000) * S ^ 2 + (56871 / 200000000) * S ^ 3
    - (741299 / 250000000000) * S ^ 4 + (63 / 6250000000) * S ^ 5

def upperIntegrand (a z y : Rat) : Rat :=
  let h := 1 - a * (1 - y ^ 2)
  y ^ 2 * (4 * h ^ 3 * (1 - y ^ 2) + 4 * z * h ^ 3 - z ^ 2 * a * h * (1 + h))

theorem cleared_residual_identity (a p S : Rat) (ha : a ≠ 0) :
    clearedResidual a p (2 / a - (4 + 12 * p) / 5) S = a ^ 2 * S ^ 2 * Qpoly a p S := by
  unfold clearedResidual Qpoly
  grind

theorem lower_poly_eq (S : Rat) :
    clearedResidual (1 / 100) 0 (1989 / 10) S = S * lowerPoly S := by
  unfold clearedResidual lowerPoly
  grind

theorem lower_poly_pos (S : Rat) (hS0 : 0 ≤ S) (hS1 : S ≤ 1) :
    (328168701 / 250000000000 : Rat) ≤ lowerPoly S := by
  unfold lowerPoly
  have h1mS : 0 ≤ 1 - S := by grind
  have hS_ge_S2 : S ^ 2 ≤ S := by
    have h := Rat.mul_nonneg hS0 h1mS
    grind
  have hS2_nonneg : 0 ≤ S ^ 2 := by
    have h := Rat.mul_nonneg hS0 hS0
    grind
  have hS3_nonneg : 0 ≤ S ^ 3 := by
    have h := Rat.mul_nonneg hS0 hS2_nonneg
    grind
  have hS4_nonneg : 0 ≤ S ^ 4 := by
    have h := Rat.mul_nonneg hS2_nonneg hS2_nonneg
    grind
  have hS5_nonneg : 0 ≤ S ^ 5 := by
    have h := Rat.mul_nonneg hS0 hS4_nonneg
    grind
  have hS2_le_1 : S ^ 2 ≤ 1 := by
    have h := Rat.mul_nonneg hS0 (show 0 ≤ 1 + S by grind)
    have h2 : S ^ 2 ≤ S := hS_ge_S2
    grind
  have hS4_le_1 : S ^ 4 ≤ 1 := by
    have h := Rat.mul_nonneg (show 0 ≤ 1 - S ^ 2 by grind) (show 0 ≤ 1 + S ^ 2 by grind)
    grind
  grind

theorem upper_integrand_eq (y : Rat) :
    upperIntegrand (1 / 100) (1993 / 10) y =
      upperPolyEven 0 (-512981469 / 100000000) (391989079 / 50000000)
        (8062391 / 100000000) (-967 / 2500000) (-1 / 250000) y := by
  unfold upperIntegrand upperPolyEven
  grind

theorem upper_moment_neg :
    momentEval 0 (-512981469 / 100000000) (391989079 / 50000000)
        (8062391 / 100000000) (-967 / 2500000) (-1 / 250000) = -353288027 / 2707031250 ∧
      momentEval 0 (-512981469 / 100000000) (391989079 / 50000000)
        (8062391 / 100000000) (-967 / 2500000) (-1 / 250000) < 0 := by
  unfold momentEval
  grind

theorem h_sub_D_pos (a S : Rat) (ha0 : 0 < a) (ha1 : a < 1) (hS0 : 0 < S) (hS1 : S ≤ 1) :
    0 < (1 - a * S) - (1 - a * S) ^ 3 := by
  have haS_pos : 0 < a * S := Rat.mul_pos ha0 hS0
  have haS_le_a : a * S ≤ a := by
    have := Rat.mul_nonneg (show 0 ≤ a by grind) (show 0 ≤ 1 - S by grind)
    grind
  have hh_pos : 0 < 1 - a * S := by grind
  have h1mh_pos : 0 < 1 - (1 - a * S) := by grind
  have h1ph_pos : 0 < 1 + (1 - a * S) := by grind
  have hp1 : 0 < (1 - a * S) * (1 - (1 - a * S)) := Rat.mul_pos hh_pos h1mh_pos
  have hp2 : 0 < (1 - a * S) * (1 - (1 - a * S)) * (1 + (1 - a * S)) := Rat.mul_pos hp1 h1ph_pos
  have hid : (1 - a * S) - (1 - a * S) ^ 3 = (1 - a * S) * (1 - (1 - a * S)) * (1 + (1 - a * S)) := by grind
  grind

end PlateGroove

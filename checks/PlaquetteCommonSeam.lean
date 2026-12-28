import Mathlib

namespace TectYM.PlaquetteCommonSeam

theorem double_projection (B C o p : ℝ) :
    C*(-2+4*B)*o + B*(-2+4*C)*o + 8*B*C*p =
      -2*(B+C)*o + 8*(o+p)*B*C := by ring

theorem square_bracket (B C : ℝ) :
    (4*(B+C-1))^2 + (4:ℝ)^2 - (4*B)^2 - (4*C)^2 =
      32*(1-B)*(1-C) := by ring

theorem harmonic_rectangle (B C : ℝ) :
    2*B*C*(1+B)*(1+C)+(B+C)*(1+B)*(1+C)
    -2*B*(B+C)*(1+C)-2*C*(B+C)*(1+B) =
      (1-B)*(1-C)*(2*B*C+B+C) := by ring

theorem range_lower (B C : ℝ) (hb : 0 ≤ B) (hc : 0 ≤ C)
    (ub : B ≤ 1) (uc : C ≤ 1) :
    (B+C)*(1+B)*(1+C) ≤ 2*(2*B*C+B+C) := by
  have h : 0 ≤ B*(1-B)+C*(1-C)+B*C*(2-B-C) := by
    have h₁ : 0 ≤ 1-B := by linarith
    have h₂ : 0 ≤ 1-C := by linarith
    have h₃ : 0 ≤ 2-B-C := by linarith
    positivity
  linarith

theorem range_upper (B C : ℝ) (hb : 0 ≤ B) (hc : 0 ≤ C) :
    2*B*C+B+C ≤ (B+C)*(1+B)*(1+C) := by
  have h : 0 ≤ B^2+C^2+(B+C)*B*C := by positivity
  linarith

theorem rationalized (B C l d z : ℝ)
    (h : l^2+d*(B+C)*l=(2*d+z)*z*B*C) :
    (l*(B+C)-2*z*B*C)*(l*(B+C)+2*z*B*C+d*(B+C)^2) =
      z^2*B*C*(B-C)^2 := by
  linear_combination (B+C)^2 * h

theorem radical_numerator (B C d A : ℝ) :
    2*(d^2*(B-C)^2+4*A^2*B*C)*(4*A^2-2*d^2)
    -(2*d^2*(B-C)+4*A^2*C)*(-2*d^2*(B-C)+4*A^2*B) =
      16*A^2*(A^2-d^2)*B*C := by ring

theorem corner (o p h v a b : ℝ) :
    (o+p+512*(v-h))/64+256*(h+a^2/2-a*b)/8 =
      (o+p)/64+24*h+8*v+16*a^2-32*a*b := by ring

theorem coefficient_margin (v S m F : ℝ) (hv : 0 < v) (uv : v < 1/9)
    (hs : 2+18*v ≤ S) (hm : -(421/100)*v^2 ≤ m) (hf : 1/2 ≤ F) :
    4 < 4*S*F+32*m := by
  have hS : 0 < S := by linarith
  nlinarith [mul_nonneg hS.le (sub_nonneg.mpr hf),
    mul_lt_mul_of_pos_left uv hv]

end TectYM.PlaquetteCommonSeam

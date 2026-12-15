import Mathlib

noncomputable section
namespace TectYM.PlaquetteCurvatureAudit

/- Algebraic checks conditional on the operator and counting arguments. -/

theorem contour_budget (d e : ℝ) (hd : d = 1/45) (he : e = d/(7/32-d)) :
    4*d*(1+e)/(1-e) = 28/251 := by
  subst d
  subst e
  norm_num

theorem height_difference (x : ℝ) :
    (1+x)^4*(1+8*x+x^2) -
      (1+8*x+26*x^2+36*x^3+26*x^4+8*x^5+x^6) =
    x*(4+13*x+20*x^2+13*x^3+4*x^4) := by ring

theorem opposite_sum (x : ℝ) (hx : 0 < x) (hy : x < 1) :
    let u := x/(1-x)
    let v := x^2/(1-x^2)
    1+12*u+2*v+28*u^2+8*u*v+16*u^3+8*u^2*v =
      (1+x)^4*(1+8*x+x^2)/(1-x^2)^3 := by
  dsimp
  have hp : 0 < 1-x := by linarith
  have hq : 0 < 1-x^2 := by nlinarith
  field_simp
  ring

theorem adjacent_sum (x : ℝ) (hx : 0 < x) (hy : x < 1) :
    let u := x/(1-x)
    let v := x^2/(1-x^2)
    1+8*u+6*v+15*u^2+14*u*v+7*v^2+8*u^3+6*u^2*v+8*u*v^2+2*v^3 =
      (1+8*x+26*x^2+36*x^3+26*x^4+8*x^5+x^6)/(1-x^2)^3 := by
  dsimp
  have hp : 0 < 1-x := by linarith
  have hq : 0 < 1-x^2 := by nlinarith
  field_simp
  ring

theorem quotient_error (r t u v d : ℝ)
    (h : 127/128 ≤ r) (hd : 0 ≤ d)
    (hu : |u-v| ≤ d) (hv : |v-r*t| ≤ d/4) :
    |u/r-t| ≤ 2*d := by
  have hr : 0 < r := by linarith
  have heq : u/r-t = (u-r*t)/r := by field_simp
  rw [heq, abs_div, abs_of_pos hr, div_le_iff₀ hr]
  apply abs_le.mpr
  constructor <;> nlinarith [(abs_le.mp hu).1, (abs_le.mp hu).2,
    (abs_le.mp hv).1, (abs_le.mp hv).2]

theorem grid_comparison (x y z d f w : ℝ) (hw : 0 < w)
    (ha : |x-y*w/2| ≤ 16*f*w^2) (hb : |y-z| ≤ 2*d) :
    |2*x/w-z| ≤ 32*f*w+2*d := by
  rw [abs_le]
  constructor
  · rw [le_sub_iff_add_le, le_div_iff₀ hw]
    nlinarith only [(abs_le.mp ha).1, mul_le_mul_of_nonneg_right (abs_le.mp hb).1 hw.le]
  · rw [sub_le_iff_le_add, div_le_iff₀ hw]
    nlinarith only [(abs_le.mp ha).2, mul_le_mul_of_nonneg_right (abs_le.mp hb).2 hw.le]

end TectYM.PlaquetteCurvatureAudit

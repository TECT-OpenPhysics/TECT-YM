import Mathlib

noncomputable section
namespace TectYM.PlaquetteDoubleSeam

theorem parity (x y : ℝ) :
    1-x-y+x*y=(1-x)*(1-y) := by ring

theorem seam_product (r a c d : ℝ) :
    r*max c d-a^2 = r*(r-2*a+c) - (r-a)^2 + r*max 0 (d-c) := by
  rcases le_total d c with h|h
  · rw [max_eq_left h, max_eq_left (sub_nonpos.mpr h)]
    ring
  · rw [max_eq_right h, max_eq_right (sub_nonneg.mpr h)]
    ring

theorem time_feedback (j u : ℝ) :
    (j*u+u*j)-u*j+j^2+j^2-j*j = j*u+j^2 := by ring

theorem product_lead (u : ℝ) :
    32+64*u+128*u^2-(4+8*u)^2 = 16+64*u^2 := by ring

theorem margin (u w e : ℝ) (hw : 0 < w) (he : -w < e) :
    15*w < (16+64*u^2)*w + e := by
  nlinarith [mul_nonneg (sq_nonneg u) hw.le]

theorem ordered (r a c d w : ℝ) (hr : 0 ≤ r)
    (h : 15*w < r*c-a^2) : 15*w < r*max c d-a^2 := by
  exact lt_of_lt_of_le h (sub_le_sub_right (mul_le_mul_of_nonneg_left
    (le_max_left c d) hr) _)

end TectYM.PlaquetteDoubleSeam

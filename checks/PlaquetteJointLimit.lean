import Mathlib

noncomputable section
namespace TectYM.PlaquetteJointLimit

/- Scalar and finite sum identities. Analytic estimates are separate. -/

theorem log_loss (x y d : ℝ) (hx : 127/128 ≤ x) (hy : 127/128 ≤ y)
    (hd : |x-y| ≤ d) :
    |Real.log x - Real.log y| ≤ 128/127*d := by
  have h (a b : ℝ) (ha : 127/128 ≤ a) (hb : 127/128 ≤ b) (ht : a-b ≤ d) :
      Real.log a - Real.log b ≤ 128/127*d := by
    have ha' : 0 < a := by linarith
    have hb' : 0 < b := by linarith
    have hd' : 0 ≤ d := (abs_nonneg _).trans hd
    rw [← Real.log_div ha'.ne' hb'.ne']
    refine (Real.log_le_sub_one_of_pos (div_pos ha' hb')).trans ?_
    rw [sub_le_iff_le_add, div_le_iff₀ hb']
    nlinarith [mul_le_mul_of_nonneg_right hb hd']
  apply abs_le.mpr
  constructor
  · linarith [h y x hy hx (by linarith [(abs_le.mp hd).1])]
  · exact h x y hx hy (abs_le.mp hd).2

theorem shift_factor (n a e f : ℝ) :
    Real.exp (n*a*e) * Real.exp (-(n*a*f)) =
    Real.exp (-(n*a*(f-e))) := by
  rw [← Real.exp_add]
  congr 1
  ring

theorem scaled_quartic (n p c : ℝ) (hn : 0 < n) :
    c*(Real.sqrt n*p)^4/n = n*c*p^4 := by
  rw [mul_pow, show Real.sqrt n ^ 4 = n^2 by
    rw [show 4 = 2 * 2 by rfl, pow_mul, Real.sq_sqrt hn.le]]
  field_simp

theorem correction_remainder (w u h j r : ℝ) :
    (w+u+h)*(1-j+r) - (w+u-w*j) =
    h - (u+h)*j + (w+u+h)*r := by ring

theorem first_shell (x : ℝ) :
    (1+2*x)^3 - 1 - 6*x = 12*x^2 + 8*x^3 := by ring

theorem scale_volume (n d N : ℝ) (hn : 0 < n) (hd : 0 < d) (hN : 0 < N) :
    (Real.sqrt (n*d/N^2))^3 * N^3 = (Real.sqrt (n*d))^3 := by
  rw [Real.sqrt_div (mul_pos hn hd).le, Real.sqrt_sq hN.le, ← mul_pow,
      div_mul_cancel₀ _ hN.ne']

end TectYM.PlaquetteJointLimit

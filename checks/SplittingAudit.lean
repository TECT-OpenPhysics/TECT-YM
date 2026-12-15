import Mathlib

noncomputable section
namespace TectYM.SplittingAudit

/- Scalar consequences only. The operator, time summation and Haar
arguments are given separately. The variables for the rates are real. -/

theorem symmetric_cost (b r : ℝ) (hb : b ≠ 0) (hr : b - r ≠ 0) :
    (b+r)/(4*b) + (b+r)^2/(4*b*(b-r)) = (b+r)/(2*(b-r)) := by
  field_simp
  ring

theorem response (x y b : ℝ)
    (hx : 1-x ≠ 0) (hy : 1-y ≠ 0) (hb : 1-b ≠ 0) :
    (1+x)/(8*(1-x)) + 3*(1+y)/(8*(1-y)) - (1+b)/(2*(1-b)) =
    x/(4*(1-x)) + 3*y/(4*(1-y)) - b/(1-b) := by
  field_simp
  ring

theorem lower (x : ℝ) (h : 0 ≤ x) (u : x ≤ 1/9) :
    x/2 ≤ 3*(x*(1-3*x)/(4*(1-x^2))) := by
  have z : 0 < 4*(1-x^2) := by nlinarith
  rw [← mul_div_assoc]
  apply (le_div_iff₀ z).2
  nlinarith [mul_nonneg h (sq_nonneg x)]

theorem cube (V : ℝ) (h : 0 < V) :
    3 * (4 / V) * (2 * 2) * (V * ((1/2)^5 * 2 * (1/2)^6)) = 3/64 := by
  field_simp
  ring

theorem contour :
    (216 * 64 / 5 : ℝ) * (4/3)^4 / 2^17 = 1/15 ∧
    (10 : ℝ) * (1/15) < 1 ∧
    (1 : ℝ)/10 < 1 - 9/16 := by
  norm_num

theorem relative (s t c : ℝ) (hs : s^2 ≤ 1 / 2^124) (hc : t^2/128 ≤ c) :
    2^73*t^2*s^4 + 2^101*s^6 ≤ (c*s^2 + 3/64*s^4)/2^18 := by
  have p := mul_le_mul_of_nonneg_right hs (show 0 ≤ t^2*s^2 by positivity)
  have q := mul_le_mul_of_nonneg_right hs (show 0 ≤ s^4 by positivity)
  have r := mul_le_mul_of_nonneg_right hc (sq_nonneg s)
  nlinarith only [p, q, r, show 0 ≤ t^2*s^2 by positivity, show 0 ≤ s^4 by positivity]

end TectYM.SplittingAudit

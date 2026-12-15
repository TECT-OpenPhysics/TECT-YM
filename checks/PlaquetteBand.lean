import Mathlib

noncomputable section
namespace TectYM.PlaquetteBand

/- Scalar consequences. Inputs from the harmonic analysis, chart,
spectral projections and limiting arguments need separate review. -/

theorem harmonic (k a : ℝ) (hk : 0 ≤ k)
    (ha : 0 ≤ a) (hu : a ≤ 3*k^2/4) :
    a^2 ≤ 9*k^4/16 := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr hu)
    (show 0 ≤ 3*k^2/4 + a by positivity)]

theorem radius_loss (r J d : ℝ) (hr : 0 < r) (ht : r ≤ 2)
    (hj : 0 ≤ J) (hd : d ≤ 6144 + 12288*J - 32768*J/r) :
    d ≤ 6144 := by
  have h : 16384*J ≤ 32768*J/r := by
    apply (le_div_iff₀ hr).2
    nlinarith only [mul_le_mul_of_nonneg_left ht hj]
  linarith

theorem fixed_control (x e : ℝ) (h : x ≤ 3*x/4 + e) :
    x ≤ 4*e := by linarith

theorem band_gap (b x y : ℝ) (hx : b-b/128 ≤ x)
    (hy : y ≤ 9*b/16+b/128) :
    27*b/64 ≤ x-y := by linarith

theorem cauchy_weight (w s H : ℝ) (hs : 0 ≤ s) (hh : s < H)
    (hr : 2147483648*s ≤ H)
    (hw : |w-1/4| ≤ 16777216*s/(H-s)) :
    1/8 ≤ w := by
  have h : 16777216*s/(H-s) ≤ 1/8 := by
    apply (div_le_iff₀ (sub_pos.mpr hh)).2
    linarith
  linarith [(abs_le.mp (le_trans hw h)).1]

theorem visible_top (x y a b R : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : 1/8 ≤ a) (hb : 1/8 ≤ b) (hr : 0 ≤ R) :
    max x y / 24 ≤ a*x/3 + 2*b*y/3 + R := by
  have h := mul_le_mul_of_nonneg_right ha hx
  have g := mul_le_mul_of_nonneg_right hb hy
  rcases le_total x y with hxy | hyx
  · rw [max_eq_right hxy]
    linarith
  · rw [max_eq_left hyx]
    linarith

end TectYM.PlaquetteBand

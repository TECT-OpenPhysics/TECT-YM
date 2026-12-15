import Mathlib

noncomputable section
namespace TectYM.MomentumBand

/- Scalar implications. Operator and thermodynamic inputs are analytic. -/

theorem character_cost (a b c d : ℝ) :
    (a*c+b*d)+(a*d+b*c) = (a+b)*(c+d) := by ring

theorem band_gap (u d b : ℝ) (hb : 0 < b)
    (hu : 127/128 ≤ u/b) (hd : d/b ≤ 73/128) :
    27*b/64 ≤ u-d := by
  have x := (le_div_iff₀ hb).mp hu
  have y := (div_le_iff₀ hb).mp hd
  linarith

theorem weight (w e : ℝ) (he : 0 ≤ e)
    (h : 1/4-e ≤ (73/128)*(1/4+e)+(1+e/2^23-73/128)*w) :
    1/4-4*e ≤ w := by
  by_contra! hlt
  have hpos : 0 < 1+e/2^23-73/128 := by linarith
  have hmul := mul_lt_mul_of_pos_left hlt hpos
  nlinarith [sq_nonneg e]

theorem momentum_gap (u d r f : ℝ)
    (h : u-d = f) (hr : r ≤ f/8) :
    3*f/4 ≤ (u-r)-(d+r) := by linarith

theorem diagonal (a b : ℝ) (ha : 0 ≤ a) :
    12*(a+b)/16 ≤ (8*a+6*b)/8 := by linarith

theorem survives (f x y : ℝ) (hf : 0 < f)
    (hx : f/16 - f/2^17 ≤ x)
    (hy : y ≤ f/2^17) :
    0 < x-y := by
  linarith

end TectYM.MomentumBand

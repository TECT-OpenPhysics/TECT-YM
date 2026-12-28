import Mathlib

/- Scalar controls only. No analytic Wilson inputs are formalized here. -/
namespace TectYM.PlaquettePiStrip

theorem scalar_part (l b c : ℝ) :
    (l + b + c)^2 + (l + 2)^2 - (l + b + 1)^2 - (l + 1 + c)^2 =
    2 * (1 - b) * (1 - c) := by ring

theorem compression (p q m t a : ℝ) :
    p + 4*m*(2-t) + (q + 4*m*(t-2+2*a)) = p+q+8*m*a := by ring

theorem harmonic (b c : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c) (hp : 0 < b+c) :
    b*c/(b+c) + 1/2 - b/(1+b) - c/(1+c) =
    (1-b)*(1-c)*(b+c+2*b*c)/(2*(b+c)*(1+b)*(1+c)) := by
  have hn : b+c ≠ 0 := ne_of_gt hp
  have hn' : 1+b ≠ 0 := by linarith
  have hn'' : 1+c ≠ 0 := by linarith
  field_simp
  <;> ring

theorem reserve_polynomial (b c : ℝ) :
    2*(b+c+2*b*c)-(b+c)*(1+b)*(1+c) =
    b*(1-b) + c*(1-c) + b*c*(2-b-c) := by ring

theorem chain (b c : ℝ) :
    2*(c^2/(b+c)^2)*(b^2/(b+c)^2) =
    (b*c/(b+c))*(2*b*c/(b+c)^3) := by
  simp only [div_eq_mul_inv, ← inv_pow]
  ring

theorem slope (a u h : ℝ) :
    (a^2*h + 2*u^2)^2 - a^2*(a^2*h^2 + 4*u^2*h) = 4*u^4 := by ring

theorem curvature (a u h : ℝ) (hh : 0 ≤ h) :
    4*u^4*h ≤ (a^2*h + 2*u^2)*(a^2*h^2 + 4*u^2*h)/2 := by
  have hn : 0 ≤ a^4*h^3 + 6*a^2*h^2*u^2 := by positivity
  linarith

theorem pair_root (x y z r : ℝ) (hr : r^2 = ((x-y)/2)^2 + z) :
    ((x+y)/2+r-x)*((x+y)/2+r-y) = z := by
  linarith

theorem margin (d u a m e : ℝ) (hd : 0 < d) (hu : 0 ≤ u)
    (ha : 2*d ≤ a) (hm : -(52/1000)*d ≤ m)
    (he : e ≤ 12/1000*(d+u)) :
    d + u/4 < 4*(3*a/8 + u/12 + 8*m - e) := by
  linarith

end TectYM.PlaquettePiStrip

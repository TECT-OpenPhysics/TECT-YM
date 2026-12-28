import Mathlib

/- Scalar checks. The analytic inputs are outside this file. -/
namespace TectYM.PlaquetteAllCommon

theorem lead_cubic (a b c x : ℝ) :
    (x+a)*(x+b)*(x+c)-a*b*(x+c)-a*c*(x+b)-b*c*(x+a)-2*a*b*c =
    x^2*(x+a+b+c)-4*a*b*c := by ring

theorem scalar_bracket (l b c : ℝ) :
    (l+b+c)^2+(l+2)^2-(l+b+1)^2-(l+c+1)^2 = 2*(1-b)*(1-c) := by ring

theorem relative_pencil (z n d e : ℝ) (hd : d ≠ 0) :
    d*(z-n+z*(1/d^2-1)-e/d^2)*d = z-d*n*d-e := by
  field_simp
  ring

theorem variation (p t z r : ℝ) :
    z*p-r*t = (z-r)*p + r*(p-t) := by ring

theorem two_edges (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hz : 1/2 ≤ z) : 4000*x*y ≤ 8000*x*y*z := by
  nlinarith [mul_le_mul_of_nonneg_left hz (mul_nonneg hx hy)]

theorem inner_coefficient (v s m : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1/9)
    (hs : 2+18*v ≤ s) (hm : -(421/100)*v^2 ≤ m) :
    14/5 ≤ 7/5*s+32*m := by
  have h : 0 ≤ v*(1/9-v) := mul_nonneg hv (sub_nonneg.mpr hv')
  linarith

theorem inner (d p q : ℝ) (hd : 0 < d) (hp : 0 ≤ p)
    (hq : 999/1000*p ≤ q) :
    279/100*d+595/1000*p < 14/5*d+3/5*q-144/100000*(q+d) := by
  linarith

theorem outer (d p q : ℝ) (hd : 0 < d)
    (hq : 999/1000*p ≤ q) (hc : d ≤ (235/10000000000)*p) :
    279/100*d+58/100*p < 16/27*q-400002*d := by
  linarith

theorem scale (a t s : ℝ) (ht : 0 < t) (hs : 0 < s)
    (h : s ≤ t / 10000000000) (ha : t^2/600 ≤ a) :
    s^4/256 ≤ (235/(10:ℝ)^22)*(s^2*a) := by
  have hm : 600 * s^2 ≤ (235/(10:ℝ)^22) * 256 * t^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ t/10000000000+s by positivity)]
  have hk : s^2/256 ≤ (235/(10:ℝ)^22) * a := by linarith
  linarith [mul_le_mul_of_nonneg_left hk (sq_nonneg s)]

end TectYM.PlaquetteAllCommon

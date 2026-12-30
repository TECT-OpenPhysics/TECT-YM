import Mathlib

namespace PlaquetteOptimumCheck

theorem common (q : ℝ) :
    (q/3-1)-2*(q/2-1) = 1-2*q/3 := by ring

theorem transverse (q : ℝ) :
    let p := q/3-1
    let d := -q*p/9
    let b := q^2/9-q/3
    let r := q*p^2/27-q*d/9
    let s := q*p/9-q*b/9-2*q^2*p/27
    4*(3*r+s) = 4*q^2*(3-q)/81 := by
  dsimp
  ring

theorem switchDifference (v : ℝ) :
    8*v*(3-v)/27-4*(v-1) = -4*(2*v^2+21*v-27)/27 := by ring

theorem reduction (a b x y z r s t u : ℝ) (ha : a ≠ 0) :
    a*((x-r*s/a)*(y-t*u/a)-(z-r*u/a)*(b-t*s/a)) =
    a*(x*y-z*b)-x*t*u-y*r*s+z*t*s+b*r*u := by
  field_simp
  ring

theorem angular (h k a : ℝ) :
    (h*a-h*(1-a))^2 + 4*k^2*a*(1-a) =
    h^2+4*(k^2-h^2)*a*(1-a) := by ring

theorem direction (h k a : ℝ) (hh : 0 < h) (hk : h < k)
    (ha : 0 ≤ a) (hb : a ≤ 1) :
    h^2 ≤ h^2+4*(k^2-h^2)*a*(1-a) := by
  have d : 0 < k^2-h^2 := by nlinarith
  have y : 0 ≤ 1-a := by linarith
  exact le_add_of_nonneg_right (by positivity)

theorem balanced (a : ℝ) : a*(1-a) ≤ 1/4 := by nlinarith [sq_nonneg (a-1/2)]

theorem restoring (h k g c : ℝ) :
    4*((h+k)/2-c+g)-4*(h-c+g) = 2*(k-h) := by ring

theorem origin (e r z x y : ℝ) (he : e ≥ 13/10*z)
    (hr : r ≥ e+3/10*x+1/10*y) (hx : 0 ≤ x) :
    r ≥ 13/10*z+(x+y)/10 := by linarith

theorem uniform (u v w a b : ℝ) (hw : 0 ≤ w)
    (ha : a ≤ u) (hb : b ≤ v) :
    w*min a b ≤ w*min u v := by
  exact mul_le_mul_of_nonneg_left (min_le_min ha hb) hw

end PlaquetteOptimumCheck

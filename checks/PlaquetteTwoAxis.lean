import Mathlib

noncomputable section
namespace TectYM.PlaquetteTwoAxis

/- Scalar identities and implications used by the two-axis comparison. -/

theorem secular_subtract (f a b x y p q : ℝ)
    (e : f - a - b + 3 = x*(a-f) + y*(b-f))
    (hp : p = 3-a) (hq : q = 3-b) :
    (1+x+y)*(f-a-b+3) = x*q + y*p := by
  rw [hp, hq]
  linarith

theorem lower_barrier (b c d e p q : ℝ)
    (hb : 0 ≤ b) (hc : 0 ≤ c)
    (he : e ≤ b*(q-e)+c*(p-e))
    (hd : (1+b+c)*d = b*q+c*p) : e ≤ d := by
  apply le_of_mul_le_mul_left _ (show 0 < 1+b+c by linarith)
  linarith

theorem shared_margin (x y h : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hh : 0 ≤ h) (ht : x+y ≤ 2) :
    h*x*y*(2-x-y)/20 ≤
      (2*h*x*(1-x)/9)*(7*y/30) + (2*h*y*(1-y)/9)*(7*x/30) := by
  have u := mul_nonneg (mul_nonneg (mul_nonneg hh hx) hy)
    (show 0 ≤ 2-x-y by linarith)
  linarith

theorem logarithm (x y u : ℝ) :
    let g := fun t : ℝ => -16*u*t*(3-t)-8*u^2*(3-t)^2
    g (x+y) - g x - g y + g 0 = (32*u-16*u^2)*x*y := by
  dsimp
  ring

theorem full_plane (a w : ℝ) (hw : 0 < w) (ha : a ≤ 1000*w) :
    9*w < 159*w/10-6*(a+w)/1000 := by linarith

theorem central_square (a w t : ℝ) (ha : 0 ≤ a) (hw : 0 < w)
    (ht : t ≤ 1) :
    18*(a+w)/100 < 19*a*(2-t)/100 + 159*w/10-6*(a+w)/1000 := by
  nlinarith [mul_nonneg ha (sub_nonneg.mpr ht)]

end TectYM.PlaquetteTwoAxis

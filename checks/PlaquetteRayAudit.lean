import Mathlib

/- Algebraic steps in the joint Wilson limit audit. -/
namespace PlaquetteRayAudit

theorem symmetricWeight (x : ℝ) (hx : x ≠ 1) :
    (1+x)/4 + (1+x)^2/(4*(1-x)) = 1/2 + x/(1-x) := by
  have h : 1-x ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  field_simp
  ring

theorem vacuum (b : ℝ) (h : b ≠ 1) :
    (b+1)/(2*(b-1)) + (1+b)/(2*(1-b)) = 0 := by
  have h1 : 1-b ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  have h2 : b-1 ≠ 0 := sub_ne_zero.mpr h
  field_simp
  ring

theorem projectCube :
    (2:ℝ)^8 / (2^12 * 2^4) = 1 / 256 := by norm_num

theorem planeSlope (q m l : ℝ) (h : 3*l = 3*(q-m) - (3-m)*q) :
    l = m*(q/3-1) := by
  linear_combination h/3

theorem planeSecond (q m l b : ℝ) (hl : l = m*(q/3-1))
    (hb : 3*b = (q-m-l)*l) : b = q*m*(3-m)*(q-3)/27 := by
  subst l
  linear_combination hb/3

theorem polarize (q : ℝ) :
    4*(q*2*(3-2)*(q-3)/27 - 2*(q*1*(3-1)*(q-3)/27)) =
    8*q*(3-q)/27 := by ring

theorem flux (p q y f : ℝ) (hy : y < 1) :
    p * (q - 1 - (f - (1+(q-1)*y))/(1-y)) = p * (q-f)/(1-y) := by
  have h : 1-y ≠ 0 := by linarith
  field_simp
  ring

theorem lossSplit (a b d c u v j k s t : ℝ)
    (ha : u*a = j) (hb : v*b = k) (hd : c*d = s+t) :
    c*(a+b-d) = a*(c-u)+b*(c-v)+(j-s)+(k-t) := by
  linear_combination ha + hb - hd

theorem strictLoss (a d c : ℝ) (he : c*a = 1) (hc : 0 < c)
    (h : c*d < 2) : 0 < a+a-d := by
  apply pos_of_mul_pos_right _ hc.le
  nlinarith

theorem corner (q : ℝ) (hq : q < 2) :
    4*(0-(q/2-1))/(1-q/2) = 4 := by
  apply (div_eq_iff (by linarith : 1-q/2 ≠ 0)).2
  ring

end PlaquetteRayAudit

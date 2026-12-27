import Mathlib

namespace TectYM.PlaquetteQTwoAudit

theorem congruence_form (x y z : ℝ) :
    (x+y+z)^2 - 2*(x^2+y^2+z^2) =
      x^2+y^2+z^2 - ((x-y)^2+(x-z)^2+(y-z)^2) := by
  ring

theorem imbalance (u v : ℝ) (hu : 0 ≤ u) (hu' : u ≤ 2) (hv : 1 ≤ v) :
    (16*v+12*u-u^3)^3 ≤
      27*v^2*(u+2*v)*(u^2+4*u*v+4)*(u^4-6*u^2+8*u*v+24) := by
  have h : 0 ≤ 2-u := sub_nonneg.mpr hu'
  have hw : 0 ≤ v-1 := sub_nonneg.mpr hv
  have cert : 0 ≤
      (u-1)^2*(u+2)^5*((u-4)^2+18) +
      6*(u+2)^3*(9*u^4+19*u^3+96*u*(2-u)+6*u+68)*(v-1) +
      3*(u+2)*(9*u^6+144*u^5+126*u^4+792*u^2*(2-u)+256*u^2+5536*u+544)*(v-1)^2 +
      2*(81*u^6+432*u^5+270*u^2*(2-u)*(2+u)+9288*u^2+13824*u+544)*(v-1)^3 +
      216*u*(u^4+40*u+32)*(v-1)^4 + 1728*u^2*(v-1)^5 := by positivity
  linarith only [cert]

theorem tangent (k : ℝ) (hk : 0 ≤ k) :
    k*(1+(4-k^2)/8) ≤ 2 := by
  have h : 0 ≤ (k-2)^2*(k+4) := by positivity
  linarith only [h]

theorem moment (y z : ℝ) (hy : 0 ≤ y) (hy' : y ≤ 1) (hz : z ≤ 1) :
    y/12 ≤ y*(1/2-y/3)*(1-z/2) := by
  have h : 0 ≤ y*((1-y)*(2-z)+(1-z)/2) :=
    mul_nonneg hy (add_nonneg (mul_nonneg (by linarith) (by linarith)) (by linarith))
  linarith only [h]

theorem diagonal_series (e : ℝ) :
    (1-2*e/3-4*e^2/27)^2+(1-2*e/3-4*e^2/27)-2*(1-e) =
      16*e^3/81+16*e^4/729 := by
  ring

theorem single_series (e : ℝ) :
    (1-e/3-4*e^2/27)^2+(1-e)*(1-e/3-4*e^2/27)-2*(1-e) =
      20*e^3/81+16*e^4/729 := by
  ring

theorem symmetric_weight (b r : ℝ) (hb : b ≠ 0) (hr : b-r ≠ 0) :
    (b+r)/(4*b)+(b+r)^2/(4*b*(b-r)) = (b+r)/(2*(b-r)) := by
  field_simp
  ring

end TectYM.PlaquetteQTwoAudit

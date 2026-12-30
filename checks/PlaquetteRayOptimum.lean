import Mathlib

namespace PlaquetteRayOptimum

theorem switch (v : ℝ) (hv : 0 ≤ v) :
    4*(1-v)/(1+v) - (16/27)*(1+3*v)/(1+v)^2 =
    4*(23-12*v-27*v^2)/(27*(1+v)^2) := by
  have hp : 0 < 1+v := by linarith
  field_simp
  ring

theorem uniqueRoot (v t : ℝ) (hv : 0 ≤ v) (ht : 0 ≤ t)
    (h : 23-12*t-27*t^2 = 0) :
    23-12*v-27*v^2 < 0 ↔ t < v := by
  have hpos : 0 < 12+27*(t+v) := by linarith
  have he : 23-12*v-27*v^2 = (t-v)*(12+27*(t+v)) := by
    linarith
  rw [he]
  constructor
  · intro hn
    by_contra! hg
    exact (not_lt_of_ge (mul_nonneg (sub_nonneg.mpr hg) hpos.le)) hn
  · intro hl
    exact mul_neg_of_neg_of_pos (sub_neg.mpr hl) hpos

theorem scale (u v : ℝ) : 2*u*v ≤ u^2+v^2 := by
  nlinarith [sq_nonneg (u-v)]

theorem contact (q k : ℝ) :
    k*(2-(q-1)*k)-(2+k-q) = (1-k)*((q-1)*k-(2-q)) := by
  ring

theorem invertLoss (a C Y q z A : ℝ)
    (h : a*C*(A-z*a-q*Y) = Y*(1-a)) :
    a*C*(A-z*a) = Y*(1-a+q*a*C) := by
  linarith

theorem slack (a C Y q z A : ℝ)
    (h : a*C*(A-z*a-q*Y) = Y*(1-a)) (ha : A = q+z) :
    (1-Y)*(A-z*a) = (1-z*a*C)*(A-z*a-q*Y) := by
  subst A
  linear_combination z*h

theorem increments (a b Y Z T M : ℝ) (h : b = Z*T) :
    a+b-M*Y*Z-a = Z*(T-M*Y) := by
  rw [h]
  ring

theorem edgeBound (q k s t L J M : ℝ) (hk : k ≤ 1)
    (hst : s+t ≤ 1) (hm : M ≤ q-1) :
    k-q+M+L+J+(1-k)*(s+t) ≤ L+J := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hk) (sub_nonneg.mpr hst)]

theorem edgeMaximum (z h q a Y L J : ℝ) (hq : 0 ≤ q)
    (hh : z*(1-h) ≤ L+J) (hj : J ≤ L) (hy : 1-Y ≤ (1-a)*L) :
    z*(1-h)+q*(1-Y) ≤ (2+q*(1-a))*L := by
  nlinarith [mul_le_mul_of_nonneg_left hy hq]

theorem strictCorner (q a M : ℝ) (hq : 3/2 ≤ q) (ha : 0 ≤ a)
    (hl : 1 ≤ (3-q)*a) (hm : M ≤ 1/6) : 1 < a+a-M := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hq) ha]

end PlaquetteRayOptimum

import Mathlib

noncomputable section
namespace TectYM.PlaquetteGlobalMinimum

/- Finite scalar steps. The physical operator hypotheses are external. -/

theorem face_loss (x y z : ℝ) :
    (1-x*y)+(1-x*z) =
    ((1-x^2)+(1-y^2)+(1-z^2)+(1-x^2)+(x-y)^2+(x-z)^2)/2 := by ring

theorem signed_defect (c e d : ℝ) (hc : 0 ≤ c) (hu : c ≤ 1)
    (he : |e| ≤ d) (ha : 0 ≤ d) (hb : d ≤ 1) :
    |c+e| ≤ 1+e-(1-2*d)*(1-c) := by
  apply abs_le.mpr
  constructor
  · nlinarith [(abs_le.mp he).1]
  · nlinarith

theorem row_bound (f s t : ℝ) (hf : 0 ≤ f)
    (ht : s/2 ≤ t) :
    (1/6-16/16384)*f*s ≤
      (f/3-2*f/16384)*t - 15*f*s/16384 := by
  have h : 0 ≤ f/3-2*f/16384 := by linarith
  nlinarith only [mul_le_mul_of_nonneg_left ht h]

theorem log_margin (f w s : ℝ) (hf : 0 ≤ f) (hw : 0 ≤ w) (h : w ≤ 10*s) :
    f*w/64 ≤ 128/129*((1/6-16/16384)*f*s) := by
  nlinarith only [mul_le_mul_of_nonneg_left h hf, mul_nonneg hf hw]

theorem seam_block (u v h z : ℝ) :
    (z-u-h)*(z-v-h)-h^2 = (z-u)*(z-v)-h*((z-u)+(z-v)) := by ring

theorem overlap_bound (x w c : ℝ) (hx : 0 ≤ x) (hw : 6/25 ≤ w)
    (hc : x*w ≤ c) : x ≤ 25/6*c := by
  nlinarith

end TectYM.PlaquetteGlobalMinimum

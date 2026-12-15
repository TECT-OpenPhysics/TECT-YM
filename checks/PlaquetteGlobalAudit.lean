import Mathlib

noncomputable section
namespace TectYM.PlaquetteGlobalAudit

/- Conditional scalar steps only. No operator or measure hypotheses inferred. -/
theorem second_minor (u v h x y : ℝ) :
    (u+h*x^2)*(v+h*y^2)-(h*x*y)^2 =
    u*v+h*(u*y^2+v*x^2) := by ring

theorem stiffness (q s y : ℝ) (ha : s-y ≤ q) (hb : 2*y ≤ q) :
    2*s/3 ≤ q := by linarith

theorem pair_slack (m r c : ℝ) (hr : |r| ≤ m) (hl : 0 ≤ c) (hu : c ≤ 1) :
    m-r ≤ 2*(m-c*r) := by
  have hp : 0 ≤ m+r := by linarith [(abs_le.mp hr).1]
  have hm : 0 ≤ m-r := by linarith [(abs_le.mp hr).2]
  have hc0 : 0 ≤ 1-c := by linarith
  nlinarith only [mul_nonneg hc0 hp, mul_nonneg hl hm]

theorem form_margin (z : ℝ) (hz : 0 ≤ z) :
    11/50*z ≤ ((1/3-2/16384)*(2/3)-26/16384)*z := by linarith

theorem physical_margin (f s w : ℝ) (hf : 0 ≤ f) (hw : 0 ≤ w)
    (h : w ≤ 10*s) :
    f*w/46 ≤ 128/129*(11/50*f*s) := by
  nlinarith only [mul_le_mul_of_nonneg_left h hf, mul_nonneg hf hw]

theorem window_factor (w r q : ℝ) (hq : 0 < q) :
    w * (4*q^2/3)*r^3 / (2*q^2)^3 * (3*q/4) =
    w*r^3/(2*q)^3 := by
  field_simp

end TectYM.PlaquetteGlobalAudit

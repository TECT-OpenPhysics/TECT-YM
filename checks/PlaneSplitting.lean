import Mathlib

noncomputable section
namespace TectYM.PlaneSplitting

/- Scalar checks. The harmonic projections, graph bounds and physical
normalization in the accompanying argument are analytic inputs. -/

theorem vacuum_cancel (b : ℝ) (hb : 0 < b) (hu : b < 1) :
    (1/2 + 1/(b-1)) + (1/2 + b^2/(b-b^2)) = 0 := by
  have h2 : 1-b ≠ 0 := by linarith
  rw [show b-b^2 = b*(1-b) by ring, show b-1 = -(1-b) by ring]
  field_simp [h2, ne_of_gt hb]
  ring

theorem shared_pair (q r u : ℝ) :
    3 * (-(1/2+u) + (1/2+q)/4 + 3*(1/2+r)/4) =
    3 * (q/4+3*r/4-u) := by ring

theorem positive_term (x t v : ℝ)
    (hx : 0 ≤ x) (hu : x ≤ (13/40)^2) (hl : t^2 ≤ 25*x) (hv : 0 ≤ v) :
    t^2/128 ≤ 3*(x/(4*(1-x)) + v - x^2/(1-x^2)) := by
  have ha : 0 < 1-x := by linarith
  have hb : 0 < 1-x^2 := by nlinarith
  have hq : x/4 ≤ x/(4*(1-x)) := by
    apply (le_div_iff₀ (by positivity : 0 < 4*(1-x))).2
    nlinarith
  have hr : x/(1-x^2) ≤ 1/8 := by
    apply (div_le_iff₀ hb).2
    nlinarith
  have hm := mul_le_mul_of_nonneg_left hr hx
  rw [← mul_div_assoc, ← sq] at hm
  linarith

theorem complementary_graphs (d : ℝ) (hd : d ≤ 9/100) :
    16/7*d*(3/2)^2 < 1/2 ∧ 32/7*d*(3/2) < 1 ∧ 3*d < 1/3 := by
  constructor
  · linarith
  constructor <;> linarith

theorem remainder (s t q : ℝ) (hs : s^2 ≤ 1/(2^124))
    (hq : t^2/128 ≤ q) :
    2^77*t^2*s^4 + 2^109*s^6 ≤ (q*s^2 + 3/64*s^4)/512 := by
  have h := mul_le_mul_of_nonneg_left hs (show 0 ≤ t^2*s^2 by positivity)
  have g := mul_le_mul_of_nonneg_left hs (show 0 ≤ s^4 by positivity)
  have f := mul_le_mul_of_nonneg_right hq (sq_nonneg s)
  nlinarith only [h, g, f, show 0 ≤ t^2*s^2 by positivity, show 0 ≤ s^4 by positivity]

theorem amplitude (u d f : ℝ) (hu : 0 < u) (hh : u ≤ 129/128)
    (hf : 0 ≤ f) (hg : 511/512*f ≤ u-d) :
    d/u ≤ 1-(128/129)*(511/512)*f := by
  apply (div_le_iff₀ hu).2
  nlinarith only [hg, mul_le_mul_of_nonneg_right hh hf]

end TectYM.PlaneSplitting

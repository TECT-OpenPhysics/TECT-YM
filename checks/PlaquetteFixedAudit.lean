import Mathlib

/- Local algebra for the fixed-coupling review. Analytic hypotheses,
   spectral identification and the finite grid calculation are separate. -/
namespace PlaquetteFixedAudit

theorem meanStart (a b c m : ℝ) (h : a + b + c = 3*m) :
    m^2 * (a+b+c+m) - 4*a*b*c = 4*(m^3-a*b*c) := by
  rw [h]
  ring

theorem scalarFeedback (x t : ℝ) (ht : 0 ≤ t)
    (h : x ≤ (1 + 34/200)^2*t+(34/200)^2*x) :
    x ≤ 3*t/2 := by
  linarith

theorem derivativeSigns (a b : ℝ) (ha : a = 4/27) (hb : b = 4/81) :
    4*(a/2-b) = 8/81 ∧ -4*b < 0 := by
  rw [ha, hb]
  norm_num

theorem rectangleIdentity (b c : ℝ) :
    2*(2*b*c+b+c) - (b+c)*(1+b)*(1+c) =
      b*(1-b)*(1+c) + c*(1-c)*(1+b) := by
  ring

theorem transverseGain (b c : ℝ) (hb : 3/8 ≤ b) (hc : c ≤ 1)
    (hu : b ≤ 1) : (b+c)*(1+b) ≤ 8*b := by
  nlinarith [mul_nonneg (show 0 ≤ 2-(b+c) by linarith)
                          (show 0 ≤ 1+b by linarith)]

theorem localPassage (v r z s : ℝ) (hr : z + v/400 ≤ r)
    (hs : s-z ≤ v/2000) : s + v/500 ≤ r := by
  linarith

theorem distantCompetitor (n r c : ℝ) (hn : 36 ≤ n)
    (hr : 36/10000*n^2 ≤ r) (hc : c ≤ 442/1000*10) :
    1/25 < r-c := by
  nlinarith [sq_nonneg (n-36)]

theorem localCompetitor (v h : ℝ) (hv : 4 ≤ v)
    (hh : 26/1000*v ≤ h) : 1/25 < h := by
  linarith

theorem slopeAfterAverage (s e : ℝ) (hl : 368/1000 < s)
    (hu : s < 441/1000) (he : |e| ≤ 1/10^9) :
    184/1000-1/10^9 < s/2+e ∧ s/2+e < 221/1000 := by
  obtain ⟨el, eu⟩ := abs_le.mp he
  constructor <;> linarith

theorem tinyShift (v : ℝ) (hv : v = 1/10^10) :
    16/27*v*v - 1/10^18 < 0 := by
  rw [hv]
  norm_num

end PlaquetteFixedAudit

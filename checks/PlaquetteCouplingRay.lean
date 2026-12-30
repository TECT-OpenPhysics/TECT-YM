import Mathlib

/- Scalar implications for the small-coupling limit. The Wilson graph,
the analytic estimates and passage to the infimum are separate inputs. -/
namespace PlaquetteCouplingRay

theorem normalize (a u : ℝ) (ha : a ≠ 0) (hau : a + u ≠ 0) :
    1 / (1 + u / a) = a / (a + u) := by
  rw [show 1 + u / a = (a + u) / a by field_simp]
  field_simp

theorem shareError (a u : ℝ) (hu : 0 ≤ u) (ha : 0 < a) :
    a / (a + u) - 1 / (1 + u) = u * (a - 1) / ((a + u) * (1 + u)) := by
  have h : 0 < a + u := by positivity
  have h' : 0 < 1 + u := by positivity
  field_simp
  ring

theorem mixedRoot (q l m : ℝ) (hl : 3 * l = q - 3)
    (hm : 9 * m = -2 * q * l) :
    m = 2 * q * (3 - q) / 27 := by
  linear_combination (1 / 9) * hm - (2 * q / 27) * hl

theorem mixing (q : ℝ) :
    1 / 6 - 2 * (q - 3 / 2)^2 / 27 = 2 * q * (3 - q) / 27 := by
  ring

theorem angle (a b m : ℝ) (e : ℝ) (hb : b ≠ 0)
    (he : -a * e = 4 * b * m * (1 / 2) * (1 / 2)) :
    -4 * a * e / b = 4 * m := by
  apply (div_eq_iff hb).2
  linear_combination 4 * he

theorem rayValue (u : ℝ) (hu : 0 ≤ u) :
    8 * (2 / (1 + u)) * (3 - 2 / (1 + u)) / 27 =
      (16 / 27) * (1 + 3 * u) / (1 + u)^2 := by
  have h : 0 < 1 + u := by positivity
  field_simp
  ring

theorem shift (u : ℝ) (hu : 0 ≤ u) :
    (16 / 27) * (1 + 3 * u) / (1 + u)^2 - 16 / 27 =
      (16 / 27) * u * (1 - u) / (1 + u)^2 := by
  have h : 0 < 1 + u := by positivity
  field_simp
  ring

theorem truncation (u : ℝ) (hu : 0 ≤ u) :
    (16 / 27) * (1 + u) - (16 / 27) * (1 + 3 * u) / (1 + u)^2 =
      (16 / 27) * u^2 * (3 + u) / (1 + u)^2 := by
  have h : 0 < 1 + u := by positivity
  field_simp
  ring

theorem compareRays (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (1 + 3 * v) / (1 + v)^2 - (1 + 3 * u) / (1 + u)^2 =
      (v - u) * (1 - u - v - 3 * u * v) / ((1 + u)^2 * (1 + v)^2) := by
  have h : 0 < 1 + u := by positivity
  have h' : 0 < 1 + v := by positivity
  field_simp
  ring

theorem corner (q : ℝ) (h : q ≤ 1) :
    4 * (max (1 : ℝ) q - 2 - 2 + 3) = 0 := by
  rw [max_eq_left h]
  norm_num

end PlaquetteCouplingRay

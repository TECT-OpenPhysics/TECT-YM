import Mathlib

noncomputable section
namespace TectYM.PlaquetteCurvature

/- Finite implications. Locality and the spectral limit are analytic inputs. -/

theorem split_tail (x y a b : ℝ) (hx : x ≤ a / 2^13) (hy : y ≤ b / 2^13) :
    x + y ≤ (a+b) / 2^13 := by linarith

theorem cube_difference (u v : ℝ) :
    (1+12*u+2*v+28*u^2+8*u*v+16*u^3+8*u^2*v) -
      (1+8*u+6*v+15*u^2+14*u*v+7*v^2+8*u^3+6*u^2*v+8*u*v^2+2*v^3) =
    (u-v)*(4+13*u+7*v+8*u^2+10*u*v+2*v^2) := by ring

theorem diagonal_check (h x y p q : ℝ) :
    (12*x+(2*p+8*q)*y) - ((4*(1-h)+8*(1-h/2))*x +
      (2*p*(1-h)+8*q*(1-h/2))*y) = h*(8*x+(2*p+4*q)*y) := by ring

theorem curvature_budget (x y e : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (he : |e| ≤ 12*(x+y)/2^13) :
    (1/6-1/2^13)*(12*(x+y)) ≤ 8/3*x+2*y+e ∧
    8/3*x+2*y+e ≤ (2/9+1/2^13)*(12*(x+y)) := by
  constructor
  · linarith [(abs_le.mp he).1]
  · linarith [(abs_le.mp he).2]

theorem rate_division (z r f : ℝ) (hf : 0 < f)
    (hl : 127/128 ≤ r) (hu : r ≤ 129/128)
    (hz : (1/6-1/2^13)*f ≤ z) (hw : z ≤ (2/9+1/2^13)*f) :
    f/7 < z/r ∧ z/r < f/4 := by
  have hr : 0 < r := by linarith
  constructor
  · apply (lt_div_iff₀ hr).2
    linarith [mul_le_mul_of_nonneg_left hu hf.le]
  · apply (div_lt_iff₀ hr).2
    linarith [mul_le_mul_of_nonneg_left hl hf.le]

theorem kinetic (a f k d : ℝ) (ha : 0 < a) (hf : 0 < f)
    (hd : 0 < d) (h : f/(7*a) < k) (g : k < f/(4*a)) :
    4*a/(d^2*f) < 1/(d^2*k) ∧ 1/(d^2*k) < 7*a/(d^2*f) := by
  have hk : 0 < k := lt_trans (by positivity) h
  have hl := (lt_div_iff₀ (by positivity : 0 < 4*a)).mp g
  have hu := (div_lt_iff₀ (by positivity : 0 < 7*a)).mp h
  have hh : 0 < d^2 := by positivity
  constructor
  · apply (div_lt_div_iff₀ (by positivity) (by positivity)).2
    nlinarith only [mul_lt_mul_of_pos_left hl hh]
  · apply (div_lt_div_iff₀ (by positivity) (by positivity)).2
    nlinarith only [mul_lt_mul_of_pos_left hu hh]

end TectYM.PlaquetteCurvature

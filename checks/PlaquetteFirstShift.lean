import Mathlib

namespace PlaquetteFirstShift

-- Scalar checks only. The graph expansion and the Haar integrals
-- that produce these inputs are analytic parts of the note.
theorem jointCut (a b c : ℝ) (h : c * (a+b) = a*b+1/4) :
    c * (a+b)^2 = (a*b+1/4)*(a+b) := by
  rw [sq, ← mul_assoc, h]

theorem isolatedThird (a b : ℝ) :
    (a*b+1/4)*(a+b)+(b-a-b-b)/2 -
      ((b*b+1/4)*(b+b)+(b-b-b-b)/2) =
    (b*b-1/4)*(a-b)+b*(a*a-b*b) := by ring

theorem centered (x y z k r : ℝ) :
    (r+1/2)*(x+y)*(x+z)+(k-x-y-z)/2 =
    (x+k-1)/2+(x-1/2+(y-1/2))*(x-1/2+(z-1/2))/2+
      r*(x+y)*(x+z) := by ring

theorem twoFaceNorm : (4/3 : ℝ)^2*(3/16) = 1/3 := by norm_num

theorem commonLinkNorm :
    (2/3 : ℝ)^2*(3*(1/4)+6*(1/16)) = 1/2 ∧
    (1/4 : ℝ)+3*(1/16) = 7/16 := by norm_num

theorem cubicDifference (m k d : ℝ) :
    -(3*(-k+d)+8*m-2*k)/12 + (3*(-k+d)+8*k-2*k)/12 =
      -2*(m-k)/3 := by ring

theorem feedback (n k d u e : ℝ) :
    (n-2)*((k^2-1/4)*u+k*e) -
    (d^2-1/4+(n-2)*(k^2-1/4)+12*e)*u -
    (d+(n-2)*k+12*u)*e =
    -(d^2-1/4)*u-d*e-24*u*e := by ring

theorem squareDerivative :
    24*(16/27 : ℝ)+2*(16/3)^2 = 120*(16/27) := by norm_num

theorem subtractDenominator (x b o p m : ℝ) (h : 1+x ≠ 0) :
    (16/27 + x*(16/27)*(16*b+o/2+3*p/2+120*m))/(1+x)-16/27 =
    x/(1+x)*(16/27)*(16*b+o/2+3*p/2+120*m-1) := by
  field_simp
  ring

theorem transfer (x f e : ℝ) (hx : 0 < x) (hu : x ≤ 1/1000)
    (hf : 98/100 < f) (hg : f < 6) (he : |e| < 51/10000) :
    57/100*x < x/(1+x)*(16/27*f+e) ∧
    x/(1+x)*(16/27*f+e) < 36/10*x := by
  have hp : 0 < 1+x := by linarith
  rw [div_mul_eq_mul_div x (1+x) (16/27*f+e)]
  constructor
  · apply (lt_div_iff₀ hp).2
    rw [mul_comm (57/100 : ℝ), mul_assoc x (57/100 : ℝ)]
    apply mul_lt_mul_of_pos_left _ hx
    linarith [(abs_lt.mp he).1]
  · apply (div_lt_iff₀ hp).2
    rw [mul_comm (36/10 : ℝ), mul_assoc x (36/10 : ℝ)]
    apply mul_lt_mul_of_pos_left _ hx
    linarith [(abs_lt.mp he).2]

end PlaquetteFirstShift

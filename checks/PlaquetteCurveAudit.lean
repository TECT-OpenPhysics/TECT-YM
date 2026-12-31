import Mathlib

namespace PlaquetteCurveAudit

theorem compression (l w m z : ℝ) :
    ((3-m)*l)*(m*l*(1-z)+w*z)-(3-m)*m*l^2*(1-z) = (3-m)*l*w*z := by
  ring

theorem recurrence (l w m z p b : ℝ) :
    let y := 3*l+p*z+b*z^2
    y^2-(3*l+(w-m*l)*z)*y+(3-m)*l*w*z =
      (3*l*p+m*l*(3*l-w))*z + (3*l*b-p*(w-m*l-p))*z^2
      + (2*p-w+m*l)*b*z^3+b^2*z^4 := by
  dsimp
  ring

theorem extract (l w : ℝ) :
    let p := w/3-l
    4*(2*p*(w-2*l-2*p)-2*p*(w-l-p)) = 8*w*(3*l-w)/9 := by
  dsimp
  ring

theorem seam (j o a : ℝ) :
    let l := j+a
    let w := 2*j-o+a
    4*(w-2*l-2*l+3*l) = 4*(j-o) := by
  dsimp
  ring

theorem normalized (a b d h k : ℝ) :
    (a*d-h*k)-(b*d-h*k) = (a-b)*d := by ring

theorem tieSlope (u : ℝ) :
    (3*(1+u)-2*(1+3*u))*16/27 - (-4*(1+u)-4*(1-u))*(1+u) =
      8*(1+u)+16*(1-3*u)/27 := by ring

theorem cubic (q : ℝ) :
    let p := q/3-1
    let b := p*(q-1-p)/3
    let e := b*(q-1-2*p)/3
    let f := b*(q-2-4*p)/3
    12*(e-f)-q*b = b*(5*q-12)/3 ∧ 2*(f-2*e) = -2*q*b/3 := by
  dsimp
  constructor <;> ring

theorem transverse (q : ℝ) (hq : q ≤ 117/100) :
    1-(29/5)*(q-1) ≥ 7/500 ∧ 29/5-(q-1) ≥ 563/100 := by
  constructor <;> linarith

theorem move (r k x : ℝ) :
    (r-k*x)^2-(r^2-2*r*k*x) = k^2*x^2 := by ring

theorem convert (r z a : ℝ) (ha : 0 ≤ a) (hs : 8/5 ≤ r+z)
    (he : |r^2-z^2| ≤ (3/2)*a) : |r-z| ≤ a := by
  have h : |r-z| * (r+z) ≤ (3/2)*a := by
    rw [show r+z = |r+z| from (abs_of_nonneg (by linarith : 0 ≤ r+z)).symm,
        ← abs_mul, show (r-z)*(r+z) = r^2-z^2 by ring]
    exact he
  nlinarith [mul_nonneg (abs_nonneg (r-z)) (sub_nonneg.mpr hs)]

end PlaquetteCurveAudit

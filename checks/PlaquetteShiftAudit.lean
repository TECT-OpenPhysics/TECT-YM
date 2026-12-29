import Mathlib

namespace PlaquetteShiftAudit

-- Formal consequences of the symmetric mass expansion and norm estimates.
theorem maskSum (a b c : ℝ) :
    -1/24 + (a+c)/6 + b/4 - (a*b+a*c+b*c)/2 + a*b*c =
    -1/24 + (a+c)/6 - a*c/2 + b*(a-1/2)*(c-1/2) := by ring

theorem restoreLog (a b c q : ℝ) :
    -1/24+(a+c)/6-a*c/2+(b+q/2)*(a-1/2)*(c-1/2)
      +(1-q)*(a-1/2)*(c-1/2)/2 =
    b*(a-1/2)*(c-1/2)-((a-1/2)+(c-1/2))/12 := by ring

theorem projector (m n : ℝ) (h : 4*m = 1) (k : 8*n = 1) :
    4*n = 1/2 ∧ 4*(4*n-m)/3 = 1/3 := by constructor <;> linarith

theorem recouple (u v : ℝ) :
    (1/4 : ℝ)*u + (1/3-1/4)*v = (3*u/4+v/4)/3 := by ring

theorem sharedGram (s t : ℝ) :
    s^2*(7/16 : ℝ) + 2*s*t*(9/16 : ℝ) + t^2*(7/16 : ℝ) =
    2*t^2+2*t*(s-t)+7*(s-t)^2/16 := by ring

theorem countNeighbors (a b c d : ℝ) :
    18*(b-a) + 2*(c-a) - 2*d = 22*(b-a)+2*(c-2*b+a-d) := by ring

theorem cancelVolume (a b : ℝ) :
    (a*b+1/4)*(a+b)-(a+b)/2 - ((b*b+1/4)*(b+b)-(b+b)/2) =
    (b^2-1/4)*(a-b)+b*(a^2-b^2) := by ring

theorem determinantResponse (r s : ℝ)
    (hr : 9*r+12/9+4/3 = 4) (hs : 9*s+2+3*r = 3*r+2/3+2) :
    4*r = 16/27 ∧ 4*s = 8/27 := by constructor <;> linarith

theorem conversion (v w : ℝ) (hv : 0 < v) (hw : v < 1/9)
    (hl : 19.66*v < w-1) (hu : w-1 < 35.84*v) :
    1 < w ∧ w < 4.99 := by constructor <;> linarith

theorem signRange (f e x : ℝ) (hl : 1 < f) (hu : f < 4.99)
    (he : |e| < 0.00131) (hx : 0 < x) (hx' : x < 0.0001) :
    0.591 < (16/27*f+e)/(1+x) ∧ (16/27*f+e)/(1+x) < 2.96 := by
  have hp : 0 < 1+x := by linarith
  rw [lt_div_iff₀ hp, div_lt_iff₀ hp]
  constructor
  · linarith [(abs_lt.mp he).1]
  · linarith [(abs_lt.mp he).2]

end PlaquetteShiftAudit

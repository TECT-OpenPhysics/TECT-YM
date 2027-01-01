import Mathlib

namespace PlaquetteFiniteResponse

theorem powerLoss (b t e : ℝ) (hb : 127/128 ≤ b)
    (ht : 0 ≤ t) (he : e ≤ t/16 + 131072/15*t) :
    e ≤ b * (16384*t) := by
  nlinarith

theorem pencil (b c r y e : ℝ) (hc : 0 < c) (hy : 0 ≤ y)
    (hb : r*c ≤ b*(1+y)) (he : b ≤ e*c) :
    r ≤ e*(1+y) := by
  apply le_of_mul_le_mul_right _ hc
  calc
    r*c ≤ b*(1+y) := hb
    _ ≤ e*c*(1+y) := mul_le_mul_of_nonneg_right he (by linarith)
    _ = e*(1+y)*c := by ring

theorem fourLog (f g h k l m n o : ℝ) :
    (f-g-h+k)-(l-m-n+o) = (f-l)-(g-m)-(h-n)+(k-o) := by ring

theorem angle (a b c d z : ℝ) :
    let E := fun y w => a+b*y+c*w+d*y^2*w^2
    16*(E z z-E z 0-E 0 z+E 0 0) = 4*(4*d)*z^4 := by
  dsimp
  ring

theorem twoRadii (a b c h : ℝ) :
    (4*(a+b*h^2+c*h^4)-(a+b*(2*h)^2+c*(2*h)^4))/3 =
    a-4*c*h^4 := by ring

theorem fourMotion (l w : ℝ) (hl : l ≠ 0) :
    let p := w/3-l
    let b := fun i => i*p*(w-i*l-i*p)/(3*l)
    4*(b 2-2*b 1) = 8*w*(3*l-w)/(27*l) := by
  dsimp
  field_simp
  ring

theorem cubicMotion (q : ℝ) :
    let p := q/3-1
    let b := fun i => i*p*(q-i-i*p)/3
    let c := fun i => b i*(q-i-2*i*p)/3
    c 2-2*c 1 = q/3*(b 2-2*b 1) := by
  dsimp
  ring

theorem movingRoot (u : ℝ) :
    let l := 1+u
    let d := -7/48-u/12+10*u/16-7*u^2/24
    let v := 2*(-7/48-u/12)-2*u/16
    54*l*d-21*(2*d+l*v)-8*v = (322+634*u+1530*u^2-756*u^3)/48 := by
  dsimp
  ring

theorem rootError (u v b E : ℝ) (hE : 0 ≤ E) (hb : 2 ≤ b)
    (h : |b*(u-v)| ≤ E) : |u-v| ≤ E/2 := by
  rw [abs_mul, abs_of_pos (show 0 < b by linarith)] at h
  nlinarith [abs_nonneg (u-v)]

end PlaquetteFiniteResponse

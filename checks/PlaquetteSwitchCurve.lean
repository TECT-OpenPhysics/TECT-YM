import Mathlib

namespace PlaquetteSwitchCurve

theorem incidence (u x : ℝ) :
    let a := 1+(-7/48-u/12)*x
    let b := u+(12*u/16-7*u^2/24)*x
    let c := u+(10*u/16-7*u^2/24)*x
    a+c = 1+u+(-7+26*u-14*u^2)*x/48 ∧
    2*a-b+c = 2-7*(1+u)*x/24 := by
  dsimp
  constructor <;> ring

theorem numerator (l w : ℝ) :
    8*w*(3*l-w)-108*l*(w-l) = 4*(27*l^2-21*l*w-2*w^2) := by ring

theorem polynomial (u x : ℝ) :
    let a := (-7+26*u-14*u^2)/48
    let b := -7*(1+u)/24
    let l := 1+u+a*x
    let w := 2+b*x
    27*l^2-21*l*w-2*w^2 =
      27*u^2+12*u-23 + x*(322+634*u+1530*u^2-756*u^3)/48
        + x^2*(27*a^2-21*a*b-2*b^2) := by
  dsimp
  ring

theorem tie (v : ℝ) (hv : v^2=73) :
    27*((v-2)/9)^2+12*((v-2)/9)-23 = 0 := by
  linear_combination hv/3

theorem correction (v : ℝ) (hv : v^2=73) :
    let u := (v-2)/9
    (322+634*u+1530*u^2-756*u^3)/48 = (28324-1259*v)/648 := by
  dsimp
  have h : v^3=73*v := by linear_combination v*hv
  linear_combination (-7/324)*h + (113/216)*hv

theorem slope (v : ℝ) : 54*((v-2)/9)+12 = 6*v := by ring

theorem shift (u b x : ℝ) :
    27*(u-b*x)^2+12*(u-b*x)-23 =
      27*u^2+12*u-23-(54*u+12)*b*x+27*b^2*x^2 := by ring

theorem residual (y d c : ℝ) (hy : 0 ≤ y)
    (hd : 50*y ≤ d) (hc : d ≤ 32*c) : y ≤ c := by linarith

theorem convert (r k x : ℝ) :
    (r-k*x)^2 = r^2-2*r*k*x+k^2*x^2 := by ring

theorem selection (o s a : ℝ) (h : o < s) (ha : s ≤ a) : o < a := by
  exact lt_of_lt_of_le h ha

end PlaquetteSwitchCurve

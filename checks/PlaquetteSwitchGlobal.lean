import Mathlib

namespace PlaquetteSwitchGlobal

theorem tie (q : ℝ) (h : 2*q^2+21*q-27=0) :
    8*q*(3-q)/27=4*(q-1) := by linear_combination (-4/27)*h

theorem cubicSlope (q : ℝ) :
    let p := fun m : ℝ => m*(q/3-1)
    let b := fun m : ℝ => q*m*(3-m)*(q-3)/27
    let c := fun m : ℝ => b m*(q-m-2*p m)/3
    2*(c 2-2*c 1)=4*q^2*(3-q)/81 := by
  dsimp
  ring

theorem originGain (q : ℝ) (lo : 1 < q) (hi : q < 2) :
    0 < 4*q^2*(3-q)/81 := by
  have h : 0 < 3-q := by linarith
  positivity

theorem singleCost (q : ℝ) (hi : q < 29/25) :
    2/(2-q) < 5/2 := by
  rw [div_lt_iff₀ (by linarith : 0 < 2-q)]
  linarith

theorem pairTrial (m r v p : ℝ) (hm : 0 < m) (hr : 0 ≤ r)
    (hu : r ≤ 33/200) (hv : v ≤ (29/5+17/100)*m)
    (hp : 99/100*m ≤ p) : r*v-p < 0 := by
  have h := mul_le_mul_of_nonneg_left hv hr
  have k := mul_le_mul_of_nonneg_right hu hm.le
  linarith

theorem quadraticTest (z a b p : ℝ) (h : (z-a)*(z-b)-p < 0) :
    (2*z-a-b)^2 < (a-b)^2+4*p := by nlinarith

theorem bestAxis (u v m : ℝ) (hu : u ≤ m) (hv : v ≤ m) :
    29/10*(u+v) ≤ 29/5*m := by linarith

theorem bracketGain (u v x y z : ℝ)
    (hx : 29/10*(u+v) ≤ x) (hy : y ≤ 5/2*u) (hz : z ≤ 5/2*v) :
    2/5*(u+v) ≤ x-y-z := by linarith

theorem divide (p r w d s : ℝ) (hp : 0 ≤ p) (hw : 0 < w) (hW : w ≤ 1)
    (hd : 0 < d) (hD : d ≤ 1) (hs : 0 ≤ s) (hg : p+2/5*s ≤ r) :
    4*p/w+s ≤ 4*r/(w*d) := by
  have h1 := mul_le_of_le_one_right (show 0 ≤ 4*p+w*s by positivity) hD
  have h2 := mul_le_of_le_one_left hs hW
  rw [le_div_iff₀ (mul_pos hw hd), ← mul_assoc, add_mul, div_mul_cancel₀ _ hw.ne']
  nlinarith

theorem originSplit (e r p x y c : ℝ) (he : e ≤ r-c*y)
    (hp : p+x ≤ e) (hx : 0 ≤ x) (hc : c ≤ 1) :
    c*(x+y) ≤ r-p := by nlinarith

end PlaquetteSwitchGlobal

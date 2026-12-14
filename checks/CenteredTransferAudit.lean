import Mathlib

noncomputable section
namespace TectYM.CenteredTransferAudit

/- Scalar comparison only. The analytic link response, matrix comparison
and singular-function argument are hypotheses of the application. -/

theorem margin (u : ℝ) (hu : 0 ≤ u) (hs : u^2 = 12) :
    13/10 * ((16/15 : ℝ) + 15/16 - 2) < u - 2*(1729/1000) := by
  have h : (34641/10000 : ℝ) < u := by
    by_contra! hn
    nlinarith
  linarith

def G (k : ℕ) : ℝ := (16 * (16/15 : ℝ)^k + 15 * (15/16 : ℝ)^k) / 31
def D (k : ℕ) : ℝ := ((16/15 : ℝ)^k - (15/16 : ℝ)^k) / 31

theorem step (k : ℕ) :
    D (k+1) = D k + G k / 240 ∧ G (k+1) = G k + D (k+1) := by
  unfold G D
  simp only [pow_succ]
  constructor <;> ring

theorem compare (v j : ℕ → ℝ) (n : ℕ)
    (hv : v 0 = 1) (hj : j 0 = 0)
    (hi : ∀ k, k < n → j k + v k / 240 ≤ j (k+1))
    (hh : ∀ k, k < n → v k + j (k+1) ≤ v (k+1)) :
    G n ≤ v n ∧ D n ≤ j n := by
  induction n with
  | zero => norm_num [G, D, hv, hj]
  | succ n ih =>
    obtain ⟨a,b⟩ := ih (fun k h => hi k (by omega)) (fun k h => hh k (by omega))
    obtain ⟨c,d⟩ := step n
    have e := hi n (Nat.lt_succ_self n)
    have f := hh n (Nat.lt_succ_self n)
    constructor <;> linarith

theorem envelope (k : ℕ) :
    G k * (1 + (15/16 : ℝ)) * (15/16 : ℝ)^k =
    1 + (15/16 : ℝ)^(2*k+1) := by
  have h : (16/15 : ℝ)^k * (15/16 : ℝ)^k = 1 := by
    rw [← mul_pow]
    norm_num
  rw [pow_succ, mul_comm 2 k, pow_mul]
  unfold G
  linear_combination h

theorem growth (k : ℕ) : (241/240 : ℝ) * G k ≤ G (k+1) := by
  have h : (15/16 : ℝ)^k ≤ (16/15 : ℝ)^k :=
    pow_le_pow_left₀ (by norm_num) (by norm_num) _
  unfold G
  simp only [pow_succ]
  linarith

theorem singular (a b p q z : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hp : 0 ≤ p) (hz : 0 ≤ z)
    (hf : z*a ≤ p*b) (hr : z*b ≤ q*a) :
    z^2 ≤ p*q := by
  apply le_of_mul_le_mul_right _ (mul_pos ha hb)
  calc
    z^2 * (a*b) = (z*a)*(z*b) := by ring
    _ ≤ (p*b)*(q*a) := mul_le_mul hf hr (by positivity) (by positivity)
    _ = (p*q)*(a*b) := by ring

end TectYM.CenteredTransferAudit

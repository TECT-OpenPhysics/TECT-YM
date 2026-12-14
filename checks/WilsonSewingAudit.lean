import Mathlib

noncomputable section
namespace TectYM.WilsonSewingAudit

/-!
A discrete random update for the sheet variance estimate.
The analytic conditional gradient recursion
and existence of a finite initial Poincare bound are inputs.
-/

open Finset

theorem row_square {ι : Type*} [Fintype ι] (w a : ι → ℝ) (b r : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hr : 0 < r) (hrow : ∑ i, w i ≤ r)
    (hb : 0 ≤ b) (h : b ≤ ∑ i, w i * a i) :
    b^2 ≤ r * ∑ i, w i * (a i)^2 := by
  have aux : 0 ≤ ∑ i, w i * (r * a i - b)^2 :=
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have e : (∑ i, w i * (r * a i - b)^2) =
      r^2 * (∑ i, w i * (a i)^2) -
        2*r*b * (∑ i, w i * a i) + b^2 * (∑ i, w i) := by
    simp only [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [e] at aux
  apply le_of_mul_le_mul_left _ hr
  nlinarith only [aux, mul_le_mul_of_nonneg_left hrow (sq_nonneg b),
    mul_le_mul_of_nonneg_left h (show 0 ≤ 2*r*b by positivity)]

theorem scan_gradient {ι : Type*} [Fintype ι] (p a b : ι → ℝ) (H : ι → ι → ℝ)
    (r : ℝ) (hr : 0 < r) (hp : ∀ i, 0 ≤ p i) (hb : ∀ j, 0 ≤ b j)
    (hn : ∀ j i, 0 ≤ H j i) (hs : ∀ i j, H i j = H j i)
    (hc : ∀ j, ∑ i, H j i * p i ≤ r)
    (step : ∀ j, b j ≤ ∑ i, H j i * p i * a i) :
    (∑ j, p j * (b j)^2) ≤ r^2 * ∑ i, p i * (a i)^2 := by
  calc
    _ ≤ ∑ j, p j * (r * ∑ i, H j i * p i * (a i)^2) := by
      apply sum_le_sum
      intro j _
      exact mul_le_mul_of_nonneg_left (row_square (fun i => H j i * p i) a (b j) r
        (fun i => mul_nonneg (hn j i) (hp i)) hr (hc j) (hb j) (step j)) (hp j)
    _ = ∑ i, r * p i * (a i)^2 * (∑ j, H i j * p j) := by
      simp only [mul_sum]
      rw [sum_comm]
      apply sum_congr rfl
      intro i _
      apply sum_congr rfl
      intro j _
      rw [hs j i]
      ring
    _ ≤ _ := by
      rw [mul_sum]
      apply sum_le_sum
      intro i _
      have hi := hp i
      have h := mul_le_mul_of_nonneg_left (hc i)
        (show 0 ≤ r * p i * (a i)^2 by positivity)
      convert h using 1
      ring

theorem finite_bootstrap (C d : ℝ) (hC : 0 ≤ C) (hd : 0 < d) (hone : d ≤ 1)
    (hyp : C ≤ 2*d + (1 - 3*d/1000)^2 * C) :
    (38/100 : ℝ) * C ≤ 127 := by
  have aux : (3/1000 : ℝ) * (2 - 3*d/1000) * C ≤ 2 := by
    apply le_of_mul_le_mul_left _ hd
    nlinarith only [hyp]
  nlinarith [mul_nonneg (sub_nonneg.mpr hone) hC]

theorem lifted : (1/3 : ℝ) + 127*(1 + (3756/1000)^2/12) ≤ 300 := by
  norm_num

theorem translated_cut (C : ℝ) (h : C ≤ 2 * 300 + C/2) : C ≤ 1200 := by
  linarith

theorem cross_score (v w : ℝ) (h : w ≤ 1560^2 * (v-w)) :
    w ≤ (2433600/2433601 : ℝ) * v := by
  linarith

end TectYM.WilsonSewingAudit

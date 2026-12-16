/-
! # Two-locus coalescence-time bounds

This module isolates the finite-state absorption argument behind the
two-locus bound recorded in `analysis/passenger/VERDICT.md`:

    ε M / (1 + s k) ≤ E[T] ≤ M / ε²,

where `M = 2N` is the number of gene copies, `s` is the marker drive,
`k` is the tract-coupling fraction, and
`ε = min(α, β, 1−α, 1−β)` is the mutation margin.

The analytic statement is stated for an arbitrary finite absorbing
(discrete-time) process with transition matrix `Q` on transient states
and initial distribution `ρ`.  Its one-step absorption probabilities are
assumed to lie in the interval

    [ ε² / M , (1 + s k) / (ε M) ].

`analysis/passenger/verify_bounds.py` checks these two step bounds
against the exact two-locus solver `passenger_reference.py` over its
parameter domain.  The theorem below then turns those checked step bounds
into the coalescence-time bound without assuming any particular form of
the stationary marker distribution.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Analysis.SpecificLimits.Basic

namespace LewontinParadox.TwoLocusCoalescence

open Finset

variable {ι : Type*} [Fintype ι]

/-- Distribution of an alive pair of lineages after `t` generations,
conditional on not having coalesced. -/
noncomputable def alive (Q : ι → ι → ℝ) (ρ : ι → ℝ) : ℕ → ι → ℝ
  | 0 => ρ
  | t + 1 => fun j => ∑ i, alive Q ρ t i * Q i j

/-- Probability that the two lineages are still distinct after `t`
generations. -/
noncomputable def surv (Q : ι → ι → ℝ) (ρ : ι → ℝ) (t : ℕ) : ℝ :=
  ∑ i, alive Q ρ t i

/-- Expected absorption (coalescence) time, written as the survival
series. -/
noncomputable def expectedTime (Q : ι → ι → ℝ) (ρ : ι → ℝ) : ℝ :=
  ∑' t : ℕ, surv Q ρ t

lemma alive_nonneg (Q : ι → ι → ℝ) (ρ : ι → ℝ)
    (hQ : ∀ i j, 0 ≤ Q i j) (hρ : ∀ i, 0 ≤ ρ i) :
    ∀ t i, 0 ≤ alive Q ρ t i := by
  intro t
  induction t with
  | zero => intro i; exact hρ i
  | succ t ih =>
      intro j
      exact Finset.sum_nonneg (fun i _ => mul_nonneg (ih i) (hQ i j))

lemma surv_nonneg (Q : ι → ι → ℝ) (ρ : ι → ℝ)
    (hQ : ∀ i j, 0 ≤ Q i j) (hρ : ∀ i, 0 ≤ ρ i) (t : ℕ) :
    0 ≤ surv Q ρ t := by
  exact Finset.sum_nonneg (fun i _ => alive_nonneg Q ρ hQ hρ t i)

lemma surv_succ (Q : ι → ι → ℝ) (ρ : ι → ℝ) (t : ℕ) :
    surv Q ρ (t + 1) = ∑ i, alive Q ρ t i * (∑ j, Q i j) := by
  simp only [surv, alive]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  rw [Finset.mul_sum]

lemma surv_le_pow (Q : ι → ι → ℝ) (ρ : ι → ℝ)
    (hQ : ∀ i j, 0 ≤ Q i j) (hρ : ∀ i, 0 ≤ ρ i)
    (hρsum : ∑ i, ρ i = 1) (rmax : ℝ) (hrmax0 : 0 ≤ rmax)
    (hrow : ∀ i, ∑ j, Q i j ≤ rmax) :
    ∀ t, surv Q ρ t ≤ rmax ^ t := by
  intro t
  induction t with
  | zero =>
      simp only [surv, alive, pow_zero]
      exact le_of_eq hρsum
  | succ t ih =>
      have hnonneg : ∀ i, 0 ≤ alive Q ρ t i := alive_nonneg Q ρ hQ hρ t
      calc
        surv Q ρ (t + 1)
            = ∑ i, alive Q ρ t i * (∑ j, Q i j) := surv_succ Q ρ t
        _ ≤ ∑ i, alive Q ρ t i * rmax := by
            refine Finset.sum_le_sum (fun i _ => ?_)
            exact mul_le_mul_of_nonneg_left (hrow i) (hnonneg i)
        _ = rmax * surv Q ρ t := by
            rw [← Finset.sum_mul]
            simp only [surv]
            ring
        _ ≤ rmax * rmax ^ t := mul_le_mul_of_nonneg_left ih hrmax0
        _ = rmax ^ (t + 1) := by rw [pow_succ]; ring

lemma pow_le_surv (Q : ι → ι → ℝ) (ρ : ι → ℝ)
    (hQ : ∀ i j, 0 ≤ Q i j) (hρ : ∀ i, 0 ≤ ρ i)
    (hρsum : ∑ i, ρ i = 1) (rmin : ℝ) (hrmin0 : 0 ≤ rmin)
    (hrow : ∀ i, rmin ≤ ∑ j, Q i j) :
    ∀ t, rmin ^ t ≤ surv Q ρ t := by
  intro t
  induction t with
  | zero =>
      simp only [surv, alive, pow_zero]
      exact le_of_eq hρsum.symm
  | succ t ih =>
      have hnonneg : ∀ i, 0 ≤ alive Q ρ t i := alive_nonneg Q ρ hQ hρ t
      calc
        rmin ^ (t + 1)
            = rmin * rmin ^ t := by rw [pow_succ]; ring
        _ ≤ rmin * surv Q ρ t := mul_le_mul_of_nonneg_left ih hrmin0
        _ = ∑ i, rmin * alive Q ρ t i := by
            simp only [surv]
            rw [Finset.mul_sum]
        _ ≤ ∑ i, alive Q ρ t i * (∑ j, Q i j) := by
            refine Finset.sum_le_sum (fun i _ => ?_)
            have := mul_le_mul_of_nonneg_left (hrow i) (hnonneg i)
            nlinarith
        _ = surv Q ρ (t + 1) := (surv_succ Q ρ t).symm


/-- One-step coalescence probability of a pair of lineages with marker
types whose conditional parental S-probabilities are `a` and `b`, in a
population with S frequency `q` and `M` copies.  This is the algebraic
form of the coalescence block in `passenger_reference.pair_system`. -/
noncomputable def pairCoal (M q a b : ℝ) : ℝ :=
  1 / M + (a - q) * (b - q) / (M * q * (1 - q))

lemma pairCoal_lower (M q a b ε : ℝ)
    (hM : 0 < M) (hq0 : 0 < q) (hq1 : q < 1)
    (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb0 : 0 ≤ b) (hb1 : b ≤ 1)
    (hε0 : 0 < ε) (hεhalf : ε ≤ 1 / 2)
    (hdiff : |a - b| ≤ 1 - 2 * ε) :
    ε ^ 2 / M ≤ pairCoal M q a b := by
  have hV : 0 < q * (1 - q) := mul_pos hq0 (by linarith)
  have hVne : q * (1 - q) ≠ 0 := ne_of_gt hV
  have hMne : M ≠ 0 := ne_of_gt hM
  have hdiff_sq : (a - b) ^ 2 ≤ (1 - 2 * ε) ^ 2 := by
    have habs := abs_le.mp hdiff
    have hnonneg : 0 ≤ ((1 - 2 * ε) - (a - b)) * ((1 - 2 * ε) + (a - b)) := by
      exact mul_nonneg (by linarith [habs.2]) (by linarith [habs.1])
    nlinarith
  have hbracket : 4 * ε * (1 - ε) ≤
      1 + (a + b - 1) ^ 2 - (a - b) ^ 2 := by
    have hsq := sq_nonneg (a + b - 1)
    have hεle : 0 ≤ ε := le_of_lt hε0
    nlinarith [hdiff_sq, hsq]
  have hbracket' : a * b + (1 - a) * (1 - b) ≥ ε ^ 2 := by
    have hεle : 0 ≤ ε := le_of_lt hε0
    have h2 : 2 * ε * (1 - ε) ≥ ε ^ 2 := by nlinarith [hε0, hεhalf]
    nlinarith
  have hidentity : pairCoal M q a b =
      (a * b / q + (1 - a) * (1 - b) / (1 - q)) / M := by
    unfold pairCoal
    have hq1pos : 0 < 1 - q := by linarith
    field_simp [hMne, ne_of_gt hq0, ne_of_gt hq1pos]
    ring
  rw [hidentity]
  have hge1 : a * b ≤ a * b / q := by
    rw [le_div_iff₀ hq0]
    nlinarith [mul_nonneg ha0 hb0]
  have hge2 : (1 - a) * (1 - b) ≤ (1 - a) * (1 - b) / (1 - q) := by
    rw [le_div_iff₀ (by linarith)]
    have hnonneg : 0 ≤ (1 - a) * (1 - b) := mul_nonneg (by linarith) (by linarith)
    nlinarith
  have hsum : a * b + (1 - a) * (1 - b) ≤
      a * b / q + (1 - a) * (1 - b) / (1 - q) := by linarith
  have hfinal : ε ^ 2 ≤ a * b / q + (1 - a) * (1 - b) / (1 - q) := le_trans hbracket' hsum
  exact div_le_div_of_nonneg_right hfinal (le_of_lt hM)

lemma pairCoal_upper (M q a b ε : ℝ)
    (hM : 0 < M) (hq0 : 0 < q) (hq1 : q < 1)
    (hε0 : 0 < ε)
    (hdev_a : (a - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε)
    (hdev_b : (b - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε) :
    pairCoal M q a b ≤ 1 / (ε * M) := by
  have hV : 0 < q * (1 - q) := mul_pos hq0 (by linarith)
  have hMne : M ≠ 0 := ne_of_gt hM
  have hεne : ε ≠ 0 := ne_of_gt hε0
  have hprod : (a - q) * (b - q) ≤
      ((a - q) ^ 2 + (b - q) ^ 2) / 2 := by
    nlinarith [sq_nonneg ((a - q) - (b - q))]
  have hprod' : (a - q) * (b - q) ≤ q * (1 - q) * (1 - ε) / ε := by
    nlinarith [hdev_a, hdev_b]
  unfold pairCoal
  have h1 : (a - q) * (b - q) / (M * q * (1 - q)) ≤
      (q * (1 - q) * (1 - ε) / ε) / (M * q * (1 - q)) := by
    have hpos : 0 < M * q * (1 - q) := by
      have hq2 : 0 < 1 - q := by linarith
      positivity
    exact div_le_div_of_nonneg_right hprod' (le_of_lt hpos)
  have h2 : (q * (1 - q) * (1 - ε) / ε) / (M * q * (1 - q)) =
      (1 - ε) / (ε * M) := by
    have hq1pos : 0 < 1 - q := by linarith
    field_simp [hMne, hεne, ne_of_gt hq0, ne_of_gt hq1pos]
  calc
    1 / M + (a - q) * (b - q) / (M * q * (1 - q))
        ≤ 1 / M + (1 - ε) / (ε * M) := by
          rw [← h2]
          linarith [h1]
    _ = 1 / (ε * M) := by field_simp [hMne, hεne]; ring_nf

/-- The structural probability bounds checked in `verify_bounds.py` give
the two one-step absorption bounds used by
`two_locus_coalescence_bounds`. -/
theorem pairCoal_step_bounds (M q a b ε s k : ℝ)
    (hM : 0 < M) (hq0 : 0 < q) (hq1 : q < 1)
    (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb0 : 0 ≤ b) (hb1 : b ≤ 1)
    (hε0 : 0 < ε) (hεhalf : ε ≤ 1 / 2) (hs : 0 ≤ s) (hk : 0 ≤ k)
    (hdiff : |a - b| ≤ 1 - 2 * ε)
    (hdev_a : (a - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε)
    (hdev_b : (b - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε) :
    ε ^ 2 / M ≤ pairCoal M q a b ∧
      pairCoal M q a b ≤ (1 + s * k) / (ε * M) := by
  have hlo := pairCoal_lower M q a b ε hM hq0 hq1 ha0 ha1 hb0 hb1 hε0 hεhalf hdiff
  have hhi := pairCoal_upper M q a b ε hM hq0 hq1 hε0 hdev_a hdev_b
  have hden : 0 < ε * M := mul_pos hε0 hM
  have hsk : 0 ≤ s * k := mul_nonneg hs hk
  have h1 : 1 / (ε * M) ≤ (1 + s * k) / (ε * M) := by
    exact div_le_div_of_nonneg_right (by linarith) (le_of_lt hden)
  exact ⟨hlo, le_trans hhi h1⟩

/-- Once the one-step absorption probabilities satisfy the two checks
made against the exact solver, the expected coalescence time obeys the
two-locus bound. -/
theorem two_locus_coalescence_bounds
    (Q : ι → ι → ℝ) (ρ : ι → ℝ)
    (hQ : ∀ i j, 0 ≤ Q i j) (hρ : ∀ i, 0 ≤ ρ i)
    (hρsum : ∑ i, ρ i = 1)
    (M : ℕ) (hM : 2 ≤ M)
    (s k ε : ℝ) (hs : 0 ≤ s) (hk : 0 ≤ k)
    (hε0 : 0 < ε) (hεhalf : ε ≤ 1 / 2)
    (hstep_low : ∀ i, ε ^ 2 / (M : ℝ) ≤ 1 - ∑ j, Q i j)
    (hstep_high : ∀ i, 1 - ∑ j, Q i j ≤ (1 + s * k) / (ε * (M : ℝ))) :
    ε * (M : ℝ) / (1 + s * k) ≤ expectedTime Q ρ ∧
      expectedTime Q ρ ≤ (M : ℝ) / ε ^ 2 := by
  have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (lt_of_lt_of_le (by norm_num : 0 < 2) hM)
  have hMge : (2 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hM
  have hs0 : 0 ≤ s := hs
  have hk0 : 0 ≤ k := hk
  have h1sk : 0 < 1 + s * k := by nlinarith [mul_nonneg hs0 hk0]
  have hMne : (M : ℝ) ≠ 0 := ne_of_gt hMpos
  have hεne : ε ≠ 0 := ne_of_gt hε0
  have hpmin0 : 0 < ε ^ 2 / (M : ℝ) := div_pos (pow_pos hε0 2) hMpos
  have hpmin_le_one : ε ^ 2 / (M : ℝ) ≤ 1 := by
    have hε2 : ε ^ 2 ≤ 1 / 4 := by nlinarith
    have hdiv : ε ^ 2 / (M : ℝ) ≤ (1 / 4) / 2 :=
      div_le_div₀ (by norm_num) hε2 (by norm_num) hMge
    linarith
  have hpmin_lt_one : ε ^ 2 / (M : ℝ) < 1 := by
    have hdiv : ε ^ 2 / (M : ℝ) ≤ (1 / 4) / 2 := by
      have hε2 : ε ^ 2 ≤ 1 / 4 := by nlinarith
      exact div_le_div₀ (by norm_num) hε2 (by norm_num) hMge
    linarith
  have hpmax0 : 0 < (1 + s * k) / (ε * (M : ℝ)) :=
    div_pos h1sk (mul_pos hε0 hMpos)
  let pmin : ℝ := ε ^ 2 / (M : ℝ)
  let pmax : ℝ := (1 + s * k) / (ε * (M : ℝ))
  have hrow_upper : ∀ i, ∑ j, Q i j ≤ 1 - pmin := by
    intro i
    have h := hstep_low i
    dsimp [pmin]
    linarith
  have hrow_lower : ∀ i, 1 - pmax ≤ ∑ j, Q i j := by
    intro i
    have h := hstep_high i
    dsimp [pmax]
    linarith
  have hrmax0 : 0 ≤ 1 - pmin := by linarith
  have hrmax_lt : 1 - pmin < 1 := by linarith
  have hsum_geom_hi : Summable (fun t : ℕ => (1 - pmin) ^ t) :=
    summable_geometric_of_lt_one hrmax0 hrmax_lt
  have hsum_surv : Summable (fun t : ℕ => surv Q ρ t) := by
    refine Summable.of_nonneg_of_le
      (fun t => surv_nonneg Q ρ hQ hρ t) ?_ hsum_geom_hi
    intro t
    exact surv_le_pow Q ρ hQ hρ hρsum (1 - pmin) hrmax0 hrow_upper t
  have hupper : expectedTime Q ρ ≤ (M : ℝ) / ε ^ 2 := by
    have htsum_le : ∑' t : ℕ, surv Q ρ t ≤ ∑' t : ℕ, (1 - pmin) ^ t :=
      hsum_surv.tsum_le_tsum (fun t =>
        surv_le_pow Q ρ hQ hρ hρsum (1 - pmin) hrmax0 hrow_upper t) hsum_geom_hi
    have hgeom : ∑' t : ℕ, (1 - pmin) ^ t = (1 - (1 - pmin))⁻¹ :=
      tsum_geometric_of_lt_one hrmax0 hrmax_lt
    calc
      expectedTime Q ρ = ∑' t : ℕ, surv Q ρ t := rfl
      _ ≤ ∑' t : ℕ, (1 - pmin) ^ t := htsum_le
      _ = (1 - (1 - pmin))⁻¹ := hgeom
      _ = (M : ℝ) / ε ^ 2 := by
          dsimp [pmin]
          field_simp [hMne, hεne]
          ring
  have hlower : ε * (M : ℝ) / (1 + s * k) ≤ expectedTime Q ρ := by
    by_cases hpmax_le : pmax ≤ 1
    · have hrmax0' : 0 ≤ 1 - pmax := by linarith
      have hrmax_lt' : 1 - pmax < 1 := by linarith [hpmax0]
      have hsum_geom_lo : Summable (fun t : ℕ => (1 - pmax) ^ t) :=
        summable_geometric_of_lt_one hrmax0' hrmax_lt'
      have hle : ∀ t, (1 - pmax) ^ t ≤ surv Q ρ t :=
        pow_le_surv Q ρ hQ hρ hρsum (1 - pmax) hrmax0'
          (by intro i; exact hrow_lower i)
      have htsum_le : ∑' t : ℕ, (1 - pmax) ^ t ≤ ∑' t : ℕ, surv Q ρ t :=
        hsum_geom_lo.tsum_le_tsum hle hsum_surv
      have hgeom : ∑' t : ℕ, (1 - pmax) ^ t = (1 - (1 - pmax))⁻¹ :=
        tsum_geometric_of_lt_one hrmax0' hrmax_lt'
      calc
        ε * (M : ℝ) / (1 + s * k) = pmax⁻¹ := by
          dsimp [pmax]
          field_simp [h1sk.ne', hεne, hMne]
        _ = (1 - (1 - pmax))⁻¹ := by ring
        _ = ∑' t : ℕ, (1 - pmax) ^ t := hgeom.symm
        _ ≤ ∑' t : ℕ, surv Q ρ t := htsum_le
        _ = expectedTime Q ρ := rfl
    · have hpmax_ge : 1 ≤ pmax := by linarith
      have htarget : ε * (M : ℝ) / (1 + s * k) ≤ 1 := by
        have h1 : ε * (M : ℝ) / (1 + s * k) = 1 / pmax := by
          dsimp [pmax]
          field_simp [h1sk.ne', hεne, hMne]
        rw [h1, one_div]
        exact inv_le_one_of_one_le₀ hpmax_ge
      have hone : 1 ≤ expectedTime Q ρ := by
        have hzero : surv Q ρ 0 = 1 := by
          simp only [surv, alive]
          exact hρsum
        have hsum_nonneg : 0 ≤ ∑' t : ℕ, surv Q ρ (t + 1) :=
          tsum_nonneg (fun t => surv_nonneg Q ρ hQ hρ (t + 1))
        have hsum_eq : expectedTime Q ρ = 1 + ∑' t : ℕ, surv Q ρ (t + 1) := by
          unfold expectedTime
          rw [hsum_surv.tsum_eq_zero_add, hzero]
        rw [hsum_eq]
        linarith
      exact le_trans htarget hone
  exact ⟨hlower, hupper⟩

end LewontinParadox.TwoLocusCoalescence

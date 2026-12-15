/-
! # Passenger equilibrium: linked pseudoselection and diversity

Let `p` be the frequency of a GC-conserving passenger allele `A` at the centre
of a tract, `a(x)` its expected pre-mutation shift given the population state
`x`, `ν` the symmetric centre mutation probability and `λ = (1 − 2ν)²`. Let

    H_* = M/(M − 1) · E[2p(1 − p)]

be the rescaled population heterozygosity (`Hstar`).

## The identity

From the conditional sampling moments of `WrightFisherMoments.lean` and
stationarity of the population distribution,

    [1 − λ(1 − 1/M)] · H_* = 2ν(1 − ν) + λ · { 2E[(1 − 2p)a] − 2E[a²] }

(`passenger_equilibrium`). The two moments `E[(1 − 2p)a]` and `E[a²]` are
reported separately: opposite phase effects can cancel in `E[a]` while
changing diversity through `E[(1 − 2p)a]` and `E[a²]`.

## Neutral solution

With `a = 0`, `H_* = 2Mν(1 − ν)/(1 + 4(M − 1)ν(1 − ν))` (`neutral_Hstar`),
the distinct-chromosome fixed point of `LinkedDynamics.distinct_fixed_point`.

## Two-locus specialization

In the two-locus biased tract-transmission model of `TractTransmission.lean`
the expected passenger shift is `a = 2uδk·D = carryCoeff u δ k · D`
(`passenger_equilibrium_D`, using `passenger_marginal`).

## Whole-tract form

For the whole tract, with `z` the indicator of the central `A` and `I` the
covered interval,

    a(x) = δ · E[1_{centre ∈ I} · (z₂ − z₁) · sgn(G₂ − G₁) | x]

(`tract_shift`): the fair part cancels by exchangeability, and only the
signed product of the central difference with the interval GC contrast
survives. `G` counts GC bases inside the interval.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import LewontinParadox.Heterozygosity
import LewontinParadox.TwoLocus
import LewontinParadox.TractTransmission
import LewontinParadox.WrightFisherMoments
import LewontinParadox.LinkedDynamics
import LewontinParadox.TractChoice

namespace LewontinParadox.PassengerEquilibrium

open Finset
open LewontinParadox.Heterozygosity (het)
open LewontinParadox.WrightFisherMoments (expect het_add)
open LewontinParadox.LinkedDynamics (het_mutated)
open LewontinParadox.TractTransmission (carryCoeff)
open LewontinParadox.TractChoice (sgn)

variable {Ω : Type*} [Fintype Ω]

/-- Rescaled population heterozygosity `H_* = M/(M − 1)·E[2p(1 − p)]`. -/
noncomputable def Hstar (M : ℕ) (w p : Ω → ℝ) : ℝ :=
  (M : ℝ) / ((M : ℝ) - 1) * expect w (fun ω => het (p ω))

/-- **Passenger equilibrium identity.** Stationarity of the population
distribution together with the conditional sampling moments gives

`[1 − λ(1 − 1/M)]·H_* = 2ν(1 − ν) + λ·{2E[(1 − 2p)a] − 2E[a²]}`,

with `λ = (1 − 2ν)²` and `H_* = M/(M − 1)·E[2p(1 − p)]`. -/
theorem passenger_equilibrium
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (ν : ℝ) (p a : Ω → ℝ)
    (hstat : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + a ω)))) :
    (1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ))) * Hstar M w p
      = 2 * ν * (1 - ν)
        + (1 - 2 * ν) ^ 2 * (expect w (fun ω => 2 * (1 - 2 * p ω) * a ω)
            - expect w (fun ω => 2 * (a ω) ^ 2)) := by
  have hMne : (M : ℝ) ≠ 0 := by
    have : (0:ℝ) < M := by exact_mod_cast (lt_trans Nat.zero_lt_one hM)
    exact ne_of_gt this
  have hM1 : (M : ℝ) - 1 ≠ 0 := by
    have : (1:ℝ) < M := by exact_mod_cast hM
    linarith
  have hcne : (1 : ℝ) - 1 / (M : ℝ) ≠ 0 := by
    have hMreal : (1:ℝ) < M := by exact_mod_cast hM
    have hMpos : (0:ℝ) < M := by linarith
    have hlt : 1 / (M : ℝ) < 1 := by
      rw [div_lt_one hMpos]
      linarith
    linarith
  have hpoint : ∀ ω, het (ν + (1 - 2 * ν) * (p ω + a ω))
      = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2
          * (het (p ω) + 2 * (1 - 2 * p ω) * a ω - 2 * (a ω) ^ 2) := by
    intro ω
    rw [het_mutated]
    have h := het_add (p ω) 1 (a ω)
    simp only [one_mul, one_pow] at h
    rw [h]
    ring
  have hexp : expect w (fun ω => het (ν + (1 - 2 * ν) * (p ω + a ω)))
      = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2
          * (expect w (fun ω => het (p ω))
            + expect w (fun ω => 2 * (1 - 2 * p ω) * a ω)
            - expect w (fun ω => 2 * (a ω) ^ 2)) := by
    unfold WrightFisherMoments.expect
    calc ∑ ω, w ω * het (ν + (1 - 2 * ν) * (p ω + a ω))
        = ∑ ω, (w ω * (2 * ν * (1 - ν))
            + (1 - 2 * ν) ^ 2 * (w ω * het (p ω)
              + w ω * (2 * (1 - 2 * p ω) * a ω)
              - w ω * (2 * (a ω) ^ 2))) := by
            refine Finset.sum_congr rfl (fun ω _ => ?_)
            rw [hpoint ω]; ring
      _ = (∑ ω, w ω * (2 * ν * (1 - ν)))
            + (1 - 2 * ν) ^ 2 * ((∑ ω, w ω * het (p ω))
              + (∑ ω, w ω * (2 * (1 - 2 * p ω) * a ω))
              - (∑ ω, w ω * (2 * (a ω) ^ 2))) := by
            rw [Finset.sum_add_distrib]
            congr 1
            rw [← Finset.mul_sum]
            congr 1
            rw [Finset.sum_sub_distrib, Finset.sum_add_distrib]
      _ = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * ((∑ ω, w ω * het (p ω))
              + (∑ ω, w ω * (2 * (1 - 2 * p ω) * a ω))
              - (∑ ω, w ω * (2 * (a ω) ^ 2))) := by
            rw [← Finset.sum_mul, hw1, one_mul]
  -- Let S, A, B be the three expectations and k = M/(M−1).
  set S : ℝ := expect w (fun ω => het (p ω)) with hSdef
  set A : ℝ := expect w (fun ω => 2 * (1 - 2 * p ω) * a ω) with hAdef
  set B : ℝ := expect w (fun ω => 2 * (a ω) ^ 2) with hBdef
  have hstat' : S = (1 - 1 / (M : ℝ)) * (2 * ν * (1 - ν)
      + (1 - 2 * ν) ^ 2 * (S + A - B)) := by
    calc S = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
            het (ν + (1 - 2 * ν) * (p ω + a ω))) := hstat
      _ = (1 - 1 / (M : ℝ)) * (2 * ν * (1 - ν)
            + (1 - 2 * ν) ^ 2 * (S + A - B)) := by rw [hexp]
  have hK : (M : ℝ) / ((M : ℝ) - 1) * (1 - 1 / (M : ℝ)) = 1 := by
    field_simp [hMne, hM1]
  have h2 : (M : ℝ) / ((M : ℝ) - 1) * S
      = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (S + A - B) := by
    calc (M : ℝ) / ((M : ℝ) - 1) * S
        = (M : ℝ) / ((M : ℝ) - 1) * ((1 - 1 / (M : ℝ))
            * (2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (S + A - B))) := by
            conv_lhs => rw [hstat']
      _ = ((M : ℝ) / ((M : ℝ) - 1) * (1 - 1 / (M : ℝ)))
            * (2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (S + A - B)) := by ring
      _ = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (S + A - B) := by rw [hK, one_mul]
  have hH : Hstar M w p = (M : ℝ) / ((M : ℝ) - 1) * S := rfl
  have hck : (1 - 1 / (M : ℝ)) * ((M : ℝ) / ((M : ℝ) - 1)) = 1 := by
    rw [mul_comm]; exact hK
  calc (1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ))) * Hstar M w p
      = (1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ)))
          * ((M : ℝ) / ((M : ℝ) - 1) * S) := by rw [hH]
    _ = (M : ℝ) / ((M : ℝ) - 1) * S - (1 - 2 * ν) ^ 2 * S := by
          have : (1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ)))
              * ((M : ℝ) / ((M : ℝ) - 1) * S)
              = (M : ℝ) / ((M : ℝ) - 1) * S
                - (1 - 2 * ν) ^ 2 * ((1 - 1 / (M : ℝ))
                    * ((M : ℝ) / ((M : ℝ) - 1))) * S := by ring
          rw [this, hck]; ring
    _ = 2 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (A - B) := by
          rw [h2]; ring

/-- **Neutral solution.** With `a = 0`, the equilibrium identity gives the
distinct-chromosome fixed point
`H_* = 2Mν(1 − ν)/(1 + 4(M − 1)ν(1 − ν))`. -/
theorem neutral_Hstar (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (ν : ℝ) (hν0 : 0 ≤ ν) (hν1 : ν ≤ 1)
    (p : Ω → ℝ)
    (hstat0 : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω => het (ν + (1 - 2 * ν) * p ω))) :
    Hstar M w p = 2 * (M : ℝ) * ν * (1 - ν)
      / (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) := by
  have hMne : (M : ℝ) ≠ 0 := by
    have : (0:ℝ) < M := by exact_mod_cast (lt_trans Nat.zero_lt_one hM)
    exact ne_of_gt this
  have hstat : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + 0))) := by
    simpa using hstat0
  have hid := passenger_equilibrium w hw1 M hM ν p (0 : Ω → ℝ) hstat
  have hid' : (1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ))) * Hstar M w p
      = 2 * ν * (1 - ν) := by
    simpa [WrightFisherMoments.expect] using hid
  -- `hid` is now `(1 − λ(1 − 1/M))·H_* = 2ν(1 − ν)` up to zero terms.
  have hcoef : 1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ))
      = (1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν)) / (M : ℝ) := by
    field_simp [hMne]
    ring
  rw [hcoef] at hid'
  have hdenpos : 0 < 1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν) := by
    have hM1le : (0:ℝ) ≤ (M : ℝ) - 1 := by
      have : (1:ℝ) < M := by exact_mod_cast hM
      linarith
    have h4 : (0:ℝ) ≤ 4 := by norm_num
    have hν : 0 ≤ ν * (1 - ν) := mul_nonneg hν0 (by linarith)
    nlinarith
  have hdenne : 1 + 4 * ((M : ℝ) - 1) * ν * (1 - ν) ≠ 0 := ne_of_gt hdenpos
  have h1 := congrArg (fun z => (M : ℝ) * z) hid'
  field_simp [hMne] at h1
  rw [eq_div_iff hdenne]
  ring_nf at h1 ⊢
  linarith

/-- **Two-locus specialization.** With `a = carryCoeff u δ k · D` (the
`TractTransmission` passenger shift `2uδkD`) the identity reads as stated. -/
theorem passenger_equilibrium_D
    (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (ν : ℝ) (u δ k : ℝ) (p D : Ω → ℝ)
    (hstat : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + carryCoeff u δ k * D ω)))) :
    (1 - (1 - 2 * ν) ^ 2 * (1 - 1 / (M : ℝ))) * Hstar M w p
      = 2 * ν * (1 - ν)
        + (1 - 2 * ν) ^ 2
            * (expect w (fun ω => 2 * (1 - 2 * p ω) * (carryCoeff u δ k * D ω))
              - expect w (fun ω => 2 * (carryCoeff u δ k * D ω) ^ 2)) :=
  passenger_equilibrium w hw1 M hM ν p (fun ω => carryCoeff u δ k * D ω) hstat

/-- **From conditional sampling moments and an invariant law to the stationarity
premise.** If `P` is the one-generation transition kernel on population states,
`w` is invariant (`w ω = ∑ ω', w ω' · P ω' ω`), and conditional on state `ω`
the sampling moments give
`E[het(p') | ω] = (1 − 1/M)·het(ν + (1 − 2ν)(p ω + a ω))`, then the stationarity
premise `hstat` of `passenger_equilibrium` holds. -/
theorem hstat_of_invariant_law
    (w : Ω → ℝ) (M : ℕ) (hM : 1 < M) (ν : ℝ) (p a : Ω → ℝ)
    (P : Ω → Ω → ℝ)
    (hinv : ∀ ω, w ω = ∑ ω', w ω' * P ω' ω)
    (hsamp : ∀ ω, ∑ ω', P ω ω' * het (p ω')
      = (1 - 1 / (M : ℝ)) * het (ν + (1 - 2 * ν) * (p ω + a ω))) :
    expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + a ω))) := by
  unfold WrightFisherMoments.expect
  calc ∑ ω, w ω * het (p ω)
      = ∑ ω, (∑ ω', w ω' * P ω' ω) * het (p ω) := by
          refine Finset.sum_congr rfl (fun ω _ => ?_)
          rw [hinv ω]
    _ = ∑ ω, ∑ ω', w ω' * P ω' ω * het (p ω) := by
          refine Finset.sum_congr rfl (fun ω _ => ?_)
          rw [Finset.sum_mul]
    _ = ∑ ω', ∑ ω, w ω' * P ω' ω * het (p ω) := Finset.sum_comm
    _ = ∑ ω', w ω' * ∑ ω, P ω' ω * het (p ω) := by
          refine Finset.sum_congr rfl (fun ω' _ => ?_)
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl (fun ω _ => by ring)
    _ = ∑ ω', w ω' * ((1 - 1 / (M : ℝ))
          * het (ν + (1 - 2 * ν) * (p ω' + a ω'))) := by
          refine Finset.sum_congr rfl (fun ω' _ => ?_)
          rw [hsamp ω']
    _ = (1 - 1 / (M : ℝ)) * ∑ ω', w ω'
          * het (ν + (1 - 2 * ν) * (p ω' + a ω')) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl (fun ω' _ => by ring)

/-- **Passenger marginal applied to actual haplotype frequencies.** For a
collection of haplotype-frequency vectors `x ω` (each normalised), the
expected center-A shift of the two-locus biased tract rule is `b·D(x ω)` with
`b = carryCoeff u δ k` (`TractTransmission.passenger_marginal`). -/
theorem passenger_shift_eq_carry {Ω : Type*} [Fintype Ω]
    (x : Ω → LewontinParadox.TwoLocus.Hap → ℝ)
    (hn : ∀ ω, ∑ i, x ω i = 1) (s b : ℝ) :
    (fun ω => LewontinParadox.TwoLocus.p
        (LewontinParadox.TractTransmission.gametes s b (x ω))
        - LewontinParadox.TwoLocus.p (x ω))
      = fun ω => b * LewontinParadox.TwoLocus.D (x ω) := by
  funext ω
  rw [LewontinParadox.TractTransmission.passenger_marginal (x ω) (hn ω) s b]
  ring

/-! ## The whole-tract shift formula -/

/-- A three-site haplotype: at the flank sites `true` means S (G/C); at the
central site `true` means the GC-conserving allele A. -/
abbrev Hap3 := Fin 3 → Bool

/-- Indicator of the central A. -/
def centerA (h : Hap3) : ℝ := if h 1 then 1 else 0

/-- GC count inside the interval `I`, counting only flank (W/S) sites. -/
noncomputable def gcCount (I : Finset (Fin 3)) (h : Hap3) : ℝ :=
  ∑ j ∈ I, if j = 1 then 0 else (if h j then 1 else 0)

/-- Whole-tract choice of the second homolog with probability
`1/2 + δ·sgn(G₂ − G₁)` (conditional on coverage of the centre). -/
noncomputable def centerAfter (I : Finset (Fin 3)) (δ : ℝ) (x : Hap3 → ℝ) : ℝ :=
  ∑ h1, ∑ h2, x h1 * x h2
    * ((1 / 2 + δ * sgn (gcCount I h2 - gcCount I h1)) * centerA h2
      + (1 / 2 - δ * sgn (gcCount I h2 - gcCount I h1)) * centerA h1)

/-- Interval average of the whole-tract shift over a distribution `μ` on
intervals; intervals not containing the centre contribute zero shift. -/
noncomputable def intervalShift (μ : Finset (Fin 3) → ℝ) (x : Hap3 → ℝ) (δ : ℝ) : ℝ :=
  ∑ I, if (1 : Fin 3) ∈ I then
      μ I * (δ * ∑ h1, ∑ h2, x h1 * x h2
        * ((centerA h2 - centerA h1) * sgn (gcCount I h2 - gcCount I h1)))
    else 0

/-- **Whole-tract shift.** For an interval containing the centre, the
expected central-A shift of the whole-tract sign rule equals

`δ · E[(z₂ − z₁)·sgn(G₂ − G₁)]`

over ordered pairs; the fair part cancels by exchangeability. -/
theorem tract_shift (x : Hap3 → ℝ) (hx : ∑ h, x h = 1)
    (I : Finset (Fin 3)) (hc : (1 : Fin 3) ∈ I) (δ : ℝ) :
    centerAfter I δ x - ∑ h, x h * centerA h
      = δ * ∑ h1, ∑ h2, x h1 * x h2
          * ((centerA h2 - centerA h1) * sgn (gcCount I h2 - gcCount I h1)) := by
  have hexp : centerAfter I δ x
      = ∑ h1, ∑ h2, x h1 * x h2
          * ((1 / 2) * (centerA h2 - centerA h1)
            + δ * sgn (gcCount I h2 - gcCount I h1) * (centerA h2 - centerA h1))
        + ∑ h1, ∑ h2, x h1 * x h2 * centerA h1 := by
    unfold centerAfter
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl (fun h1 _ => ?_)
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl (fun h2 _ => ?_)
    ring
  have hcancel : ∑ h1, ∑ h2, x h1 * x h2 * ((1 / 2) * (centerA h2 - centerA h1)) = 0 := by
    have hA : ∑ h1, ∑ h2, x h1 * x h2 * centerA h2 = ∑ h, x h * centerA h := by
      calc ∑ h1, ∑ h2, x h1 * x h2 * centerA h2
          = ∑ h1, x h1 * (∑ h2, x h2 * centerA h2) := by
              refine Finset.sum_congr rfl (fun h1 _ => ?_)
              rw [Finset.mul_sum]
              exact Finset.sum_congr rfl (fun h2 _ => by ring)
        _ = (∑ h1, x h1) * (∑ h2, x h2 * centerA h2) := by
              rw [Finset.sum_mul_sum]
              refine Finset.sum_congr rfl (fun h1 _ => ?_)
              rw [Finset.mul_sum]
        _ = ∑ h, x h * centerA h := by rw [hx, one_mul]
    have hB : ∑ h1, ∑ h2, x h1 * x h2 * centerA h1 = ∑ h, x h * centerA h := by
      calc ∑ h1, ∑ h2, x h1 * x h2 * centerA h1
          = ∑ h1, (x h1 * centerA h1) * (∑ h2, x h2) := by
              refine Finset.sum_congr rfl (fun h1 _ => ?_)
              rw [Finset.mul_sum]
              exact Finset.sum_congr rfl (fun h2 _ => by ring)
        _ = (∑ h1, x h1 * centerA h1) * (∑ h2, x h2) := by
              rw [Finset.sum_mul_sum]
              refine Finset.sum_congr rfl (fun h1 _ => ?_)
              rw [Finset.mul_sum]
        _ = ∑ h, x h * centerA h := by rw [hx, mul_one]
    have hdiff : ∑ h1, ∑ h2, x h1 * x h2 * ((1 / 2) * (centerA h2 - centerA h1))
        = (1 / 2) * (∑ h1, ∑ h2, x h1 * x h2 * centerA h2)
          - (1 / 2) * (∑ h1, ∑ h2, x h1 * x h2 * centerA h1) := by
      have hpt : ∀ h1 h2, x h1 * x h2 * ((1 / 2) * (centerA h2 - centerA h1))
          = (1 / 2) * (x h1 * x h2 * centerA h2)
            - (1 / 2) * (x h1 * x h2 * centerA h1) := by intro h1 h2; ring
      simp only [hpt, Finset.sum_sub_distrib]
      rw [Finset.mul_sum, Finset.mul_sum]
      congr 1
      · refine Finset.sum_congr rfl (fun h1 _ => ?_)
        rw [Finset.mul_sum]
      · refine Finset.sum_congr rfl (fun h1 _ => ?_)
        rw [Finset.mul_sum]
    rw [hdiff, hA, hB]
    ring
  have hrest : ∑ h1, ∑ h2, x h1 * x h2
        * (δ * sgn (gcCount I h2 - gcCount I h1) * (centerA h2 - centerA h1))
      = δ * ∑ h1, ∑ h2, x h1 * x h2
          * ((centerA h2 - centerA h1) * sgn (gcCount I h2 - gcCount I h1)) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun h1 _ => ?_)
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun h2 _ => ?_)
    ring
  have hp : ∑ h1, ∑ h2, x h1 * x h2 * centerA h1 = ∑ h, x h * centerA h := by
    have : ∑ h2, x h2 = 1 := hx
    calc ∑ h1, ∑ h2, x h1 * x h2 * centerA h1
        = ∑ h1, (x h1 * centerA h1) * ∑ h2, x h2 := by
          refine Finset.sum_congr rfl (fun h1 _ => ?_)
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl (fun h2 _ => ?_)
          ring
      _ = ∑ h, x h * centerA h := by
          rw [hx]
          refine Finset.sum_congr rfl (fun h1 _ => by ring)
  have hA : ∑ h1, ∑ h2, x h1 * x h2
        * ((1 / 2) * (centerA h2 - centerA h1)
          + δ * sgn (gcCount I h2 - gcCount I h1) * (centerA h2 - centerA h1))
      = (∑ h1, ∑ h2, x h1 * x h2 * ((1 / 2) * (centerA h2 - centerA h1)))
        + (∑ h1, ∑ h2, x h1 * x h2
            * (δ * sgn (gcCount I h2 - gcCount I h1) * (centerA h2 - centerA h1))) := by
    simp only [mul_add, Finset.sum_add_distrib]
  rw [hexp, hA, hcancel, zero_add, hrest, hp]
  ring

end LewontinParadox.PassengerEquilibrium

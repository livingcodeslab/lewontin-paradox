/-
! # The extra rate C_M for a GC-conserving passenger

Both components use distinct-copy Hstar in the denominator. The systematic
component is positive for a shift towards the more frequent label. A separate
pair-system bound concerns their sum, without assuming either sign for it.
-/

import LewontinParadox.PassengerEquilibrium
import LewontinParadox.ParentalBounds

namespace LewontinParadox.PassengerEquilibrium

open LewontinParadox.Heterozygosity (het het_nonneg het_le_half)
open LewontinParadox.WrightFisherMoments (expect)
open LewontinParadox.TractChoice (sgn)

variable {Ω : Type*} [Fintype Ω]

noncomputable def systematicCM (M : ℕ) (w p a : Ω → ℝ) : ℝ :=
  expect w (fun ω => 2 * (2 * p ω - 1) * a ω) / Hstar M w p

noncomputable def quadraticCM (M : ℕ) (w p a : Ω → ℝ) : ℝ :=
  expect w (fun ω => 2 * (a ω) ^ 2) / Hstar M w p

noncomputable def passengerCM (M : ℕ) (w p a : Ω → ℝ) : ℝ :=
  systematicCM M w p a + quadraticCM M w p a

/-- Rearrangement before division, also valid when the mutation input vanishes. -/
theorem passengerCM_balance (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (ν : ℝ) (p a : Ω → ℝ) (hH : 0 < Hstar M w p)
    (hstat : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + a ω)))) :
    (4 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (1 / (M : ℝ) + passengerCM M w p a))
      * Hstar M w p = 2 * ν * (1 - ν) := by
  have he := passenger_equilibrium w hw1 M hM ν p a hstat
  have hlin : expect w (fun ω => 2 * (1 - 2 * p ω) * a ω) =
      -expect w (fun ω => 2 * (2 * p ω - 1) * a ω) := by
    unfold expect
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl (fun ω _ => by ring)
  rw [hlin] at he
  have hCM : passengerCM M w p a * Hstar M w p =
      expect w (fun ω => 2 * (2 * p ω - 1) * a ω) + expect w (fun ω => 2 * (a ω) ^ 2) := by
    unfold passengerCM systematicCM quadraticCM
    rw [← add_div, div_mul_cancel₀ _ hH.ne']
  linear_combination he + (1 - 2 * ν) ^ 2 * hCM

/-- Exact fixed point. Positive mutation input and Hstar imply a nonzero
    denominator; no sign assumption on passengerCM is needed. -/
theorem passengerCM_fixed_point (w : Ω → ℝ) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hM : 1 < M) (ν : ℝ) (hν : 0 < ν) (hν1 : ν < 1)
    (p a : Ω → ℝ) (hH : 0 < Hstar M w p)
    (hstat : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + a ω)))) :
    Hstar M w p = 2 * ν * (1 - ν) /
      (4 * ν * (1 - ν) + (1 - 2 * ν) ^ 2 * (1 / (M : ℝ) + passengerCM M w p a)) := by
  have he := passengerCM_balance w hw1 M hM ν p a hH hstat
  have hpos : 0 < 2 * ν * (1 - ν) := mul_pos (by positivity) (by linarith)
  apply (eq_div_iff ?_).mpr
  · rw [mul_comm]; exact he
  · intro h
    rw [h, zero_mul] at he
    exact hpos.ne he

/-- A uniform shift bound must be squared, doubled and divided by Hstar. -/
theorem quadraticCM_le (w p a : Ω → ℝ) (hw : ∀ ω, 0 ≤ w ω) (hw1 : ∑ ω, w ω = 1)
    (M : ℕ) (hH : 0 < Hstar M w p) (d : ℝ) (ha : ∀ ω, |a ω| ≤ d) :
    quadraticCM M w p a ≤ 2 * d ^ 2 / Hstar M w p := by
  apply div_le_div_of_nonneg_right _ hH.le
  calc
    _ ≤ ∑ ω, w ω * (2 * d ^ 2) := by
      refine Finset.sum_le_sum (fun ω _ => mul_le_mul_of_nonneg_left ?_ (hw ω))
      have hs := sq_le_sq' (abs_le.mp (ha ω)).1 (abs_le.mp (ha ω)).2
      linarith
    _ = _ := by rw [← Finset.sum_mul, hw1, one_mul]

private lemma mean_het_eq (M : ℕ) (hM : 1 < M) (w p : Ω → ℝ) :
    expect w (fun ω => het (p ω)) = (1 - 1 / (M : ℝ)) * Hstar M w p := by
  have h : (1 : ℝ) < M := by exact_mod_cast hM
  have h0 : (M : ℝ) ≠ 0 := by linarith
  have h1 : (M : ℝ) - 1 ≠ 0 := by linarith
  unfold Hstar
  field_simp

/-- The stronger shift envelope d·het(p) removes the small denominator. -/
theorem quadraticCM_le_of_het (w p a : Ω → ℝ) (hw : ∀ ω, 0 ≤ w ω)
    (M : ℕ) (hM : 1 < M) (hH : 0 < Hstar M w p) (d : ℝ)
    (hp : ∀ ω, 0 ≤ p ω ∧ p ω ≤ 1) (ha : ∀ ω, |a ω| ≤ d * het (p ω)) :
    quadraticCM M w p a ≤ d ^ 2 * (1 - 1 / (M : ℝ)) := by
  rw [quadraticCM, div_le_iff₀ hH, mul_assoc, ← mean_het_eq M hM]
  unfold expect
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum (fun ω _ => ?_)
  rw [mul_left_comm (d ^ 2)]
  apply mul_le_mul_of_nonneg_left _ (hw ω)
  have hs := sq_le_sq' (abs_le.mp (ha ω)).1 (abs_le.mp (ha ω)).2
  have hh := het_nonneg (hp ω).1 (hp ω).2
  nlinarith [mul_nonneg (sq_nonneg d) (mul_nonneg hh (sub_nonneg.mpr (het_le_half (hp ω).1 (hp ω).2)))]

/-- Envelope for the signed total, using only that the shifted and original
    frequencies have sum in [0,2]. -/
theorem abs_passengerCM_le_of_het (w p a : Ω → ℝ) (hw : ∀ ω, 0 ≤ w ω)
    (M : ℕ) (hM : 1 < M) (hH : 0 < Hstar M w p) (d : ℝ)
    (ha : ∀ ω, |a ω| ≤ d * het (p ω)) (hp : ∀ ω, |2 * p ω - 1 + a ω| ≤ 1) :
    |passengerCM M w p a| ≤ 2 * d * (1 - 1 / (M : ℝ)) := by
  rw [passengerCM, systematicCM, quadraticCM, ← add_div, abs_div, abs_of_pos hH,
    div_le_iff₀ hH, mul_assoc, ← mean_het_eq M hM]
  unfold expect
  rw [← Finset.sum_add_distrib, Finset.mul_sum]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  refine Finset.sum_le_sum (fun ω _ => ?_)
  rw [show w ω * (2 * (2 * p ω - 1) * a ω) + w ω * (2 * a ω ^ 2) =
      2 * w ω * ((2 * p ω - 1 + a ω) * a ω) by ring,
      abs_mul, abs_of_nonneg (mul_nonneg (by norm_num) (hw ω)), abs_mul,
      show 2 * d * (w ω * het (p ω)) = 2 * w ω * (d * het (p ω)) by ring]
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg (by norm_num) (hw ω))
  exact (mul_le_of_le_one_left (abs_nonneg _) (hp ω)).trans (ha ω)

/-! ## The envelopes in the two models -/

/-- In the ordered-pair two-locus rule the relevant envelope is b/2. -/
theorem carry_shift_le_het (x : TwoLocus.Hap → ℝ) (hx : ∀ i, 0 ≤ x i)
    (hn : ∑ i, x i = 1) (b : ℝ) (hb : 0 ≤ b) :
    |b * TwoLocus.D x| ≤ b / 2 * het (TwoLocus.p x) := by
  have hsum := TractTransmission.sum_four_eq_one hn
  rw [abs_mul, abs_of_nonneg hb, TwoLocus.ld_eq_det x hn,
    show b / 2 * het (TwoLocus.p x) = b * (TwoLocus.p x * (1 - TwoLocus.p x)) by
      unfold het; ring]
  apply mul_le_mul_of_nonneg_left _ hb
  unfold TwoLocus.p
  rw [show 1 - (x 0 + x 1) = x 2 + x 3 by linarith]
  apply abs_le.mpr
  constructor <;> nlinarith [mul_nonneg (hx 0) (hx 2), mul_nonneg (hx 0) (hx 3),
    mul_nonneg (hx 1) (hx 2), mul_nonneg (hx 1) (hx 3)]

/-- For any sign score bounded by one, the two parents have to differ at
    the binary passenger. The resulting factor is het(p), not one. -/
theorem signed_pair_le_het (x z : Ω → ℝ) (hx : ∀ i, 0 ≤ x i)
    (hn : ∑ i, x i = 1) (hz : ∀ i, z i = 0 ∨ z i = 1)
    (g : Ω → Ω → ℝ) (hg : ∀ i j, |g i j| ≤ 1) :
    |∑ i, ∑ j, x i * x j * ((z j - z i) * g i j)| ≤ het (∑ i, x i * z i) := by
  calc
    _ ≤ ∑ i, ∑ j, (x i * (x j * z j) + x i * z i * x j
          - 2 * (x i * z i) * (x j * z j)) := by
      apply (Finset.abs_sum_le_sum_abs _ _).trans
      refine Finset.sum_le_sum (fun i _ => (Finset.abs_sum_le_sum_abs _ _).trans ?_)
      refine Finset.sum_le_sum (fun j _ => ?_)
      rw [abs_mul, abs_of_nonneg (mul_nonneg (hx i) (hx j)), abs_mul]
      apply (mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (abs_nonneg _) (hg i j))
        (mul_nonneg (hx i) (hx j))).trans
      rcases hz i with hi | hi <;> rcases hz j with hj | hj <;> rw [hi, hj] <;>
        norm_num
      apply le_of_eq
      ring
    _ = _ := by
      simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, hn,
        mul_one, one_mul, ← Finset.sum_mul]
      unfold het
      ring

/-- In intervalShift the envelope is δ times total centre coverage. -/
theorem intervalShift_le_het (μ : Finset (Fin 3) → ℝ) (hμ : ∀ I, 0 ≤ μ I)
    (x : Hap3 → ℝ) (hx : ∀ i, 0 ≤ x i) (hn : ∑ i, x i = 1) (δ : ℝ) (hδ : 0 ≤ δ) :
    |intervalShift μ x δ| ≤ ((∑ I, if (1 : Fin 3) ∈ I then μ I else 0) * δ) *
      het (∑ i, x i * centerA i) := by
  unfold intervalShift
  rw [Finset.sum_mul, Finset.sum_mul]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  refine Finset.sum_le_sum (fun I _ => ?_)
  by_cases hi : (1 : Fin 3) ∈ I
  · rw [if_pos hi, if_pos hi, ← mul_assoc, abs_mul,
      abs_of_nonneg (mul_nonneg (hμ I) hδ)]
    apply mul_le_mul_of_nonneg_left _ (mul_nonneg (hμ I) hδ)
    apply signed_pair_le_het x centerA hx hn
    · intro h; unfold centerA; split <;> simp
    · intro i j; unfold sgn; split <;> [simp; split <;> simp]
  · simp [hi]

/-! ## From transient pair rows to a bound on the extra rate -/

/-- A finite pair Bellman equation and the balance equation force the total
    rate 1/M + C_M between the smallest and largest row absorption bounds.
    The statewise solution y is a mismatch probability, or a mean time for
    λ = 1 if the input and H are rescaled. -/
theorem passengerCM_bounds_of_pair_system {ι : Type*} [Fintype ι]
    (Q : ι → ι → ℝ) (ρ y : ι → ℝ) (hQ : ∀ i j, 0 ≤ Q i j)
    (hρ : ∀ i, 0 ≤ ρ i) (hρ1 : ∑ i, ρ i = 1) (hy : ∀ i, 0 ≤ y i)
    (L U lam input H rate : ℝ) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (hL : 0 ≤ L) (hLU : L ≤ U) (hH : 0 < H) (havg : ∑ i, ρ i * y i = H)
    (hstep : ∀ i, L ≤ 1 - ∑ j, Q i j ∧ 1 - ∑ j, Q i j ≤ U)
    (hpair : ∀ i, y i = input + lam * ∑ j, Q i j * y j)
    (hbalance : (1 - lam + lam * rate) * H = input) :
    L ≤ rate ∧ rate ≤ U := by
  have hne : (Finset.univ : Finset ι).Nonempty := by
    by_contra h
    rw [Finset.not_nonempty_iff_eq_empty.mp h, Finset.sum_empty] at hρ1
    norm_num at hρ1
  obtain ⟨i, _, hi⟩ := Finset.exists_min_image Finset.univ y hne
  obtain ⟨k, _, hk⟩ := Finset.exists_max_image Finset.univ y hne
  have bounds (f : ι → ℝ) (hf : ∀ j, 0 ≤ f j) :
      (∑ j, f j) * y i ≤ ∑ j, f j * y j ∧ ∑ j, f j * y j ≤ (∑ j, f j) * y k := by
    rw [Finset.sum_mul, Finset.sum_mul]
    exact ⟨Finset.sum_le_sum (fun j hj => mul_le_mul_of_nonneg_left (hi j hj) (hf j)),
      Finset.sum_le_sum (fun j hj => mul_le_mul_of_nonneg_left (hk j hj) (hf j))⟩
  have hmean := bounds ρ hρ
  rw [havg, hρ1, one_mul, one_mul] at hmean
  have hlo : (1 - lam + lam * L) * H ≤ input := by
    apply (mul_le_mul_of_nonneg_left hmean.2
      (show 0 ≤ 1 - lam + lam * L by nlinarith)).trans
    have hsum := (bounds (Q k) (hQ k)).2.trans
      (mul_le_mul_of_nonneg_right (show (∑ j, Q k j) ≤ 1 - L by linarith [(hstep k).1]) (hy k))
    linarith [mul_le_mul_of_nonneg_left hsum hlam.le, hpair k]
  have hhi : input ≤ (1 - lam + lam * U) * H := by
    apply le_trans _ (mul_le_mul_of_nonneg_left hmean.1
      (show 0 ≤ 1 - lam + lam * U by nlinarith))
    have hsum := (mul_le_mul_of_nonneg_right
      (show 1 - U ≤ ∑ j, Q i j by linarith [(hstep i).2]) (hy i)).trans
      (bounds (Q i) (hQ i)).1
    linarith [mul_le_mul_of_nonneg_left hsum hlam.le, hpair i]
  constructor
  · apply le_of_mul_le_mul_left _ (mul_pos hlam hH)
    linarith
  · apply le_of_mul_le_mul_left _ (mul_pos hlam hH)
    linarith

/-- Cross moment conditional on a polymorphic child marker count. The group
    frequencies X and Y have the two binomial first and second moments and
    independent product moment. t is the realised child S fraction, h its
    probability, ρ = 1/M, and L the pre-passenger-mutation difference of the
    two conditional passenger frequencies. The last term has zero mean after
    tilting the binomial count law by t(1-t), not before that tilt. -/
theorem tilted_cross_moment (w X Y : Ω → ℝ) (t h ρ ν p a L u v : ℝ)
    (hX : expect w X = u) (hY : expect w Y = v)
    (hXX : t * expect w (fun ω => X ω ^ 2) = t * u ^ 2 + ρ * u * (1 - u))
    (hYY : (1 - t) * expect w (fun ω => Y ω ^ 2) = (1 - t) * v ^ 2 + ρ * v * (1 - v))
    (hXY : expect w (fun ω => X ω * Y ω) = u * v)
    (hmean : h * u + (1 - h) * v = ν + (1 - 2 * ν) * (p + a))
    (hdiff : u - v = (1 - 2 * ν) * L) :
    expect w (fun ω => (2 * (t * X ω + (1 - t) * Y ω) - 1) * (X ω - Y ω)) =
      (1 - 2 * ν) ^ 2 * ((1 - 2 * ρ) * (2 * (p + a) - 1) * L
        + 2 * (t - h - ρ * (1 - 2 * h)) * L ^ 2) := by
  calc
    _ = 2 * (t * expect w (fun ω => X ω ^ 2)) - 2 * ((1 - t) * expect w (fun ω => Y ω ^ 2))
        + 2 * (1 - 2 * t) * expect w (fun ω => X ω * Y ω) - expect w X + expect w Y := by
      unfold expect
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl (fun ω _ => by ring)
    _ = (1 - 2 * ρ) * (2 * (h * u + (1 - h) * v) - 1) * (u - v)
        + 2 * (t - h - ρ * (1 - 2 * h)) * (u - v) ^ 2 := by
      rw [hXX, hYY, hXY, hX, hY]
      ring
    _ = _ := by rw [hmean, hdiff]; ring

/-- Full-support marker mutation: if each conditional passenger-parent law
    dominates ε times the same probability vector c, and the first law has
    density at most B/ε relative to uniform, the collision rate is order 1/M.
    Indices here are individual parental copies, not marker classes. -/
theorem parent_collision_bounds (M : ℕ) (hM : 0 < M) (ε B : ℝ) (he : 0 < ε)
    (c u v : Fin M → ℝ) (hc : ∀ i, 0 ≤ c i) (hc1 : ∑ i, c i = 1) (hv1 : ∑ i, v i = 1)
    (hu : ∀ i, ε * c i ≤ u i) (hv : ∀ i, ε * c i ≤ v i)
    (hu' : ∀ i, u i ≤ B / (ε * M)) :
    ε ^ 2 / (M : ℝ) ≤ ∑ i, u i * v i ∧ ∑ i, u i * v i ≤ B / (ε * M) := by
  have hm : (0 : ℝ) < M := by exact_mod_cast hM
  have hmin : 1 / (M : ℝ) ≤ ∑ i, c i ^ 2 := by
    have hsq : 0 ≤ ∑ i, (c i ^ 2 - 2 / (M : ℝ) * c i + (1 / (M : ℝ)) ^ 2) := by
      refine Finset.sum_nonneg (fun i _ => ?_)
      convert sq_nonneg (c i - 1 / (M : ℝ)) using 1
      ring
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      hc1, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hsq
    field_simp at hsq ⊢
    linarith
  constructor
  · calc
      _ = ε ^ 2 * (1 / (M : ℝ)) := by ring
      _ ≤ ε ^ 2 * ∑ i, c i ^ 2 := mul_le_mul_of_nonneg_left hmin (sq_nonneg ε)
      _ ≤ _ := by
        rw [Finset.mul_sum]
        refine Finset.sum_le_sum (fun i _ => ?_)
        have h := mul_nonneg he.le (hc i)
        rw [← mul_pow, sq]
        exact mul_le_mul (hu i) (hv i) h (h.trans (hu i))
  · calc
      _ ≤ ∑ i, B / (ε * M) * v i := Finset.sum_le_sum (fun i _ =>
          mul_le_mul_of_nonneg_right (hu' i) ((mul_nonneg he.le (hc i)).trans (hv i)))
      _ = _ := by rw [← Finset.mul_sum, hv1, mul_one]

open LewontinParadox.TwoLocusCoalescence (pairCoal parentalS parentalS_pairCoal_bounds)

/-- Conditional probability of an S parent given the sampled child's marker
    (`true` for S). The parameter q is the *parental* S frequency. -/
noncomputable def markerPosterior (s k r α β q : ℝ) (childS : Bool) : ℝ :=
  let y := q + s * (q * (1 - q))
  let c := q + s * k * (q * (1 - q))
  if childS then parentalS y c r (1 - α) β else parentalS y c r α (1 - β)

/-- Two-locus obstruction at every M. The probabilistic premises are the
    forward stationary sampling equation, the pair mismatch Bellman equation
    with the same average Hstar, and the decomposition of row absorption as
    a probability mixture over parental counts. No step inequalities or
    bounds on the stationary count weights are assumed. -/
theorem passengerCM_two_locus_bounds {ι J : Type*} [Fintype ι] [Fintype J]
    (M : ℕ) (hM : 1 < M) (ν : ℝ) (hν0 : 0 ≤ ν) (hν : ν < 1/2)
    (s k r α β ε : ℝ) (hs : 0 ≤ s ∧ s ≤ 1) (hk : 0 ≤ k ∧ k ≤ 1)
    (hr : 0 ≤ r ∧ r ≤ 1) (he : 0 < ε)
    (hα : ε ≤ α ∧ α ≤ 1 - ε) (hβ : ε ≤ β ∧ β ≤ 1 - ε)
    (w p a : Ω → ℝ) (hw1 : ∑ ω, w ω = 1) (hH : 0 < Hstar M w p)
    (hstat : expect w (fun ω => het (p ω))
      = (1 - 1 / (M : ℝ)) * expect w (fun ω =>
          het (ν + (1 - 2 * ν) * (p ω + a ω))))
    (Q : ι → ι → ℝ) (ρ y : ι → ℝ) (hQ : ∀ i j, 0 ≤ Q i j)
    (hρ : ∀ i, 0 ≤ ρ i) (hρ1 : ∑ i, ρ i = 1) (hy : ∀ i, 0 ≤ y i)
    (havg : ∑ i, ρ i * y i = Hstar M w p)
    (hpair : ∀ i, y i = 2 * ν * (1 - ν) + (1 - 2 * ν)^2 * ∑ j, Q i j * y j)
    (q : J → ℝ) (hq : ∀ j, 0 ≤ q j ∧ q j ≤ 1) (x₁ x₂ : ι → Bool)
    (R : ι → J → ℝ) (hR : ∀ i j, 0 ≤ R i j) (hR1 : ∀ i, ∑ j, R i j = 1)
    (hblock : ∀ i, 1 - ∑ l, Q i l = ∑ j, R i j * pairCoal M (q j)
      (markerPosterior s k r α β (q j) (x₁ i)) (markerPosterior s k r α β (q j) (x₂ i))) :
    ε^2 / (M : ℝ) ≤ 1 / (M : ℝ) + passengerCM M w p a ∧
      1 / (M : ℝ) + passengerCM M w p a ≤ 1 / (ε * (M : ℝ)) := by
  have hm : (0 : ℝ) < M := by exact_mod_cast Nat.zero_lt_of_lt hM
  have hl : 0 < (1 - 2 * ν)^2 := sq_pos_of_ne_zero (by linarith)
  have hlu : ε^2 / (M : ℝ) ≤ 1 / (ε * (M : ℝ)) := by
    have hh : ε ≤ 1 / 2 := by linarith
    exact (div_le_div_of_nonneg_right (show ε^2 ≤ 1 by nlinarith) hm.le).trans
      (one_div_le_one_div_of_le (mul_pos he hm) (by nlinarith))
  apply passengerCM_bounds_of_pair_system Q ρ y hQ hρ hρ1 hy _ _ _ _ _ _ hl (by nlinarith)
    (by positivity) hlu hH havg _ hpair
  · rw [show 1 - (1 - 2 * ν)^2 = 4 * ν * (1 - ν) by ring]
    exact passengerCM_balance w hw1 M hM ν p a hH hstat
  intro i
  rw [hblock i]
  have bound (j : J) := parentalS_pairCoal_bounds (M : ℝ) (q j) s k r α β ε hm
    (hq j) hs hk hr he hα hβ (markerPosterior s k r α β (q j) (x₁ i))
    (markerPosterior s k r α β (q j) (x₂ i))
    (by unfold markerPosterior; split <;> simp) (by unfold markerPosterior; split <;> simp)
  constructor
  · calc
      _ = ∑ j, R i j * (ε^2 / (M : ℝ)) := by rw [← Finset.sum_mul, hR1, one_mul]
      _ ≤ _ := Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (bound j).1 (hR i j))
  · calc
      _ ≤ ∑ j, R i j * (1 / (ε * (M : ℝ))) :=
        Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (bound j).2 (hR i j))
      _ = _ := by rw [← Finset.sum_mul, hR1, one_mul]

end LewontinParadox.PassengerEquilibrium

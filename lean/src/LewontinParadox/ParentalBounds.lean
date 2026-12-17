/-
! # Conditional parental-S probabilities in the two-locus solver

q is the S frequency, y its value after marker drive, c the probability of
an S passenger parent, h the child S probability after mutation. u and v
are the two likelihoods for the observed child marker given the gamete
marker S and W. Recombination mixes the linked and independent joints.
-/

import LewontinParadox.TwoLocusCoalescence

namespace LewontinParadox.TwoLocusCoalescence

/-- Probability that a child's passenger parent carried S, conditional on
    observing the specified marker outcome in the child. -/
noncomputable def parentalS (y c r u v : ℝ) : ℝ :=
  let h := u * y + v * (1 - y)
  c * ((1 - r) * u + r * h) / h

/-- The two columns are exactly the joint-over-marginal formulas of
    passenger_reference.pair_system, including the complementary outcome. -/
theorem parentalS_columns (y c r α β : ℝ) :
    let j := (1 - r) * c + r * c * y
    let joint := (1 - α) * j + β * (c - j)
    let h := β + (1 - α - β) * y
    parentalS y c r (1 - α) β = joint / h ∧
    parentalS y c r α (1 - β) = (c - joint) / (1 - h) := by
  dsimp [parentalS]
  constructor <;> congr 1 <;> ring

private lemma mix_margin {ε u v t : ℝ} (hu : ε ≤ u ∧ u ≤ 1 - ε)
    (hv : ε ≤ v ∧ v ≤ 1 - ε) (ht : 0 ≤ t ∧ t ≤ 1) :
    ε ≤ u * t + v * (1 - t) ∧ u * t + v * (1 - t) ≤ 1 - ε := by
  constructor
  · linarith [mul_le_mul_of_nonneg_right hu.1 ht.1,
      mul_le_mul_of_nonneg_right hv.1 (sub_nonneg.mpr ht.2)]
  · linarith [mul_le_mul_of_nonneg_right hu.2 ht.1,
      mul_le_mul_of_nonneg_right hv.2 (sub_nonneg.mpr ht.2)]

/-- Sharp binary-channel gap bound. Expand h(1-h) in y², (1-y)² and
    y(1-y), then use y² + (1-y)² ≥ 2y(1-y). -/
private lemma channel_gap {ε u v y : ℝ} (he : 0 < ε)
    (hu : ε ≤ u ∧ u ≤ 1 - ε) (hv : ε ≤ v ∧ v ≤ 1 - ε)
    (hy : 0 ≤ y ∧ y ≤ 1) :
    let h := u * y + v * (1 - y)
    |u - v| * y * (1 - y) ≤ (1 - 2 * ε) * (h * (1 - h)) := by
  intro h
  have he1 : ε ≤ 1 := by linarith
  have he2 : 0 ≤ 1 - 2 * ε := by linarith
  have hed : |u - v| ≤ 1 - 2 * ε := abs_le.mpr ⟨by linarith, by linarith⟩
  have hvy := mul_nonneg hy.1 (sub_nonneg.mpr hy.2)
  have hu' : ε * (1 - ε) ≤ u * (1 - u) := by nlinarith [hu.1, hu.2]
  have hv' : ε * (1 - ε) ≤ v * (1 - v) := by nlinarith [hv.1, hv.2]
  have hx : |u - v| + 2 * ε ^ 2 ≤ u * (1 - v) + v * (1 - u) := by
    rw [← le_sub_iff_add_le, abs_le]
    constructor
    · nlinarith [mul_le_mul hu.1 (show ε ≤ 1 - v by linarith) he.le (he.le.trans hu.1)]
    · nlinarith [mul_le_mul hv.1 (show ε ≤ 1 - u by linarith) he.le (he.le.trans hv.1)]
  have hb : (|u - v| + 2 * ε) * (y * (1 - y)) ≤ h * (1 - h) := by
    dsimp [h]
    linarith [mul_le_mul_of_nonneg_right hu' (sq_nonneg y),
      mul_le_mul_of_nonneg_right hv' (sq_nonneg (1 - y)),
      mul_le_mul_of_nonneg_right hx hvy,
      mul_nonneg (mul_nonneg he.le (sub_nonneg.mpr he1)) (sq_nonneg (2 * y - 1))]
  have hd : |u - v| ≤ (1 - 2 * ε) * (|u - v| + 2 * ε) := by nlinarith
  linarith [mul_le_mul_of_nonneg_right hd hvy, mul_le_mul_of_nonneg_left hb he2]

/-- The recombination and partial-carry factors cannot enlarge the gap. -/
theorem parentalS_gap {ε u v y c r : ℝ} (he : 0 < ε)
    (hu : ε ≤ u ∧ u ≤ 1 - ε) (hv : ε ≤ v ∧ v ≤ 1 - ε)
    (hy : 0 ≤ y ∧ y ≤ 1) (hc : 0 ≤ c ∧ c ≤ y) (hr : 0 ≤ r ∧ r ≤ 1) :
    |parentalS y c r u v - parentalS y c r (1 - u) (1 - v)| ≤ 1 - 2 * ε := by
  let h := u * y + v * (1 - y)
  have hh : ε ≤ h ∧ h ≤ 1 - ε := mix_margin hu hv hy
  have hh0 : 0 < h := by linarith
  have hh1 : 0 < 1 - h := by linarith
  have hd := mul_pos hh0 hh1
  have hid : parentalS y c r u v - parentalS y c r (1 - u) (1 - v) =
      (1 - r) * c * (1 - y) * (u - v) / (h * (1 - h)) := by
    unfold parentalS
    dsimp only
    rw [show (1 - u) * y + (1 - v) * (1 - y) = 1 - h by unfold h; ring]
    change c * ((1 - r) * u + r * h) / h - _ = _
    field_simp
    unfold h
    ring
  rw [hid, abs_div, abs_of_pos hd, abs_mul, abs_of_nonneg
    (mul_nonneg (mul_nonneg (sub_nonneg.mpr hr.2) hc.1) (sub_nonneg.mpr hy.2)), div_le_iff₀ hd]
  have hrc : (1 - r) * c ≤ y := by nlinarith [hc.1, hc.2, hr.1]
  apply le_trans _ (channel_gap he hu hv hy)
  linarith [mul_le_mul_of_nonneg_right hrc (mul_nonneg (sub_nonneg.mpr hy.2) (abs_nonneg (u - v)))]

/-- Deviation estimate for a posterior A. For A ≥ q, the odds bound is
    combined with 4(A-q)(1-A) ≤ (1-q)² and A-q ≤ A(1-q). -/
private lemma posterior_deviation {q c A ε : ℝ} (he : 0 < ε) (he1 : ε ≤ 1)
    (hq : 0 ≤ q ∧ q ≤ 1) (hc : q ≤ c ∧ c ≤ q * (2 - q))
    (hA : 0 ≤ A ∧ A ≤ 1) (hcomp : (1 - A) * ε ≤ (1 - c) * (1 - ε))
    (hodds : A * ε * (1 - c) ≤ (1 - A) * (1 - ε) * c) :
    (A - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε := by
  rw [le_div_iff₀ he]
  have hq' := sub_nonneg.mpr hq.2
  have hA' := sub_nonneg.mpr hA.2
  have he' := sub_nonneg.mpr he1
  rcases le_total A q with h | h
  · have hsq : (A - q) ^ 2 ≤ q * (1 - A) := by nlinarith [hA.1, hq.1, hq.2]
    have hc' : (1 - A) * ε ≤ (1 - q) * (1 - ε) := by
      linarith [mul_le_mul_of_nonneg_right hc.1 he']
    linarith [mul_le_mul_of_nonneg_right hsq he.le, mul_le_mul_of_nonneg_left hc' hq.1]
  by_cases h1 : q = 1
  · have : A = 1 := by linarith [hA.2]
    simp [h1, this]
  by_cases h2 : A = 0
  · have : q = 0 := by linarith [hq.1]
    simp [h2, this]
  have hsmall : A * ε * (1 - q) ^ 2 ≤ (1 - A) * (1 - ε) * (2 * q) := by
    have hleft : (1 - q) ^ 2 ≤ 1 - c := by nlinarith [hc.2]
    have hright : c ≤ 2 * q := by nlinarith [hc.2]
    exact (mul_le_mul_of_nonneg_left hleft (mul_nonneg hA.1 he.le)).trans
      (hodds.trans (mul_le_mul_of_nonneg_left hright (mul_nonneg hA' he')))
  have hprod : 2 * (A - q) ^ 2 * (1 - A) ≤ A * (1 - q) ^ 3 := by
    have hx : A - q ≤ A * (1 - q) := by nlinarith [hq.1, hA.2]
    have hy : 2 * (A - q) * (1 - A) ≤ (1 - q) ^ 2 := by
      nlinarith [sq_nonneg (A - q), sq_nonneg (1 - A)]
    linarith [mul_le_mul hx hy (mul_nonneg (mul_nonneg (by norm_num) (sub_nonneg.mpr h)) hA')
      (mul_nonneg hA.1 hq')]
  have hpos : 0 < A * (1 - q) ^ 2 := mul_pos (lt_of_le_of_ne hA.1 (Ne.symm h2))
    (sq_pos_of_ne_zero (sub_ne_zero.mpr (Ne.symm h1)))
  apply le_of_mul_le_mul_left _ hpos
  linarith [mul_le_mul_of_nonneg_right hsmall (sq_nonneg (A - q)),
    mul_le_mul_of_nonneg_right hprod (mul_nonneg hq.1 he')]

/-- Posterior bounds for either child marker outcome, without division by
    either parental frequency (in particular valid at q = 0 and q = 1). -/
theorem parentalS_bounds {q y c r u v ε : ℝ} (he : 0 < ε)
    (hu : ε ≤ u ∧ u ≤ 1 - ε) (hv : ε ≤ v ∧ v ≤ 1 - ε)
    (hq : 0 ≤ q ∧ q ≤ 1) (hc : q ≤ c ∧ c ≤ y) (hy : y ≤ q * (2 - q))
    (hr : 0 ≤ r ∧ r ≤ 1) :
    let A := parentalS y c r u v
    (0 ≤ A ∧ A ≤ 1) ∧ (A - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε := by
  intro A
  let h := u * y + v * (1 - y)
  let z := (1 - r) * u + r * h
  have he1 : ε ≤ 1 := by linarith
  have hc0 := hq.1.trans hc.1
  have hy0 := hc0.trans hc.2
  have hy1 : y ≤ 1 := by nlinarith [sq_nonneg (1 - q)]
  have hc1 := hc.2.trans hy1
  have hh : ε ≤ h ∧ h ≤ 1 - ε := mix_margin hu hv ⟨hy0, hy1⟩
  have hh0 : 0 < h := by linarith
  have hz : ε ≤ z ∧ z ≤ 1 - ε := by
    unfold z
    constructor <;> linarith [(mix_margin hh hu hr).1, (mix_margin hh hu hr).2]
  have hAh : A * h = c * z := div_mul_cancel₀ _ hh0.ne'
  have hother : ε * (1 - c) ≤ h - c * u ∧ h - c * u ≤ (1 - ε) * (1 - c) := by
    have hdiff := sub_nonneg.mpr hc.2
    have hbar := sub_nonneg.mpr hy1
    unfold h
    constructor
    · linarith [mul_le_mul_of_nonneg_right hu.1 hdiff, mul_le_mul_of_nonneg_right hv.1 hbar]
    · linarith [mul_le_mul_of_nonneg_right hu.2 hdiff, mul_le_mul_of_nonneg_right hv.2 hbar]
  have hW : ε * (1 - c) ≤ (1 - A) * h ∧ (1 - A) * h ≤ (1 - ε) * (1 - c) := by
    unfold z at hAh
    constructor
    · linarith [mul_le_mul_of_nonneg_left hother.1 (sub_nonneg.mpr hr.2),
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hh.1 (sub_nonneg.mpr hc1)) hr.1]
    · linarith [mul_le_mul_of_nonneg_left hother.2 (sub_nonneg.mpr hr.2),
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hh.2 (sub_nonneg.mpr hc1)) hr.1]
  have hA : 0 ≤ A ∧ A ≤ 1 := by
    constructor
    · apply nonneg_of_mul_nonneg_left _ hh0
      rw [hAh]; exact mul_nonneg hc0 (he.le.trans hz.1)
    · apply le_of_mul_le_mul_right _ hh0
      linarith [hW.1, mul_nonneg he.le (sub_nonneg.mpr hc1)]
  refine ⟨hA, posterior_deviation he he1 hq ⟨hc.1, hc.2.trans hy⟩ hA ?_ ?_⟩
  · linarith [hW.2, mul_le_mul_of_nonneg_left hh.1 (sub_nonneg.mpr hA.2)]
  · have htop : A * h ≤ c * (1 - ε) := hAh.trans_le (mul_le_mul_of_nonneg_left hz.2 hc0)
    linarith [mul_le_mul_of_nonneg_left hW.1 hA.1,
      mul_le_mul_of_nonneg_left htop (sub_nonneg.mpr hA.2)]

/-- Both structural inequalities of verify_bounds.py for every real parameter
    tuple in the solver domain. Any positive common mutation margin works. -/
theorem two_locus_structural_bounds (q s k r α β ε : ℝ)
    (hq : 0 ≤ q ∧ q ≤ 1) (hs : 0 ≤ s ∧ s ≤ 1) (hk : 0 ≤ k ∧ k ≤ 1)
    (hr : 0 ≤ r ∧ r ≤ 1) (he : 0 < ε)
    (hα : ε ≤ α ∧ α ≤ 1 - ε) (hβ : ε ≤ β ∧ β ≤ 1 - ε) :
    let y := q + s * (q * (1 - q))
    let c := q + s * k * (q * (1 - q))
    let A := parentalS y c r (1 - α) β
    let B := parentalS y c r α (1 - β)
    (0 ≤ A ∧ A ≤ 1) ∧ (0 ≤ B ∧ B ≤ 1) ∧ |A - B| ≤ 1 - 2 * ε ∧
      (A - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε ∧
      (B - q) ^ 2 ≤ q * (1 - q) * (1 - ε) / ε := by
  intro y c A B
  have hv := mul_nonneg hq.1 (sub_nonneg.mpr hq.2)
  have hc : q ≤ c ∧ c ≤ y := by
    unfold c y
    constructor
    · exact le_add_of_nonneg_right (mul_nonneg (mul_nonneg hs.1 hk.1) hv)
    · exact add_le_add_right (mul_le_mul_of_nonneg_right (mul_le_of_le_one_right hs.1 hk.2) hv) _
  have hy : y ≤ q * (2 - q) := by
    unfold y
    linarith [mul_le_of_le_one_left hv hs.2]
  have hα' : ε ≤ 1 - α ∧ 1 - α ≤ 1 - ε := ⟨by linarith, by linarith⟩
  have hβ' : ε ≤ 1 - β ∧ 1 - β ≤ 1 - ε := ⟨by linarith, by linarith⟩
  have hA := parentalS_bounds he hα' hβ hq hc hy hr
  have hB := parentalS_bounds he hα hβ' hq hc hy hr
  refine ⟨hA.1, hB.1, ?_, hA.2, hB.2⟩
  have hgap := parentalS_gap he hα' hβ (y := y) (c := c)
    ⟨by linarith [hq.1, hc.1, hc.2], by nlinarith [sq_nonneg (1 - q)]⟩
    ⟨hq.1.trans hc.1, hc.2⟩ hr
  rw [sub_sub_cancel] at hgap
  exact hgap

/-- All SS, SW and WW blocks, including monomorphic parents. At a zero
    denominator `pairCoal` reduces to 1/M, exactly uniform parental sampling. -/
theorem parentalS_pairCoal_bounds (M q s k r α β ε : ℝ) (hM : 0 < M)
    (hq : 0 ≤ q ∧ q ≤ 1) (hs : 0 ≤ s ∧ s ≤ 1) (hk : 0 ≤ k ∧ k ≤ 1)
    (hr : 0 ≤ r ∧ r ≤ 1) (he : 0 < ε)
    (hα : ε ≤ α ∧ α ≤ 1 - ε) (hβ : ε ≤ β ∧ β ≤ 1 - ε) :
    let y := q + s * (q * (1 - q))
    let c := q + s * k * (q * (1 - q))
    let A := parentalS y c r (1 - α) β
    let B := parentalS y c r α (1 - β)
    ∀ a b : ℝ, (a = A ∨ a = B) → (b = A ∨ b = B) →
      ε ^ 2 / M ≤ pairCoal M q a b ∧ pairCoal M q a b ≤ 1 / (ε * M) := by
  intro y c A B a b ha hb
  have he2 : ε ≤ 1/2 := by linarith
  by_cases h : q = 0 ∨ q = 1
  · have hend : pairCoal M q a b = 1/M := by rcases h with h | h <;> simp [pairCoal, h]
    rw [hend]
    constructor
    · exact div_le_div_of_nonneg_right (by nlinarith) hM.le
    · exact one_div_le_one_div_of_le (mul_pos he hM) (by nlinarith)
  have hq0 : 0 < q := lt_of_le_of_ne hq.1 (fun e => h (Or.inl e.symm))
  have hq1 : q < 1 := lt_of_le_of_ne hq.2 (fun e => h (Or.inr e))
  obtain ⟨hA, hB, hgap, hdA, hdB⟩ := two_locus_structural_bounds q s k r α β ε hq hs hk hr he hα hβ
  have hprob : ∀ a : ℝ, (a = A ∨ a = B) → (0 ≤ a ∧ a ≤ 1) ∧
      (a - q)^2 ≤ q*(1-q)*(1-ε)/ε := by
    rintro z (rfl | rfl)
    · exact ⟨hA, hdA⟩
    · exact ⟨hB, hdB⟩
  obtain ⟨⟨ha0, ha1⟩, hda⟩ := hprob a ha
  obtain ⟨⟨hb0, hb1⟩, hdb⟩ := hprob b hb
  refine ⟨pairCoal_lower M q a b ε hM hq0 hq1 ha0 ha1 hb0 hb1 he he2 ?_,
    pairCoal_upper M q a b ε hM hq0 hq1 he hda hdb⟩
  rcases ha with ha | ha <;> rcases hb with hb | hb <;> rw [ha, hb]
  · rw [sub_self, abs_zero]; linarith
  · exact hgap
  · rw [abs_sub_comm]; exact hgap
  · rw [sub_self, abs_zero]; linarith

end LewontinParadox.TwoLocusCoalescence

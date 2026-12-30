/-
# Stage 3: matched-subset overlap bounds

Formalizes the exact finite-set cardinal inequalities used in the Stage 3
whole-assembly-to-subset GC overlap bounds:

* `subset_count_le_min`: the number of GC bases in a matched subset `S` is at
  most both the total number of GC bases and the subset size.
* `subset_count_ge_sdiff`: the subset must contain at least all GC bases that
  do not fit in the complement `U \ S`, giving the cardinal lower bound
  `|G| - (|U| - |S|) ≤ |G ∩ S|` when `S ⊆ U`.

Scope: exact finite-set cardinal bounds only.  The empirical coordinate
parsing, assembly/site masks, numerical feasibility envelopes and biological
interpretations are not formalized here.
-/
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Basic
import Mathlib.Tactic.Linarith

namespace LewontinParadox.BiologicalPlateauStage3

open Finset

/-- A subset's GC count cannot exceed either the total GC count or its size. -/
theorem subset_count_le_min {α : Type*} [DecidableEq α]
    (G S : Finset α) :
    (G ∩ S).card ≤ min G.card S.card := by
  apply le_min
  · exact Finset.card_le_card (Finset.inter_subset_left)
  · exact Finset.card_le_card (Finset.inter_subset_right)

/-- For `S ⊆ U`, at least `|G| - (|U| - |S|)` GC bases must lie in `S`. -/
theorem subset_count_ge_sdiff {α : Type*} [DecidableEq α]
    (U G S : Finset α) (hG : G ⊆ U) (hS : S ⊆ U) :
    G.card - (U.card - S.card) ≤ (G ∩ S).card := by
  have hsplit : G.card = (G ∩ S).card + (G \ S).card := by
    rw [Finset.card_inter_add_card_sdiff]
  have hsub : (G \ S).card ≤ (U \ S).card := by
    apply Finset.card_le_card
    intro x hx
    rw [Finset.mem_sdiff] at hx ⊢
    exact ⟨hG hx.1, hx.2⟩
  have hU : (U \ S).card = U.card - S.card := by
    rw [Finset.card_sdiff_of_subset hS]
  have hsum : G.card ≤ (G ∩ S).card + (U.card - S.card) := by
    calc G.card = (G ∩ S).card + (G \ S).card := hsplit
      _ ≤ (G ∩ S).card + (U \ S).card := Nat.add_le_add_left hsub _
      _ = (G ∩ S).card + (U.card - S.card) := by rw [hU]
  exact (Nat.sub_le_iff_le_add).2 hsum

/-- Combined exact cardinal interval for the number of GC bases in a subset. -/
theorem subset_count_bounds {α : Type*} [DecidableEq α]
    (U G S : Finset α) (hG : G ⊆ U) (hS : S ⊆ U) :
    G.card - (U.card - S.card) ≤ (G ∩ S).card ∧
      (G ∩ S).card ≤ min G.card S.card := by
  constructor
  · exact subset_count_ge_sdiff U G S hG hS
  · exact subset_count_le_min G S

end LewontinParadox.BiologicalPlateauStage3

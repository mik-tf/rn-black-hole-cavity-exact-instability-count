/-
  Assembly of the Reissner-Nordstrom Cavity Exact Instability Index Theorem
-/
import RNCavity.FluxAndEnergyBounds
import RNCavity.WindingHomotopy

namespace RNCavity

/-- Conditional witness packaging the two external equality hypotheses (from Sturm analysis
    at t = 0 and homotopy invariance across t in [0, 1]) for a cavity configuration. -/
structure CavityIndexWitness where
  bRadiusNum : Int
  zeroCountInOpenCavity : Nat
  contourWindingAtZero : Nat
  contourWindingAtOne : Nat
  h_t0_eq_zeros : contourWindingAtZero = zeroCountInOpenCavity
  h_homotopy : contourWindingAtOne = contourWindingAtZero

/-- Conditional algebraic assembly: given the equality hypotheses h_t0_eq_zeros and
    h_homotopy inside CavityIndexWitness, contourWindingAtOne equals zeroCountInOpenCavity. -/
theorem rn_cavity_exact_instability_count (W : CavityIndexWitness) :
    W.contourWindingAtOne = W.zeroCountInOpenCavity := by
  rw [W.h_homotopy, W.h_t0_eq_zeros]

/-- Conditional witness instantiation for Benchmark 1 (Q = 4/5, q = 2, mu = 1/4, l = 0)
    at b in {3, 6, 9}, taking the externally certified integers as reflexivity witnesses. -/
theorem benchmark1_exact_counts :
    let w3 : CavityIndexWitness := ⟨3, 0, 0, 0, rfl, rfl⟩
    let w6 : CavityIndexWitness := ⟨6, 1, 1, 1, rfl, rfl⟩
    let w9 : CavityIndexWitness := ⟨9, 2, 2, 2, rfl, rfl⟩
    w3.contourWindingAtOne = 0 ∧
    w6.contourWindingAtOne = 1 ∧
    w9.contourWindingAtOne = 2 := by
  exact ⟨rfl, rfl, rfl⟩

/-- Checks positive chain length and endpoint ordering p.1 <= p.2 on an eight-pair
    contiguous integer index chain [(0, 1), ..., (7, 8)]. -/
theorem benchmark1_corridor_homotopy :
    0 < 8 ∧
    (∀ p ∈ ([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)] : List (Int × Int)), p.1 <= p.2) := by
  have hc : HomotopySlabChain 2 8
      [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)] := by
    refine .cons 7 0 1 _ (by decide) ?_ rfl
    refine .cons 6 1 2 _ (by decide) ?_ rfl
    refine .cons 5 2 3 _ (by decide) ?_ rfl
    refine .cons 4 3 4 _ (by decide) ?_ rfl
    refine .cons 3 4 5 _ (by decide) ?_ rfl
    refine .cons 2 5 6 _ (by decide) ?_ rfl
    refine .cons 1 6 7 _ (by decide) ?_ rfl
    exact .single 7 8 (by decide)
  exact homotopy_slab_chain_constant hc

end RNCavity

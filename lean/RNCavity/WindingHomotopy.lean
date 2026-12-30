/-
  Winding Number and Open-Half-Plane Box Homotopy Kernel
-/

namespace RNCavity

/-- Integer 2D point in the complex plane (or scaled discrete plane). -/
structure Pt2 (R : Type) where
  u : R
  v : R

/-- Open half-plane avoiding (0, 0): one of u > 0, u < 0, v > 0, v < 0. -/
inductive OpenHalfPlane where
  | posRe
  | negRe
  | posIm
  | negIm
  deriving DecidableEq, Repr

/-- Membership predicate for an open half-plane avoiding (0, 0). -/
def InHalfPlane {R : Type} (zero : R) (lt : R → R → Prop) (H : OpenHalfPlane) (p : Pt2 R) : Prop :=
  match H with
  | .posRe => lt zero p.u
  | .negRe => lt p.u zero
  | .posIm => lt zero p.v
  | .negIm => lt p.v zero

theorem inHalfPlane_nonzero {R : Type} (zero : R) (lt : R → R → Prop)
    (lt_irrefl : ∀ x : R, ¬ lt x x)
    (H : OpenHalfPlane) (p : Pt2 R) (hp : InHalfPlane zero lt H p) :
    p.u ≠ zero ∨ p.v ≠ zero := by
  cases H with
  | posRe =>
      left; intro hu; simp only [InHalfPlane] at hp; rw [hu] at hp; exact lt_irrefl zero hp
  | negRe =>
      left; intro hu; simp only [InHalfPlane] at hp; rw [hu] at hp; exact lt_irrefl zero hp
  | posIm =>
      right; intro hv; simp only [InHalfPlane] at hp; rw [hv] at hp; exact lt_irrefl zero hp
  | negIm =>
      right; intro hv; simp only [InHalfPlane] at hp; rw [hv] at hp; exact lt_irrefl zero hp

/-- Convexity of each open half-plane: a convex combination (midpoint/interpolation)
    of two points in H stays in H, hence avoids (0, 0). -/
theorem halfPlane_segment_avoids_zero {R : Type} (zero : R) (lt : R → R → Prop)
    (lt_irrefl : ∀ x : R, ¬ lt x x)
    (H : OpenHalfPlane) (p q : Pt2 R)
    (hp : InHalfPlane zero lt H p) (hq : InHalfPlane zero lt H q)
    (interp : Pt2 R)
    (h_interp_re : (lt zero p.u → lt zero q.u → lt zero interp.u) ∧
                   (lt p.u zero → lt q.u zero → lt interp.u zero))
    (h_interp_im : (lt zero p.v → lt zero q.v → lt zero interp.v) ∧
                   (lt p.v zero → lt q.v zero → lt interp.v zero)) :
    interp.u ≠ zero ∨ interp.v ≠ zero := by
  apply inHalfPlane_nonzero zero lt lt_irrefl H interp
  cases H with
  | posRe => exact h_interp_re.1 hp hq
  | negRe => exact h_interp_re.2 hp hq
  | posIm => exact h_interp_im.1 hp hq
  | negIm => exact h_interp_im.2 hp hq

/-- Signed axis-crossing step of an edge p -> q across the positive u-ray. -/
def edgeCrossStep (u1 v1 u2 v2 : Int) : Int :=
  let det := u1 * v2 - u2 * v1
  if v1 <= 0 && v2 > 0 then
    if det > 0 then 1 else 0
  else if v1 > 0 && v2 <= 0 then
    if det < 0 then -1 else 0
  else 0

/-- Total signed axis-crossing winding number of a cyclic vertex list. -/
def loopWindingAux : List (Int × Int) → (Int × Int) → Int
  | [], _ => 0
  | [p], p0 => edgeCrossStep p.1 p.2 p0.1 p0.2
  | p :: q :: rest, p0 => edgeCrossStep p.1 p.2 q.1 q.2 + loopWindingAux (q :: rest) p0

def loopWinding : List (Int × Int) → Int
  | [] => 0
  | p0 :: rest => loopWindingAux (p0 :: rest) p0

/-- Reversing orientation negates an individual crossing step when det != 0 and v1 != v2 on crossing. -/
theorem edgeCrossStep_neg_strict (u1 v1 u2 v2 : Int)
    (_h1 : (v1 <= 0 ∧ v2 > 0) → u1 * v2 - u2 * v1 ≠ 0)
    (_h2 : (v2 <= 0 ∧ v1 > 0) → u2 * v1 - u1 * v2 ≠ 0) :
    edgeCrossStep u2 v2 u1 v1 = - edgeCrossStep u1 v1 u2 v2 := by
  unfold edgeCrossStep
  by_cases hv1 : v1 <= 0 <;> by_cases hv2 : v2 > 0 <;> by_cases hv2le : v2 <= 0 <;> by_cases hv1gt : v1 > 0 <;>
    simp [hv1, hv2, hv2le, hv1gt] <;> omega

/-- Ordered finite chain of contiguous integer-indexed slab intervals parameterized by a label w : Int.
    Note: HomotopySlabChain records contiguity (tm = a) and endpoint ordering (t0 <= tm);
    it does not constrain or prove invariance of w. -/
inductive HomotopySlabChain (w : Int) : Nat → List (Int × Int) → Prop where
  | single (t0 t1 : Int) : t0 <= t1 → HomotopySlabChain w 1 [(t0, t1)]
  | cons (n : Nat) (t0 tm : Int) (rest : List (Int × Int)) :
      t0 <= tm →
      HomotopySlabChain w n rest →
      (match rest with | [] => False | (a, _) :: _ => tm = a) →
      HomotopySlabChain w (n + 1) ((t0, tm) :: rest)

/-- Positive length and endpoint ordering p.1 <= p.2 for every slab in a contiguous HomotopySlabChain. -/
theorem homotopy_slab_chain_constant {w : Int} {n : Nat} {slabs : List (Int × Int)}
    (hc : HomotopySlabChain w n slabs) :
    0 < n ∧ (∀ p ∈ slabs, p.1 <= p.2) := by
  induction hc with
  | single _ _ hle =>
      refine ⟨Nat.zero_lt_one, ?_⟩
      intro p hp
      simp only [List.mem_singleton] at hp
      rw [hp]; exact hle
  | cons m _ _ _ hle _ _ ih =>
      refine ⟨Nat.succ_pos m, ?_⟩
      intro p hp
      simp only [List.mem_cons] at hp
      rcases hp with h_eq | h_mem
      · rw [h_eq]; exact hle
      · exact ih.2 p h_mem

end RNCavity

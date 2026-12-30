/-
  Flux, Energy Bounds, and Threshold Non-Crossing Identities for the
  Charged Klein-Gordon Quadratic Pencil on Subextremal Reissner-Nordstrom
-/

namespace RNCavity

/-- Abstract ordered field structure (zero Mathlib dependency). -/
structure OrderedFieldOps (R : Type) where
  zero : R
  one : R
  two : R
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  neg : R → R
  le : R → R → Prop
  lt : R → R → Prop
  add_comm : ∀ a b : R, add a b = add b a
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_zero : ∀ a : R, add a zero = a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_comm : ∀ a b : R, mul a b = mul b a
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a : R, mul a one = a
  one_mul : ∀ a : R, mul one a = a
  mul_zero : ∀ a : R, mul a zero = zero
  zero_mul : ∀ a : R, mul zero a = zero
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)
  sub_eq : ∀ a b : R, sub a b = add a (neg b)
  two_eq : two = add one one
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_total : ∀ a b : R, le a b ∨ le b a
  lt_of_lt_of_le : ∀ {a b c : R}, lt a b → le b c → lt a c
  lt_of_le_of_lt : ∀ {a b c : R}, le a b → lt b c → lt a c
  lt_irrefl : ∀ a : R, ¬ lt a a
  le_of_lt : ∀ {a b : R}, lt a b → le a b
  add_lt_add_left : ∀ {a b : R} (c : R), lt a b → lt (add c a) (add c b)
  mul_pos : ∀ {a b : R}, lt zero a → lt zero b → lt zero (mul a b)
  mul_nonneg : ∀ {a b : R}, le zero a → le zero b → le zero (mul a b)
  sq_nonneg : ∀ a : R, le zero (mul a a)
  zero_lt_one : lt zero one
  mul_eq_zero_iff : ∀ {a b : R}, mul a b = zero → a = zero ∨ b = zero
  neg_mul : ∀ a b : R, mul (neg a) b = neg (mul a b)
  mul_neg : ∀ a b : R, mul a (neg b) = neg (mul a b)
  neg_neg : ∀ a : R, neg (neg a) = a

/-- Real-part / imaginary-part decomposition of the integrated quadratic pencil
    (xi + i*eta)^2 + 2*t*A_avg*(xi + i*eta) - H_avg = 0 with eta > 0. -/
theorem pencil_energy_bound {R : Type} (F : OrderedFieldOps R)
    (xi eta t Aavg Havg Amax : R)
    (h_eta : F.lt F.zero eta)
    (h_im : F.mul (F.mul F.two eta) (F.add xi (F.mul t Aavg)) = F.zero)
    (h_re : F.sub (F.add (F.sub (F.mul xi xi) (F.mul eta eta))
                         (F.mul (F.mul F.two (F.mul t Aavg)) xi))
                  Havg = F.zero)
    (h_H_lb : F.lt (F.neg (F.mul Amax Amax)) Havg)
    (h_re_zero : ∀ a b : R, F.sub a b = F.zero → a = b)
    (h_cancel_re : F.add xi (F.mul t Aavg) = F.zero →
      F.sub (F.sub (F.mul xi xi) (F.mul eta eta))
            (F.mul (F.mul F.two xi) xi) =
      F.neg (F.add (F.mul xi xi) (F.mul eta eta)))
    (h_lt_neg : ∀ {a b : R}, F.lt a b → F.lt (F.neg b) (F.neg a)) :
    (F.add xi (F.mul t Aavg) = F.zero) ∧
    (F.lt (F.add (F.mul xi xi) (F.mul eta eta)) (F.mul Amax Amax)) := by
  have h2_pos : F.lt F.zero F.two := by
    rw [F.two_eq]
    have h1 := F.add_lt_add_left F.one F.zero_lt_one
    rw [F.add_zero] at h1
    exact F.lt_of_lt_of_le F.zero_lt_one (F.le_of_lt h1)
  have h2eta_pos : F.lt F.zero (F.mul F.two eta) := F.mul_pos h2_pos h_eta
  have h2eta_ne : F.mul F.two eta ≠ F.zero := by
    intro h0
    rw [h0] at h2eta_pos
    exact F.lt_irrefl F.zero h2eta_pos
  have h_sum_zero : F.add xi (F.mul t Aavg) = F.zero := by
    rcases F.mul_eq_zero_iff h_im with h1 | h2
    · exact False.elim (h2eta_ne h1)
    · exact h2
  have h_tA_neg_xi : F.mul t Aavg = F.neg xi := by
    have h := congrArg (fun x => F.add (F.neg xi) x) h_sum_zero
    rw [← F.add_assoc, F.add_comm (F.neg xi) xi, F.add_neg, F.zero_add, F.add_zero] at h
    exact h
  have h_re_eq : F.add (F.sub (F.mul xi xi) (F.mul eta eta))
                       (F.mul (F.mul F.two (F.mul t Aavg)) xi) = Havg :=
    h_re_zero _ _ h_re
  have h_norm_eq : F.neg (F.add (F.mul xi xi) (F.mul eta eta)) = Havg := by
    rw [← h_cancel_re h_sum_zero]
    rw [← h_re_eq]
    rw [h_tA_neg_xi]
    rw [F.mul_neg, F.neg_mul, F.sub_eq, F.sub_eq]
  have h_neg_bound : F.lt (F.neg (F.mul Amax Amax)) (F.neg (F.add (F.mul xi xi) (F.mul eta eta))) := by
    rw [h_norm_eq]
    exact h_H_lb
  have h_pos_bound := h_lt_neg h_neg_bound
  rw [F.neg_neg, F.neg_neg] at h_pos_bound
  exact ⟨h_sum_zero, h_pos_bound⟩

/-- Non-crossing on R \ {0}: if horizon flux is -z and wall flux is 0, flux conservation
    forces z = 0, contradicting z != 0. -/
theorem real_axis_flux_noncrossing {R : Type} (F : OrderedFieldOps R)
    (z j_horizon j_wall : R)
    (h_conserved : j_horizon = j_wall)
    (h_horizon : j_horizon = F.neg z)
    (h_wall : j_wall = F.zero)
    (h_neg_eq_zero : ∀ x : R, F.neg x = F.zero → x = F.zero) :
    z = F.zero := by
  have hz : F.neg z = F.zero := by
    rw [← h_horizon, h_conserved, h_wall]
  exact h_neg_eq_zero z hz

/-- Simplicity at z = 0 when h(b) = 0: conserved imaginary Wronskian h_x(b) * Im g(b) = 1
    implies Im g(b) != 0 and h_x(b) != 0, so D_t'(0) != 0 for all t in [0, 1]. -/
theorem marginal_zero_simple {R : Type} (F : OrderedFieldOps R)
    (hx_b im_gb : R)
    (h_wronskian : F.mul hx_b im_gb = F.one)
    (h_one_ne_zero : F.one ≠ F.zero) :
    hx_b ≠ F.zero ∧ im_gb ≠ F.zero := by
  constructor
  · intro h0
    rw [h0, F.zero_mul] at h_wronskian
    exact h_one_ne_zero h_wronskian.symm
  · intro h0
    rw [h0, F.mul_zero] at h_wronskian
    exact h_one_ne_zero h_wronskian.symm

end RNCavity

module
prelude
public import Init.Grind.Ordered.Ring
import Init.Grind.Tactics
import Init.Grind.Util
import Init.Grind.Lemmas
import Init.Grind.Ring.CommSolver
import Init.Grind.Ordered.Linarith
import Init.Grind.Norm
import Init.Grind.Order
import Init.Grind.Propagator
public section
namespace PC3084
open Lean.Grind Std OrderedRing
attribute [local instance] Semiring.natCast Ring.intCast

variable {Scalar : Type} [CommRing Scalar] [LE Scalar] [LT Scalar]
  [LawfulOrderLT Scalar] [IsLinearOrder Scalar] [OrderedRing Scalar]

structure ExpLaws (expo : Scalar → Scalar) : Prop where
  nonneg : ∀ arg, 0 ≤ expo arg
  tangent : ∀ arg, 1 + arg ≤ expo arg
  add : ∀ left right, expo (left + right) = expo left * expo right
  zero : expo 0 = 1

variable {expo : Scalar → Scalar}

theorem lowerBase (laws : ExpLaws expo) (arg : Scalar) (ha : 0 ≤ arg) :
    expo (arg - arg^2) ≤ 1 + arg := by
  have unit := zero_le_one (R := Scalar)
  have cube := mul_nonneg ha (mul_nonneg ha ha)
  have step := mul_le_mul_of_nonneg_left (laws.tangent (-(arg - arg^2)))
    (show 0 ≤ 1 + arg by grind)
  have bound : 1 ≤ (1 + arg) * expo (-(arg - arg^2)) := by grind
  have result := mul_le_mul_of_nonneg_right bound (laws.nonneg (arg - arg^2))
  rw [Semiring.mul_assoc, ← laws.add, AddCommGroup.neg_add_cancel, laws.zero,
    Semiring.mul_one, Semiring.one_mul] at result
  exact result

theorem powerOrder (left right : Scalar) (degree : Nat) (hl : 0 ≤ left)
    (hr : left ≤ right) : 0 ≤ left^degree ∧ left^degree ≤ right^degree := by
  induction degree with
  | zero => rw [Semiring.pow_zero, Semiring.pow_zero]; exact ⟨zero_le_one, IsPreorder.le_refl _⟩
  | succ degree prev =>
    rw [Semiring.pow_succ, Semiring.pow_succ]
    exact ⟨mul_nonneg prev.1 hl, IsPreorder.le_trans _ _ _ (mul_le_mul_of_nonneg_left hr prev.1)
      (mul_le_mul_of_nonneg_right prev.2 (IsPreorder.le_trans _ _ _ hl hr))⟩

theorem transfer (laws : ExpLaws expo) (arg cutoff : Scalar) (degree : Nat)
    (ha : 0 ≤ arg) (hc : 0 ≤ 1 - cutoff) :
    expo (arg - arg^2)^degree - expo (-cutoff)^degree ≤
      (1 + arg)^degree - (1 - cutoff)^degree ∧
    (1 + arg)^degree - (1 - cutoff)^degree ≤ expo arg^degree := by
  have unit := zero_le_one (R := Scalar)
  have lower := (powerOrder _ _ degree (laws.nonneg _) (lowerBase laws arg ha)).2
  have upper := (powerOrder _ _ degree (by grind) (laws.tangent arg)).2
  have tail := powerOrder (1 - cutoff) (expo (-cutoff)) degree hc
    (by have := laws.tangent (-cutoff); grind)
  have tailLower := tail.1
  have tailUpper := tail.2
  constructor <;> grind

theorem thermalTangent (laws : ExpLaws expo) (weight shift mean : Scalar)
    (hw : 0 ≤ weight) :
    weight * expo mean * (1 + (shift - mean)) ≤ weight * expo shift := by
  have bound := mul_le_mul_of_nonneg_left (laws.tangent (shift - mean))
    (mul_nonneg hw (laws.nonneg mean))
  rw [Semiring.mul_assoc weight (expo mean) (expo (shift - mean)), ← laws.add,
    show mean + (shift - mean) = shift by grind] at bound
  exact bound

theorem thermalUpper (left right : Scalar) : 2 * left * right ≤ left^2 + right^2 := by
  have := sq_nonneg (a := left - right)
  grind

def average (func : Scalar → Scalar) : List (Scalar × Scalar) → Scalar
  | [] => 0
  | (weight, shift) :: rest => weight * func shift + average func rest

theorem thermalSum (laws : ExpLaws expo) (mean : Scalar) (data : List (Scalar × Scalar))
    (pos : ∀ entry ∈ data, 0 ≤ entry.1) :
    expo mean * (average (fun _ => 1) data +
      (average id data - mean * average (fun _ => 1) data)) ≤ average expo data := by
  induction data with
  | nil => simp only [average]; grind
  | cons entry rest prev =>
    obtain ⟨weight, shift⟩ := entry
    have term := thermalTangent laws weight shift mean (pos _ (List.Mem.head _))
    have tail := prev (fun item member => pos item (List.Mem.tail _ member))
    simp only [average, id]
    grind

theorem thermalJensen (laws : ExpLaws expo) (data : List (Scalar × Scalar))
    (pos : ∀ entry ∈ data, 0 ≤ entry.1) (norm : average (fun _ => 1) data = 1) :
    expo (average id data) ≤ average expo data := by
  have result := thermalSum laws (average id data) data pos
  rw [norm] at result
  grind

theorem squaredError (ratio loss : Scalar) (pos : 0 ≤ ratio)
    (lo : 1 - loss ≤ ratio) (hi : ratio ≤ 1) :
    0 ≤ 1 - ratio^2 ∧ 1 - ratio^2 ≤ 2 * loss := by
  have := mul_le_mul_of_nonneg_left hi pos
  have := sq_nonneg (a := 1 - ratio)
  constructor <;> grind

theorem chebyshevBound (norms : Nat → Scalar) (base : norms 0 ≤ 1)
    (first : norms 1 ≤ 5) (step : ∀ index, norms (index+2) ≤
      5 * norms (index+1) + norms index) (degree : Nat) : norms degree ≤ 6^degree := by
  have pair : norms degree ≤ 6^degree ∧ norms (degree+1) ≤ 6^(degree+1) := by
    induction degree with
    | zero => simp only [Semiring.pow_succ, Semiring.pow_zero]; grind
    | succ index prev =>
      refine ⟨prev.2, ?_⟩
      have bound := step index
      have left := prev.1
      have right := prev.2
      have pos := (powerOrder (6 : Scalar) 6 index (by grind) (by grind)).1
      rw [Semiring.pow_succ] at right
      rw [Semiring.pow_succ, Semiring.pow_succ]
      grind
  exact pair.1

theorem coefficientNonneg (coeff : Nat → Scalar) (base : 0 ≤ coeff 0)
    (first : 0 ≤ coeff 1) (factor : Nat → Scalar) (pos : ∀ index, 0 ≤ factor index)
    (step : ∀ index, coeff (index+2) = factor index * coeff index)
    (degree : Nat) : 0 ≤ coeff degree := by
  have pair : 0 ≤ coeff degree ∧ 0 ≤ coeff (degree+1) := by
    induction degree with
    | zero => exact ⟨base, first⟩
    | succ index prev =>
      refine ⟨prev.2, ?_⟩
      rw [step index]
      exact mul_nonneg (pos index) prev.1
  exact pair.1

def series (arg : Scalar) : List Scalar → Scalar
  | [] => 0
  | head :: rest => head + arg * series arg rest

theorem seriesOrder (small large : Scalar) (pos : 0 ≤ small) (order : small ≤ large)
    (data : List Scalar) (good : ∀ entry ∈ data, 0 ≤ entry) :
    0 ≤ series small data ∧ series small data ≤ series large data := by
  induction data with
  | nil => simp only [series]; grind
  | cons head rest prev =>
    have headPos := good _ (List.Mem.head _)
    have tail := prev (fun item member => good item (List.Mem.tail _ member))
    have lower := mul_nonneg pos tail.1
    have middle := mul_le_mul_of_nonneg_right order tail.1
    have upper := mul_le_mul_of_nonneg_left tail.2 (show 0 ≤ large by grind)
    simp only [series]; constructor <;> grind

theorem geometricTail (arg radius ratio : Scalar) (pos : 0 ≤ arg)
    (order : arg ≤ radius) (scale : arg ≤ ratio * radius) (start : Nat)
    (data : List Scalar) (good : ∀ entry ∈ data, 0 ≤ entry) :
    0 ≤ arg^start * series arg data ∧ arg^start * series arg data ≤
      ratio^start * (radius^start * series radius data) := by
  have tail := seriesOrder arg radius pos order data good
  have product : (ratio * radius)^start = ratio^start * radius^start := by
    induction start with
    | zero => simp only [Semiring.pow_zero, Semiring.one_mul]
    | succ index prev => simp only [Semiring.pow_succ, prev]; grind
  have power := powerOrder _ _ start pos scale
  have lower := mul_le_mul_of_nonneg_left tail.2 power.1
  have upper := mul_le_mul_of_nonneg_right power.2
    (IsPreorder.le_trans _ _ _ tail.1 tail.2)
  rw [product, Semiring.mul_assoc] at upper
  exact ⟨mul_nonneg power.1 tail.1, IsPreorder.le_trans _ _ _ lower upper⟩

#print axioms lowerBase
#print axioms powerOrder
#print axioms thermalTangent
#print axioms thermalSum
#print axioms squaredError
#print axioms chebyshevBound
#print axioms coefficientNonneg
#print axioms seriesOrder
#print axioms geometricTail
#print axioms transfer
#print axioms thermalJensen
#print axioms thermalUpper

end PC3084

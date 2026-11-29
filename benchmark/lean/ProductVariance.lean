import Std

/-! Finite-product variance inequality over the exact rationals. For a ±1
sample mean x is the squared population mean, and t the reciprocal sample
count. The probability model and independence assumption justify multiplying
second moments; the inequalities below concern the resulting scalar products. -/

namespace WQCC.ProductVariance

structure Factor where
  x : Rat
  t : Rat

def signalProduct : List Factor → Rat
  | [] => 1
  | f :: fs => f.x * signalProduct fs

def secondProduct : List Factor → Rat
  | [] => 1
  | f :: fs => (f.x + (1-f.x)*f.t) * secondProduct fs

def allowed (u : Rat) : List Factor → Prop
  | [] => True
  | f :: fs => 0 ≤ f.x ∧ f.x ≤ 1 ∧ 0 ≤ f.t ∧ f.t ≤ u ∧ allowed u fs

theorem product_envelope (u : Rat) (hu : 0 ≤ u) (hu1 : u ≤ 1) (fs : List Factor)
    (hf : allowed u fs) :
    0 ≤ signalProduct fs ∧ signalProduct fs ≤ 1 ∧
    secondProduct fs ≤ u + (1-u)*signalProduct fs := by
  induction fs with
  | nil =>
    simp [signalProduct, secondProduct]
    grind
  | cons f fs ih =>
    obtain ⟨hx, hx1, ht, htu, htail⟩ := hf
    obtain ⟨hp, hp1, hq⟩ := ih htail
    let x := f.x
    let t := f.t
    let p := signalProduct fs
    let q := secondProduct fs
    change 0 ≤ x*p ∧ x*p ≤ 1 ∧ (x+(1-x)*t)*q ≤ u+(1-u)*(x*p)
    change 0 ≤ x at hx
    change x ≤ 1 at hx1
    change 0 ≤ t at ht
    change t ≤ u at htu
    change 0 ≤ p at hp
    change p ≤ 1 at hp1
    change q ≤ u+(1-u)*p at hq
    have hxbar : 0 ≤ 1-x := by grind
    have hubar : 0 ≤ 1-u := by grind
    have hpbar : 0 ≤ 1-p := by grind
    have hpout := Rat.mul_nonneg hx hp
    have hpupper := Rat.mul_le_mul_of_nonneg_left hp1 hx
    have hyt := Rat.mul_nonneg hxbar ht
    have hA : 0 ≤ x+(1-x)*t := by grind
    have hdu := Rat.mul_le_mul_of_nonneg_left htu hxbar
    have hAB : x+(1-x)*t ≤ x+(1-x)*u := by grind
    have htailterm := Rat.mul_nonneg hubar hp
    have hT : 0 ≤ u+(1-u)*p := by grind
    have hstep1 := Rat.mul_le_mul_of_nonneg_left hq hA
    have hstep2 := Rat.mul_le_mul_of_nonneg_right hAB hT
    have hgap := Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg hu hubar) hxbar) hpbar
    have hid : u+(1-u)*(x*p) - (x+(1-x)*u)*(u+(1-u)*p)
        = u*(1-u)*(1-x)*(1-p) := by grind
    grind

theorem variance_at_most (u : Rat) (hu : 0 ≤ u) (hu1 : u ≤ 1) (fs : List Factor)
    (hf : allowed u fs) :
    secondProduct fs - signalProduct fs ≤ u := by
  obtain ⟨hp, _, hq⟩ := product_envelope u hu hu1 fs hf
  have h := Rat.mul_nonneg hu hp
  grind

/-- A zero-mean factor measured with reciprocal shot count u attains the
    bound in the presence of arbitrarily many deterministic factors. -/
theorem attained (u : Rat) (ts : List Rat) :
    let fs := (⟨0, u⟩ : Factor) :: ts.map (fun t => (⟨1, t⟩ : Factor))
    secondProduct fs - signalProduct fs = u := by
  have tail : secondProduct (ts.map (fun t => (⟨1, t⟩ : Factor))) = 1 := by
    induction ts with
    | nil => rfl
    | cons t ts ih =>
      simp [secondProduct, ih]
      grind
  simp [secondProduct, signalProduct, tail]
  grind

end WQCC.ProductVariance

import Std

/-! Algebra underlying reference-interval and pilot-cost certificates at fixed shots.
All quantities are rational to permit a standard-library-only check. -/
namespace WQCC.WiderRisk

def risk (m v y : Rat) := (m-y)*(m-y)+v
def gap (c d vc vd y : Rat) := risk c vc y-risk d vd y

theorem gap_formula (c d vc vd y : Rat) :
    gap c d vc vd y = vc-vd+(c-d)*(c+d-2*y) := by
  unfold gap risk
  grind

theorem improvement_criterion (c d vc vd y : Rat) :
    gap c d vc vd y < 0 ↔ (c-d)*(c-d)+vc-vd < 2*(c-d)*(y-d) := by
  unfold gap risk
  grind

theorem perturbation (c d vc vd y z : Rat) :
    gap c d vc vd y-gap c d vc vd z = -2*(c-d)*(y-z) := by
  unfold gap risk
  grind

theorem ordered_le (c d vc vd y z : Rat) (hcd : d ≤ c) (hyz : y ≤ z) :
    gap c d vc vd z ≤ gap c d vc vd y := by
  have h := Rat.mul_nonneg (show 0 ≤ c-d by grind) (show 0 ≤ z-y by grind)
  have e := perturbation c d vc vd z y
  grind

theorem ordered_ge (c d vc vd y z : Rat) (hcd : c ≤ d) (hyz : y ≤ z) :
    gap c d vc vd y ≤ gap c d vc vd z := by
  have h := Rat.mul_nonneg (show 0 ≤ d-c by grind) (show 0 ≤ z-y by grind)
  have e := perturbation c d vc vd z y
  grind

/-- Both endpoint tests are necessary and sufficient for strict victory on the whole interval. -/
theorem endpoint_certificate (c d vc vd lo hi : Rat) (hw : lo ≤ hi) :
    (∀ y, lo ≤ y → y ≤ hi → gap c d vc vd y < 0) ↔
      gap c d vc vd lo < 0 ∧ gap c d vc vd hi < 0 := by
  constructor
  · intro h
    exact ⟨h lo (by grind) hw, h hi hw (by grind)⟩
  · intro h y hlo hhi
    by_cases hdir : d ≤ c
    · have hmax := ordered_le c d vc vd lo y hdir hlo
      grind
    · have hmax := ordered_ge c d vc vd y hi (by grind) hhi
      grind

/-- This two-target result allows different signs of the cut displacement. -/
theorem sharp_corner (c d v z lo c' d' v' z' hi' y y' w w' : Rat)
    (h1 : d ≤ c) (h2 : c' ≤ d') (ha : lo ≤ y) (hb : y' ≤ hi')
    (hw : 0 ≤ w) (hw' : 0 ≤ w') :
    w*gap c d v z y+w'*gap c' d' v' z' y' ≤
      w*gap c d v z lo+w'*gap c' d' v' z' hi' := by
  have e1 := ordered_le c d v z lo y h1 ha
  have e2 := ordered_ge c' d' v' z' y' hi' h2 hb
  have p := Rat.mul_nonneg hw (show 0 ≤ gap c d v z lo-gap c d v z y by grind)
  have q := Rat.mul_nonneg hw' (show 0 ≤ gap c' d' v' z' hi'-gap c' d' v' z' y' by grind)
  grind

theorem pilot_decomposition (p cut directAfter directBefore : Rat) :
    p*cut + (1-p)*directAfter - directBefore =
      (directAfter - directBefore) + p*(cut-directAfter) := by grind

theorem direct_pilot_cost (variance budget pilot : Rat)
    (hb : 0 < budget) (hm : 0 < budget-pilot) :
    variance/(budget-pilot) - variance/budget =
      variance*pilot/(budget*(budget-pilot)) := by
  have H : 0 < budget*(budget-pilot) := Rat.mul_pos hb hm
  have h₁ := Rat.div_mul_cancel (a := variance) (show budget-pilot ≠ 0 by grind)
  have h₂ := Rat.div_mul_cancel (a := variance) (show budget ≠ 0 by grind)
  have h₃ := Rat.div_mul_cancel (a := variance*pilot) (show budget*(budget-pilot) ≠ 0 by grind)
  have hfour : (variance/(budget-pilot) - variance/budget) * (budget*(budget-pilot)) =
      (variance*pilot/(budget*(budget-pilot))) * (budget*(budget-pilot)) := by grind
  have inv : (1/(budget*(budget-pilot)))*(budget*(budget-pilot)) = (1:Rat) :=
    Rat.div_mul_cancel (by grind)
  have hcancel := congrArg (fun x : Rat => x * (1/(budget*(budget-pilot)))) hfour
  grind

end WQCC.WiderRisk

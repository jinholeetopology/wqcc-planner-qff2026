import Std

/-! An exact even-budget window for a two-fragment product estimator.
For positive N, t=1/N. The cut estimates the product of two independent
sign means m and spends N/2 on each, while the direct sign has mean y.
The MSE gap is relative to the common ideal target y. -/
namespace WQCC.BudgetWindow

def cutRisk (t : Rat) : Rat :=
  let m : Rat := 6/25
  let y : Rat := 1/16
  let x := m*m
  let e := x+2*t*(1-x)
  (x-y)*(x-y)+e*e-x*x

def directRisk (t : Rat) : Rat :=
  let y : Rat := 1/16
  t*(1-y*y)

theorem gap_coefficients (t : Rat) :
    100000000 * (cutRisk t - directRisk t) =
      2401 - 77896479*t + 355247104*t*t := by
  unfold cutRisk directRisk
  grind

def scaled (n : Int) : Int := 2401*n*n - 77896479*n + 355247104

theorem middle_negative (n : Int) (hl : 6 ≤ n) (hu : n ≤ 32438) : scaled n < 0 := by
  have hx := Int.mul_nonneg (show 0 ≤ n-6 by omega) (show 0 ≤ 32438-n by omega)
  unfold scaled
  grind

theorem upper_positive (n : Int) (hn : 32440 ≤ n) : 0 < scaled n := by
  have hx := Int.mul_nonneg (show 0 ≤ n-32440 by omega) (show 0 ≤ n-32440 by omega)
  unfold scaled
  grind

theorem interval_scaled (n : Int) (hf : 4 ≤ n) (he : n % 2 = 0) :
    scaled n < 0 ↔ 6 ≤ n ∧ n ≤ 32438 := by
  constructor
  · intro h
    have low : 6 ≤ n := by
      apply Classical.byContradiction
      intro hsmall
      have : n = 4 := by omega
      subst n
      exact (show ¬ scaled 4 < 0 by decide) h
    have high : n ≤ 32438 := by
      apply Classical.byContradiction
      intro hbig
      have hpos := upper_positive n (by omega)
      omega
    exact ⟨low,high⟩
  · intro h
    exact middle_negative n h.1 h.2

theorem direct_vs_cut (n : Int) (hf : 4 ≤ n) (he : n % 2 = 0) :
    cutRisk (1/(n:Rat)) < directRisk (1/(n:Rat)) ↔ 6 ≤ n ∧ n ≤ 32438 := by
  let q : Rat := n
  have hqpos : 0 < q := Rat.intCast_lt_intCast.mpr (show (0 : Int) < n by omega)
  have inv : (1/q)*q = (1:Rat) := Rat.div_mul_cancel (by grind)
  have scalePos : 0 < 100000000*q*q := Rat.mul_pos (Rat.mul_pos (by decide) hqpos) hqpos
  have c := gap_coefficients (1/q)
  have bridge : 100000000*q*q*(cutRisk (1/q)-directRisk (1/q)) = (scaled n : Rat) := by
    unfold scaled
    dsimp [q] at *
    push_cast
    grind
  have sign : (cutRisk (1/q) < directRisk (1/q)) ↔ scaled n < 0 := by
    constructor
    · intro h
      have hp := Rat.mul_pos scalePos (show 0 < directRisk (1/q) - cutRisk (1/q) by grind)
      apply (Rat.intCast_lt_intCast (a := scaled n) (b := 0)).mp
      change (scaled n : Rat) < 0
      grind
    · intro h
      have castNeg : (scaled n : Rat) < 0 := Rat.intCast_lt_intCast.mpr h
      apply Classical.byContradiction
      intro hbad
      have hp := Rat.mul_nonneg (show 0 ≤ 100000000*q*q by grind)
                 (show 0 ≤ cutRisk (1/q)-directRisk (1/q) by grind)
      grind
  exact sign.trans (interval_scaled n hf he)

example : scaled 4 > 0 ∧ scaled 6 < 0 ∧ scaled 32438 < 0 ∧ scaled 32440 > 0 := by decide
end WQCC.BudgetWindow

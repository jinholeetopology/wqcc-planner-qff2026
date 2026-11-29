import Std

/-! Rational signs for the balanced stratified-estimator example.
The two strata have sign means +d and -d. The direct marginal sign has mean zero. -/
namespace WQCC.IntegerWindows

def cut (d n m : Rat) : Rat := ((1-d*d)/n + (1-d*d)/m)/4
def direct (b : Rat) : Rat := 1/b

theorem cleared (d n m : Rat) (hn : n ≠ 0) (hm : m ≠ 0)
    (hb : n+m ≠ 0) :
    (cut d n m - direct (n+m)) * (4*n*m*(n+m)) =
      (n-m)*(n-m) - d*d*(n+m)*(n+m) := by
  have en := Rat.div_mul_cancel (a := 1-d*d) hn
  have em := Rat.div_mul_cancel (a := 1-d*d) hm
  have eb := Rat.div_mul_cancel (a := 1) hb
  have ef := Rat.div_mul_cancel (a := (1-d*d)/n+(1-d*d)/m) (show (4:Rat) ≠ 0 by decide)
  unfold cut direct
  grind

def gapAt (b : Nat) (d : Rat) :=
  cut d ((b/2:Nat):Rat) ((b-b/2:Nat):Rat) - direct (b:Rat)

example : gapAt 11999 (1/12032) > 0 ∧ gapAt 12000 (1/12032) < 0 ∧
    gapAt 12001 (1/12032) > 0 ∧ gapAt 12002 (1/12032) < 0 := by decide +kernel
end WQCC.IntegerWindows

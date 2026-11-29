import Std

/-! Algebra for the WQCC physical-edge selector. All quantities in this file are
    exact rationals. Check with Lean 4.36.0 using only its standard library. -/

namespace WQCC.EdgeRanking

/-- The first argument is the candidate's sampling term. -/
def score (sampling exposure : Rat) : Rat := sampling + exposure * exposure

/-- The location-dependent correction when the mean exposure u changes by d. -/
def correction (u d : Rat) : Rat := 2*u*d + d*d

theorem score_decomposition (s u d : Rat) :
    score s (u+d) = score s u + correction u d := by
  unfold score correction
  grind

/-- A positive mean-score margin favors A. B becomes strictly preferred
    precisely when the excess correction to A crosses this margin. -/
theorem strict_reversal_iff (sa sb ua ub da db : Rat) :
    score sb (ub+db) < score sa (ua+da) ↔
    score sb ub - score sa ua < correction ua da - correction ub db := by
  rw [score_decomposition sb ub db, score_decomposition sa ua da]
  grind

theorem tied_scores_iff (sa sb ua ub da db : Rat) :
    score sb (ub+db) = score sa (ua+da) ↔
    score sb ub - score sa ua = correction ua da - correction ub db := by
  rw [score_decomposition sb ub db, score_decomposition sa ua da]
  grind

/-- If corrections are bounded, a strictly larger mean-score margin
    certifies the same strict winner for the edge-resolved score. -/
theorem stable_margin (sa sb ua ub da db ba bb : Rat)
    (ha : correction ua da ≤ ba) (hb : -bb ≤ correction ub db)
    (hm : ba + bb < score sb ub - score sa ua) :
    score sa (ua+da) < score sb (ub+db) := by
  rw [score_decomposition sb ub db, score_decomposition sa ua da]
  grind

/-- For one ±1 observable whose mean is attenuated by 1-q, s is its
    squared ideal expectation and t is the reciprocal fixed shot count. -/
def risk (s t q : Rat) : Rat := s*q*q + (1-s*(1-q)*(1-q))*t

theorem risk_difference (s t low high : Rat) :
    risk s t high - risk s t low =
      s*(high-low)*((1-t)*(low+high)+2*t) := by
  unfold risk
  grind

theorem risk_strictly_increases (s t low high : Rat)
    (hs : 0 < s) (ht : 0 < t) (ht1 : t ≤ 1) (hl : 0 ≤ low) (hh : low < high) :
    risk s t low < risk s t high := by
  have hfirst := Rat.mul_pos hs (show 0 < high-low by grind)
  have hpart := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ low+high by grind)
  have hsecond : 0 < (1-t)*(low+high)+2*t := by grind
  have hprod := Rat.mul_pos hfirst hsecond
  have hdiff := risk_difference s t low high
  grind

theorem zero_ideal_signal (t q : Rat) : risk 0 t q = t := by
  unfold risk
  grind

/-- One retained logical CNOT and two spectator CNOTs: the all-gate
    score ranks A before B; single-Pauli measurement risk ranks B before A. -/
example :
    let l : Rat := 44/1000
    let h : Rat := 60/1000
    let t : Rat := 1/12000
    score t (h+2*l) < score t (l+2*h) ∧ risk 1 t l < risk 1 t h := by
  dsimp [score, risk]
  grind

end WQCC.EdgeRanking

import Std

namespace WQCC.PaidPilot

-- q is the probability of returning to direct. Each price is nonnegative
-- when the remaining ledger is componentwise dominated by the original.
theorem paid_vs_graph (q d c pd pc : Rat) :
    q*(d+pd)+(1-q)*(c+pc)-c = q*(d-c)+q*pd+(1-q)*pc := by grind

theorem strict_savings (q d c pd pc : Rat) :
    q*(d+pd)+(1-q)*(c+pc)<c ↔ q*(c-d)>q*pd+(1-q)*pc := by grind

-- Two equally weighted circuits, with cut-minus-direct residual gaps h1,h2.
theorem information_contrast (q1 q2 h1 h2 : Rat) :
    (q1*h1+q2*h2)/2-((q1+q2)/2)*((h1+h2)/2) =
      (q1-q2)*(h1-h2)/4 := by grind

-- Single-crossing algebra on a two-point prior after a likelihood-ratio tilt.
theorem one_crossing_step (a b r1 r2 : Rat) (hb : 0 ≤ b)
    (h12 : 0 ≤ r1) (h : r1 ≤ r2) (old : a ≤ b) : a*r1 ≤ b*r2 := by
  have h₁ : a*r1 ≤ b*r1 := Rat.mul_le_mul_of_nonneg_right old h12
  have h₂ : b*r1 ≤ b*r2 := Rat.mul_le_mul_of_nonneg_left h hb
  exact Rat.le_trans h₁ h₂

end WQCC.PaidPilot

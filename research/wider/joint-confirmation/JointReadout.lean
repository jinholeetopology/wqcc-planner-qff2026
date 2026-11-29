import Std

namespace WQCC.JointReadout

-- b is the original magnetization bias and delta is the change of noisy mean.
theorem regrouping_sign (b delta vJ vS : Rat) :
    (b + delta)^2 + vJ < b^2 + vS ↔ delta*(2*b+delta) < vS-vJ := by
  grind

-- Multiplying the variance saving by w^2 N gives these three terms.
theorem variance_decomposition (scaledSeparate scaledJoint sumS sumT : Rat) :
    scaledSeparate - scaledJoint =
      (scaledSeparate - sumS^2) + (sumT^2-scaledJoint) + (sumS^2-sumT^2) := by
  grind

-- A paid return to direct must recover the fixed loss from shortening the joint ledger.
theorem paid_improves (q dM jM jB : Rat) :
    q*dM+(1-q)*jM < jB ↔ jM-jB < q*(jM-dM) := by
  grind

-- The marginal price of increasing the direct-return count threshold.
theorem threshold_increment (before mass direct joint : Rat) :
    (before+mass)*direct + (1-before-mass)*joint -
      (before*direct+(1-before)*joint) = mass*(direct-joint) := by
  grind

theorem cheaper_joint_raises_increment (mass direct oldJoint newJoint : Rat)
    (h : newJoint ≤ oldJoint) (hMass : 0 ≤ mass) :
    mass*(direct-oldJoint) ≤ mass*(direct-newJoint) := by
  have hd : direct-oldJoint ≤ direct-newJoint := by grind
  exact Rat.mul_le_mul_of_nonneg_left hd hMass

end WQCC.JointReadout

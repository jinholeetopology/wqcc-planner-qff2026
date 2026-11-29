import Std

namespace WQCC.EndpointReuse

/-- The direct-parity endpoint is read from the existing magnetization record;
the endpoint contribution has half the weight in the reported risk. -/
theorem risk_change (l c d z vc vd g : Rat) :
  ((((1-l)*c+l*d-z)^2 + (1-l)^2*vc + l^2*vd + 2*l*(1-l)*g)
       - ((c-z)^2+vc)) / 2 =
  -l*(vc-(c-z)*(d-c)) + l^2*(vc+vd+(d-c)^2)/2 + l*(1-l)*g := by grind

theorem slope_when_reference_changes (l c d z e vc : Rat) :
  (-l*(vc-(c-(z+e))*(d-c))) - (-l*(vc-(c-z)*(d-c))) =
    -l*e*(d-c) := by grind

end WQCC.EndpointReuse

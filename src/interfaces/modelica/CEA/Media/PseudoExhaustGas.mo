within CEA.Media;
package PseudoExhaustGas
  import Modelica.Units.SI;

  replaceable package handle = CEA.Interfaces.ProblemHandle;

  extends Modelica.Media.Interfaces.PartialMedium(
    mediumName = "PseudoExhaustGas " + String(handle.id),
    substanceNames = {mediumName},
    singleState = false,
    reference_X = fill(0, 0));

  impure function calc_frozen_exhaust
    input SI.Temperature T;
    output SI.SpecificHeatCapacityAtConstantPressure cp;
    output SI.RatioOfSpecificHeatCapacities gamma;
    output SI.DynamicViscosity mu;
    output SI.ThermalConductivity k;
    output SI.DimensionlessRatio Pr;
  algorithm
    (cp, gamma, mu, k, Pr) := handle.calc_frozen_exhaust(T);
  end calc_frozen_exhaust;

end PseudoExhaustGas;

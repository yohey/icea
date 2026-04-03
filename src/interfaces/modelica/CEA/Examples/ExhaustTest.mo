within CEA.Examples;
package ExhaustTest
  extends Modelica.Icons.Example;
  import Modelica.Units.SI;

  model CombustionChamber
    replaceable package Medium_e = CEA.Media.PseudoExhaustGas;

    package handle = Medium_e.handle;

    SI.AbsolutePressure pc;
    SI.DimensionlessRatio MR;
    SI.Temperature Tc;

  protected
    impure function calc_chamber_temperature
      input SI.AbsolutePressure pc;
      input SI.DimensionlessRatio MR;
      output SI.Temperature Tc;
    algorithm
      handle.set_chamber_pressures({pc});
      handle.set_mixture_ratios({MR});
      handle.run();
      Tc := handle.get_chamber_temperature();
    end calc_chamber_temperature;

  equation
    MR = 5.55157;

    if initial() then
      Tc = 300.;
    else
      Tc = calc_chamber_temperature(pc, MR);
    end if;

  end CombustionChamber;


  model RunTest
    package handle
      extends CEA.Interfaces.ProblemHandle(id = 0);
    end handle;

    package ExhaustGas = CEA.Media.PseudoExhaustGas(
      redeclare package handle = handle
    );

    CombustionChamber Chamber(
      redeclare package Medium_e = ExhaustGas,
      pc(start = 1e6)
    );

    Modelica.Blocks.Sources.Ramp pc_ramp(
      offset    = 1e6,
      height    = 5e6,
      startTime = 0.2,
      duration  = 0.6);

    SI.SpecificHeatCapacityAtConstantPressure cp;
    SI.RatioOfSpecificHeatCapacities gamma;
    SI.DynamicViscosity mu;
    SI.ThermalConductivity k;
    SI.DimensionlessRatio Pr;

  equation
    Chamber.pc = pc_ramp.y;

  initial algorithm
    CEA.Interfaces.ffi_cea_registry_initialize(nHandles = 1);

    handle.set_problem("rocket", "Example 8", equilibrium = false, frozen = true, frozen_at_throat = true);
    handle.set_output_options(SI = true, transport = true);
    handle.add_reactant("fuel", "H2(L)", ratio = 100, T = 20.27);
    handle.add_reactant("oxyd", "O2(L)", ratio = 100, T = 90.17);

  algorithm
    if initial() then
      cp := 1; gamma := 1; mu := 1e-5; k := 1; Pr := 0.7;
    else
      (cp, gamma, mu, k, Pr) := ExhaustGas.calc_frozen_exhaust(2000.);
    end if;

  end RunTest;

end ExhaustTest;

within CEA.Media;
package PseudoExhaustGas
  replaceable package handle = CEA.Interfaces.ProblemHandle;

  constant String ceaSubstanceNames[:] = fill("", 0) "Substances handled by CEA";
  constant String otherSubstanceNames[:] = fill("", 0) "Substances not handled by CEA";

  final constant Integer Ngc = size(ceaSubstanceNames, 1) "Number of substances handled by CEA";

  extends Modelica.Media.Interfaces.PartialMedium(
    final ThermoStates = Modelica.Media.Interfaces.Choices.IndependentVariables.pT,
    mediumName = "PseudoExhaustGas " + String(handle.id),
    final substanceNames = cat(1, ceaSubstanceNames, otherSubstanceNames),
    singleState = false,
    final reducedX = false,
    reference_X = cat(1, fill(0., Ngc), fill(1. / (nX - Ngc), nX - Ngc))
  );

  constant MolarMass M_default;
  constant SpecificHeatCapacity cp_default;
  constant DynamicViscosity mu_default;
  constant ThermalConductivity k_default;
  constant Temperature T_min = 300.;

  redeclare replaceable record ThermodynamicState
    MolarMass M;
    AbsolutePressure p;
    Temperature T;
    MassFraction[nX] X;
    Density rho;
    SpecificEnthalpy h;
    SpecificHeatCapacity R;
    SpecificHeatCapacity cp;
    IsentropicExponent gamma;
    DynamicViscosity mu;
    ThermalConductivity k;
    PrandtlNumber Pr;
  end ThermodynamicState;

  redeclare replaceable model extends BaseProperties(
    p(stateSelect = StateSelect.prefer),
    T(stateSelect = StateSelect.prefer),
    h(stateSelect = StateSelect.never),
    d(stateSelect = StateSelect.never))
  equation
    state = setState_pT(p, T);
    MM = state.M;
    R_s = state.R;
    d = state.rho;
    h = state.h;
    u = state.h - state.p / state.rho;
  end BaseProperties;

  redeclare replaceable impure function setState_pTX "Return thermodynamic state as function of p and T (X is ignored)"
    input AbsolutePressure p "Pressure";
    input Temperature T "Temperature";
    input MassFraction X[:] = reference_X "Mass fractions";
    output ThermodynamicState state "Thermodynamic state record";
  algorithm
    // if p < 0 or T < 0 then
    //   Modelica.Utilities.Streams.print("[WARNING] Negative value at setState_pTX: p = " + String(p) + ", T = " + String(T));
    // end if;
    state.p := p;
    state.T := T;
    state.X := X;
    if handle.exists() and state.T > T_min then
      state.M := handle.get_molecular_weight(1, 2); // temporary (2 = throat)
      state.R := Modelica.Constants.R / state.M;
      (state.cp, state.gamma, state.mu, state.k, state.Pr) := handle.calc_frozen_exhaust(state.T);
    else
      state.M := M_default;
      state.R := Modelica.Constants.R / state.M;
      state.cp := cp_default;
      state.mu := mu_default;
      state.k := k_default;
      state.gamma := state.cp / (state.cp - state.R);
      state.Pr := state.mu * state.cp / state.k;
    end if;
    state.rho := state.p / (state.R * state.T);
    state.h := state.cp * state.T;
  end setState_pTX;

  impure function setState_pT "Return thermodynamic state as function of p and T"
    input AbsolutePressure p "Pressure";
    input Temperature T "Temperature";
    output ThermodynamicState state "Thermodynamic state record";
  algorithm
    state := setState_pTX(p, T, fill(0.0, 0));
  end setState_pT;

  redeclare replaceable impure function setState_phX "Return thermodynamic state from p and h (X is ignored)"
    extends Modelica.Icons.Function;
    input AbsolutePressure p "Pressure";
    input SpecificEnthalpy h "Specific enthalpy";
    input MassFraction X[:] = reference_X "Mass fractions (ignored)";
    output ThermodynamicState state "Thermodynamic state record";
  protected
    Temperature T_old;
  algorithm
    // if p < 0 or h < 0 then
    //   Modelica.Utilities.Streams.print("[WARNING] Negative value at setState_phX: p = " + String(p) + ", T = " + String(T));
    // end if;
    state.p := p;
    state.h := h;
    state.X := X;
    state.T := state.h / cp_default;
    if handle.exists() and state.T > T_min then
      state.M := handle.get_molecular_weight(1, 2); // temporary (2 = throat)
      state.R := Modelica.Constants.R / state.M;
      for i in 1:10 loop
        T_old := state.T;
        (state.cp, state.gamma, state.mu, state.k, state.Pr) := handle.calc_frozen_exhaust(state.T);
        state.T := state.h / state.cp;
        // Modelica.Utilities.Streams.print("[DEBUG] setState_phX: i = " + String(i) + ", T = " + String(state.T));
        if abs(state.T - T_old) < 1e-5 then
          break;
        end if;
      end for;
    else
      state.M := M_default;
      state.R := Modelica.Constants.R / state.M;
      state.cp := cp_default;
      state.mu := mu_default;
      state.k := k_default;
      state.gamma := state.cp / (state.cp - state.R);
      state.Pr := state.mu * state.cp / state.k;
    end if;
    state.rho := state.p / (state.R * state.T);
  end setState_phX;

  impure function setState_ph "Return thermodynamic state as function of p and h"
    input AbsolutePressure p "Pressure";
    input SpecificEnthalpy h "Specific enthalpy";
    output ThermodynamicState state "Thermodynamic state record";
  algorithm
    state := setState_phX(p, h, fill(0.0, 0));
  end setState_ph;

  redeclare replaceable function molarMass "Return the molar mass of the medium"
    extends Modelica.Icons.Function;
    input ThermodynamicState state "Thermodynamic state record";
    output MolarMass M "Molar mass";
  algorithm
    M := state.M;
  end molarMass;

  redeclare replaceable function pressure "Return pressure"
    extends Modelica.Icons.Function;
    input ThermodynamicState state "Thermodynamic state record";
    output AbsolutePressure p "Pressure";
  algorithm
    p := state.p;
  end pressure;

  redeclare replaceable function temperature "Return temperature"
    extends Modelica.Icons.Function;
    input ThermodynamicState state "Thermodynamic state record";
    output Temperature T "Temperature";
  algorithm
    T := state.T;
  end temperature;

  redeclare replaceable function density "Return density"
    extends Modelica.Icons.Function;
    input ThermodynamicState state "Thermodynamic state record";
    output Density rho "Density";
  algorithm
    rho := state.rho;
  end density;

  redeclare replaceable function specificEnthalpy "Return specific enthalpy"
    input ThermodynamicState state "Thermodynamic state record";
    output SpecificEnthalpy h "Specific enthalpy";
  algorithm
    h := state.h;
  end specificEnthalpy;

  redeclare replaceable function isentropicExponent "Return isentropic exponent"
    extends Modelica.Icons.Function;
    input ThermodynamicState state "Thermodynamic state record";
    output IsentropicExponent gamma "Isentropic exponent";
  algorithm
    gamma := state.gamma;
  end isentropicExponent;

  redeclare replaceable function dynamicViscosity "Return dynamic viscosity"
    extends Modelica.Icons.Function;
    input ThermodynamicState state "Thermodynamic state record";
    output DynamicViscosity mu "Dynamic viscosity";
  algorithm
    mu := state.mu;
  end dynamicViscosity;

  impure function specificEnthalpy_pT "Return specific enthalpy from p and T"
    input AbsolutePressure p "Pressure";
    input Temperature T "Temperature";
    output SpecificEnthalpy h "Specific enthalpy";
  algorithm
    h := specificEnthalpy(setState_pT(p, T));
  end specificEnthalpy_pT;

  impure function checkSubstances
  protected
    Integer status;
  algorithm
    status := handle.check_thermo_species(ceaSubstanceNames);
    assert(status == 0,
           "checkSubstances failed. (status = " + String(status) + ")",
           level = AssertionLevel.error);
  end checkSubstances;

end PseudoExhaustGas;

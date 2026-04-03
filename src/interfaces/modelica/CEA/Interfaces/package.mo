within CEA;
package Interfaces
  extends Modelica.Icons.Package;
  import Modelica.Units.SI;

  class CEA_Problem
    extends ExternalObject;

    function constructor
      output CEA_Problem prob;
    external "C" prob = _ffi_cea_new_problem_C_impl()
        annotation(Include = "#include \"ffi_cea_modelica.h\"",
                   Library = {"cea_modelica", "-lc++", "-lc++abi", "-lgfortran"});
    end constructor;

    function destructor
      input CEA_Problem prob;
    external "C" _ffi_cea_del_problem_C_impl(prob);
    end destructor;

  end CEA_Problem;

  function ffi_cea_replica
    input CEA_Problem prob;
    output CEA_Problem prob_replica;
  external "C" prob_replica = _ffi_cea_replica_C_impl(prob);
  end ffi_cea_replica;

  function ffi_cea_set_problem
    input CEA_Problem prob;
    input String mode;
    input String name = "Modelica Interface";
    input Boolean mole_ratios = false;
    input Boolean equilibrium = false;
    input Boolean ions = false;
    input Boolean frozen = false;
    input Boolean frozen_at_throat = false;
    input Boolean incident = false;
    input Boolean reflected = false;
  external "C" _ffi_cea_set_problem_C_impl(prob, mode, name, mole_ratios, equilibrium, ions, frozen, frozen_at_throat, incident, reflected);
  end ffi_cea_set_problem;

  function ffi_cea_set_output_options
    input CEA_Problem prob;
    input Boolean SI = false;
    input Integer debug_points[:] = fill(0, 0);
    input Boolean mass_fractions = false;
    input Boolean short = false;
    input Real trace_tol = 0;
    input Boolean transport = false;
    input String plot[:] = fill("", 0);
  external "C" _ffi_cea_set_output_options_C_impl(prob, SI, debug_points, size(debug_points, 1), mass_fractions, short, trace_tol, transport, plot, size(plot, 1));
  end ffi_cea_set_output_options;

  function ffi_cea_set_chamber_pressures
    input CEA_Problem prob;
    input SI.Pressure pressures[:];
    input String unit = "Pa";
  external "C" _ffi_cea_set_chamber_pressures_C_impl(prob, pressures, size(pressures, 1), unit);
  end ffi_cea_set_chamber_pressures;

  function ffi_cea_set_chamber_temperatures
    input CEA_Problem prob;
    input SI.Temperature temperatures[:];
    input String unit = "K";
  external "C" _ffi_cea_set_chamber_temperatures_C_impl(prob, temperatures, size(temperatures, 1), unit);
  end ffi_cea_set_chamber_temperatures;

  function ffi_cea_set_chamber_densities
    input CEA_Problem prob;
    input SI.Density densities[:];
    input String unit = "kg/m^3";
  external "C" _ffi_cea_set_chamber_densities_C_impl(prob, densities, size(densities, 1), unit);
  end ffi_cea_set_chamber_densities;

  function ffi_cea_set_chamber_internal_energy
    input CEA_Problem prob;
    input SI.DimensionlessRatio uByR;
  external "C" _ffi_cea_set_chamber_internal_energy_C_impl(prob, uByR);
  end ffi_cea_set_chamber_internal_energy;

  function ffi_cea_set_mixture_ratios
    input CEA_Problem prob;
    input SI.DimensionlessRatio ratios[:];
    input String _type = "";
  external "C" _ffi_cea_set_mixture_ratios_C_impl(prob, ratios, size(ratios, 1), _type);
  end ffi_cea_set_mixture_ratios;

  function ffi_cea_set_pressure_ratios
    input CEA_Problem prob;
    input SI.DimensionlessRatio ratios[:];
  external "C" _ffi_cea_set_pressure_ratios_C_impl(prob, ratios, size(ratios, 1));
  end ffi_cea_set_pressure_ratios;

  function ffi_cea_set_subsonic_area_ratios
    input CEA_Problem prob;
    input SI.DimensionlessRatio ratios[:];
  external "C" _ffi_cea_set_subsonic_area_ratios_C_impl(prob, ratios, size(ratios, 1));
  end ffi_cea_set_subsonic_area_ratios;

  function ffi_cea_set_supersonic_area_ratios
    input CEA_Problem prob;
    input SI.DimensionlessRatio ratios[:];
  external "C" _ffi_cea_set_supersonic_area_ratios_C_impl(prob, ratios, size(ratios, 1));
  end ffi_cea_set_supersonic_area_ratios;

  function ffi_cea_set_finite_area_combustor
    input CEA_Problem prob;
    input SI.DimensionlessRatio contraction_ratio = ffi_cea_quiet_NaN();
    input SI.DimensionlessRatio mass_flow_ratio = ffi_cea_quiet_NaN();
  external "C" _ffi_cea_set_finite_area_combustor_C_impl(prob, contraction_ratio, mass_flow_ratio);
  end ffi_cea_set_finite_area_combustor;

  function ffi_cea_set_initial_velocities
    input CEA_Problem prob;
    input Real velocities[:]; // Velocity [m/s] or Mach Number [-]
    input Boolean is_mach = false;
  external "C" _ffi_cea_set_initial_velocities_C_impl(prob, velocities, size(velocities, 1), is_mach);
  end ffi_cea_set_initial_velocities;

  function ffi_cea_add_reactant
    input CEA_Problem prob;
    input String _type;
    input String name;
    input String formula = "";
    input Real ratio = ffi_cea_quiet_NaN();
    input SI.Temperature T = ffi_cea_quiet_NaN();
    input SI.Density rho = ffi_cea_quiet_NaN();
    input SI.SpecificEnthalpy h = ffi_cea_quiet_NaN();
    input SI.SpecificInternalEnergy u = ffi_cea_quiet_NaN();
    input String T_unit = "";
    input String rho_unit = "";
    input String h_unit = "";
    input String u_unit = "";
  external "C" _ffi_cea_add_reactant_C_impl(prob, _type, name, formula, ratio, T, rho, h, u, T_unit, rho_unit, h_unit, u_unit);
  end ffi_cea_add_reactant;

  function ffi_cea_set_reactant
    input CEA_Problem prob;
    input Integer index;
    input Real ratio = ffi_cea_quiet_NaN();
    input SI.Temperature T = ffi_cea_quiet_NaN();
    input SI.Density rho = ffi_cea_quiet_NaN();
    input SI.SpecificEnthalpy h = ffi_cea_quiet_NaN();
    input SI.SpecificInternalEnergy u = ffi_cea_quiet_NaN();
    input String T_unit = "";
    input String rho_unit = "";
    input String h_unit = "";
    input String u_unit = "";
  external "C" _ffi_cea_set_reactant_C_impl(prob, index, ratio, T, rho, h, u, T_unit, rho_unit, h_unit, u_unit);
  end ffi_cea_set_reactant;

  function ffi_cea_set_insert_species
    input CEA_Problem prob;
    input String species[:] = fill("", 0);
  external "C" _ffi_cea_set_insert_species_C_impl(prob, species, size(species, 1));
  end ffi_cea_set_insert_species;

  function ffi_cea_set_omit_species
    input CEA_Problem prob;
    input String species[:] = fill("", 0);
  external "C" _ffi_cea_set_omit_species_C_impl(prob, species, size(species, 1));
  end ffi_cea_set_omit_species;

  function ffi_cea_set_only_species
    input CEA_Problem prob;
    input String species[:] = fill("", 0);
  external "C" _ffi_cea_set_only_species_C_impl(prob, species, size(species, 1));
  end ffi_cea_set_only_species;

  function ffi_cea_set_legacy_mode
    input CEA_Problem prob;
    input Boolean legacy_mode = true;
  external "C" _ffi_cea_set_legacy_mode_C_impl(prob, legacy_mode);
  end ffi_cea_set_legacy_mode;

  function ffi_cea_run
    input CEA_Problem prob;
    input String out_filename = "";
    input String plt_filename = "";
  external "C" _ffi_cea_run_C_impl(prob, out_filename, plt_filename);
  end ffi_cea_run;

  function ffi_cea_get_pressure
    input CEA_Problem prob;
    input Integer iOF;
    input Integer ipt;
    output SI.Pressure P;
  external "C" P = _ffi_cea_get_pressure_C_impl(prob, iOF, ipt);
  end ffi_cea_get_pressure;

  function ffi_cea_get_temperature
    input CEA_Problem prob;
    input Integer iOF;
    input Integer ipt;
    output SI.Temperature T;
  external "C" T = _ffi_cea_get_temperature_C_impl(prob, iOF, ipt);
  end ffi_cea_get_temperature;

  function ffi_cea_get_chamber_temperature
    input CEA_Problem prob;
    output SI.Temperature T;
  external "C" T = _ffi_cea_get_chamber_temperature_C_impl(prob);
  end ffi_cea_get_chamber_temperature;

  function ffi_cea_get_molecular_weight
    input CEA_Problem prob;
    input Integer iOF;
    input Integer ipt;
    output SI.MolarMass M;
  external "C" M = _ffi_cea_get_molecular_weight_C_impl(prob, iOF, ipt);
  end ffi_cea_get_molecular_weight;

  function ffi_cea_get_specific_heat
    input CEA_Problem prob;
    input Integer iOF;
    input Integer ipt;
    output SI.SpecificHeatCapacityAtConstantPressure cp;
  external "C" cp = _ffi_cea_get_specific_heat_C_impl(prob, iOF, ipt);
  end ffi_cea_get_specific_heat;

  function ffi_cea_get_specific_heat_ratio
    input CEA_Problem prob;
    input Integer iOF;
    input Integer ipt;
    output SI.RatioOfSpecificHeatCapacities gamma;
  external "C" gamma = _ffi_cea_get_specific_heat_ratio_C_impl(prob, iOF, ipt);
  end ffi_cea_get_specific_heat_ratio;

  function ffi_cea_get_characteristic_velocity
    input CEA_Problem prob;
    output SI.Velocity cstar;
  external "C" cstar = _ffi_cea_get_characteristic_velocity_C_impl(prob);
  end ffi_cea_get_characteristic_velocity;

  function ffi_cea_get_specific_impulse
    input CEA_Problem prob;
    input Integer iOF;
    input Integer ipt;
    input Boolean vacuum = false;
    output SI.Time Isp;
  external "C" Isp = _ffi_cea_get_specific_impulse_C_impl(prob, iOF, ipt, vacuum);
  end ffi_cea_get_specific_impulse;

  function ffi_cea_calc_frozen_exhaust
    input CEA_Problem prob;
    input SI.Temperature T;
    output SI.SpecificHeatCapacityAtConstantPressure cp;
    output SI.RatioOfSpecificHeatCapacities gamma;
    output SI.DynamicViscosity mu;
    output SI.ThermalConductivity k;
    output SI.DimensionlessRatio Pr;
  external "C" _ffi_cea_calc_frozen_exhaust_C_impl(prob, T, cp, gamma, mu, k, Pr);
  end ffi_cea_calc_frozen_exhaust;

  function ffi_cea_get_thermo_reference_properties
    input CEA_Problem prob;
    input String name;
    output SI.MolarMass M;
    output SI.Temperature T_ref;
    output SI.SpecificEnthalpy h0_ref;
  external "C" _ffi_cea_get_thermo_reference_properties_C_impl(prob, name, M, T_ref, h0_ref);
  end ffi_cea_get_thermo_reference_properties;

  function ffi_cea_write_debug_output
    input CEA_Problem prob;
    input String filename;
  external "C" _ffi_cea_write_debug_output_C_impl(prob, filename);
  end ffi_cea_write_debug_output;

  function ffi_cea_sizeof
    input CEA_Problem prob;
    output Integer n;
  external "C" n = _ffi_cea_sizeof_C_impl(prob);
  end ffi_cea_sizeof;

  function ffi_cea_quiet_NaN
    output Real NaN;
  external "C" NaN = _ffi_cea_quiet_NaN_C_impl();
  end ffi_cea_quiet_NaN;

  function ffi_cea_registry_initialize
    input Integer nHandles;
  external "C" _ffi_cea_registry_initialize_C_impl(nHandles)
      annotation(Include = "#include \"ffi_cea_modelica.h\"",
                 Library = {"cea_modelica", "-lc++", "-lc++abi", "-lgfortran"});
  end ffi_cea_registry_initialize;

end Interfaces;

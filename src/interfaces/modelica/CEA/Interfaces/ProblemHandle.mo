within CEA.Interfaces;
partial package ProblemHandle
  extends Modelica.Icons.Package;
  import Modelica.Units.SI;

  constant Integer id;

  function exists
    output Boolean _exists;
  external "C" _exists = _ffi_cea_registry_exists_C_impl(id);
  end exists;

  function set_problem
    input String mode;
    input String name = "Modelica Interface";
    input Boolean mole_ratios = false;
    input Boolean equilibrium = false;
    input Boolean ions = false;
    input Boolean frozen = false;
    input Boolean frozen_at_throat = false;
    input Boolean incident = false;
    input Boolean reflected = false;
  external "C" _ffi_cea_registry_set_problem_C_impl(id, mode, name, mole_ratios, equilibrium, ions, frozen, frozen_at_throat, incident, reflected);
  end set_problem;

  function set_output_options
    input Boolean SI = false;
    input Integer debug_points[:] = fill(0, 0);
    input Boolean mass_fractions = false;
    input Boolean short = false;
    input Real trace_tol = 0;
    input Boolean transport = false;
    input String plot[:] = fill("", 0);
  external "C" _ffi_cea_registry_set_output_options_C_impl(id, SI, debug_points, size(debug_points, 1), mass_fractions, short, trace_tol, transport, plot, size(plot, 1));
  end set_output_options;

  function set_chamber_pressures
    input SI.Pressure pressures[:];
    input String unit = "Pa";
  external "C" _ffi_cea_registry_set_chamber_pressures_C_impl(id, pressures, size(pressures, 1), unit);
  end set_chamber_pressures;

  function set_chamber_temperatures
    input SI.Temperature temperatures[:];
    input String unit = "K";
  external "C" _ffi_cea_registry_set_chamber_temperatures_C_impl(id, temperatures, size(temperatures, 1), unit);
  end set_chamber_temperatures;

  function set_chamber_densities
    input SI.Density densities[:];
    input String unit = "kg/m^3";
  external "C" _ffi_cea_registry_set_chamber_densities_C_impl(id, densities, size(densities, 1), unit);
  end set_chamber_densities;

  function set_chamber_internal_energy
    input SI.DimensionlessRatio uByR;
  external "C" _ffi_cea_registry_set_chamber_internal_energy_C_impl(id, uByR);
  end set_chamber_internal_energy;

  function set_mixture_ratios
    input SI.DimensionlessRatio ratios[:];
    input String _type = "";
  external "C" _ffi_cea_registry_set_mixture_ratios_C_impl(id, ratios, size(ratios, 1), _type);
  end set_mixture_ratios;

  function set_pressure_ratios
    input SI.DimensionlessRatio ratios[:];
  external "C" _ffi_cea_registry_set_pressure_ratios_C_impl(id, ratios, size(ratios, 1));
  end set_pressure_ratios;

  function set_subsonic_area_ratios
    input SI.DimensionlessRatio ratios[:];
  external "C" _ffi_cea_registry_set_subsonic_area_ratios_C_impl(id, ratios, size(ratios, 1));
  end set_subsonic_area_ratios;

  function set_supersonic_area_ratios
    input SI.DimensionlessRatio ratios[:];
  external "C" _ffi_cea_registry_set_supersonic_area_ratios_C_impl(id, ratios, size(ratios, 1));
  end set_supersonic_area_ratios;

  function set_finite_area_combustor
    input SI.DimensionlessRatio contraction_ratio = ffi_cea_quiet_NaN();
    input SI.DimensionlessRatio mass_flow_ratio = ffi_cea_quiet_NaN();
  external "C" _ffi_cea_registry_set_finite_area_combustor_C_impl(id, contraction_ratio, mass_flow_ratio);
  end set_finite_area_combustor;

  function set_initial_velocities
    input Real velocities[:]; // Velocity [m/s] or Mach Number [-]
    input Boolean is_mach = false;
  external "C" _ffi_cea_registry_set_initial_velocities_C_impl(id, velocities, size(velocities, 1), is_mach);
  end set_initial_velocities;

  function add_reactant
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
  external "C" _ffi_cea_registry_add_reactant_C_impl(id, _type, name, formula, ratio, T, rho, h, u, T_unit, rho_unit, h_unit, u_unit);
  end add_reactant;

  function set_reactant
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
  external "C" _ffi_cea_registry_set_reactant_C_impl(id, index, ratio, T, rho, h, u, T_unit, rho_unit, h_unit, u_unit);
  end set_reactant;

  function set_insert_species
    input String species[:] = fill("", 0);
  external "C" _ffi_cea_registry_set_insert_species_C_impl(id, species, size(species, 1));
  end set_insert_species;

  function set_omit_species
    input String species[:] = fill("", 0);
  external "C" _ffi_cea_registry_set_omit_species_C_impl(id, species, size(species, 1));
  end set_omit_species;

  function set_only_species
    input String species[:] = fill("", 0);
  external "C" _ffi_cea_registry_set_only_species_C_impl(id, species, size(species, 1));
  end set_only_species;

  function set_legacy_mode
    input Boolean legacy_mode = true;
  external "C" _ffi_cea_registry_set_legacy_mode_C_impl(id, legacy_mode);
  end set_legacy_mode;

  function run
    input String out_filename = "";
    input String plt_filename = "";
  external "C" _ffi_cea_registry_run_C_impl(id, out_filename, plt_filename);
  end run;

  function get_pressure
    input Integer iOF;
    input Integer ipt;
    output SI.Pressure P;
  external "C" P = _ffi_cea_registry_get_pressure_C_impl(id, iOF, ipt);
  end get_pressure;

  function get_temperature
    input Integer iOF;
    input Integer ipt;
    output SI.Temperature T;
  external "C" T = _ffi_cea_registry_get_temperature_C_impl(id, iOF, ipt);
  end get_temperature;

  function get_chamber_temperature
    output SI.Temperature T;
  external "C" T = _ffi_cea_registry_get_chamber_temperature_C_impl(id);
  end get_chamber_temperature;

  function get_molecular_weight
    input Integer iOF;
    input Integer ipt;
    output SI.MolarMass M;
  external "C" M = _ffi_cea_registry_get_molecular_weight_C_impl(id, iOF, ipt);
  end get_molecular_weight;

  function get_specific_heat
    input Integer iOF;
    input Integer ipt;
    output SI.SpecificHeatCapacityAtConstantPressure cp;
  external "C" cp = _ffi_cea_registry_get_specific_heat_C_impl(id, iOF, ipt);
  end get_specific_heat;

  function get_specific_heat_ratio
    input Integer iOF;
    input Integer ipt;
    output SI.RatioOfSpecificHeatCapacities gamma;
  external "C" gamma = _ffi_cea_registry_get_specific_heat_ratio_C_impl(id, iOF, ipt);
  end get_specific_heat_ratio;

  function get_characteristic_velocity
    output SI.Velocity cstar;
  external "C" cstar = _ffi_cea_registry_get_characteristic_velocity_C_impl(id);
  end get_characteristic_velocity;

  function get_specific_impulse
    input Integer iOF;
    input Integer ipt;
    input Boolean vacuum = false;
    output SI.Time Isp;
  external "C" Isp = _ffi_cea_registry_get_specific_impulse_C_impl(id, iOF, ipt, vacuum);
  end get_specific_impulse;

  function calc_frozen_exhaust
    input SI.Temperature T;
    output SI.SpecificHeatCapacityAtConstantPressure cp;
    output SI.RatioOfSpecificHeatCapacities gamma;
    output SI.DynamicViscosity mu;
    output SI.ThermalConductivity k;
    output SI.DimensionlessRatio Pr;
  external "C" _ffi_cea_registry_calc_frozen_exhaust_C_impl(id, T, cp, gamma, mu, k, Pr);
  end calc_frozen_exhaust;

  function get_thermo_reference_properties
    input String name;
    output SI.MolarMass M;
    output SI.Temperature T_ref;
    output SI.SpecificEnthalpy h0_ref;
  external "C" _ffi_cea_registry_get_thermo_reference_properties_C_impl(id, name, M, T_ref, h0_ref);
  end get_thermo_reference_properties;

  function check_thermo_species
    input String species[:] = fill("", 0);
    output Integer status;
  external "C" status = _ffi_cea_registry_check_thermo_species_C_impl(id, species, size(species, 1));
  end check_thermo_species;

  function get_mass_fractions
    input Integer iOF;
    input Integer ipt;
    input Integer Ngc;
    output SI.MassFraction[Ngc] X;
  external "C" _ffi_cea_registry_get_mass_fractions_C_impl(id, iOF, ipt, X, size(X, 1));
  end get_mass_fractions;

  function calc_frozen_properties
    input SI.Temperature T;
    input SI.MassFraction[:] X;
    output SI.SpecificHeatCapacityAtConstantPressure cp;
    output SI.RatioOfSpecificHeatCapacities gamma;
    output SI.DynamicViscosity mu;
    output SI.ThermalConductivity k;
    output SI.DimensionlessRatio Pr;
  external "C" _ffi_cea_registry_calc_frozen_properties_C_impl(id, T, X, size(X, 1), cp, gamma, mu, k, Pr);
  end calc_frozen_properties;

end ProblemHandle;

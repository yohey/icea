
#include <functional>
#include <iostream>
#include <limits>
#include <vector>

#include "mod_ffi.h"
#include "ffi_cea_modelica.h"


std::vector<std::unique_ptr<void, std::function<void(const _FFI_CEA_Problem_Ptr&)>>> _ffi_cea_problem_registry;


extern "C" {

  _FFI_CEA_Problem_Ptr _ffi_cea_new_problem_C_impl()
  {
    return _ffi_cea_new_problem();
  }

  void _ffi_cea_del_problem_C_impl(const _FFI_CEA_Problem_Ptr p)
  {
    _ffi_cea_del_problem(p);
  }

  _FFI_CEA_Problem_Ptr _ffi_cea_replica_C_impl(const _FFI_CEA_Problem_Ptr p)
  {
    return _ffi_cea_replica(p);
  }

  void _ffi_cea_set_problem_C_impl(const _FFI_CEA_Problem_Ptr p, const char* mode, const char* name, int mole_ratios, int equilibrium, int ions,
                                   int frozen, int frozen_at_throat, int incident, int reflected)
  {
    const bool _mole_ratios      = (mole_ratios != 0);
    const bool _equilibrium      = (equilibrium != 0);
    const bool _ions             = (ions != 0);
    const bool _frozen           = (frozen != 0);
    const bool _frozen_at_throat = (frozen_at_throat != 0);
    const bool _incident         = (incident != 0);
    const bool _reflected        = (reflected != 0);
    _ffi_cea_set_problem(p, mode, name, _mole_ratios, _equilibrium, _ions, _frozen, _frozen_at_throat, _incident, _reflected);
  }

  void _ffi_cea_set_output_options_C_impl(const _FFI_CEA_Problem_Ptr p, int SI, const int* debug_points, size_t num_debug_points,
                                          int mass_fractions, int _short, double trace_tol, int transport,
                                          const char** plot, size_t num_plot)
  {
    const bool _SI = (SI != 0);
    const bool _mass_fractions = (mass_fractions != 0);
    const bool __short = (_short != 0);
    const bool _transport = (transport != 0);

    std::vector<size_t> _debug_points_size_t;
    _debug_points_size_t.reserve(num_debug_points);
    for (size_t i = 0; i < num_debug_points; ++i) {
      _debug_points_size_t.push_back(static_cast<size_t>(debug_points[i]));
    }
    _FFI_SizeT_Array _debug_points{_debug_points_size_t.data(), _debug_points_size_t.size()};

    std::vector<size_t> _char_length_array(num_plot);
    std::vector<const char*> _char_ptr_array(num_plot);
    for (size_t i = 0; i < num_plot; ++i) {
      _char_length_array[i] = strlen(plot[i]);
      _char_ptr_array[i] = plot[i];
    }
    _FFI_SizeT_Array _char_length_array_ptr{_char_length_array.data(), _char_length_array.size()};

    _ffi_cea_set_output_options(p, _SI, _debug_points, _mass_fractions, __short, trace_tol, _transport, _char_ptr_array.data(), _char_length_array_ptr);
  }

  void _ffi_cea_set_chamber_pressures_C_impl(const _FFI_CEA_Problem_Ptr p, const double* pressures, size_t num_pressures, const char* unit)
  {
    _FFI_Double_Array _pressures{pressures, num_pressures};
    const char* _unit = strlen(unit) > 0 ? unit : nullptr;
    _ffi_cea_set_chamber_pressures(p, _pressures, _unit);
  }

  void _ffi_cea_set_chamber_temperatures_C_impl(const _FFI_CEA_Problem_Ptr p, const double* temperatures, size_t num_temperatures, const char* unit)
  {
    _FFI_Double_Array _temperatures{temperatures, num_temperatures};
    const char* _unit = strlen(unit) > 0 ? unit : nullptr;
    _ffi_cea_set_chamber_temperatures(p, _temperatures, _unit);
  }

  void _ffi_cea_set_chamber_densities_C_impl(const _FFI_CEA_Problem_Ptr p, const double* densities, size_t num_densities, const char* unit)
  {
    _FFI_Double_Array _densities{densities, num_densities};
    const char* _unit = strlen(unit) > 0 ? unit : nullptr;
    _ffi_cea_set_chamber_densities(p, _densities, _unit);
  }

  void _ffi_cea_set_chamber_internal_energy_C_impl(const _FFI_CEA_Problem_Ptr p, double uByR)
  {
    _ffi_cea_set_chamber_internal_energy(p, uByR);
  }


  void _ffi_cea_set_mixture_ratios_C_impl(const _FFI_CEA_Problem_Ptr p, const double* ratios, size_t num_ratios, const char* type)
  {
    _FFI_Double_Array _ratios{ratios, num_ratios};
    const char* _type = strlen(type) > 0 ? type : nullptr;
    _ffi_cea_set_mixture_ratios(p, _ratios, _type);
  }

  void _ffi_cea_set_pressure_ratios_C_impl(const _FFI_CEA_Problem_Ptr p, const double* ratios, size_t num_ratios)
  {
    _FFI_Double_Array _ratios{ratios, num_ratios};
    _ffi_cea_set_pressure_ratios(p, _ratios);
  }

  void _ffi_cea_set_subsonic_area_ratios_C_impl(const _FFI_CEA_Problem_Ptr p, const double* ratios, size_t num_ratios)
  {
    _FFI_Double_Array _ratios{ratios, num_ratios};
    _ffi_cea_set_subsonic_area_ratios(p, _ratios);
  }

  void _ffi_cea_set_supersonic_area_ratios_C_impl(const _FFI_CEA_Problem_Ptr p, const double* ratios, size_t num_ratios)
  {
    _FFI_Double_Array _ratios{ratios, num_ratios};
    _ffi_cea_set_supersonic_area_ratios(p, _ratios);
  }

  void _ffi_cea_set_finite_area_combustor_C_impl(const _FFI_CEA_Problem_Ptr p, double contraction_ratio, double mass_flow_ratio)
  {
    double* _contraction_ratio = std::isnan(contraction_ratio) ? nullptr : &contraction_ratio;
    double* _mass_flow_ratio = std::isnan(mass_flow_ratio) ? nullptr : &mass_flow_ratio;
    _ffi_cea_set_finite_area_combustor(p, _contraction_ratio, _mass_flow_ratio);
  }

  void _ffi_cea_set_initial_velocities_C_impl(const _FFI_CEA_Problem_Ptr p, const double* velocities, size_t num_velocities, int is_mach)
  {
    _FFI_Double_Array _velocities{velocities, num_velocities};
    const bool _is_mach = (is_mach != 0);
    _ffi_cea_set_initial_velocities(p, _velocities, _is_mach);
  }

  void _ffi_cea_add_reactant_C_impl(const _FFI_CEA_Problem_Ptr p, const char* type, const char* name, const char* formula, double ratio,
                                    double T, double rho, double h, double u, const char* T_unit, const char* rho_unit, const char* h_unit, const char* u_unit)
  {
    double* _ratio = std::isnan(ratio) ? nullptr : &ratio;
    double* _T = std::isnan(T) ? nullptr : &T;
    double* _rho = std::isnan(rho) ? nullptr : &rho;
    double* _h = std::isnan(h) ? nullptr : &h;
    double* _u = std::isnan(u) ? nullptr : &u;
    const char* _T_unit = strlen(T_unit) > 0 ? T_unit : nullptr;
    const char* _rho_unit = strlen(rho_unit) > 0 ? rho_unit : nullptr;
    const char* _h_unit = strlen(h_unit) > 0 ? h_unit : nullptr;
    const char* _u_unit = strlen(u_unit) > 0 ? u_unit : nullptr;
    _ffi_cea_add_reactant(p, type, name, formula, _ratio, _T, _rho, _h, _u, _T_unit, _rho_unit, _h_unit, _u_unit);
  }

  void _ffi_cea_set_reactant_C_impl(const _FFI_CEA_Problem_Ptr p, int index, double ratio,
                                    double T, double rho, double h, double u, const char* T_unit, const char* rho_unit, const char* h_unit, const char* u_unit)
  {
    size_t _index = static_cast<size_t>(index);
    double* _ratio = std::isnan(ratio) ? nullptr : &ratio;
    double* _T = std::isnan(T) ? nullptr : &T;
    double* _rho = std::isnan(rho) ? nullptr : &rho;
    double* _h = std::isnan(h) ? nullptr : &h;
    double* _u = std::isnan(u) ? nullptr : &u;
    const char* _T_unit = strlen(T_unit) > 0 ? T_unit : nullptr;
    const char* _rho_unit = strlen(rho_unit) > 0 ? rho_unit : nullptr;
    const char* _h_unit = strlen(h_unit) > 0 ? h_unit : nullptr;
    const char* _u_unit = strlen(u_unit) > 0 ? u_unit : nullptr;
    _ffi_cea_set_reactant(p, _index, _ratio, _T, _rho, _h, _u, _T_unit, _rho_unit, _h_unit, _u_unit);
  }

  void _ffi_cea_set_insert_species_C_impl(const _FFI_CEA_Problem_Ptr p, const char** species, size_t num_species)
  {
    std::vector<size_t> _char_length_array(num_species);
    std::vector<const char*> _char_ptr_array(num_species);
    for (size_t i = 0; i < num_species; ++i) {
      _char_length_array[i] = strlen(species[i]);
      _char_ptr_array[i] = species[i];
    }
    _FFI_SizeT_Array _char_length_array_ptr{_char_length_array.data(), _char_length_array.size()};

    _ffi_cea_set_insert_species(p, _char_ptr_array.data(), _char_length_array_ptr);
  }

  void _ffi_cea_set_omit_species_C_impl(const _FFI_CEA_Problem_Ptr p, const char** species, size_t num_species)
  {
    std::vector<size_t> _char_length_array(num_species);
    std::vector<const char*> _char_ptr_array(num_species);
    for (size_t i = 0; i < num_species; ++i) {
      _char_length_array[i] = strlen(species[i]);
      _char_ptr_array[i] = species[i];
    }
    _FFI_SizeT_Array _char_length_array_ptr{_char_length_array.data(), _char_length_array.size()};

    _ffi_cea_set_omit_species(p, _char_ptr_array.data(), _char_length_array_ptr);
  }

  void _ffi_cea_set_only_species_C_impl(const _FFI_CEA_Problem_Ptr p, const char** species, size_t num_species)
  {
    std::vector<size_t> _char_length_array(num_species);
    std::vector<const char*> _char_ptr_array(num_species);
    for (size_t i = 0; i < num_species; ++i) {
      _char_length_array[i] = strlen(species[i]);
      _char_ptr_array[i] = species[i];
    }
    _FFI_SizeT_Array _char_length_array_ptr{_char_length_array.data(), _char_length_array.size()};

    _ffi_cea_set_only_species(p, _char_ptr_array.data(), _char_length_array_ptr);
  }

  void _ffi_cea_set_legacy_mode_C_impl(const _FFI_CEA_Problem_Ptr p, int legacy_mode)
  {
    const bool _legacy_mode = (legacy_mode != 0);
    _ffi_cea_set_legacy_mode(p, _legacy_mode);
  }

  void _ffi_cea_run_C_impl(const _FFI_CEA_Problem_Ptr p, const char* out_filename, const char* plt_filename)
  {
    const char* _out_filename = strlen(out_filename) > 0 ? out_filename : nullptr;
    const char* _plt_filename = strlen(plt_filename) > 0 ? plt_filename : nullptr;
    _ffi_cea_run(p, _out_filename, _plt_filename);
  }

  double _ffi_cea_get_pressure_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt)
  {
    return _ffi_cea_get_pressure(p, iOF, ipt);
  }

  double _ffi_cea_get_temperature_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt)
  {
    return _ffi_cea_get_temperature(p, iOF, ipt);
  }

  double _ffi_cea_get_chamber_temperature_C_impl(const _FFI_CEA_Problem_Ptr p)
  {
    return _ffi_cea_get_chamber_temperature(p);
  }

  double _ffi_cea_get_molecular_weight_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt)
  {
    return _ffi_cea_get_molecular_weight(p, iOF, ipt) * 1e-3; // [g/mol] -> [kg/mol]
  }

  double _ffi_cea_get_specific_heat_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt)
  {
    return _ffi_cea_get_specific_heat(p, iOF, ipt) * 1e3; // [kJ/(kg·K)] -> [J/(kg·K)]
  }

  double _ffi_cea_get_specific_heat_ratio_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt)
  {
    return _ffi_cea_get_specific_heat_ratio(p, iOF, ipt);
  }

  double _ffi_cea_get_characteristic_velocity_C_impl(const _FFI_CEA_Problem_Ptr p)
  {
    return _ffi_cea_get_characteristic_velocity(p);
  }

  double _ffi_cea_get_specific_impulse_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt, int vacuum)
  {
    const bool _vacuum = (vacuum != 0);
    return _ffi_cea_get_specific_impulse(p, iOF, ipt, _vacuum);
  }

  void _ffi_cea_calc_frozen_exhaust_C_impl(const _FFI_CEA_Problem_Ptr p, double T, double* cp, double* gamma, double* mu, double* k, double* Pr)
  {
    _ffi_cea_calc_frozen_exhaust(p, T, cp, gamma, mu, k, Pr);
    *cp *= 1e3; // [kJ/(kg·K)] -> [J/(kg·K)]
    *mu *= 1e-6; // [µPa·s] -> [Pa·s]
  }

  void _ffi_cea_get_thermo_reference_properties_C_impl(const _FFI_CEA_Problem_Ptr p, const char* name, double* M, double* T_ref, double* h0_ref)
  {
    _ffi_cea_get_thermo_reference_properties(p, name, M, T_ref, h0_ref);
    *M *= 1e-3; // [g/mol] -> [kg/mol]
  }

  int _ffi_cea_check_thermo_species_C_impl(const _FFI_CEA_Problem_Ptr p, const char** species, size_t num_species)
  {
    const char* const* _char_ptr_array = nullptr;
    _FFI_SizeT_Array _char_length_array{};
    _ffi_cea_get_thermo_species(p, &_char_ptr_array, &_char_length_array);

    const std::vector<std::string_view> modelica_species(species, species + num_species);
    const std::vector<std::string_view> cea_species(_char_ptr_array, _char_ptr_array + _char_length_array.size);

    int status = 0;

    for (std::size_t i = 0; i < std::min(num_species, _char_length_array.size); ++i) {
      if (modelica_species[i] != cea_species[i]) {
        status = i + 1;
        std::cerr << "[ERROR] specie at index " << i + 1 << " does not match"
                  << " (Modelica: " << modelica_species[i]
                  << ", CEA: " << cea_species[i]
                  << ")." << std::endl;
        break;
      }
    }

    if (status != 0) {
      std::cerr << "[DEBUG]   Modelica species = {";
      for (std::size_t i = 0; i < num_species; ++i) {
        std::cerr << '"' << modelica_species[i] << '"';
        if (i + 1 < num_species) {
          std::cerr << ", ";
        }
      }
      std::cerr << "}" << std::endl;

      std::cerr << "[DEBUG]   CEA species      = {";
      for (std::size_t i = 0; i < _char_length_array.size; ++i) {
        std::cerr << '"' << cea_species[i] << '"';
        if (i + 1 < _char_length_array.size) {
          std::cerr << ", ";
        }
      }
      std::cerr << "}" << std::endl;
    }

    _ffi_cea_deallocate_string_array(&_char_ptr_array, &_char_length_array);

    return status;
  }

  void _ffi_cea_get_mass_fractions_C_impl(const _FFI_CEA_Problem_Ptr p, int iOF, int ipt, const double* X, size_t num_species)
  {
    _FFI_Double_Array _X{X, num_species};
    _ffi_cea_get_mass_fractions(p, iOF, ipt, _X);
  }

  void _ffi_cea_calc_frozen_properties_C_impl(const _FFI_CEA_Problem_Ptr p, double T, const double* X, size_t num_species, double* cp, double* gamma, double* mu, double* k, double* Pr)
  {
    _FFI_Double_Array _X{X, num_species};
    _ffi_cea_calc_frozen_properties(p, T, _X, cp, gamma, mu, k, Pr);
    *cp *= 1e3; // [kJ/(kg·K)] -> [J/(kg·K)]
    *mu *= 1e-6; // [µPa·s] -> [Pa·s]
  }

  void _ffi_cea_write_debug_output_C_impl(const _FFI_CEA_Problem_Ptr p, const char* filename)
  {
    _ffi_cea_write_debug_output(p, filename);
  }

  int _ffi_cea_sizeof_C_impl(const _FFI_CEA_Problem_Ptr p)
  {
    size_t n = _ffi_cea_sizeof(p);

    if (n > static_cast<size_t>(std::numeric_limits<int>::max())) {
      return -1;
    }

    return static_cast<int>(n);
  }

  double _ffi_cea_quiet_NaN_C_impl()
  {
    return std::numeric_limits<double>::quiet_NaN();
  }


  void _ffi_cea_registry_initialize_C_impl(int size)
  {
    _ffi_cea_problem_registry.clear();
    for (size_t i = 0; i < size; ++i) {
      _ffi_cea_problem_registry.emplace_back(_ffi_cea_new_problem(), [](void* p){ _ffi_cea_del_problem(p); });
    }
  }

  int _ffi_cea_registry_exists_C_impl(int id)
  {
    return (0 <= id && id < _ffi_cea_problem_registry.size()) ? 1 : 0;
  }

  void _ffi_cea_registry_set_problem_C_impl(int id, const char* mode, const char* name, int mole_ratios, int equilibrium, int ions,
                                            int frozen, int frozen_at_throat, int incident, int reflected)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_problem_C_impl(p, mode, name, mole_ratios, equilibrium, ions, frozen, frozen_at_throat, incident, reflected);
  }

  void _ffi_cea_registry_set_output_options_C_impl(int id, int SI, const int* debug_points, size_t num_debug_points,
                                                   int mass_fractions, int _short, double trace_tol, int transport,
                                                   const char** plot, size_t num_plot)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_output_options_C_impl(p, SI, debug_points, num_debug_points, mass_fractions, _short, trace_tol, transport, plot, num_plot);
  }

  void _ffi_cea_registry_set_chamber_pressures_C_impl(int id, const double* pressures, size_t num_pressures, const char* unit)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_chamber_pressures_C_impl(p, pressures, num_pressures, unit);
  }

  void _ffi_cea_registry_set_chamber_temperatures_C_impl(int id, const double* temperatures, size_t num_temperatures, const char* unit)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_chamber_temperatures_C_impl(p, temperatures, num_temperatures, unit);
  }

  void _ffi_cea_registry_set_chamber_densities_C_impl(int id, const double* densities, size_t num_densities, const char* unit)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_chamber_densities_C_impl(p, densities, num_densities, unit);
  }

  void _ffi_cea_registry_set_chamber_internal_energy_C_impl(int id, double uByR)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_chamber_internal_energy_C_impl(p, uByR);
  }

  void _ffi_cea_registry_set_mixture_ratios_C_impl(int id, const double* ratios, size_t num_ratios, const char* type)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_mixture_ratios_C_impl(p, ratios, num_ratios, type);
  }

  void _ffi_cea_registry_set_pressure_ratios_C_impl(int id, const double* ratios, size_t num_ratios)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_pressure_ratios_C_impl(p, ratios, num_ratios);
  }

  void _ffi_cea_registry_set_subsonic_area_ratios_C_impl(int id, const double* ratios, size_t num_ratios)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_subsonic_area_ratios_C_impl(p, ratios, num_ratios);
  }

  void _ffi_cea_registry_set_supersonic_area_ratios_C_impl(int id, const double* ratios, size_t num_ratios)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_supersonic_area_ratios_C_impl(p, ratios, num_ratios);
  }

  void _ffi_cea_registry_set_finite_area_combustor_C_impl(int id, double contraction_ratio, double mass_flow_ratio)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_finite_area_combustor_C_impl(p, contraction_ratio, mass_flow_ratio);
  }

  void _ffi_cea_registry_set_initial_velocities_C_impl(int id, const double* velocities, size_t num_velocities, int is_mach)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_initial_velocities_C_impl(p, velocities, num_velocities, is_mach);
  }

  void _ffi_cea_registry_add_reactant_C_impl(int id, const char* type, const char* name, const char* formula, double ratio,
                                             double T, double rho, double h, double u, const char* T_unit, const char* rho_unit, const char* h_unit, const char* u_unit)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_add_reactant_C_impl(p, type, name, formula, ratio, T, rho, h, u, T_unit, rho_unit, h_unit, u_unit);
  }

  void _ffi_cea_registry_set_reactant_C_impl(int id, int index, double ratio,
                                             double T, double rho, double h, double u, const char* T_unit, const char* rho_unit, const char* h_unit, const char* u_unit)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_reactant_C_impl(p, index, ratio, T, rho, h, u, T_unit, rho_unit, h_unit, u_unit);
  }

  void _ffi_cea_registry_set_insert_species_C_impl(int id, const char** species, size_t num_species)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_insert_species_C_impl(p, species, num_species);
  }

  void _ffi_cea_registry_set_omit_species_C_impl(int id, const char** species, size_t num_species)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_omit_species_C_impl(p, species, num_species);
  }

  void _ffi_cea_registry_set_only_species_C_impl(int id, const char** species, size_t num_species)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_only_species_C_impl(p, species, num_species);
  }

  void _ffi_cea_registry_set_legacy_mode_C_impl(int id, int legacy_mode)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_set_legacy_mode_C_impl(p, legacy_mode);
  }

  void _ffi_cea_registry_run_C_impl(int id, const char* out_filename, const char* plt_filename)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_run_C_impl(p, out_filename, plt_filename);
  }

  double _ffi_cea_registry_get_pressure_C_impl(int id, int iOF, int ipt)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_pressure(p, iOF, ipt);
  }

  double _ffi_cea_registry_get_temperature_C_impl(int id, int iOF, int ipt)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_temperature(p, iOF, ipt);
  }

  double _ffi_cea_registry_get_chamber_temperature_C_impl(int id)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_chamber_temperature(p);
  }

  double _ffi_cea_registry_get_molecular_weight_C_impl(int id, int iOF, int ipt)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_molecular_weight_C_impl(p, iOF, ipt);
  }

  double _ffi_cea_registry_get_specific_heat_C_impl(int id, int iOF, int ipt)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_specific_heat_C_impl(p, iOF, ipt);
  }

  double _ffi_cea_registry_get_specific_heat_ratio_C_impl(int id, int iOF, int ipt)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_specific_heat_ratio(p, iOF, ipt);
  }

  double _ffi_cea_registry_get_characteristic_velocity_C_impl(int id)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_characteristic_velocity(p);
  }

  double _ffi_cea_registry_get_specific_impulse_C_impl(int id, int iOF, int ipt, int vacuum)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_get_specific_impulse_C_impl(p, iOF, ipt, vacuum);
  }

  void _ffi_cea_registry_calc_frozen_exhaust_C_impl(int id, double T, double* cp, double* gamma, double* mu, double* k, double* Pr)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_calc_frozen_exhaust_C_impl(p, T, cp, gamma, mu, k, Pr);
  }

  void _ffi_cea_registry_get_thermo_reference_properties_C_impl(int id, const char* name, double* M, double* T_ref, double* h0_ref)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_get_thermo_reference_properties_C_impl(p, name, M, T_ref, h0_ref);
  }

  int _ffi_cea_registry_check_thermo_species_C_impl(int id, const char** species, size_t num_species)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    return _ffi_cea_check_thermo_species_C_impl(p, species, num_species);
  }

  void _ffi_cea_registry_get_mass_fractions_C_impl(int id, int iOF, int ipt, double* X, size_t num_species)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_get_mass_fractions_C_impl(p, iOF, ipt, X, num_species);
  }

  void _ffi_cea_registry_calc_frozen_properties_C_impl(int id, double T, const double* X, size_t num_species, double* cp, double* gamma, double* mu, double* k, double* Pr)
  {
    const _FFI_CEA_Problem_Ptr p = _ffi_cea_problem_registry[id].get();
    _ffi_cea_calc_frozen_properties_C_impl(p, T, X, num_species, cp, gamma, mu, k, Pr);
  }

}

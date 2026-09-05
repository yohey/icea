#pragma once

typedef void* _FFI_CEA_Problem_Ptr;

#ifdef __cplusplus
extern "C" {
#endif

  _FFI_CEA_Problem_Ptr _ffi_cea_new_problem_C_impl();
  void _ffi_cea_del_problem_C_impl(const _FFI_CEA_Problem_Ptr);
  _FFI_CEA_Problem_Ptr _ffi_cea_replica_C_impl(const _FFI_CEA_Problem_Ptr);

  void _ffi_cea_set_problem_C_impl(const _FFI_CEA_Problem_Ptr, const char*, const char*, int, int, int, int, int, int, int);

  void _ffi_cea_set_output_options_C_impl(const _FFI_CEA_Problem_Ptr, int, const int*, size_t, int, int, double, int, const char**, size_t);

  void _ffi_cea_set_chamber_pressures_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t, const char*);
  void _ffi_cea_set_chamber_temperatures_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t, const char*);
  void _ffi_cea_set_chamber_densities_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t, const char*);
  void _ffi_cea_set_chamber_internal_energy_C_impl(const _FFI_CEA_Problem_Ptr, double);

  void _ffi_cea_set_mixture_ratios_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t, const char*);
  void _ffi_cea_set_pressure_ratios_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t);
  void _ffi_cea_set_subsonic_area_ratios_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t);
  void _ffi_cea_set_supersonic_area_ratios_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t);

  void _ffi_cea_set_finite_area_combustor_C_impl(const _FFI_CEA_Problem_Ptr, double, double);

  void _ffi_cea_set_initial_velocities_C_impl(const _FFI_CEA_Problem_Ptr, const double*, size_t, int);

  void _ffi_cea_add_reactant_C_impl(const _FFI_CEA_Problem_Ptr, const char*, const char*, const char*, double,
                                    double, double, double, double, const char*, const char*, const char*, const char*);

  void _ffi_cea_set_reactant_C_impl(const _FFI_CEA_Problem_Ptr, int, double, double, double, double, double,
                                    const char*, const char*, const char*, const char*);

  void _ffi_cea_set_insert_species_C_impl(const _FFI_CEA_Problem_Ptr, const char**, size_t);
  void _ffi_cea_set_omit_species_C_impl(const _FFI_CEA_Problem_Ptr, const char**, size_t);
  void _ffi_cea_set_only_species_C_impl(const _FFI_CEA_Problem_Ptr, const char**, size_t);

  void _ffi_cea_set_legacy_mode_C_impl(const _FFI_CEA_Problem_Ptr, int);
  void _ffi_cea_run_C_impl(const _FFI_CEA_Problem_Ptr, const char*, const char*);

  double _ffi_cea_get_pressure_C_impl(const _FFI_CEA_Problem_Ptr, int, int);
  double _ffi_cea_get_temperature_C_impl(const _FFI_CEA_Problem_Ptr, int, int);
  double _ffi_cea_get_chamber_temperature_C_impl(const _FFI_CEA_Problem_Ptr);
  double _ffi_cea_get_molecular_weight_C_impl(const _FFI_CEA_Problem_Ptr, int, int);
  double _ffi_cea_get_specific_heat_C_impl(const _FFI_CEA_Problem_Ptr, int, int);
  double _ffi_cea_get_specific_heat_ratio_C_impl(const _FFI_CEA_Problem_Ptr, int, int);
  double _ffi_cea_get_characteristic_velocity_C_impl(const _FFI_CEA_Problem_Ptr);
  double _ffi_cea_get_specific_impulse_C_impl(const _FFI_CEA_Problem_Ptr, int, int, int);

  void _ffi_cea_calc_frozen_exhaust_C_impl(const _FFI_CEA_Problem_Ptr, double, double*, double*, double*, double*, double*);
  void _ffi_cea_get_thermo_reference_properties_C_impl(const _FFI_CEA_Problem_Ptr, const char*, double*, double*, double*);

  int _ffi_cea_check_thermo_species_C_impl(const _FFI_CEA_Problem_Ptr, const char**, size_t);
  void _ffi_cea_get_mass_fractions_C_impl(const _FFI_CEA_Problem_Ptr, int, int, const double*, size_t);
  void _ffi_cea_calc_frozen_properties_C_impl(const _FFI_CEA_Problem_Ptr, double, const double*, size_t, double*, double*, double*, double*, double*);

  void _ffi_cea_write_debug_output_C_impl(const _FFI_CEA_Problem_Ptr, const char*);

  int _ffi_cea_sizeof_C_impl(const _FFI_CEA_Problem_Ptr);

  double _ffi_cea_quiet_NaN_C_impl();

  void _ffi_cea_registry_initialize_C_impl(int);
  int _ffi_cea_registry_exists_C_impl(int);

  void _ffi_cea_registry_set_problem_C_impl(int, const char*, const char*, int, int, int, int, int, int, int);
  void _ffi_cea_registry_set_output_options_C_impl(int, int, const int*, size_t, int, int, double, int, const char**, size_t);
  void _ffi_cea_registry_set_chamber_pressures_C_impl(int, const double*, size_t, const char*);
  void _ffi_cea_registry_set_chamber_temperatures_C_impl(int, const double*, size_t, const char*);
  void _ffi_cea_registry_set_chamber_densities_C_impl(int, const double*, size_t, const char*);
  void _ffi_cea_registry_set_chamber_internal_energy_C_impl(int, double);

  void _ffi_cea_registry_set_mixture_ratios_C_impl(int, const double*, size_t, const char*);
  void _ffi_cea_registry_set_pressure_ratios_C_impl(int, const double*, size_t);
  void _ffi_cea_registry_set_subsonic_area_ratios_C_impl(int, const double*, size_t);
  void _ffi_cea_registry_set_supersonic_area_ratios_C_impl(int, const double*, size_t);

  void _ffi_cea_registry_set_finite_area_combustor_C_impl(int, double, double);

  void _ffi_cea_registry_set_initial_velocities_C_impl(int, const double*, size_t, int);

  void _ffi_cea_registry_add_reactant_C_impl(int, const char*, const char*, const char*, double,
                                             double, double, double, double, const char*, const char*, const char*, const char*);

  void _ffi_cea_registry_set_reactant_C_impl(int, int, double, double, double, double, double,
                                             const char*, const char*, const char*, const char*);

  void _ffi_cea_registry_set_insert_species_C_impl(int, const char**, size_t);
  void _ffi_cea_registry_set_omit_species_C_impl(int, const char**, size_t);
  void _ffi_cea_registry_set_only_species_C_impl(int, const char**, size_t);

  void _ffi_cea_registry_set_legacy_mode_C_impl(int, int);
  void _ffi_cea_registry_run_C_impl(int, const char*, const char*);

  double _ffi_cea_registry_get_pressure_C_impl(int, int, int);
  double _ffi_cea_registry_get_temperature_C_impl(int, int, int);
  double _ffi_cea_registry_get_chamber_temperature_C_impl(int);
  double _ffi_cea_registry_get_molecular_weight_C_impl(int, int, int);
  double _ffi_cea_registry_get_specific_heat_C_impl(int, int, int);
  double _ffi_cea_registry_get_specific_heat_ratio_C_impl(int, int, int);
  double _ffi_cea_registry_get_characteristic_velocity_C_impl(int);
  double _ffi_cea_registry_get_specific_impulse_C_impl(int, int, int, int);

  void _ffi_cea_registry_calc_frozen_exhaust_C_impl(int, double, double*, double*, double*, double*, double*);
  void _ffi_cea_registry_get_thermo_reference_properties_C_impl(int, const char*, double*, double*, double*);

  int _ffi_cea_registry_check_thermo_species_C_impl(int, const char**, size_t);
  void _ffi_cea_registry_get_mass_fractions_C_impl(int, int, int, double*, size_t);
  void _ffi_cea_registry_calc_frozen_properties_C_impl(int, double, const double*, size_t, double*, double*, double*, double*, double*);

#ifdef __cplusplus
}
#endif

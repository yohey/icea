within CEA.Examples;
model Example12
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "rocket", name = "Example 12", equilibrium = true, frozen = true, frozen_at_throat = true);

  ffi_cea_set_output_options(prob, SI = true, mass_fractions = true, plot = {"aeat", "t", "p", "ivac", "isp", "mach", "cf"});

  ffi_cea_add_reactant(prob, "fuel", "CH6N2(L)", rho =  874);
  ffi_cea_add_reactant(prob, "oxyd", "N2O4(L)",  rho = 1431);

  ffi_cea_set_chamber_pressures(prob, {1000}, unit = "legacy-psi");
  ffi_cea_set_mixture_ratios(prob, {2.5});
  ffi_cea_set_pressure_ratios(prob, {68.0457});
  ffi_cea_set_supersonic_area_ratios(prob, {5, 10, 25, 50, 75, 100, 150, 200});

  ffi_cea_set_only_species(prob, {"CO", "CO2", "H",   "HNO", "HNO2",   "HO2", "H2", "H2O", "H2O2",
                                  "N",  "NO",  "NO2", "N2",  "N2O",    "O",   "OH", "O2",  "HCO",
                                  "NH", "CH4", "NH2", "NH3", "H2O(L)", "C(gr)"});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, out_filename = "example-12.out", plt_filename = "example-12.plt");
end Example12;

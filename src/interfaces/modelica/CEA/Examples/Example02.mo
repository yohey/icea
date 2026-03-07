within CEA.Examples;
model Example02
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "tv", name = "Example 2");

  ffi_cea_set_output_options(prob, SI = false, transport = true);

  ffi_cea_add_reactant(prob, "fuel", "H2",  ratio = 100);
  ffi_cea_add_reactant(prob, "oxyd", "Air", ratio = 100);

  ffi_cea_set_chamber_temperatures(prob, {3000});
  ffi_cea_set_chamber_densities(prob, {9.1864e-5, 8.0877e-6, 6.6054e-7}, unit = "g/cc");
  ffi_cea_set_mixture_ratios(prob, {1.0}, _type = "eq.ratio");

  ffi_cea_set_only_species(prob, {"Ar",   "C",    "CO",   "CO2",  "H",    "H2",   "H2O",  "HNO",  "HO2",  "HNO2", "HNO3",
                                  "N",    "NH",   "NO",   "N2",   "N2O3", "O",    "O2",   "OH",   "O3"});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-02.out");
end Example02;

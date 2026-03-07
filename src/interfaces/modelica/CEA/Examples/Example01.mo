within CEA.Examples;
model Example01
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "tp", name = "Example 1", mole_ratios = true);

  ffi_cea_set_output_options(prob, SI = false);

  ffi_cea_add_reactant(prob, "fuel", "H2",  ratio = 1.0);
  ffi_cea_add_reactant(prob, "oxyd", "Air", ratio = 1.0);

  ffi_cea_set_chamber_pressures(prob, {1.0, 0.1, 0.01}, unit = "atm");
  ffi_cea_set_chamber_temperatures(prob, {3000, 2000});
  ffi_cea_set_mixture_ratios(prob, {1.0, 1.5}, _type = "eq.ratio");

  ffi_cea_set_only_species(prob, {"Ar",   "C",    "CO",   "CO2",  "H",    "H2",   "H2O",  "HNO",  "HO2",  "HNO2", "HNO3",
                                  "N",    "NH",   "NO",   "N2",   "N2O3", "O",    "O2",   "OH",   "O3"});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-01.out");
end Example01;

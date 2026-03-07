within CEA.Examples;
model Example06
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "deton", name = "Example 6");

  ffi_cea_set_output_options(prob, SI = false, transport = true);

  ffi_cea_add_reactant(prob, "oxyd", "O2", ratio = 100, T = 298.15);
  ffi_cea_add_reactant(prob, "fuel", "H2", ratio = 100, T = 298.15);

  ffi_cea_set_chamber_temperatures(prob, {298.15, 500});
  ffi_cea_set_chamber_pressures(prob, {1, 20}, unit = "bar");
  ffi_cea_set_mixture_ratios(prob, {1.0}, _type = "eq.ratio");

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-06.out");
end Example06;

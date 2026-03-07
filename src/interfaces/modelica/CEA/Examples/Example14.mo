within CEA.Examples;
model Example14
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "tp", name = "Example 14", mole_ratios = true);

  ffi_cea_set_output_options(prob, SI = true, debug_points = {5});

  ffi_cea_add_reactant(prob, "name", "H2(L)", "H 2", ratio = 100, rho =  874);
  ffi_cea_add_reactant(prob, "name", "O2(L)", "O 2", ratio =  60, rho = 1431);

  ffi_cea_set_chamber_pressures(prob, {0.05}, unit = "atm");
  ffi_cea_set_chamber_temperatures(prob, {1000, 500, 350, 305, 304.3, 304.2, 304, 300});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-14.out");
end Example14;

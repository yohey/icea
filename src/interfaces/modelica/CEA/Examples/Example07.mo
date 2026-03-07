within CEA.Examples;
model Example07
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "shock", name = "Example 7", mole_ratios = true, equilibrium = true, frozen = true, incident = true);

  ffi_cea_add_reactant(prob, "name", "H2", ratio = 0.05, T = 300);
  ffi_cea_add_reactant(prob, "name", "O2", ratio = 0.05, T = 300);
  ffi_cea_add_reactant(prob, "name", "Ar", ratio = 0.90, T = 300);

  ffi_cea_set_chamber_pressures(prob, {10, 20}, unit = "mmHg");

  ffi_cea_set_initial_velocities(prob, {1000, 1100, 1200, 1250, 1300, 1350, 1400});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-07.out");
end Example07;

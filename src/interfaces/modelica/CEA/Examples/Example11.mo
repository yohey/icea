within CEA.Examples;
model Example11
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "rocket", name = "Example 11", equilibrium = true, mole_ratios = true, ions = true);

  ffi_cea_set_output_options(prob, SI = true, transport = true);

  ffi_cea_add_reactant(prob, "fuel", "Li(cr)", ratio = 1.0000, T = 298.15);
  ffi_cea_add_reactant(prob, "oxyd", "F2(L)",  ratio = 0.5556, T =  85.02);

  ffi_cea_set_chamber_pressures(prob, {1000}, unit = "legacy-psi");
  ffi_cea_set_pressure_ratios(prob, {68.0457});
  ffi_cea_set_subsonic_area_ratios(prob, {10});
  ffi_cea_set_supersonic_area_ratios(prob, {10, 20, 100});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-11.out");
end Example11;

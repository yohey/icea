within CEA.Examples;
model Example13
  extends Modelica.Icons.Example;
  import CEA.Interfaces.*;

  CEA_Problem prob = CEA_Problem();

initial algorithm
  ffi_cea_set_problem(prob, mode = "rocket", name = "Example 13", equilibrium = true);

  ffi_cea_set_output_options(prob, SI = false, trace_tol = 1e-10);

  ffi_cea_add_reactant(prob, "fuel", "N2H4(L)", ratio = 0.8, T = 298.15, rho =  874);
  ffi_cea_add_reactant(prob, "fuel", "Be(a)",   ratio = 0.2, T = 298.15, rho = 1431);
  ffi_cea_add_reactant(prob, "oxyd", "H2O2(L)", ratio = 1.0, T = 298.15);

  ffi_cea_set_chamber_pressures(prob, {3000}, unit = "legacy-psi");
  ffi_cea_set_mixture_ratios(prob, {67}, _type = "%fuel");
  ffi_cea_set_pressure_ratios(prob, {3, 10, 30, 300});

  ffi_cea_set_insert_species(prob, {"BeO(L)"});

  ffi_cea_set_legacy_mode(prob, true);

  ffi_cea_run(prob, "example-13.out");
end Example13;

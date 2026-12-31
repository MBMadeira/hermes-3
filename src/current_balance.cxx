#include "../include/current_balance.hxx"

#include "../include/component.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/field3d.hxx>
#include <bout/fv_ops.hxx>
#include <bout/globals.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/output_bout_types.hxx>
#include <bout/solver.hxx>
#include <bout/sys/range.hxx>

#include <cmath>
#include <string>

using bout::globals::mesh;

CurrentBalance::CurrentBalance(std::string name, Options& alloptions, Solver* solver)
    : NamedComponent(name, {
                               readWrite("fields:phi"),
                               readOnly("species:e:density", Regions::Interior),
                               readOnly("species:e:temperature", Regions::Interior),
                               readOnly("species:e:AA"),
                               readIfSet("species:{ions}:density", Regions::Interior),
                               readIfSet("species:{ions}:velocity", Regions::Interior),
                               readIfSet("species:{ions}:charge"),
                               readIfSet("species:{ions}:AA"),
                               readWrite("species:e:velocity"),
                               readWrite("species:e:momentum"),
                               readWrite("species:e:energy_source"),
                           }) {
  auto& options = alloptions[name];
  const Options& units = alloptions["units"];
  const BoutReal Nnorm = units["inv_meters_cubed"];
  const BoutReal Tnorm = units["eV"];
  const BoutReal rho_s0 = units["meters"];
  const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();
  const BoutReal Cs0 = rho_s0 * Omega_ci;

  if (mesh->LocalNz != 1) {
    throw BoutException("current_balance is only implemented for 2D (nz = 1)");
  }

  // Conductivity [S/m] -> normalised. j is in units of e Nnorm Cs0, and the
  // electric field in Tnorm / rho_s0 [V/m]
  const BoutReal sigma_norm = (SI::qe * Nnorm * Cs0) / (Tnorm / rho_s0);

  capacitance = options["capacitance"]
                    .doc("Capacitance per volume [F/m^3] in the relaxation of phi. Does "
                         "not affect the steady state")
                    .withDefault<BoutReal>(1e-3)
                * Tnorm / (SI::qe * Nnorm);
  if (!(capacitance > 0.0)) {
    throw BoutException("current_balance: capacitance must be > 0");
  }
  sigma_perp = options["sigma_perp"]
                   .doc("Anomalous perpendicular conductivity [S/m]")
                   .withDefault(Field3D(1e-5))
               / sigma_norm;

  viscosity = options["viscosity"]
                  .doc("Ion viscosity in the perpendicular current [m^2/s]")
                  .withDefault(Field3D(0.0))
              / (SQ(rho_s0) * Omega_ci);
  viscous = max(viscosity, true) > 0.0;

  const BoutReal coulomb_log = options["coulomb_log"]
                                   .doc("Coulomb logarithm in the parallel conductivity")
                                   .withDefault<BoutReal>(14.0);
  // Spitzer: sigma_par = 1.96 n e^2 tau_e / m_e, tau_e = 3.44e11 T^1.5 / (n log)
  // with T in eV, n in m^-3 (singly charged ions)
  sigma_factor = 1.96 * SQ(SI::qe) * 3.44e11 * std::pow(Tnorm, 1.5)
                 / (coulomb_log * SI::Me) / sigma_norm;

  thermal_coef = options["thermal_force"]
                         .doc("Include the thermal force in Ohm's law?")
                         .withDefault<bool>(true)
                     ? 0.71
                     : 0.0;
  current_limit = options["current_limit"]
                      .doc("Limit the parallel current to this fraction of "
                           "e n sqrt(Te / m_e). 0: no limit")
                      .withDefault<BoutReal>(0.0);
  outer_equipotential =
      options["outer_equipotential"]
          .doc("Outer radial boundary: 1 where it is an equipotential, at a value for "
               "which no net current flows through it; 0 where phi has zero gradient")
          .withDefault(Field3D(0.0));
  const auto ending_name =
      options["ending_lines"]
          .doc("Grid variable with the part of the field lines in a cell that end on both "
               "sides before the next cell, e.g. shadow_part. They carry no current from "
               "cell to cell. Default: none")
          .withDefault<std::string>("");
  Field2D ending = 0.0;
  if (!ending_name.empty()) {
    if (mesh->get(ending, ending_name) != 0) {
      throw BoutException("current_balance: '{}' is not in the grid", ending_name);
    }
    mesh->communicate(ending);
  }
  connected = 1.0 - ending;
  diagnose = options["diagnose"].doc("Save the current?").withDefault<bool>(false);

  solver->add(phi, "phi");
}

void CurrentBalance::setTargetGuards() {
  for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
    for (int jy = 0; jy < mesh->ystart; jy++) {
      phi(r.ind, jy, 0) = phi(r.ind, mesh->ystart, 0);
    }
  }
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jy = mesh->yend + 1; jy < mesh->LocalNy; jy++) {
      phi(r.ind, jy, 0) = phi(r.ind, mesh->yend, 0);
    }
  }
}

void CurrentBalance::transform_impl(GuardedOptions& state) {
  mesh->communicate(phi);
  setTargetGuards();
  // Zero gradient, so no current, through the radial boundaries by default
  for (int jy = 0; jy < mesh->LocalNy; jy++) {
    if (mesh->firstX()) {
      for (int jx = 0; jx < mesh->xstart; jx++) {
        phi(jx, jy, 0) = phi(mesh->xstart, jy, 0);
      }
    }
    if (mesh->lastX()) {
      for (int jx = mesh->xend + 1; jx < mesh->LocalNx; jx++) {
        phi(jx, jy, 0) = phi(mesh->xend, jy, 0);
      }
    }
  }
  if (mesh->lastX()) {
    // Part of the outer boundary can be an equipotential, e.g. the last closed flux
    // surface next to an island. Its potential is the average of phi in the last cells,
    // weighted with the conductance, so that the net current is zero
    const int x = mesh->xend;
    const auto* metric = mesh->getCoordinates();
    BoutReal local[2] = {0.0, 0.0};
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      const BoutReal weight = outer_equipotential(x, y, 0) * sigma_perp(x, y, 0)
                              * metric->J()(x, y, 0) * metric->g11()(x, y, 0)
                              * metric->dy()(x, y, 0) / metric->dx()(x, y, 0);
      local[0] += weight * phi(x, y, 0);
      local[1] += weight;
    }
    BoutReal total[2];
    MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, mesh->getYcomm(x));
    if (total[1] > 0.0) {
      const BoutReal phi_edge = total[0] / total[1];
      for (int y = 0; y < mesh->LocalNy; y++) {
        for (int jx = x + 1; jx < mesh->LocalNx; jx++) {
          phi(jx, y, 0) += 2.0 * outer_equipotential(x, y, 0) * (phi_edge - phi(x, y, 0));
        }
      }
    }
  }
  set(state["fields"]["phi"], phi);

  GuardedOptions allspecies = state["species"];
  GuardedOptions electrons = allspecies["e"];
  const Field3D Ne = GET_NOBOUNDARY(Field3D, electrons["density"]);
  const Field3D Te = GET_NOBOUNDARY(Field3D, electrons["temperature"]);
  const BoutReal Me = get<BoutReal>(electrons["AA"]);

  const auto* coord = mesh->getCoordinates();
  const auto& g_22 = coord->g_22();
  const auto& dy = coord->dy();

  // Part of the field lines that go from a cell to the next one
  auto joined = [&](int x, int y) {
    return std::max(connected(x, y, 0), connected(x, y + 1, 0));
  };
  // Ohm's law at cell faces between cells y and y + 1
  auto current = [&](int x, int y) {
    const BoutReal dl = 0.5 * (dy(x, y, 0) + dy(x, y + 1, 0)) * 0.5
                        * (sqrt(g_22(x, y, 0)) + sqrt(g_22(x, y + 1, 0)));
    const BoutReal n0 = floor(Ne(x, y, 0), 1e-5);
    const BoutReal n1 = floor(Ne(x, y + 1, 0), 1e-5);
    const BoutReal t0 = floor(Te(x, y, 0), 1e-5);
    const BoutReal t1 = floor(Te(x, y + 1, 0), 1e-5);
    const BoutReal t = 0.5 * (t0 + t1);
    // Grad(pe) / ne = Grad(Te) + Te Grad(log ne): exact for a Boltzmann response
    const BoutReal drive = (1. + thermal_coef) * (t1 - t0) + t * log(n1 / n0)
                           - (phi(x, y + 1, 0) - phi(x, y, 0));
    const BoutReal spitzer = sigma_factor * t * sqrt(t) * drive / dl;
    if (current_limit > 0.0) {
      const BoutReal jmax = current_limit * 0.5 * (n0 + n1) * sqrt(t / Me);
      return joined(x, y) * spitzer / sqrt(1. + SQ(spitzer / jmax));
    }
    return joined(x, y) * spitzer;
  };

  j_ylow = zeroFrom(phi);
  j_yhigh = zeroFrom(phi);
  Field3D jpar = zeroFrom(phi);
  Field3D heating = zeroFrom(phi);
  for (int x = mesh->xstart; x <= mesh->xend; x++) {
    const bool open = !mesh->periodicY(x);
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      const bool lower_target = open and mesh->firstY(x) and (y == mesh->ystart);
      const bool upper_target = open and mesh->lastY(x) and (y == mesh->yend);
      if (!lower_target) {
        j_ylow(x, y, 0) = current(x, y - 1);
      }
      if (!upper_target) {
        j_yhigh(x, y, 0) = current(x, y);
      }
      // Cell centre. Next to a target, use the value at the interior face:
      // the target current is set by the sheath in finally()
      jpar(x, y, 0) = lower_target   ? j_yhigh(x, y, 0)
                      : upper_target ? j_ylow(x, y, 0)
                                     : 0.5 * (j_ylow(x, y, 0) + j_yhigh(x, y, 0));
      const BoutReal t = floor(Te(x, y, 0), 1e-5);
      // In the lines that carry the current
      const BoutReal j =
          jpar(x, y, 0) / std::max(0.5 * (joined(x, y - 1) + joined(x, y)), 1e-3);
      heating(x, y, 0) = jpar(x, y, 0) * j / (sigma_factor * t * sqrt(t));
      if (current_limit > 0.0) {
        // Friction force that goes with the limited current: j = s / sqrt(1 + (s/jm)^2)
        const BoutReal ratio = j / (current_limit * floor(Ne(x, y, 0), 1e-5) * sqrt(t / Me));
        heating(x, y, 0) /= sqrt(std::max(1. - SQ(ratio), 0.01));
      }
    }
  }

  // Electron velocity from the current
  Field3D flow = -jpar;
  for (auto& kv : allspecies.getChildren()) {
    if (identifySpeciesType(kv.first) != SpeciesType::ion) {
      continue;
    }
    GuardedOptions species = allspecies[kv.first];
    if (!(species.isSet("density") and species.isSet("velocity"))) {
      continue;
    }
    flow += get<BoutReal>(species["charge"]) * GET_NOBOUNDARY(Field3D, species["density"])
            * GET_NOBOUNDARY(Field3D, species["velocity"]);
  }
  Field3D Ve = flow / floor(Ne, 1e-5);
  mesh->communicate(Ve);
  Ve.applyBoundary("neumann");
  set(electrons["velocity"], Ve);
  set(electrons["momentum"], Me * Ne * Ve);
  add(electrons["energy_source"], heating);
}

void CurrentBalance::finally(const Options& state) {
  const Options& allspecies = state["species"];
  const auto* coord = mesh->getCoordinates();
  const auto& J = coord->J();
  const auto& g_22 = coord->g_22();
  const auto& dy = coord->dy();

  // Current through the targets, with the velocities set by the sheath
  auto target_current = [&](int x, int y, int yg) {
    BoutReal result = 0.0;
    for (const auto& kv : allspecies.getChildren()) {
      const Options& species = kv.second;
      if (!(species.isSet("charge") and species.isSet("density")
            and species.isSet("velocity"))) {
        continue;
      }
      const BoutReal Z = get<BoutReal>(species["charge"]);
      if (std::abs(Z) < 1e-5) {
        continue;
      }
      const Field3D N = get<Field3D>(species["density"]);
      const Field3D V = get<Field3D>(species["velocity"]);
      result += Z * 0.5 * (N(x, y, 0) + N(x, yg, 0)) * 0.5 * (V(x, y, 0) + V(x, yg, 0));
    }
    return result;
  };
  for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
    j_ylow(r.ind, mesh->ystart, 0) =
        target_current(r.ind, mesh->ystart, mesh->ystart - 1);
  }
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    j_yhigh(r.ind, mesh->yend, 0) = target_current(r.ind, mesh->yend, mesh->yend + 1);
  }

  // Div(b j_par), with the same face areas as FV::Div_par_mod
  Field3D divj = zeroFrom(phi);
  for (int x = mesh->xstart; x <= mesh->xend; x++) {
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      auto area = [&](int ya) {
        return 0.5
               * (J(x, y, 0) / sqrt(g_22(x, y, 0)) + J(x, ya, 0) / sqrt(g_22(x, ya, 0)));
      };
      divj(x, y, 0) = (j_yhigh(x, y, 0) * area(y + 1) - j_ylow(x, y, 0) * area(y - 1))
                      / (J(x, y, 0) * dy(x, y, 0));
    }
  }

  // Losses of charge in the volume, e.g. target_shadow
  if (state["fields"].isSet("DivJextra")) {
    divj += get<Field3D>(state["fields"]["DivJextra"]);
  }

  // The sheath sets phi in the target guard cells to its own extrapolation, and the
  // state shares its data with phi. Restore the zero gradient: otherwise a
  // perpendicular current flows through the targets that the sheath does not see,
  // and the total current to the targets is not zero in steady state
  phi.allocate();
  setTargetGuards();

  // C dphi/dt = -Div(j_par b - sigma_perp Grad_perp(phi)). At a target phi rises
  // until the electron current into the sheath balances the ion current
  ddt(phi) = FV::Div_a_Grad_perp(sigma_perp, phi) - divj;

  if (viscous) {
    // Vorticity: Div(n m / B^2 Grad_perp(phi)), without its flux through the boundaries
    Field3D inertia = zeroFrom(phi);
    for (const auto& kv : allspecies.getChildren()) {
      const Options& species = kv.second;
      if (identifySpeciesType(kv.first) == SpeciesType::ion and species.isSet("density")) {
        inertia += get<BoutReal>(species["AA"])
                   * floor(getNoBoundary<Field3D>(species["density"]), 0.0);
      }
    }
    const auto& B = coord->Bxy();
    BOUT_FOR(i, inertia.getRegion("RGN_NOBNDRY")) { inertia[i] /= SQ(B[i]); }
    mesh->communicate(inertia);
    inertia.applyBoundary("neumann");
    Field3D vorticity = FV::Div_a_Grad_perp(inertia, phi);
    mesh->communicate(vorticity);
    vorticity.applyBoundary("neumann");
    ddt(phi) -= FV::Div_a_Grad_perp(viscosity, vorticity);
  }
  ddt(phi) /= capacitance;
}

void CurrentBalance::outputVars(Options& state) {
  const auto Nnorm = get<BoutReal>(state["Nnorm"]);
  const auto Tnorm = get<BoutReal>(state["Tnorm"]);
  const auto Cs0 = get<BoutReal>(state["Cs0"]);

  state["phi"].setAttributes({{"time_dimension", "t"},
                              {"units", "V"},
                              {"conversion", Tnorm},
                              {"standard_name", "potential"},
                              {"long_name", "plasma potential"},
                              {"source", "current_balance"}});
  if (diagnose) {
    set_with_attrs(state["ddt(phi)"], ddt(phi),
                   {{"time_dimension", "t"},
                    {"units", "V s^-1"},
                    {"conversion", Tnorm * get<BoutReal>(state["Omega_ci"])},
                    {"long_name", "Rate of change of the potential"},
                    {"source", "current_balance"}});
    set_with_attrs(state["jpar_ylow"], j_ylow,
                   {{"time_dimension", "t"},
                    {"units", "A m^-2"},
                    {"conversion", SI::qe * Nnorm * Cs0},
                    {"standard_name", "parallel current"},
                    {"long_name", "Parallel current at the lower y cell face"},
                    {"source", "current_balance"}});
    set_with_attrs(state["jpar_yhigh"], j_yhigh,
                   {{"time_dimension", "t"},
                    {"units", "A m^-2"},
                    {"conversion", SI::qe * Nnorm * Cs0},
                    {"standard_name", "parallel current"},
                    {"long_name", "Parallel current at the upper y cell face"},
                    {"source", "current_balance"}});
  }
}

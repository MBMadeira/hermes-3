#include "../include/binormal_exb_drift.hxx"

#include "../include/component.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_build_config.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/difops.hxx>
#include <bout/field3d.hxx>
#include <bout/fv_ops.hxx>
#include <bout/mesh.hxx>
#include <bout/output_bout_types.hxx>

#include <algorithm>
#include <cmath>
#include <string>

BinormalExBSettings readBinormalExBSettings(Options& options, const Options& units) {
  // Reference sound speed [m/s]: rho_s0 * Omega_ci
  const BoutReal Cs0 = get<BoutReal>(units["meters"]) / get<BoutReal>(units["seconds"]);

  const std::string mode =
      options["vE_mode"]
          .doc("How the binormal ExB velocity is set: 'constant' (input vE), "
               "'sheath' (from the sheath potential at the targets) or 'potential' "
               "(from the evolving potential fields:phi, in 2D)")
          .withDefault<std::string>("constant");

  if (mode == "potential") {
    BinormalExBSettings settings;
    settings.mode = BinormalExBSettings::Mode::potential;
    settings.momentum_advection = true;
    settings.energy_advection = true;
    settings.W = Field3D(0.0); // Set in update()
    return settings;
  }

  const Field3D Theta =
      options["Theta"]
          .doc("Field line pitch inside the island, Theta = sin(theta_i)")
          .withDefault(Field3D(1e-3));

  if (min(Theta, true, "RGN_ALL") <= 0.0) {
    throw BoutException("binormal ExB drift: Theta must be positive everywhere (min {})",
                        min(Theta, true, "RGN_ALL"));
  }

  BinormalExBSettings settings;
  settings.momentum_advection =
      options["momentum_advection"]
          .doc("Advect parallel momentum with the binormal drift?")
          .withDefault<bool>(true);
  settings.energy_advection =
      options["energy_advection"]
          .doc("Advect internal energy (3/2 p) with the binormal drift?")
          .withDefault<bool>(true);

  if (mode == "constant") {
    settings.mode = BinormalExBSettings::Mode::constant;
    const Field3D vE =
        options["vE"]
            .doc("Binormal ExB drift velocity [m/s]. Positive is towards increasing y "
                 "(the upper target)")
            .withDefault(Field3D(0.0));
    settings.W = vE / (Theta * Cs0);
    return settings;
  }
  if (mode != "sheath") {
    throw BoutException(
        "binormal ExB drift: vE_mode must be 'constant', 'sheath' or 'potential', "
        "not '{:s}'",
        mode);
  }

  settings.mode = BinormalExBSettings::Mode::sheath;
  settings.inv_Theta_Cs0 = 1. / (Theta * Cs0);
  settings.W = 0.0 * Theta; // Set in update()
  settings.Tnorm = get<BoutReal>(units["eV"]);

  const BoutReal lambda =
      options["potential_decay_length"]
          .doc("Radial decay length of the potential [m]: E_r = phi_sheath / lambda")
          .as<BoutReal>();
  if (!(lambda > 0.0)) {
    throw BoutException("binormal ExB drift: potential_decay_length must be > 0 ({:e})",
                        lambda);
  }
  const BoutReal direction =
      options["vE_direction"]
          .doc("Direction of v_E: +1 towards increasing y (the upper target), -1 "
               "towards the lower target")
          .withDefault<BoutReal>(1.0);
  if (std::abs(std::abs(direction) - 1.0) > 1e-12) {
    throw BoutException("binormal ExB drift: vE_direction must be +1 or -1 ({:e})",
                        direction);
  }
  const BoutReal B = options["B"]
                         .doc("Magnetic field [T] in v_E = phi / (B lambda)")
                         .withDefault<BoutReal>(get<BoutReal>(units["Tesla"]));
  settings.vE_per_volt = direction / (B * lambda);

  const std::string reference =
      options["sheath_potential"]
          .doc("Sheath potential that sets v_E: 'mean' of the two targets, 'lower' "
               "or 'upper'")
          .withDefault<std::string>("mean");
  if (reference == "mean") {
    settings.reference = BinormalExBSettings::Reference::mean;
  } else if (reference == "lower") {
    settings.reference = BinormalExBSettings::Reference::lower;
  } else if (reference == "upper") {
    settings.reference = BinormalExBSettings::Reference::upper;
  } else {
    throw BoutException("binormal ExB drift: sheath_potential must be 'mean', 'lower' "
                        "or 'upper', not '{:s}'",
                        reference);
  }

  settings.secondary_electron_coef =
      options["secondary_electron_coef"]
          .doc("Secondary electron emission coefficient in the sheath potential")
          .withDefault<BoutReal>(0.0);
  settings.ion_polytropic =
      options["sheath_ion_polytropic"]
          .doc("Ion polytropic coefficient in the Bohm speed for the sheath potential")
          .withDefault<BoutReal>(1.0);
  return settings;
}

std::vector<Permissions::VarRights> BinormalExBSettings::statePermissions() const {
  if (mode == Mode::potential) {
    return {readOnly("fields:phi", Regions::Interior)};
  }
  if (mode != Mode::sheath) {
    return {};
  }
  return {readOnly("species:e:density", Regions::Interior),
          readOnly("species:e:temperature", Regions::Interior),
          readOnly("species:{ions}:density", Regions::Interior),
          readOnly("species:{ions}:temperature", Regions::Interior),
          readOnly("species:{ions}:AA"),
          readOnly("species:{ions}:charge")};
}

void BinormalExBSettings::update(GuardedOptions& state) {
  if (mode == Mode::potential) {
    // ExB velocity along y as an equivalent parallel velocity. The same
    // expression as the Y flux in Div_n_bxGrad_f_B_XPPM. Radial derivatives
    // only: at a target W is the value in the last cell.
    const Field3D phi = getNoBoundary<Field3D>(state["fields"]["phi"]);
    Mesh* mesh = phi.getMesh();
    const Coordinates* coord = mesh->getCoordinates();
    const auto& g11 = coord->g11();
    const auto& g23 = coord->g23();
    const auto& g_22 = coord->g_22();
    const auto& B = coord->Bxy();
    const auto& dx = coord->dx();
    W = zeroFrom(phi);
    for (int jx = mesh->xstart; jx <= mesh->xend; jx++) {
      for (int jy = mesh->ystart; jy <= mesh->yend; jy++) {
        for (int jz = 0; jz < mesh->LocalNz; jz++) {
          const BoutReal dphidx =
              0.5 * (phi(jx + 1, jy, jz) - phi(jx - 1, jy, jz)) / dx(jx, jy, jz);
          W(jx, jy, jz) = -sqrt(g_22(jx, jy, jz)) * g11(jx, jy, jz) * g23(jx, jy, jz)
                          / SQ(B(jx, jy, jz)) * dphidx;
        }
      }
    }
    // Constant into the targets, so that the face average is the cell value
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        W(r.ind, mesh->ystart - 1, jz) = W(r.ind, mesh->ystart, jz);
      }
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int jz = 0; jz < mesh->LocalNz; jz++) {
        W(r.ind, mesh->yend + 1, jz) = W(r.ind, mesh->yend, jz);
      }
    }
    return;
  }
  if (mode != Mode::sheath) {
    return;
  }
  Mesh* mesh = W.getMesh();
  GuardedOptions allspecies = state["species"];
  GuardedOptions electrons = allspecies["e"];
  const Field3D Ne = getNoBoundary<Field3D>(electrons["density"]);
  const Field3D Te = getNoBoundary<Field3D>(electrons["temperature"]);

  // Ion species: density, temperature, mass and charge
  struct Ion {
    Field3D N, T;
    BoutReal AA, Z;
  };
  std::vector<Ion> ions;
  for (auto& kv : allspecies.getChildren()) {
    if (identifySpeciesType(kv.first) != SpeciesType::ion) {
      continue;
    }
    GuardedOptions species = allspecies[kv.first];
    ions.push_back({getNoBoundary<Field3D>(species["density"]),
                    getNoBoundary<Field3D>(species["temperature"]),
                    get<BoutReal>(species["AA"]), get<BoutReal>(species["charge"])});
  }

  const BoutReal Me = SI::Me / SI::Mp;

  // Zero-current sheath potential in the cell (x, y, z), as in
  // sheath_boundary_simple with the Bohm ion flux
  auto sheath_potential = [&](int jx, int jy, int jz) {
    BoutReal ion_sum = 0.0;
    for (const auto& ion : ions) {
      const BoutReal ti = floor(ion.T(jx, jy, jz), 1e-5);
      const BoutReal te = floor(Te(jx, jy, jz), 1e-5);
      ion_sum +=
          ion.Z * ion.N(jx, jy, jz) * sqrt((ion_polytropic * ti + ion.Z * te) / ion.AA);
    }
    const BoutReal te = floor(Te(jx, jy, jz), 1e-5);
    return te
           * log(sqrt(te / (Me * TWOPI)) * (1. - secondary_electron_coef)
                 * floor(Ne(jx, jy, jz), 1e-5) / floor(ion_sum, 1e-5));
  };

  // Sum of potentials and number of cells next to each target
  BoutReal local[4] = {0.0, 0.0, 0.0, 0.0};
  for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      local[0] += sheath_potential(r.ind, mesh->ystart, jz);
      local[1] += 1.0;
    }
  }
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    for (int jz = 0; jz < mesh->LocalNz; jz++) {
      local[2] += sheath_potential(r.ind, mesh->yend, jz);
      local[3] += 1.0;
    }
  }
  BoutReal global[4];
  MPI_Allreduce(local, global, 4, MPI_DOUBLE, MPI_SUM, BoutComm::get());
  if ((global[1] == 0.0) or (global[3] == 0.0)) {
    throw BoutException("binormal ExB drift: vE_mode = sheath needs targets at both "
                        "y boundaries");
  }
  phi_lower = Tnorm * global[0] / global[1]; // [V]
  phi_upper = Tnorm * global[2] / global[3];

  BoutReal phi = 0.5 * (phi_lower + phi_upper);
  if (reference == Reference::lower) {
    phi = phi_lower;
  } else if (reference == Reference::upper) {
    phi = phi_upper;
  }
  vE = vE_per_volt * phi;

  // Keep W's location and y direction (sheath components store it aligned).
  // Sheath mode is for 1D models, where aligned and non-aligned indices are
  // the same
  BOUT_FOR(i, W.getRegion("RGN_ALL")) { W[i] = vE * inv_Theta_Cs0[i]; }
}

namespace {
/// Minus the divergence of the ExB flux of f through the targets and the radial
/// boundaries, in the cells next to them; zero elsewhere. The interior faces are
/// in Div_n_bxGrad_f_B_XPPM (with bndry_flux = false).
///
/// Targets: face average of f set by the sheath component, and the same face area
/// as the sheath and Div_par_mod. Radial boundaries: f in the last cell for
/// outflow and the boundary value for inflow.
///
/// inner_axis: the inner boundary is a small hole around the axis (O-point) that the
/// flow crosses. What comes out carries the average of what goes in, weighted with
/// the flow, so that nothing is lost. The boundary value would be the plasma that is
/// already on that side.
///
/// reservoir: 1 where the plasma outside of the outer boundary has the boundary value. 0 where
/// there is no such plasma: what flows in there carries what flows out elsewhere at about the
/// same potential (within 10% of its range), on the same streamline. In total nothing is gained or
/// lost there. That value is `returned`, calculated only if update_returned: it ties cells together
/// that are far from each other, so the solver needs it to be constant during a timestep.
constexpr BoutReal streamline_width = 0.1; ///< Part of the range of phi on the boundary
Field3D boundaryExBSource(const Field3D& f, const Field3D& W, const Field3D& phi,
                          bool inner_axis, const Field3D& reservoir, Field3D& returned,
                          bool update_returned) {
  Mesh* mesh = f.getMesh();
  const Coordinates* coord = mesh->getCoordinates();
  const auto& J = coord->J();
  const auto& g_22 = coord->g_22();
  const auto& dy = coord->dy();
  const auto& dx = coord->dx();
  Field3D result = zeroFrom(f);

  auto target_face = [&](int x, int y, int yg, BoutReal outward) {
    for (int z = 0; z < mesh->LocalNz; z++) {
      // As in FV::Div_par_mod: average of J / sqrt(g_22) at the cell centres
      const BoutReal area =
          0.5 * (J(x, y, z) / sqrt(g_22(x, y, z)) + J(x, yg, z) / sqrt(g_22(x, yg, z)));
      const BoutReal flux =
          0.5 * (f(x, y, z) + f(x, yg, z)) * 0.5 * (W(x, y, z) + W(x, yg, z));
      result(x, y, z) -= outward * flux * area / (J(x, y, z) * dy(x, y, z));
    }
  };
  for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
    target_face(r.ind, mesh->ystart, mesh->ystart - 1, -1.0);
  }
  for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
    target_face(r.ind, mesh->yend, mesh->yend + 1, 1.0);
  }

  // J times the contravariant x component of the ExB velocity
  // at the face between x and the guard cell xg, as in Div_n_bxGrad_f_B_XPPM
  auto radial_flow = [&](int x, int xg, int y, int z) {
    const bool open = !mesh->periodicY(x);
    // One-sided derivative next to a target
    const int yp = (open and mesh->lastY(x) and y == mesh->yend) ? y : y + 1;
    const int ym = (open and mesh->firstY(x) and y == mesh->ystart) ? y : y - 1;
    const BoutReal dphidy =
        0.5 * (phi(x, yp, z) - phi(x, ym, z) + phi(xg, yp, z) - phi(xg, ym, z))
        / ((yp - ym) * dy(x, y, z));
    return J(x, y, z) * coord->g11()(x, y, z) * coord->g23()(x, y, z)
           / SQ(coord->Bxy()(x, y, z)) * dphidy;
  };
  auto radial_face = [&](int x, int xg, BoutReal outward) {
    const bool axis = inner_axis and outward < 0.0 and mesh->periodicY(x);
    BoutReal axis_value = 0.0;
    if (axis) {
      BoutReal local[2] = {0.0, 0.0};
      for (int y = mesh->ystart; y <= mesh->yend; y++) {
        for (int z = 0; z < mesh->LocalNz; z++) {
          const BoutReal into =
              std::max(outward * radial_flow(x, xg, y, z), 0.0) * dy(x, y, z);
          local[0] += into * f(x, y, z);
          local[1] += into;
        }
      }
      BoutReal total[2];
      MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, mesh->getYcomm(x));
      axis_value = (total[1] > 0.0) ? total[0] / total[1] : 0.0;
    }
    if (outward > 0.0 and update_returned) {
      returned = zeroFrom(f);
      for (int z = 0; z < mesh->LocalNz; z++) {
        auto at_face = [&](int y) { return 0.5 * (phi(x, y, z) + phi(xg, y, z)); };
        BoutReal lowest = at_face(mesh->ystart), highest = lowest;
        for (int y = mesh->ystart; y <= mesh->yend; y++) {
          lowest = std::min(lowest, at_face(y));
          highest = std::max(highest, at_face(y));
        }
        const BoutReal width = std::max(streamline_width * (highest - lowest), 1e-3);
        BoutReal out = 0.0, in = 0.0;
        for (int y = mesh->ystart; y <= mesh->yend; y++) {
          const BoutReal v = radial_flow(x, xg, y, z);
          if (v >= 0.0) {
            out += v * f(x, y, z) * (1. - reservoir(x, y, z));
            continue;
          }
          BoutReal sum = 0.0, weight = 1e-10;
          for (int i = mesh->ystart; i <= mesh->yend; i++) {
            const BoutReal w = std::max(radial_flow(x, xg, i, z), 0.0)
                               * exp(-SQ((at_face(i) - at_face(y)) / width));
            sum += w * f(x, i, z);
            weight += w;
          }
          returned(x, y, z) = sum / weight;
          in -= v * returned(x, y, z) * (1. - reservoir(x, y, z));
        }
        for (int y = mesh->ystart; y <= mesh->yend; y++) {
          returned(x, y, z) *= std::max(out, 0.0) / std::max(in, 1e-10);
        }
      }
    }
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      for (int z = 0; z < mesh->LocalNz; z++) {
        const BoutReal v = radial_flow(x, xg, y, z);
        BoutReal inflow_value = axis ? axis_value : 0.5 * (f(x, y, z) + f(xg, y, z));
        if (outward > 0.0 and returned.isAllocated()) {
          inflow_value = reservoir(x, y, z) * inflow_value
                         + (1. - reservoir(x, y, z)) * returned(x, y, z);
        }
        const BoutReal value = (outward * v > 0.0) ? f(x, y, z) : inflow_value;
        result(x, y, z) -= outward * v * value / (J(x, y, z) * dx(x, y, z));
      }
    }
  };
  if (mesh->firstX()) {
    radial_face(mesh->xstart, mesh->xstart - 1, -1.0);
  }
  if (mesh->lastX()) {
    radial_face(mesh->xend, mesh->xend + 1, 1.0);
  }
  return result;
}
} // namespace

BinormalExBDrift::BinormalExBDrift(std::string name, Options& alloptions,
                                   [[maybe_unused]] Solver* solver)
    : NamedComponent(name, {
                               // Density, momentum and pressure are read in the whole
                               // domain: the boundary (guard cell) values set by the
                               // sheath determine the drift fluxes through the targets.
                               readIfSet("species:{ions}:density"),
                               readIfSet("species:{ions}:momentum"),
                               readIfSet("species:{charged}:pressure"),
                               readWrite("species:{ions}:density_source"),
                               readWrite("species:{ions}:momentum_source"),
                               readWrite("species:{charged}:energy_source"),
                           }) {
  auto& options = alloptions[name];

  settings = readBinormalExBSettings(options, alloptions["units"]);
  abs_W = abs(settings.W);

  if (settings.mode == BinormalExBSettings::Mode::potential) {
    setPermissions(readIfSet("species:{charged}:momentum"));
    setPermissions(readWrite("species:{charged}:momentum_source"));
  }

  // With v_E set by the sheath potential, the target plasma is read too. Ion
  // density is already read in the whole domain.
  for (const auto& permission : settings.statePermissions()) {
    if (permission.name != "species:{ions}:density") {
      setPermissions(permission);
    }
  }

  inner_axis =
      options["inner_axis"]
          .doc("With vE_mode = potential: is the inner boundary a hole around an "
               "axis (O-point), which the ExB flow crosses?")
          .withDefault<bool>(false);
  outer_streamlines = options.isSet("outer_reservoir");
  if (outer_streamlines) {
    setPermissions(readOnly("time"));
  }
  outer_reservoir =
      options["outer_reservoir"]
          .doc("With vE_mode = potential: 1 where the plasma outside of the outer radial "
               "boundary has the boundary value; 0 where the ExB flow brings in what it "
               "carries out elsewhere at the same potential")
          .withDefault(Field3D(1.0));
  if (outer_streamlines and BoutComm::size() > 1) {
    throw BoutException("binormal_exb_drift: outer_reservoir needs one process");
  }
  diagnose = options["diagnose"].doc("Output diagnostics?").withDefault<bool>(false);
}

void BinormalExBDrift::transform_impl(GuardedOptions& state) {
  if (settings.selfConsistent()) {
    // v_E from the sheath potentials of the current state
    settings.update(state);
    abs_W = abs(settings.W);
  }

  bool update_returned = false;
  if (outer_streamlines) {
    // Once per timestep, from the state at its start
    const BoutReal time = get<BoutReal>(state["time"]);
    update_returned = returned.empty() or time != returned_time;
    returned_time = time;
  }

  GuardedOptions allspecies = state["species"];
  const Field3D& W = settings.W;

  for (auto& kv : allspecies.getChildren()) {
    const std::string& species_name = kv.first;

    // The drift is the same for all charged species. Ion density and momentum
    // are advected; electron density follows from quasineutrality and electron
    // parallel momentum from force balance. The internal energy of both ions
    // and electrons is advected.
    const SpeciesType species_type = identifySpeciesType(species_name);
    if (species_type == SpeciesType::neutral) {
      continue;
    }
    const bool is_ion = species_type == SpeciesType::ion;

    GuardedOptions species = allspecies[species_name];

    if (settings.mode == BinormalExBSettings::Mode::potential) {
      // Only the flow through the boundaries: the interior is in evolve_*
      const Field3D phi = getNoBoundary<Field3D>(state["fields"]["phi"]);
      if (is_ion and species.isSet("density")) {
        const Field3D S = boundaryExBSource(
            GET_VALUE(Field3D, species["density"]), settings.W, phi, inner_axis,
            outer_reservoir, returned[species_name + "_density"], update_returned);
        add(species["density_source"], S);
        if (diagnose) {
          particle_source[species_name] = S;
        }
      }
      if (species.isSet("momentum")) {
        // Also electrons, if their momentum is evolved
        add(species["momentum_source"],
            boundaryExBSource(GET_VALUE(Field3D, species["momentum"]), settings.W, phi,
                              inner_axis, outer_reservoir,
                              returned[species_name + "_momentum"], update_returned));
      }
      if (species.isSet("pressure")) {
        const Field3D E =
            1.5
            * boundaryExBSource(GET_VALUE(Field3D, species["pressure"]), settings.W, phi,
                                inner_axis, outer_reservoir,
                                returned[species_name + "_pressure"], update_returned);
        add(species["energy_source"], E);
        if (diagnose) {
          energy_source[species_name] = E;
        }
      }
      continue;
    }

    if (is_ion and species.isSet("density")) {
      const Field3D N = GET_VALUE(Field3D, species["density"]);

      Field3D flow_ylow;
      const Field3D div_flux =
          FV::Div_par_mod<hermes::Limiter>(N, W, abs_W, flow_ylow, true);
      subtract(species["density_source"], div_flux);

      if (diagnose) {
        particle_source[species_name] = -div_flux;
        particle_flow_ylow[species_name] = flow_ylow;
      }
    }

    if (is_ion and settings.momentum_advection and species.isSet("momentum")) {
      const Field3D NV = GET_VALUE(Field3D, species["momentum"]);

      Field3D flow_ylow;
      subtract(species["momentum_source"],
               FV::Div_par_mod<hermes::Limiter>(NV, W, abs_W, flow_ylow, true));
    }

    if (settings.energy_advection and species.isSet("pressure")) {
      const Field3D P = GET_VALUE(Field3D, species["pressure"]);

      // Internal energy: d(3/2 p)/dt = ... - Div(5/2 p w) + w Grad(p)
      //
      // This has the same structure as the parallel advection in
      // evolve_pressure: the enthalpy flux 5/2 p w is advected
      // conservatively and the work term w Grad(p) is a volumetric
      // exchange. For incompressible w this equals -Div(3/2 p w) in the
      // interior, but the flux through a target is the enthalpy flux
      // 5/2 p w carried by the particles, consistent with the sheath.
      Field3D flow_ylow;
      const Field3D div_flux =
          2.5 * FV::Div_par_mod<hermes::Limiter>(P, W, abs_W, flow_ylow, true)
          - W * Grad_par(P.asField3DParallel());
      subtract(species["energy_source"], div_flux);

      if (diagnose) {
        energy_source[species_name] = -div_flux;
        energy_flow_ylow[species_name] = 2.5 * flow_ylow;
      }
    }
  }
}

void BinormalExBDrift::outputVars(Options& state) {
  if (not diagnose) {
    return;
  }

  const auto Nnorm = get<BoutReal>(state["Nnorm"]);
  const auto Tnorm = get<BoutReal>(state["Tnorm"]);
  const auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  const auto Cs0 = get<BoutReal>(state["Cs0"]);
  const auto rho_s0 = get<BoutReal>(state["rho_s0"]);
  const std::string& name = objectName();

  if (settings.mode == BinormalExBSettings::Mode::potential) {
    set_with_attrs(state[std::string("w_") + name], settings.W,
                   {{"time_dimension", "t"},
                    {"units", "m / s"},
                    {"conversion", Cs0},
                    {"standard_name", "effective parallel drift velocity"},
                    {"long_name", "ExB velocity along y divided by field line pitch"},
                    {"source", "binormal_exb_drift"}});
  } else if (settings.selfConsistent()) {
    // Time-dependent v_E set by the sheath potential
    set_with_attrs(state[std::string("w_") + name], settings.W,
                   {{"time_dimension", "t"},
                    {"units", "m / s"},
                    {"conversion", Cs0},
                    {"standard_name", "effective parallel drift velocity"},
                    {"long_name", "Binormal ExB velocity divided by field line pitch"},
                    {"source", "binormal_exb_drift"}});
    set_with_attrs(state[std::string("vE_") + name], settings.vE,
                   {{"time_dimension", "t"},
                    {"units", "m / s"},
                    {"conversion", 1.0},
                    {"standard_name", "binormal ExB velocity"},
                    {"long_name", "Binormal ExB velocity from the sheath potential"},
                    {"source", "binormal_exb_drift"}});
    set_with_attrs(state[std::string("phi_sheath_lower_") + name], settings.phi_lower,
                   {{"time_dimension", "t"},
                    {"units", "V"},
                    {"conversion", 1.0},
                    {"standard_name", "sheath potential"},
                    {"long_name", "Sheath potential at the lower target"},
                    {"source", "binormal_exb_drift"}});
    set_with_attrs(state[std::string("phi_sheath_upper_") + name], settings.phi_upper,
                   {{"time_dimension", "t"},
                    {"units", "V"},
                    {"conversion", 1.0},
                    {"standard_name", "sheath potential"},
                    {"long_name", "Sheath potential at the upper target"},
                    {"source", "binormal_exb_drift"}});
  } else {
    set_with_attrs(state[std::string("w_") + name], settings.W,
                   {{"units", "m / s"},
                    {"conversion", Cs0},
                    {"standard_name", "effective parallel drift velocity"},
                    {"long_name", "Binormal ExB velocity divided by field line pitch"},
                    {"source", "binormal_exb_drift"}});
  }

  for (const auto& [species_name, source] : particle_source) {
    set_with_attrs(state[std::string("S") + species_name + std::string("_exb")], source,
                   {{"time_dimension", "t"},
                    {"units", "m^-3 s^-1"},
                    {"conversion", Nnorm * Omega_ci},
                    {"standard_name", "particle source"},
                    {"long_name", species_name + " particle source due to binormal ExB"},
                    {"species", species_name},
                    {"source", "binormal_exb_drift"}});
  }
  for (const auto& [species_name, flow] : particle_flow_ylow) {
    set_with_attrs(state[std::string("F") + species_name + std::string("_exb_ylow")],
                   flow,
                   {{"time_dimension", "t"},
                    {"units", "s^-1"},
                    {"conversion", rho_s0 * rho_s0 * rho_s0 * Nnorm * Omega_ci},
                    {"standard_name", "particle flow"},
                    {"long_name", species_name + " binormal ExB particle flow"},
                    {"species", species_name},
                    {"source", "binormal_exb_drift"}});
  }
  for (const auto& [species_name, source] : energy_source) {
    set_with_attrs(state[std::string("E") + species_name + std::string("_exb")], source,
                   {{"time_dimension", "t"},
                    {"units", "W / m^3"},
                    {"conversion", SI::qe * Tnorm * Nnorm * Omega_ci},
                    {"standard_name", "energy source"},
                    {"long_name", species_name + " energy source due to binormal ExB"},
                    {"species", species_name},
                    {"source", "binormal_exb_drift"}});
  }
  for (const auto& [species_name, flow] : energy_flow_ylow) {
    set_with_attrs(
        state[std::string("EF") + species_name + std::string("_exb_ylow")], flow,
        {{"time_dimension", "t"},
         {"units", "W"},
         {"conversion", rho_s0 * rho_s0 * rho_s0 * SI::qe * Tnorm * Nnorm * Omega_ci},
         {"standard_name", "energy flow"},
         {"long_name", species_name + " binormal ExB energy flow"},
         {"species", species_name},
         {"source", "binormal_exb_drift"}});
  }
}

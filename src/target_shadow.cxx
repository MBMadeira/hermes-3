#include "../include/target_shadow.hxx"

#include "../include/component.hxx"
#include "../include/field_line_targets.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/globals.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/output_bout_types.hxx>

#include <algorithm>
#include <cmath>
#include <string>

using bout::globals::mesh;

TargetShadow::TargetShadow(std::string name, Options& alloptions, Solver*)
    : NamedComponent(name, {
                               readIfSet("fields:phi", Regions::Interior),
                               readWrite("fields:DivJextra"),
                               readOnly("species:e:AA"),
                               readOnly("species:e:temperature", Regions::Interior),
                               readWrite("species:e:energy_source"),
                               readOnly("species:{ion}:AA"),
                               readOnly("species:{ion}:density", Regions::Interior),
                               readOnly("species:{ion}:temperature", Regions::Interior),
                               readOnly("species:{ion}:velocity", Regions::Interior),
                               readWrite("species:{ion}:{sources}"),
                               readWrite("species:{ion}:momentum_source"),
                               readIfSet("species:{neutral}:density", Regions::Interior),
                               readWrite("species:{neutral}:{sources}"),
                           }) {
  auto& options = alloptions[name];
  const Options& units = alloptions["units"];
  const BoutReal Tnorm = units["eV"];
  const BoutReal rho_s0 = units["meters"];

  ion = options["ion"].doc("Ion species").withDefault<std::string>("d+");
  neutral = options["neutral"].doc("Recycled species").withDefault<std::string>("d");
  substitutePermissions("ion", {ion});
  substitutePermissions("neutral", {neutral});
  substitutePermissions("sources", {"density_source", "energy_source"});

  const std::string grid_name =
      options["grid_name"]
          .doc("Grid variable with one over the field line length [1/m]")
          .withDefault<std::string>("shadow_inv_length");
  Field2D inv_length_2d;
  if (mesh->get(inv_length_2d, grid_name) != 0) {
    throw BoutException("target_shadow: '{}' is not in the grid", grid_name);
  }
  inv_length = inv_length_2d * rho_s0;

  recycle_multiplier = options["recycle_multiplier"]
                           .doc("Fraction of the lost ions that comes back as neutrals")
                           .withDefault<BoutReal>(0.95);
  recycle_energy = options["recycle_energy"]
                       .doc("Energy of the recycled neutrals [eV]")
                       .withDefault<BoutReal>(3.0)
                   / Tnorm;
  gamma_i = options["gamma_i"].doc("Ion heat transmission").withDefault<BoutReal>(3.5);
  gamma_e =
      options["gamma_e"]
          .doc("Electron heat transmission. Not used if there is a potential phi: then "
               "2 + phi / Te")
          .withDefault<BoutReal>(4.8);
  conduction_limit = options["conduction_limit"]
                         .doc("Limit the losses to what heat conduction along the field "
                              "can carry to the targets?")
                         .withDefault<bool>(false);
  limit_particles = options["limit_particles"]
                        .doc("With conduction_limit: limit the particle losses too, and "
                             "not only the conducted heat?")
                        .withDefault<bool>(true);
  const BoutReal kappa_0 = options["kappa_0"]
                               .doc("Electron heat conductivity at 1 eV [W m^-1 eV^-7/2]")
                               .withDefault<BoutReal>(2000.);
  conducted = 8. / 7 * kappa_0 * std::pow(Tnorm, 3.5) / SQ(rho_s0)
              / (SI::qe * Tnorm * get<BoutReal>(units["inv_meters_cubed"])
                 / get<BoutReal>(units["seconds"]));
  temperature_eV = Tnorm;
  secondary_yield = options["secondary_yield"]
                        .doc("Secondary electron emission of the targets, relative to "
                             "graphite at normal incidence")
                        .withDefault<BoutReal>(0.0);
  two_point = options["two_point"]
                  .doc("Calculate the plasma at the targets from the balances along the "
                       "field, instead of using the values of the cell?")
                  .withDefault<bool>(false);
  const BoutReal ionisation_cost =
      options["ionisation_cost"]
          .doc("Heat per ionisation in front of the targets [eV]. For two_point")
          .withDefault<BoutReal>(30.0);
  if (two_point) {
    if (conduction_limit) {
      throw BoutException("target_shadow: two_point includes the conduction. Set "
                          "conduction_limit = false");
    }
    const BoutReal Nnorm = units["inv_meters_cubed"];
    const BoutReal Omega_ci = 1. / units["seconds"].as<BoutReal>();
    Field2D line_inv_length_2d;
    if (mesh->get(line_inv_length_2d, "shadow_line_inv_length") == 0) {
      line_inv_length = line_inv_length_2d * rho_s0;
    } else {
      line_inv_length = max(inv_length, true);
    }
    line.conducted = conducted;
    // Spitzer, as in current_balance: sigma_0 = 1.96 e^2 3.44e11 / (14 m_e) at 1 eV
    line.resistance = 14. * SI::Me / (1.96 * SQ(SI::qe) * 3.44e11) * SI::qe / 6. * Nnorm
                      * Omega_ci * SQ(rho_s0) / std::pow(Tnorm, 2.5);
    line.ionisation = Omega_ci / Nnorm;
    line.ionisation_cost = ionisation_cost / Tnorm;
    line.temperature_eV = Tnorm;
    line.secondary_yield = secondary_yield;
  }
  exb_fraction =
      options["exb_fraction"]
          .doc("Fraction of the ExB flow through the shadow that is stopped by "
               "the targets. Needs exb_drift")
          .withDefault<BoutReal>(0.0);
  const std::string exb_name = options["exb_drift"]
                                   .doc("Name of the binormal_exb_drift component")
                                   .withDefault<std::string>("");
  if (exb_fraction > 0.0) {
    if (exb_name.empty()) {
      throw BoutException("target_shadow: exb_fraction needs exb_drift");
    }
    exb = readBinormalExBSettings(alloptions[exb_name], units);
    Field2D weight_2d;
    if (bout::globals::mesh->get(weight_2d, "shadow_exb_weight") != 0) {
      weight_2d = 1.0;
    }
    exb_weight = weight_2d;
    for (const auto& permission : exb.statePermissions()) {
      setPermissions(permission);
    }
  }
  const auto ending_name =
      options["ending_lines"]
          .doc("Grid variable with the part of the field lines in a cell that end on both "
               "sides before the next cell, e.g. shadow_part. Then those lines that end at "
               "the edge of the shadow are a loss too. Use it with the component "
               "ending_lines. Default: none")
          .withDefault<std::string>("");
  front = !ending_name.empty();
  if (front) {
    Field2D part;
    if (mesh->get(part, ending_name) != 0) {
      throw BoutException("target_shadow: '{}' is not in the grid", ending_name);
    }
    mesh->communicate(part);
    front_down = 0.0;
    front_up = 0.0;
    const auto* coord = mesh->getCoordinates();
    for (int x = mesh->xstart; x <= mesh->xend; x++) {
      for (int y = mesh->ystart; y <= mesh->yend; y++) {
        // Area of the face over the volume of the cell
        auto area = [&](int ya) {
          return 0.5
                 * (coord->J()(x, y, 0) / sqrt(coord->g_22()(x, y, 0))
                    + coord->J()(x, ya, 0) / sqrt(coord->g_22()(x, ya, 0)))
                 / (coord->J()(x, y, 0) * coord->dy()(x, y, 0));
        };
        front_down(x, y, 0) =
            std::max(part(x, y - 1) - part(x, y), 0.0) * area(y - 1);
        front_up(x, y, 0) = std::max(part(x, y + 1) - part(x, y), 0.0) * area(y + 1);
      }
    }
  }
  diagnose = options["diagnose"].doc("Save the losses?").withDefault<bool>(false);
}

void TargetShadow::transform_impl(GuardedOptions& state) {
  GuardedOptions electrons = state["species"]["e"];
  GuardedOptions ions = state["species"][ion];
  GuardedOptions neutrals = state["species"][neutral];

  const Field3D N = GET_NOBOUNDARY(Field3D, ions["density"]);
  const Field3D Ti = GET_NOBOUNDARY(Field3D, ions["temperature"]);
  const Field3D V = GET_NOBOUNDARY(Field3D, ions["velocity"]);
  const Field3D Te = GET_NOBOUNDARY(Field3D, electrons["temperature"]);
  const BoutReal Mi = get<BoutReal>(ions["AA"]);
  const BoutReal Me = get<BoutReal>(electrons["AA"]);
  const bool has_phi = IS_SET_NOBOUNDARY(state["fields"]["phi"]);
  Field3D phi;
  if (has_phi) {
    phi = GET_NOBOUNDARY(Field3D, state["fields"]["phi"]);
  }

  Field3D Nn;
  if (two_point) {
    line.Mi = Mi;
    line.Me = Me;
    Nn = IS_SET_NOBOUNDARY(neutrals["density"])
             ? GET_NOBOUNDARY(Field3D, neutrals["density"])
             : zeroFrom(N);
    target_temperature = zeroFrom(N);
    target_phi = zeroFrom(N);
    target_convected = zeroFrom(N);
  }

  if (exb_fraction > 0.0) {
    exb.update(state);
  }

  ion_loss = zeroFrom(N);
  electron_loss = zeroFrom(N);
  energy_loss = zeroFrom(N);
  Field3D momentum_loss = zeroFrom(N);
  Field3D ion_energy = zeroFrom(N);
  Field3D electron_energy = zeroFrom(N);

  BOUT_FOR(i, N.getRegion("RGN_NOBNDRY")) {
    if (inv_length[i] <= 0.0) {
      continue;
    }
    const BoutReal n = std::max(N[i], 0.0);
    const BoutReal te = floor(Te[i], 1e-5);
    const BoutReal ti = floor(Ti[i], 1e-5);
    if (two_point) {
      // In a cell at the edge of the shadow only a part of the lines goes to a target
      const BoutReal part = inv_length[i] / line_inv_length[i];
      if (part < 1e-8) {
        continue;
      }
      const auto ends = FieldLineTargets::solve(
          line, n, te, ti, Nn[i], has_phi ? &phi[i] : nullptr, line_inv_length[i]);
      ion_loss[i] = part * ends.ion_loss;
      electron_loss[i] = part * ends.electron_loss;
      ion_energy[i] = part * ends.ion_energy;
      electron_energy[i] = part * ends.electron_energy;
      target_temperature[i] = ends.temperature;
      target_phi[i] = ends.phi_target;
      target_convected[i] = ends.convected;
    } else {
      ion_loss[i] = n * sqrt((te + ti) / Mi) * inv_length[i];
      electron_loss[i] = ion_loss[i];
      const BoutReal delta =
          FieldLineTargets::secondaryElectrons(te * temperature_eV, secondary_yield);
      if (has_phi) {
        // The wall is at phi = 0. Below that the electron loss is saturated
        electron_loss[i] = n * sqrt(te / (TWOPI * Me)) * exp(-std::max(phi[i], 0.0) / te)
                           * inv_length[i] * (1. - delta);
      }
      ion_energy[i] = gamma_i * ti * ion_loss[i];
      // Only electrons that overcome the sheath potential are lost: 2 Te + e phi each. Secondary
      // electrons bring e phi back
      const BoutReal incident = 1. / (1. - delta);
      const BoutReal electron_heat =
          has_phi ? 2.0 * te * incident + std::max(phi[i], 0.0)
                  : (gamma_e + 2.0 * (incident - 1.) - log(incident)) * te;
      electron_energy[i] = electron_heat * electron_loss[i];
      if (conduction_limit) {
        const BoutReal most = conducted * te * te * te * sqrt(te) * SQ(inv_length[i]);
        const BoutReal ion_flow = limit_particles ? 0.0 : 2.5 * ti * ion_loss[i];
        const BoutReal electron_flow =
            limit_particles ? 0.0 : 2.5 * te * electron_loss[i];
        const BoutReal ion_heat = ion_energy[i] - ion_flow;
        const BoutReal heat = electron_energy[i] - electron_flow;
        const BoutReal factor = most / (most + std::max(ion_heat + heat, 0.0));
        ion_energy[i] = ion_flow + factor * ion_heat;
        electron_energy[i] = electron_flow + factor * heat;
        if (limit_particles) {
          ion_loss[i] *= factor;
          electron_loss[i] *= factor;
        }
      }
    }
    if (exb_fraction > 0.0) {
      // Smooth where the flow reverses, for the Newton solver
      const BoutReal w = sqrt(SQ(exb.W[i]) + SQ(0.1)) - 0.1;
      const BoutReal drift_loss = exb_fraction * exb_weight[i] * n * w * inv_length[i];
      ion_loss[i] += drift_loss;
      electron_loss[i] += drift_loss;
      ion_energy[i] += 1.5 * ti * drift_loss;
      electron_energy[i] += 1.5 * te * drift_loss;
    }
    momentum_loss[i] = Mi * V[i] * ion_loss[i];
    energy_loss[i] = ion_energy[i] + electron_energy[i];
  }

  if (front) { // Targets at the edge of the shadow, where field lines from the rest of the island end
    BOUT_FOR(i, N.getRegion("RGN_NOBNDRY")) {
      const BoutReal faces = front_down[i] + front_up[i];
      if (faces <= 0.0) {
        continue;
      }
      const BoutReal n = std::max(N[i], 0.0);
      const BoutReal te = floor(Te[i], 1e-5);
      const BoutReal ti = floor(Ti[i], 1e-5);
      const BoutReal cs = sqrt((te + ti) / Mi);
      const BoutReal down = front_down[i] * std::max(cs, -V[i]);
      const BoutReal up = front_up[i] * std::max(cs, V[i]);
      const BoutReal loss = n * (down + up);
      const BoutReal delta =
          FieldLineTargets::secondaryElectrons(te * temperature_eV, secondary_yield);
      BoutReal electrons_lost = loss;
      BoutReal sheath = te * log((1. - delta) * sqrt(te / (TWOPI * Me)) / cs); // Without current
      if (has_phi) {
        sheath = std::max(phi[i], 0.0);
        electrons_lost =
            n * faces * (1. - delta) * sqrt(te / (TWOPI * Me)) * exp(-sheath / te);
      }
      const BoutReal from_ions = gamma_i * ti * loss;
      const BoutReal from_electrons = (2. * te / (1. - delta) + sheath) * electrons_lost;
      ion_loss[i] += loss;
      electron_loss[i] += electrons_lost;
      ion_energy[i] += from_ions;
      electron_energy[i] += from_electrons;
      momentum_loss[i] +=
          Mi * n * (up * std::max(cs, V[i]) - down * std::max(cs, -V[i]));
      energy_loss[i] += from_ions + from_electrons;
    }
  }

  subtract(ions["density_source"], ion_loss);
  subtract(ions["momentum_source"], momentum_loss);
  subtract(ions["energy_source"], ion_energy);
  subtract(electrons["energy_source"], electron_energy);
  add(neutrals["density_source"], recycle_multiplier * ion_loss);
  add(neutrals["energy_source"], recycle_multiplier * recycle_energy * ion_loss);
  add(state["fields"]["DivJextra"], ion_loss - electron_loss);
}

void TargetShadow::outputVars(Options& state) {
  if (!diagnose) {
    return;
  }
  const auto Nnorm = get<BoutReal>(state["Nnorm"]);
  const auto Tnorm = get<BoutReal>(state["Tnorm"]);
  const auto Omega_ci = get<BoutReal>(state["Omega_ci"]);
  set_with_attrs(state["shadow_ion_loss"], ion_loss,
                 {{"time_dimension", "t"},
                  {"units", "m^-3 s^-1"},
                  {"conversion", Nnorm * Omega_ci},
                  {"long_name", "Ions lost to the targets"},
                  {"source", "target_shadow"}});
  set_with_attrs(state["shadow_electron_loss"], electron_loss,
                 {{"time_dimension", "t"},
                  {"units", "m^-3 s^-1"},
                  {"conversion", Nnorm * Omega_ci},
                  {"long_name", "Electrons lost to the targets"},
                  {"source", "target_shadow"}});
  set_with_attrs(state["shadow_energy_loss"], energy_loss,
                 {{"time_dimension", "t"},
                  {"units", "W m^-3"},
                  {"conversion", SI::qe * Tnorm * Nnorm * Omega_ci},
                  {"long_name", "Energy lost to the targets"},
                  {"source", "target_shadow"}});
  if (two_point) {
    set_with_attrs(state["shadow_target_Te"], target_temperature,
                   {{"time_dimension", "t"},
                    {"units", "eV"},
                    {"conversion", Tnorm},
                    {"long_name", "Electron temperature at the targets"},
                    {"source", "target_shadow"}});
    set_with_attrs(state["shadow_target_phi"], target_phi,
                   {{"time_dimension", "t"},
                    {"units", "V"},
                    {"conversion", Tnorm},
                    {"long_name", "Potential at the edge of the sheath"},
                    {"source", "target_shadow"}});
    set_with_attrs(
        state["shadow_target_convected"], target_convected,
        {{"time_dimension", "t"},
         {"units", ""},
         {"conversion", 1.0},
         {"long_name", "Ions at the targets that were not ionised in front of them"},
         {"source", "target_shadow"}});
  }
}

#include "../include/target_shadow.hxx"

#include "../include/component.hxx"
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
    ion_loss[i] = n * sqrt((te + ti) / Mi) * inv_length[i];
    electron_loss[i] = ion_loss[i];
    if (has_phi) {
      // The wall is at phi = 0. Below that the electron loss is saturated
      electron_loss[i] =
          n * sqrt(te / (TWOPI * Me)) * exp(-std::max(phi[i], 0.0) / te) * inv_length[i];
    }
    momentum_loss[i] = Mi * V[i] * ion_loss[i];
    ion_energy[i] = gamma_i * ti * ion_loss[i];
    // Only electrons that overcome the sheath potential are lost: 2 Te + e phi each
    const BoutReal electron_heat =
        has_phi ? 2.0 * te + std::max(phi[i], 0.0) : gamma_e * te;
    electron_energy[i] = electron_heat * electron_loss[i];
    energy_loss[i] = ion_energy[i] + electron_energy[i];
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
}

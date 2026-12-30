#pragma once
#ifndef TARGET_SHADOW_H
#define TARGET_SHADOW_H

#include <bout/field3d.hxx>

#include <string>

#include "component.hxx"

/// Loss of plasma to targets that cover only part of the ignored direction
///
/// In a helically symmetric 2D model of a stellarator island the divertor targets,
/// which are separate modules, cannot be drawn as a wall: behind the line that they
/// shadow there is still plasma, on short field lines. Here that region has a loss
/// at the rate at which plasma streams along field lines of length L,
///
///     S = - n C_s / L,        C_s = sqrt((Te + Ti) / m_i)
///
/// (two ends, each with a flux 0.5 n C_s at the sheath). 1/L [1/m] is read from the
/// grid (a Field2D, default name shadow_inv_length) and is zero elsewhere.
///
///   - Ions: density, their momentum, and energy gamma_i Ti per ion
///   - Electrons: energy gamma_e Te per electron. If fields:phi is set the electron
///     loss is n sqrt(Te / 2 pi m_e) exp(-phi / Te) / L with an energy 2 Te + phi
///     each, and the difference to the ion loss is added to fields:DivJextra, which
///     current_balance includes
///   - Neutrals: a fraction `recycle_multiplier` comes back in the same place
///
/// Must come after the species and after the component that sets the potential.
struct TargetShadow : public NamedComponent<TargetShadow> {
  /// Options
  ///   - ion                  Name of the ion species. Default d+
  ///   - neutral              Name of the recycled species. Default d
  ///   - grid_name            Name of 1/L in the grid. Default shadow_inv_length
  ///   - recycle_multiplier   Default 0.95
  ///   - recycle_energy       [eV]. Default 3
  ///   - gamma_i, gamma_e     Sheath heat transmission. Default 3.5, 4.8
  ///   - diagnose             Save the losses? Default false
  TargetShadow(std::string name, Options& alloptions, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "target_shadow";

private:
  std::string ion, neutral;
  Field3D inv_length; ///< 1 / L, normalised
  BoutReal recycle_multiplier, recycle_energy;
  BoutReal gamma_i, gamma_e;
  bool diagnose;

  Field3D ion_loss, electron_loss; ///< Particle losses
  Field3D energy_loss;             ///< Ions and electrons

  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<TargetShadow> registercomponenttargetshadow;
}

#endif // TARGET_SHADOW_H

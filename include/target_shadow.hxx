#pragma once
#ifndef TARGET_SHADOW_H
#define TARGET_SHADOW_H

#include <bout/field3d.hxx>

#include <string>

#include "binormal_exb_drift.hxx"
#include "component.hxx"
#include "field_line_targets.hxx"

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
/// Plasma that drifts across the field also runs into the targets. With the ExB velocity
/// written as a velocity along the field, w = v_E / Theta (see binormal_exb_drift), a fraction
/// `exb_fraction` of it is stopped by them:
///
///     S = - exb_fraction n |w| / L
///
/// for ions and electrons alike, with the energy 3/2 T each. 1 would be a target that covers the
/// whole ignored direction. If the grid has a variable `shadow_exb_weight` it multiplies the
/// fraction, because a plate reaches the outer surfaces over more of its length. For a target module in every field period the fraction is of the
/// order of the length of the module over that of the period.
///
/// Heat reaches the targets by conduction, which cannot carry the losses above if the plasma is
/// cold and dense (high recycling). With `conduction_limit = true` all losses along the field
/// are multiplied by
///
///     F = P_c / (P + P_c),      P_c = 8/7 kappa_0 Te^(7/2) / L^2
///
/// where P is the energy loss without the limit, and P_c the most that conduction with the Spitzer
/// conductivity kappa_0 Te^(5/2) carries over L / 2 to each end. The particles are included because
/// in that regime the plasma that is lost at the target is ionised in front of it, and the
/// plasma further away hardly moves. With `limit_particles = false` it does move: only the heat
/// beyond the enthalpy 5/2 T of the particles is limited. For L = 40 m: F = 0.9 at
/// 1e18 m^-3 and 45 eV, 0.06 at 2e19 m^-3 and 17 eV.
///
/// Electrons that hit graphite set free others, which return to the plasma. With
/// `secondary_yield` > 0 the electron loss is multiplied by 1 - delta(Te), so that the sheath
/// potential is lower: at 75 eV and yield 1 it is 1.6 Te and not 2.8 Te. delta is the yield of
/// graphite (maximum 1 at 300 eV, Young-Dekker curve) averaged over a Maxwellian, times
/// `secondary_yield`, and at most 0.8. A magnetic field at grazing incidence sends
/// some of the electrons back to the target: that is a smaller secondary_yield.
///
/// With `two_point = true` the plasma at the targets is not that of the cell. The cell values
/// are taken as the averages over a field line between two targets; the temperature, density
/// and flow at its ends follow from the balance of heat, pressure and particles, and the
/// potential from Ohm's law along the line: see field_line_targets.hxx. The losses are then
/// those at the targets, and conduction_limit is not used. One over the length of the lines that go to
/// the targets is the grid variable shadow_line_inv_length if there is one, and otherwise the largest
/// shadow_inv_length; where shadow_inv_length is smaller, only a part of the lines goes to the targets.
/// Without a gradient along the line phi is 3.4 Te and not 2.8 Te, because it includes the
/// drop in front of the sheath; with a cold target it is lower.
///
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
  ///   - two_point            Solve for the plasma at the targets? Default false
  ///   - ionisation_cost      Heat per ionisation in front of the targets, two_point only [eV]. Default 30
  ///   - conduction_limit     Default false
  ///   - limit_particles      Include the particles in the limit? Default true
  ///   - kappa_0              Heat conductivity at 1 eV [W m^-1 eV^-7/2]. Default 2000
  ///   - secondary_yield      Default 0: no secondary electrons
  ///   - exb_drift            Name of the binormal_exb_drift component. Default none
  ///   - exb_fraction         Default 0
  ///   - ending_lines         Grid variable with the part of the lines that end on both sides before the next
  ///                          cell. Lines that end at the edge of the shadow are then lost too. Default none
  ///   - diagnose             Save the losses? Default false
  TargetShadow(std::string name, Options& alloptions, Solver*);

  void outputVars(Options& state) override;

  static constexpr auto type = "target_shadow";

private:
  std::string ion, neutral;
  Field3D inv_length; ///< 1 / L, normalised
  BoutReal recycle_multiplier, recycle_energy;
  BoutReal gamma_i, gamma_e;
  bool conduction_limit;    ///< Limit the losses by heat conduction to the targets?
  bool limit_particles;     ///< Limit the particle losses too?
  BoutReal conducted;       ///< P_c = conducted Te^(7/2) / L^2, normalised
  BoutReal temperature_eV;  ///< Tnorm, for the yield
  BoutReal secondary_yield; ///< Multiplies the secondary electron yield of graphite
  bool two_point;           ///< Solve for the plasma at the targets?
  Field3D line_inv_length;  ///< 1 / L of the lines that go to the targets. For two_point
  FieldLineTargets::Parameters line{}; ///< For two_point
  BoutReal exb_fraction;   ///< Fraction of the drift that is stopped by targets
  Field3D exb_weight;      ///< Its dependence on position, from the grid
  BinormalExBSettings exb; ///< The drift, if exb_fraction > 0
  bool front;                   ///< Targets at the edge of the shadow?
  Field3D front_down, front_up; ///< Their area over the volume of the cell, on the two sides
  bool diagnose;

  Field3D ion_loss, electron_loss; ///< Particle losses
  Field3D energy_loss;             ///< Ions and electrons
  Field3D target_temperature;      ///< Te at the targets, with two_point
  Field3D target_phi;              ///< Potential at the edge of the sheath
  Field3D target_convected;        ///< Part of the ions at the targets from far away

  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<TargetShadow> registercomponenttargetshadow;
}

#endif // TARGET_SHADOW_H

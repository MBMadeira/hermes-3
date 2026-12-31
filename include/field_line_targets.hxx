#pragma once
#ifndef FIELD_LINE_TARGETS_H
#define FIELD_LINE_TARGETS_H

#include <bout/bout_types.hxx>

/// Losses to the targets at the two ends of a field line of length L, from the average
/// density, temperatures and potential along it.
///
/// Along the line the total pressure is constant, the plasma moves at the sound speed at the
/// targets, and heat and particles come in evenly from the sides. Neutrals are ionised
/// close to the targets. With T, n the averages and t = Te at the target, for D ions:
///
///   Ions     Gamma = n C_s / 2 sqrt(T / t) (1 + 0.12 f^2) F(t)
///            f = 1 - (ionisation along half of the line) / Gamma
///            F = (1 - exp(-t / 0.8 eV))^2.1, loss of momentum in front of a cold target
///            (Stangeby, Plasma Phys. Control. Fusion 60 (2018) 044022)
///   Heat     What the particles carry, 5/2 f Gamma (Te + Ti), and Spitzer conduction, bring
///            the heat that goes through the sheath and the one for the ionisation. This
///            sets t. Ti / Te is the same at the target
///   Ohm      phi = phi_t + 0.71 (Te - t) + (0.69 - 0.12 f^2) t - resistance * current
///   Sheath   Gamma_e = (1 - delta) n_t sqrt(t / 2 pi m_e) exp(-phi_t / t), wall at phi = 0
///            delta: secondary electrons, see target_shadow.hxx
///
/// The numbers 0.12, 0.69 and those in the conduction are from solutions along the line (field_line_check.py in
/// examples/stellarator-2D/island-limiter): t, Gamma and phi are within 14% of them.
struct FieldLineTargets {
  struct Parameters {
    BoutReal Mi, Me;     ///< Masses [m_p]
    BoutReal conducted;  ///< 8/7 kappa_0 / L^2 for T = L = 1, power per volume
    BoutReal resistance; ///< 1/6 L^2 / sigma_0 for T = L = 1, voltage per loss rate
    BoutReal ionisation; ///< Rate coefficient that is 1 in normalised units, in m^3/s
    BoutReal ionisation_cost; ///< Energy per ionisation
    BoutReal temperature_eV;  ///< Tnorm [eV]
    BoutReal secondary_yield; ///< Relative to graphite
  };

  // Results. The losses are per volume, both ends together
  BoutReal temperature;     ///< Te at the target
  BoutReal ion_loss;        ///< Ions
  BoutReal electron_loss;   ///< Electrons
  BoutReal ion_energy;      ///< Energy taken from the ions
  BoutReal electron_energy; ///< Energy taken from the electrons
  BoutReal phi_target;      ///< Potential at the edge of the sheath
  BoutReal convected;       ///< f

  /// @param inv_length   1 / L
  /// @param nn           Density of the atoms
  /// @param phi          Potential. nullptr: no current to the targets
  static FieldLineTargets solve(const Parameters& p, BoutReal n, BoutReal te, BoutReal ti,
                                BoutReal nn, const BoutReal* phi, BoutReal inv_length);

  /// Secondary electrons per incident one, for graphite, averaged over a Maxwellian
  static BoutReal secondaryElectrons(BoutReal te_eV, BoutReal yield);
};

#endif // FIELD_LINE_TARGETS_H

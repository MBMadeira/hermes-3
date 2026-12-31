#pragma once
#ifndef CURRENT_BALANCE_H
#define CURRENT_BALANCE_H

#include <bout/field3d.hxx>

#include "component.hxx"

/// Electrostatic potential from current balance, for 2D transport models
///
/// The parallel current follows from electron force balance (Ohm's law, without
/// electron inertia),
///
///     j_par = sigma_par [ Grad_par(pe) / ne + 0.71 Grad_par(Te) - Grad_par(phi) ]
///
/// with the Spitzer conductivity sigma_par, and the potential relaxes to a state
/// with divergence-free current,
///
///     C dphi/dt = - Div( b j_par ) + Div( sigma_perp Grad_perp(phi) )
///                 - Div( nu Grad_perp(omega) ),   omega = Div( n m / B^2 Grad_perp(phi) )
///
/// The last term is the current due to the viscosity nu of the ions, as in the vorticity
/// equation. It damps structures of the size of a cell and leaves larger ones alone. A
/// sigma_perp that is large enough to do that also ties the potential of the closed
/// surfaces to that of their neighbours, and heats the plasma with the current it drives.
/// For n = 1e18 m^-3, 2.5 T, nu = 0.5 m^2/s and a scale of 5 mm the viscosity amounts to a
/// sigma_perp of 1e-5 S/m.
///
/// The capacitance C sets how fast the potential responds; it does not affect
/// the steady state. Compared with the vorticity equation (relax_potential,
/// vorticity) there are no fast electrostatic waves, which allows long implicit
/// timesteps, but the ion polarisation current is not represented, so
/// transients of the potential are not physical.
///
/// If fields:DivJextra is set (target_shadow), it is added to Div( b j_par ).
///
/// At the targets the current is the one set by the sheath component:
/// sum_i Z_i n_i v_i - n_e v_e at the target face.
///
/// Sets the electron parallel velocity and momentum from j_par. The electrons
/// must not evolve momentum. The force of the parallel electric field on the
/// ions must come from electron_force_balance:
///
///     [hermes]
///     components = ..., current_balance, sheath_boundary_simple, ...,
///                  electron_force_balance, ...
///     [electron_force_balance]
///     allow_phi = true
///     [<ion>]
///     parallel_electric_force = false
///
/// At the radial boundaries the potential has zero gradient, so no current flows
/// through them. The potential varies along them, following Ohm's law, so there
/// is an ExB flow through them. It is included by binormal_exb_drift with
/// vE_mode = potential.
/// Not included: diamagnetic and polarisation currents. On closed surfaces the
/// radial electric field therefore relaxes to zero.
struct CurrentBalance : public NamedComponent<CurrentBalance> {
  /// Options
  ///   - capacitance    C [F/m^3]. Default 1e-3 (about n m_i / (B L)^2)
  ///   - sigma_perp     Anomalous perpendicular conductivity [S/m]. Default 1e-5
  ///   - viscosity      Ion viscosity [m^2/s]. Default 0
  ///   - coulomb_log    Coulomb logarithm in sigma_par. Default 14
  ///   - thermal_force  Include the 0.71 Grad_par(Te) term? Default true
  ///   - current_limit  Limit |j_par| to this fraction of e n sqrt(Te/m_e), where the
  ///                    electrons are not collisional. Default 0 (no limit)
  ///   - outer_equipotential  1 where the outer radial boundary is an equipotential
  ///                    (a closed flux surface next to the domain) at a floating value, 0
  ///                    where phi has zero gradient. Can be a function of y. Default 0
  ///   - ending_lines   Name of a variable in the grid: the part of the field lines in a cell
  ///                    that end at targets on both sides before they reach the next cell, as in the
  ///                    shadow of target_shadow. No current flows from one such cell to the
  ///                    next: they are different lines. Default: none
  ///   - diagnose       Save the parallel current? Default false
  CurrentBalance(std::string name, Options& alloptions, Solver* solver);

  void finally(const Options& state) override;
  void outputVars(Options& state) override;

  static constexpr auto type = "current_balance";

private:
  Field3D phi;             ///< Potential, evolving [Tnorm]
  Field3D j_ylow, j_yhigh; ///< Parallel current at the lower and upper y faces

  BoutReal capacitance;        ///< Normalised C
  Field3D sigma_perp;          ///< Normalised perpendicular conductivity
  Field3D viscosity;           ///< Normalised ion viscosity
  bool viscous;                ///< Is viscosity > 0 somewhere?
  BoutReal sigma_factor;       ///< sigma_par = sigma_factor * Te^(3/2), normalised
  BoutReal thermal_coef;       ///< 0.71 or 0
  BoutReal current_limit;      ///< Fraction of e n sqrt(Te/m_e), or 0
  Field3D connected;           ///< Part of the field lines that go on to the next cell
  Field3D outer_equipotential; ///< 1 where the outer boundary is an equipotential
  bool diagnose;

  /// Sets
  /// - fields:phi
  /// - species:e:velocity, momentum, energy_source (Joule heating)
  void transform_impl(GuardedOptions& state) override;

  /// Zero gradient of phi into the targets, for the perpendicular current
  void setTargetGuards();
};

namespace {
RegisterComponent<CurrentBalance> registercomponentcurrentbalance;
}

#endif // CURRENT_BALANCE_H

#pragma once
#ifndef BINORMAL_EXB_DRIFT_H
#define BINORMAL_EXB_DRIFT_H

#include <map>
#include <string>
#include <vector>

#include <bout/field3d.hxx>
#include <bout/options.hxx>

#include "component.hxx"
#include "guarded_options.hxx"
#include "permissions.hxx"

/// Settings of a binormal ExB drift in a 1D island SOL model
///
/// In a stellarator island the field line pitch inside the island is
/// Theta = sin(theta_i) ~ 1e-3. With helical symmetry (d/d zeta = 0)
/// a binormal flux F_perp contributes to the 1D divergence like a
/// parallel flux F_perp / Theta. The binormal ExB velocity v_E therefore
/// acts as an additional parallel advection velocity
///
///     w = v_E / Theta
///
/// See Kriete et al., Nucl. Fusion 63 (2023) 026022, eqs (5) and (7).
///
/// v_E is either an input (mode constant), or set by the sheath potential
/// (mode sheath): the radial electric field in the SOL is E_r = phi / lambda,
/// where phi is the potential drop across the sheath and lambda its radial
/// decay length, so that
///
///     v_E = direction * phi / (B lambda)
///
/// with phi the zero-current (floating) sheath potential at the targets,
/// evaluated as in sheath_boundary_simple with the Bohm ion flux:
///
///     phi = Te ln( sqrt(Te / (2 pi me)) (1 - Ge) ne / sum_i Z_i n_i c_si )
///
/// in the cells next to the targets. v_E is uniform along the field line, so
/// that the drift remains incompressible in 1D; it follows the target
/// conditions in time.
struct BinormalExBSettings {
  Field3D W;                      ///< w = v_E / Theta, normalised to Cs0
  bool momentum_advection{false}; ///< Advect parallel momentum with the drift?
  bool energy_advection{false};   ///< Advect internal energy with the drift?

  /// How v_E is set
  /// (potential: from the 2D potential fields:phi; W is only used at the targets)
  enum class Mode { constant, sheath, potential };
  Mode mode{Mode::constant};

  /// Which target sheath potential sets v_E in sheath mode
  enum class Reference { mean, lower, upper };
  Reference reference{Reference::mean};

  // Sheath mode parameters
  Field3D inv_Theta_Cs0;     ///< 1 / (Theta Cs0) [s/m]: W = v_E * inv_Theta_Cs0
  BoutReal vE_per_volt{0.0}; ///< direction / (B lambda) [m/s per V]
  BoutReal secondary_electron_coef{0.0}; ///< Ge in the sheath potential
  BoutReal ion_polytropic{1.0};          ///< Ion polytropic index in the Bohm speed
  BoutReal Tnorm{1.0};                   ///< Temperature (potential) normalisation [eV]

  // Values from the last update() in sheath mode
  BoutReal vE{0.0};        ///< Binormal ExB velocity [m/s]
  BoutReal phi_lower{0.0}; ///< Sheath potential at the lower target [V]
  BoutReal phi_upper{0.0}; ///< Sheath potential at the upper target [V]

  /// Is v_E set by the plasma (sheath mode)?
  bool selfConsistent() const { return mode != Mode::constant; }

  /// In potential mode, set W from the potential fields:phi in `state`.
  /// In sheath mode, set v_E and W from the sheath potentials of the plasma in
  /// `state`. Does nothing in constant mode. Must be called on all processors
  /// (the target values are shared between processors).
  void update(GuardedOptions& state);

  /// State variables read by update(), for components that do not already
  /// read them. Empty in constant mode.
  std::vector<Permissions::VarRights> statePermissions() const;

  /// Energy flux through a target carried by the binormal_exb_drift component,
  /// for a species with temperature T, density n, parallel velocity vpar and
  /// mass `mass` at the sheath entrance, where the drift velocity is w:
  /// enthalpy 5/2 n T w (if energy is advected; internal energy 3/2 n T w in
  /// potential mode) plus kinetic energy
  /// 1/2 m n v_par^2 w (if momentum is advected).
  ///
  /// Sheath components subtract this from their heat flux, so that the total
  /// energy leaving through the target is the sheath heat flux.
  BoutReal targetEnergyFlux(BoutReal T, BoutReal n, BoutReal vpar, BoutReal mass,
                            BoutReal w) const {
    BoutReal flux = 0.0;
    if (energy_advection) {
      // In potential mode the ExB drift advects the internal energy 3/2 p
      flux += (mode == Mode::potential ? 1.5 : 2.5) * T * n * w;
    }
    if (momentum_advection) {
      flux += 0.5 * mass * vpar * vpar * n * w;
    }
    return flux;
  }
};

/// Read the binormal ExB drift settings from an options section
///
/// Reads:
///   - vE_mode             How v_E is set: "constant" (default; input vE),
///                         "sheath" (from the target sheath potentials) or
///                         "potential" (2D models: from the evolving potential
///                         fields:phi; no other drift options are needed)
///   - vE                  constant mode: Binormal ExB velocity [m/s]. Positive
///                         is towards increasing y (the upper target). Should
///                         be constant: a vE varying along y makes the drift
///                         compressible in 1D (the compensating radial ExB
///                         divergence of the incompressible 2D drift is not
///                         included).
///   - potential_decay_length  sheath mode: radial decay length lambda of the
///                         potential [m], so that E_r = phi / lambda
///   - vE_direction        sheath mode: +1 (default) for v_E towards the upper
///                         target, -1 towards the lower target
///   - B                   sheath mode: magnetic field [T]. Default Bnorm
///   - sheath_potential    sheath mode: "mean" (default) of the two targets,
///                         "lower" or "upper"
///   - secondary_electron_coef, sheath_ion_polytropic  sheath mode: as in
///                         sheath_boundary_simple. Defaults 0 and 1
///   - Theta               Field line pitch inside the island. May depend on y
///                         only on an island-poloidal grid (g^22 = Theta^2 with
///                         the same Theta); on a parallel-length grid
///                         (g_22 = 1) it must be constant.
///   - momentum_advection  Advect parallel momentum? Default true
///   - energy_advection    Advect internal energy? Default true
///
/// This is a free function so that sheath boundary components use exactly the
/// same settings as the drift component (they cannot read them from the state
/// without creating a circular dependency).
BinormalExBSettings readBinormalExBSettings(Options& options, const Options& units);

/// Binormal (island-poloidal) ExB drift for 1D stellarator SOL models
///
/// Adds, with w = v_E / Theta,
///
///     dn/dt          += - Div_par( n w )                         (ions)
///     d(m n v)/dt    += - Div_par( m n v_par w )                 (ions)
///     d(3/2 p)/dt    += - Div_par( 5/2 p w ) + w Grad_par(p)     (ions and electrons)
///
/// The ExB drift is the same for all charged species and is incompressible,
/// so in the interior the energy terms equal - Div_par(3/2 p w): the work term
/// w Grad(p) cancels part of the enthalpy flux. They are written in the same
/// form as the parallel advection in evolve_pressure so that the energy flux
/// through a target is the enthalpy flux 5/2 p w carried by the particles.
///
/// The fluxes are upwinded (Lax flux with wave speed |w|, MC-limited
/// reconstruction), and at sheath boundaries use the boundary (guard-cell
/// average) values set by the sheath component. The total particle flux
/// through a target is then n (v_par + w), which the generalised Bohm
/// condition in sheath_boundary_simple (option exb_drift) sets to +/- n c_s.
///
/// In 2D models with an evolving potential (vE_mode = potential) the evolve_*
/// components already contain the ExB drift in the interior, but with
/// bndry_flux = false no ExB flow through the boundaries. This component then
/// only adds that flow, through the targets and through the radial boundaries
/// (inflow brings the boundary values of the plasma). At the targets, with
///
///     w = - sqrt(g_22) g^11 g^23 / B^2 dphi/dx
///
/// (the ExB velocity along y divided by the pitch). The particle flux through a
/// target is n (v_par + w), as in 1D. The energy flux is 3/2 p w (+ kinetic),
/// the form in which evolve_pressure advects with the ExB drift.
///
/// The operators are written in terms of Div_par, so the component works
/// both on a grid in parallel length s_par (g_22 = 1, constant Theta) and on
/// a grid in island-poloidal length s_theta with g^22 = Theta^2, where
/// Div_par(n w) = d/ds_theta (n v_E) for any Theta(s_theta).
struct BinormalExBDrift : public NamedComponent<BinormalExBDrift> {
  ///
  /// # Inputs
  ///
  /// - <name>
  ///   - vE_mode             "constant" (default) or "sheath"; see
  ///                         readBinormalExBSettings for the sheath mode options
  ///   - vE                  Binormal ExB velocity [m/s] (constant mode)
  ///   - Theta               Field line pitch
  ///   - momentum_advection  Include the momentum advection term? Default true
  ///   - energy_advection    Include the energy advection term? Default true
  ///   - inner_axis          With vE_mode = potential: the inner boundary is a hole
  ///                         around an axis, which the flow crosses. Default false
  ///   - outer_reservoir     With vE_mode = potential: 1 where the plasma outside of the
  ///                         outer radial boundary has the boundary value, 0 where there is no
  ///                         such plasma, so that the flow brings in only what it carries out
  ///                         elsewhere at the same potential. Can be a function of y. Default 1
  ///   - diagnose            Save diagnostics? Default false
  ///
  BinormalExBDrift(std::string name, Options& alloptions, Solver* solver);

  void outputVars(Options& state) override;

  static constexpr auto type = "binormal_exb_drift";

private:
  BinormalExBSettings settings;
  Field3D abs_W;   ///< |w|, wave speed used in the Lax flux
  bool inner_axis; ///< Does the ExB flow cross the inner boundary (a hole at the axis)?
  Field3D outer_reservoir; ///< Is there plasma to flow in through the outer boundary?
  bool outer_streamlines;  ///< Is outer_reservoir set?
  std::map<std::string, Field3D> returned; ///< What flows in where there is no reservoir
  BoutReal returned_time;                  ///< When it was calculated
  bool diagnose;   ///< Save diagnostics?

  /// Diagnostics for each species: particle and energy sources due to the
  /// drift, and particle and energy flows through lower y cell faces
  std::map<std::string, Field3D> particle_source, particle_flow_ylow, energy_source,
      energy_flow_ylow;

  /// Sets
  /// - species
  ///   - <ion species>
  ///     - density_source
  ///     - momentum_source
  ///     - energy_source
  ///   - e
  ///     - energy_source
  ///
  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<BinormalExBDrift> registercomponentbinormalexbdrift;
}

#endif // BINORMAL_EXB_DRIFT_H

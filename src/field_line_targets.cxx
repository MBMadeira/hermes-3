#include "../include/field_line_targets.hxx"

#include <bout/constants.hxx>
#include <bout/utils.hxx>

#include <algorithm>
#include <cmath>

BoutReal FieldLineTargets::secondaryElectrons(BoutReal te_eV, BoutReal yield) {
  if (yield <= 0.0) {
    return 0.0;
  }
  // Fit to the average of the Young-Dekker curve, with a maximum of 1 at 300 eV
  return std::min(0.8, yield * 0.875 * (1. - std::exp(-std::pow(te_eV / 46.4, 1.035))));
}

namespace {
/// The targets at temperature x Te. Returns the heat that is needed minus the one that arrives
BoutReal heatBalance(const FieldLineTargets::Parameters& p, BoutReal n, BoutReal te,
                     BoutReal ti, const BoutReal* phi, BoutReal inv_length,
                     BoutReal ionised, BoutReal x, FieldLineTargets& r) {
  const BoutReal t = x * te;
  const BoutReal t_eV = t * p.temperature_eV;
  const BoutReal sqrt_x = std::sqrt(x);
  const BoutReal x_52 = x * x * sqrt_x;
  const BoutReal momentum = std::pow(1. - std::exp(-t_eV / 0.8), 2.1);
  const BoutReal cs = std::sqrt((te + ti) / p.Mi);

  // Particles. Loss rate = 2 Gamma / L
  const BoutReal loss0 = n * cs / sqrt_x * momentum * inv_length;
  const BoutReal f = std::max(1. - ionised / loss0, 0.0);
  const BoutReal ions = loss0 * (1. + 0.12 * f * f);

  // Sheath: electron loss without the potential drop, over the ion loss
  const BoutReal delta = FieldLineTargets::secondaryElectrons(t_eV, p.secondary_yield);
  const BoutReal random = (1. - delta) * std::sqrt(t / (TWOPI * p.Me)) / (cs * sqrt_x);
  const BoutReal floating = std::log(random); // phi_t / t without current
  const BoutReal presheath = (0.69 - 0.12 * f * f) * t;
  BoutReal y = floating;
  if (phi != nullptr) {
    // y = y0 - resist (1 - electrons / ions). The resistivity ~ T^(-3/2) is integrated
    // over the profile of T that conduction gives
    const BoutReal y0 = (*phi - 0.71 * (te - t) - presheath) / t;
    const BoutReal mean =
        x > 0.9999 ? 0.5 / (t * std::sqrt(t))
                   : 0.875 * (1. - x * x) / ((1. - x_52 * x) * te * std::sqrt(te));
    const BoutReal resist = p.resistance * mean * ions / (inv_length * inv_length) / t;
    // Newton from the left: the function rises and is concave
    y = std::min(y0, floating);
    for (int i = 0; i < 60; i++) {
      const BoutReal ratio = std::exp(floating - y);
      const BoutReal dy = -(y - y0 + resist * (1. - ratio)) / (1. + resist * ratio);
      y += dy;
      if (std::abs(dy) < 1e-12) {
        break;
      }
    }
    y = std::max(y, 0.0); // Not more than all electrons
  }

  r.temperature = t;
  r.convected = f;
  r.phi_target = y * t;
  r.ion_loss = ions;
  r.electron_loss = phi == nullptr ? ions : ions * std::exp(floating - y);
  // The field in front of the sheath takes energy from the electrons and gives it to the ions
  r.electron_energy =
      r.electron_loss * (2. * t / (1. - delta) + r.phi_target) + ions * presheath;
  r.ion_energy = ions * (2.5 * x * ti + 0.5 * x * (te + ti) - presheath);

  const BoutReal needed = r.electron_energy + r.ion_energy + ionised * p.ionisation_cost;
  const BoutReal convection = 2.5 * f * ions * (te + ti) * (7. + 2. * x_52) / 9.;
  const BoutReal conduction = p.conducted * inv_length * inv_length * te * te * te
                              * std::sqrt(te) * (1. - x_52 * x) * (3.1 + 3. * (1. - x));
  return needed - convection - conduction;
}
} // namespace

FieldLineTargets FieldLineTargets::solve(const Parameters& p, BoutReal n, BoutReal te,
                                         BoutReal ti, BoutReal nn, const BoutReal* phi,
                                         BoutReal inv_length) {
  FieldLineTargets result{};
  if (n <= 0.0) {
    result.temperature = te;
    return result;
  }
  // Ionisation: 3e-14 s^2 / (3 + s^2) m^3/s with s = Te / 10 eV
  const BoutReal s2 = SQ(te * p.temperature_eV / 10.);
  const BoutReal ionised = n * std::max(nn, 0.0) * 3e-14 / p.ionisation * s2 / (3. + s2);

  auto balance = [&](BoutReal x) {
    return heatBalance(p, n, te, ti, phi, inv_length, ionised, x, result);
  };

  // The highest temperature that fits. At x = 1 nothing is conducted
  const BoutReal lowest = std::min(0.3 / (te * p.temperature_eV), 0.5);
  BoutReal high = 1.0;
  BoutReal f_high = balance(high);
  if (f_high <= 0.0) { // More is carried than needed: no gradient
    return result;
  }
  BoutReal low = high;
  BoutReal f_low = f_high;
  for (BoutReal step = 0.02; f_low > 0.0; step *= 2.) {
    if (low <= lowest) {
      return result; // Detached. The losses are small there
    }
    high = low;
    f_high = f_low;
    low = std::max(low - std::min(step, 0.2 * (low + 0.2)), lowest);
    f_low = balance(low);
  }
  // Regula falsi with the correction of Anderson and Bjorck
  int side = 0;
  for (int i = 0; i < 100; i++) {
    const BoutReal x = (low * f_high - high * f_low) / (f_high - f_low);
    const BoutReal fx = balance(x);
    if (fx > 0.0) {
      const bool done = high - x < 1e-13;
      if (side == 1) {
        const BoutReal m = 1. - fx / f_high;
        f_low *= m > 0. ? m : 0.5;
      }
      high = x;
      f_high = fx;
      side = 1;
      if (done) {
        break;
      }
    } else if (fx < 0.0) {
      const bool done = x - low < 1e-13;
      if (side == -1) {
        const BoutReal m = 1. - fx / f_low;
        f_high *= m > 0. ? m : 0.5;
      }
      low = x;
      f_low = fx;
      side = -1;
      if (done) {
        break;
      }
    } else {
      break;
    }
  }
  return result;
}

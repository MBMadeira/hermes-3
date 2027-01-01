#include "../include/ending_lines.hxx"

#include "../include/component.hxx"
#include "../include/guarded_options.hxx"
#include "../include/hermes_build_config.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/permissions.hxx"

#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/fv_ops.hxx>
#include <bout/globals.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>

#include <algorithm>
#include <cmath>
#include <string>

using bout::globals::mesh;

EndingLines::EndingLines(std::string name, Options& alloptions, Solver*)
    : NamedComponent(name, {
                               readOnly("fastest_wave"),
                               readOnly("species:{all}:{inputs}"),
                               readWrite("species:{ion}:density_source"),
                               readWrite("species:{ion}:momentum_source"),
                               readWrite("species:{all}:energy_source"),
                           }) {
  auto& options = alloptions[name];
  ion = options["ion"].doc("Ion species").withDefault<std::string>("d+");
  substitutePermissions("ion", {ion});
  substitutePermissions("all", {ion, "e"});
  substitutePermissions("inputs", {"density", "velocity", "pressure", "temperature",
                                   "kappa_par", "AA"});

  const auto part_name = options["part"]
                             .doc("Grid variable with the part of the field lines in a "
                                  "cell that end on both sides before the next cell")
                             .withDefault<std::string>("shadow_part");
  Field2D part;
  if (mesh->get(part, part_name) != 0) {
    throw BoutException("ending_lines: '{}' is not in the grid", part_name);
  }
  mesh->communicate(part);
  if (mesh->LocalNz != 1) {
    throw BoutException("ending_lines is only for 2D (nz = 1)");
  }
  blocked = zeroFrom(Field3D(part));
  for (int x = mesh->xstart; x <= mesh->xend; x++) {
    if (!mesh->periodicY(x)) {
      throw BoutException("ending_lines is only for closed surfaces");
    }
    for (int y = mesh->ystart - 1; y <= mesh->yend; y++) {
      blocked(x, y, 0) = std::max(part(x, y), part(x, y + 1));
    }
  }
}

namespace {
/// Values at the two sides of the face between y and y + 1, as in FV::Div_par_mod
struct Face {
  BoutReal lower, upper;
  Face(const Field3D& f, int x, int y) {
    hermes::Limiter cellboundary;
    FV::Stencil1D a{.c = f(x, y, 0), .m = f(x, y - 1, 0), .p = f(x, y + 1, 0)};
    FV::Stencil1D b{.c = f(x, y + 1, 0), .m = f(x, y, 0), .p = f(x, y + 2, 0)};
    cellboundary(a);
    cellboundary(b);
    lower = a.R;
    upper = b.L;
  }
};
} // namespace

void EndingLines::transform_impl(GuardedOptions& state) {
  GuardedOptions ions = state["species"][ion];
  GuardedOptions electrons = state["species"]["e"];
  const Field3D wave = get<Field3D>(state["fastest_wave"]);
  const Field3D N = get<Field3D>(ions["density"]);
  const Field3D Vi = get<Field3D>(ions["velocity"]);
  const BoutReal Mi = get<BoutReal>(ions["AA"]);

  const auto* coord = mesh->getCoordinates();
  const auto& J = coord->J();
  const auto& g_22 = coord->g_22();
  const auto& dy = coord->dy();

  // What the faces with ending lines have carried too much. f: flow per area towards larger y
  Field3D density = zeroFrom(N);
  Field3D momentum = zeroFrom(N);
  auto put_back = [&](Field3D& to, int x, int y, BoutReal f) {
    const BoutReal area = 0.5
                          * (J(x, y, 0) / sqrt(g_22(x, y, 0))
                             + J(x, y + 1, 0) / sqrt(g_22(x, y + 1, 0)));
    if (y >= mesh->ystart) {
      to(x, y, 0) += f * area / (J(x, y, 0) * dy(x, y, 0));
    }
    if (y < mesh->yend) {
      to(x, y + 1, 0) -= f * area / (J(x, y + 1, 0) * dy(x, y + 1, 0));
    }
  };
  auto all_faces = [&](auto&& function) {
    for (int x = mesh->xstart; x <= mesh->xend; x++) {
      for (int y = mesh->ystart - 1; y <= mesh->yend; y++) {
        if (blocked(x, y, 0) > 0.0) {
          function(x, y, blocked(x, y, 0));
        }
      }
    }
  };
  auto speed = [&](const Field3D& V, int x, int y) {
    return std::max({wave(x, y, 0), wave(x, y + 1, 0), std::abs(V(x, y, 0)),
                     std::abs(V(x, y + 1, 0))});
  };

  all_faces([&](int x, int y, BoutReal part) {
    const BoutReal a = speed(Vi, x, y);
    const Face n(N, x, y);
    const Face v(Vi, x, y);
    const BoutReal lower = 0.5 * n.lower * (v.lower + a);
    const BoutReal upper = 0.5 * n.upper * (v.upper - a);
    put_back(density, x, y, part * (lower + upper));
    put_back(momentum, x, y, part * Mi * (lower * v.lower + upper * v.upper));
  });

  for (const std::string& name : {ion, std::string("e")}) {
    GuardedOptions species = state["species"][name];
    const Field3D P = get<Field3D>(species["pressure"]);
    const Field3D T = get<Field3D>(species["temperature"]);
    const Field3D V = get<Field3D>(species["velocity"]);
    const Field3D kappa = get<Field3D>(species["kappa_par"]);
    Field3D energy = zeroFrom(N);
    all_faces([&](int x, int y, BoutReal part) {
      const BoutReal a = speed(V, x, y);
      const Face p(P, x, y);
      const Face v(V, x, y);
      // Conduction as in Div_par_K_Grad_par_mod. The same flux per area for J / sqrt(g_22) constant along y
      const BoutReal area = 0.5
                            * (J(x, y, 0) / sqrt(g_22(x, y, 0))
                               + J(x, y + 1, 0) / sqrt(g_22(x, y + 1, 0)));
      const BoutReal conducted =
          -0.5 * (kappa(x, y, 0) + kappa(x, y + 1, 0)) * 0.5
          * (J(x, y, 0) + J(x, y + 1, 0)) * 2. * (T(x, y + 1, 0) - T(x, y, 0))
          / (dy(x, y, 0) + dy(x, y + 1, 0))
          / (0.5 * (g_22(x, y, 0) + g_22(x, y + 1, 0))) / area;
      put_back(energy, x, y,
               part
                   * (1.25 * (p.lower * (v.lower + a) + p.upper * (v.upper - a))
                      + conducted));
      // The pressure on the other side of a target does not act
      const BoutReal half = 0.5 * part * (P(x, y + 1, 0) - P(x, y, 0));
      for (const int yc : {y, y + 1}) {
        if (yc >= mesh->ystart and yc <= mesh->yend) {
          const BoutReal gradient = half / (dy(x, yc, 0) * sqrt(g_22(x, yc, 0)));
          momentum(x, yc, 0) += gradient;
          energy(x, yc, 0) -= V(x, yc, 0) * gradient;
        }
      }
    });
    add(species["energy_source"], energy);
  }
  add(ions["density_source"], density);
  add(ions["momentum_source"], momentum);
}

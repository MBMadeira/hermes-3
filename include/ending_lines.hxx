#pragma once
#ifndef ENDING_LINES_H
#define ENDING_LINES_H

#include "component.hxx"

#include <bout/field3d.hxx>

#include <string>

/// Field lines that end on both sides before the next cell, in a 2D model with an average over the
/// toroidal angle (see target_shadow.hxx).
///
/// In a cell in the shadow of the targets a part p of the field lines connects two targets; the
/// rest comes from and goes to the neighbouring cells. Only the lines that are connected in both
/// cells, 1 - max(p), carry something through the face between them: particles, momentum, heat and
/// pressure. The operators of the species do not know that. This component calculates their fluxes
/// along the field again and takes away the part that does not exist. What ends at the targets there
/// is a loss in target_shadow (option `ending_lines` there).
///
/// Without this, plasma flows through the shadow from one side to the other, and it becomes up to 10 times
/// denser than in a model with the targets where they are.
///
/// Must come after the species, sound_speed, electron_force_balance and braginskii_conduction. Only
/// for closed surfaces (periodic y), and for singly charged ions.
struct EndingLines : public NamedComponent<EndingLines> {
  /// Options
  ///   - part      Grid variable with p. Default shadow_part
  ///   - ion       Name of the ion species. Default d+
  EndingLines(std::string name, Options& alloptions, Solver*);

  static constexpr auto type = "ending_lines";

private:
  std::string ion;
  Field3D blocked; ///< max(p) at the face between y and y + 1

  void transform_impl(GuardedOptions& state) override;
};

namespace {
RegisterComponent<EndingLines> registercomponentendinglines;
}

#endif // ENDING_LINES_H

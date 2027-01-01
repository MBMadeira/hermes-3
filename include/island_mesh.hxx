#pragma once
#ifndef ISLAND_MESH_H
#define ISLAND_MESH_H

#if __has_include("../external/BOUT-dev/src/mesh/impls/bout/boutmesh.hxx")
#include "../external/BOUT-dev/src/mesh/impls/bout/boutmesh.hxx"

/// Mesh for a magnetic island with the plasma on both sides of its separatrix
///
/// x is the flux from the O-point and y the angle around it, from one X-point to the other on the
/// first half of the grid (the side of the confined plasma), and back on the second half (the side of
/// the wall). Inside the separatrix (x index < `ix_separatrix` in the grid file, counted with the
/// guard cells) y is periodic, as in BoutMesh with ixseps1 = nx. Outside of it the two halves
/// have nothing to do with each other. Each is periodic by itself: at the X-point the next
/// island of the chain begins, which is the same as this one.
///
/// BoutMesh has no such topology: at the separatrix of a tokamak the plasma on closed surfaces is on
/// one side only.
///
/// Needs an even number of processors in y. Input:
///
///   NXPE = 1
///   [mesh]
///   type = island
class IslandMesh : public BoutMesh {
public:
  IslandMesh(GridDataSource* source, Options* options = nullptr)
      : BoutMesh(source, options) {}

  int load() override;

  MPI_Comm getYcomm(int xpos) const override;
  bool firstY(int xpos) const override;
  bool lastY(int xpos) const override;

private:
  int ix_separatrix{0};              ///< First x index outside of the separatrix
  MPI_Comm comm_half{MPI_COMM_NULL}; ///< Processors in y on this half

  bool outside(int xpos) const;
};

namespace {
const RegisterMesh<IslandMesh> register_island_mesh{"island"};
}

#endif
#endif // ISLAND_MESH_H

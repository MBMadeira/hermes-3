#include "../include/island_mesh.hxx"

#ifdef __has_include
#if __has_include("../external/BOUT-dev/src/mesh/impls/bout/boutmesh.hxx")

#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>

int IslandMesh::load() {
  const int status = BoutMesh::load();
  if (status != 0) {
    return status;
  }
  get(ix_separatrix, "ix_separatrix", GlobalNx);
  if (ix_separatrix >= GlobalNx) {
    return status; // Nothing outside
  }
  if (ix_separatrix >= GlobalNx - 2 * xstart) {
    throw BoutException("mesh:type = island: too few cells outside of the separatrix");
  }
  if (getNYPE() % 2 != 0) {
    throw BoutException("mesh:type = island needs an even number of processors in y, "
                        "not {:d}",
                        getNYPE());
  }
  const int ny = GlobalNyNoBoundaries;
  for (const int start : {0, ny / 2}) {
    // Up to the last x index, which set_connection counts without guard cells
    set_connection(start + ny / 2 - 1, start, ix_separatrix, GlobalNx - 2 * xstart);
  }
  const bool second = 2 * getYProcIndex() >= getNYPE();
  MPI_Comm_split(BoutMesh::getYcomm(0), second ? 1 : 0, getYProcIndex(), &comm_half);
  return status;
}

bool IslandMesh::outside(int xpos) const {
  return getGlobalXIndex(xpos) >= ix_separatrix and comm_half != MPI_COMM_NULL;
}

MPI_Comm IslandMesh::getYcomm(int xpos) const {
  return outside(xpos) ? comm_half : BoutMesh::getYcomm(xpos);
}

bool IslandMesh::firstY(int xpos) const {
  return outside(xpos) ? 2 * getYProcIndex() % getNYPE() == 0 : BoutMesh::firstY(xpos);
}

bool IslandMesh::lastY(int xpos) const {
  return outside(xpos) ? 2 * (getYProcIndex() + 1) % getNYPE() == 0
                       : BoutMesh::lastY(xpos);
}

#endif
#endif

#pragma once
#include "mfem.hpp"

// Square [0, L]^2 with n x n cells (triangles: each quad cut in two).
// edge_refs > 0 refines the cells touching the boundary edge_refs times; each
// pass refines the current (already thinner) boundary layer, so the mesh is
// graded towards the walls: the cells next to the walls have size h / 2^edge_refs.
// Quads get hanging nodes (non-conforming mesh); triangles stay conforming.
mfem::Mesh MakeSquareMesh(int n, double L, mfem::Element::Type type,
                          int edge_refs = 0);

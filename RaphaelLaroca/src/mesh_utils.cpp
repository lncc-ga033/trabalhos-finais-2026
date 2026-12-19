#include "mesh_utils.hpp"

using namespace mfem;

// True if any vertex of element e lies on the boundary of [0, L]^2.
static bool TouchesBoundary(Mesh &mesh, int e, double L)
{
   const double tol = 1e-12 * L;
   Array<int> verts;
   mesh.GetElementVertices(e, verts);
   for (int v : verts)
   {
      const double *x = mesh.GetVertex(v);
      for (int d = 0; d < 2; d++)
      {
         if (x[d] < tol || x[d] > L - tol) { return true; }
      }
   }
   return false;
}

Mesh MakeSquareMesh(int n, double L, Element::Type type, int edge_refs)
{
   Mesh mesh = Mesh::MakeCartesian2D(n, n, type, /*generate_edges=*/true, L, L);

   for (int r = 0; r < edge_refs; r++)
   {
      Array<int> marked;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
         if (TouchesBoundary(mesh, e, L)) { marked.Append(e); }
      }
      mesh.GeneralRefinement(marked);
   }
   return mesh;
}

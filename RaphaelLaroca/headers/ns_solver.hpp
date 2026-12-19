#pragma once
#include "mfem.hpp"
#include <memory>

// Incremental pressure-projection solver for the 2D incompressible
// Navier-Stokes equations with Taylor-Hood elements (P_k velocity, P_{k-1}
// pressure) and Dirichlet velocity data on the whole boundary.
class ProjectionNS
{
public:
   ProjectionNS(mfem::Mesh &mesh, int order, double nu, double dt,
                mfem::VectorCoefficient &u_bc);

   void SetInitialCondition(mfem::VectorCoefficient &u0, mfem::Coefficient &p0);
   void EnforceBoundaryConditions(mfem::GridFunction &v, double t);

   // Advance one step of size dt, ending at time t_new.
   void Step(double t_new);

   mfem::GridFunction &Velocity() { return u; }
   mfem::GridFunction &Pressure() { return p; }
   mfem::FiniteElementSpace &VelocitySpace() { return fes_v; }
   mfem::FiniteElementSpace &ScalarVelocitySpace() { return fes_s; }
   mfem::FiniteElementSpace &PressureSpace() { return fes_p; }

private:
   double nu, dt;
   int nsteps = 0;
   mfem::VectorCoefficient &u_bc;

   mfem::H1_FECollection fec_u, fec_p;
   mfem::FiniteElementSpace fes_v;   // vector P_k (byNODES: [ux; uy])
   mfem::FiniteElementSpace fes_s;   // scalar P_k, one velocity component
   mfem::FiniteElementSpace fes_p;   // scalar P_{k-1}

   mfem::Array<int> ess_bdr, vel_ess_tdofs, p_pin;

   mfem::GridFunction u, u_tilde, u_star, p, phi;
   mfem::VectorGridFunctionCoefficient u_star_coef;

   // Time-independent operators.
   mfem::BilinearForm mass_s;        // scalar velocity mass (for RHS)
   mfem::BilinearForm mass_bc;       // same, with Dirichlet rows eliminated
   mfem::BilinearForm lap_p;         // pressure Laplacian, one dof pinned
   mfem::MixedBilinearForm grad;     // (grad p, v)
   mfem::MixedBilinearForm div;      // (div u, q)

   mfem::SparseMatrix M_bc, L_p, A_mom;
   mfem::UMFPackSolver mass_solver, lap_solver, mom_solver;

   mfem::ConstantCoefficient nu_coef, mass_coef;
   std::unique_ptr<mfem::BilinearForm> mom;
};

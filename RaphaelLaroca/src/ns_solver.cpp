#include "ns_solver.hpp"

using namespace mfem;

ProjectionNS::ProjectionNS(Mesh &mesh, int order, double nu_, double dt_,
                           VectorCoefficient &u_bc_)
   : nu(nu_), dt(dt_), u_bc(u_bc_),
     fec_u(order, mesh.Dimension()), fec_p(order - 1, mesh.Dimension()),
     fes_v(&mesh, &fec_u, mesh.Dimension(), Ordering::byNODES),
     fes_s(&mesh, &fec_u),
     fes_p(&mesh, &fec_p),
     u(&fes_v), u_tilde(&fes_v), u_star(&fes_v),
     p(&fes_p), phi(&fes_p),
     u_star_coef(&u_star),
     mass_s(&fes_s), mass_bc(&fes_s), lap_p(&fes_p),
     grad(&fes_p, &fes_v), div(&fes_v, &fes_p),
     nu_coef(nu), mass_coef(1.0 / dt)
{
   MFEM_VERIFY(order >= 2, "Taylor-Hood needs velocity order >= 2");

   // Dirichlet velocity on every boundary attribute.
   ess_bdr.SetSize(mesh.bdr_attributes.Max());
   ess_bdr = 1;
   fes_s.GetEssentialTrueDofs(ess_bdr, vel_ess_tdofs);

   // Pure Neumann pressure problem: pin dof 0 to remove the constant mode.
   p_pin.Append(0);

   mass_s.AddDomainIntegrator(new MassIntegrator);
   mass_s.Assemble();
   mass_s.Finalize();

   mass_bc.AddDomainIntegrator(new MassIntegrator);
   mass_bc.Assemble();
   mass_bc.FormSystemMatrix(vel_ess_tdofs, M_bc);
   mass_solver.SetOperator(M_bc);

   lap_p.AddDomainIntegrator(new DiffusionIntegrator);
   lap_p.Assemble();
   lap_p.FormSystemMatrix(p_pin, L_p);
   lap_solver.SetOperator(L_p);

   grad.AddDomainIntegrator(new GradientIntegrator);
   grad.Assemble();
   grad.Finalize();

   div.AddDomainIntegrator(new VectorDivergenceIntegrator);
   div.Assemble();
   div.Finalize();

   u = 0.0; u_tilde = 0.0; u_star = 0.0; p = 0.0; phi = 0.0;
}

void ProjectionNS::SetInitialCondition(VectorCoefficient &u0, Coefficient &p0)
{
   u.ProjectCoefficient(u0);
   p.ProjectCoefficient(p0);
   EnforceBoundaryConditions(u, 0.0);   // make u consistent with the BC
   nsteps = 0;
}

void ProjectionNS::EnforceBoundaryConditions(GridFunction &v, double t)
{
   u_bc.SetTime(t);
   v.ProjectBdrCoefficient(u_bc, ess_bdr);   // writes only boundary dofs
}

void ProjectionNS::Step(double t_new)
{
   const int ns = fes_s.GetVSize();

   // linearization. advect with the previous velocity
   u_star = u;


   mom.reset(new BilinearForm(&fes_s)); //momentum reset, we init a new liniar form
   mom->AddDomainIntegrator(new MassIntegrator(mass_coef)); //add the mass term
   mom->AddDomainIntegrator(new DiffusionIntegrator(nu_coef)); //add the diff term
   mom->AddDomainIntegrator(new ConvectionIntegrator(u_star_coef)); //add the advection term, with our delayed term
   mom->Assemble();

   Vector Gp(fes_v.GetVSize()); //gradient of pressure, since we are solving for the diff, we throw this to the RHS. If first step, this is just zero and we solve chorin's std form
   grad.Mult(p, Gp);

   EnforceBoundaryConditions(u_tilde, t_new); //enforce our BC on the current time

   // ---- 1. Momentum: (u~ - u^n)/dt + u^n.grad u~ - nu lap u~ = -grad p^n ----
   Vector rhs(ns), X, B;
   for (int i = 0; i < 2; i++)
   {
      GridFunction ut_i; ut_i.MakeRef(&fes_s, u_tilde, i * ns);
      GridFunction un_i; un_i.MakeRef(&fes_s, u,       i * ns);
      Vector Gp_i(Gp.GetData() + i * ns, ns);

      mass_s.Mult(un_i, rhs);
      rhs *= 1.0 / dt;
      rhs -= Gp_i;

      mom->FormLinearSystem(vel_ess_tdofs, ut_i, rhs, A_mom, X, B);
      if (i == 0) { mom_solver.SetOperator(A_mom); }
      mom_solver.Mult(B, X);
      mom->RecoverFEMSolution(X, rhs, ut_i);
   }

   // ---- 2. Pressure increment: lap phi = div(u~)/dt ----
   Vector rhs_p(fes_p.GetVSize());
   div.Mult(u_tilde, rhs_p);
   rhs_p *= -1.0 / dt;
   phi = 0.0;
   lap_p.FormLinearSystem(p_pin, phi, rhs_p, L_p, X, B);
   lap_solver.Mult(B, X);
   lap_p.RecoverFEMSolution(X, rhs_p, phi);

   // ---- 3. Projection: u = u~ - dt grad phi, p += phi ----
   Vector Gphi(fes_v.GetVSize());
   grad.Mult(phi, Gphi);

   u = u_tilde;
   for (int i = 0; i < 2; i++)
   {
      GridFunction u_i;  u_i.MakeRef(&fes_s, u,       i * ns);
      GridFunction ut_i; ut_i.MakeRef(&fes_s, u_tilde, i * ns);
      Vector Gphi_i(Gphi.GetData() + i * ns, ns);

      mass_s.Mult(ut_i, rhs);
      rhs.Add(-dt, Gphi_i);

      mass_bc.FormLinearSystem(vel_ess_tdofs, u_i, rhs, M_bc, X, B);
      mass_solver.Mult(B, X);
      mass_bc.RecoverFEMSolution(X, rhs, u_i);
   }

   p += phi;
   nsteps++;
}

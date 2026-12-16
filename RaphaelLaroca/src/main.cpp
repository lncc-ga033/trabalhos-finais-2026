// 2D incompressible Navier-Stokes, Taylor-Hood pressure projection.
//   -e tgv     Taylor-Green vortex: spatial convergence study
//   -e cavity  Lid-driven cavity: time-marched, frames written for ParaView
#include "mfem.hpp"
#include "ldc.hpp"
#include "mesh_utils.hpp"
#include "ns_solver.hpp"
#include "taylor_green.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/stat.h>
#include <vector>

using namespace mfem;

struct Options
{
   std::string experiment = "tgv";
   int order = 2;            // velocity order k (pressure k-1)
   double Re = 100.0;
   double dt = 0.01;
   double t_final = -1.0;    // <0: experiment default (TGV 1, cavity 60)
   int n = -1;               // <0: experiment default (TGV 8, cavity 64)
   int edge_refs = 0;        // refinements of the cells touching the walls
   int levels = 4;           // TGV: number of meshes n, 2n, 4n, ...
   int samples = 101;        // TGV: grid points per side of the sampled CSV
   bool paraview = false;    // TGV: ParaView output of the finest mesh
   int frame_every = 50;     // cavity: steps between frames
   std::string out_dir = "results";
};

// Samples velocity and pressure on a regular m x m grid over [0, L]^2 and
// writes "x,y,u,v,p" rows (row-major in y, then x) for plotting.
static void WriteSampledSolution(const std::string &file, Mesh &mesh,
                                 GridFunction &u, GridFunction &p,
                                 double L, int m)
{
   DenseMatrix pts(2, m * m);
   for (int j = 0; j < m; j++)
      for (int i = 0; i < m; i++)
      {
         pts(0, j * m + i) = L * i / (m - 1);
         pts(1, j * m + i) = L * j / (m - 1);
      }
   Array<int> elems;
   Array<IntegrationPoint> ips;
   mesh.FindPoints(pts, elems, ips);

   std::ofstream out(file);
   out.precision(10);
   out << "x,y,u,v,p\n";
   Vector uv(2);
   for (int k = 0; k < m * m; k++)
   {
      MFEM_VERIFY(elems[k] >= 0, "sample point outside the mesh");
      u.GetVectorValue(elems[k], ips[k], uv);
      out << pts(0, k) << ',' << pts(1, k) << ',' << uv(0) << ',' << uv(1)
          << ',' << p.GetValue(elems[k], ips[k]) << '\n';
   }
}

// One frame as a legacy VTK file (each cell subdivided `ref` times so the
// high-order fields are resolved). Numbered files in one folder are loaded
// by ParaView as a time series.
static void WriteVTKFrame(const std::string &file, Mesh &mesh,
                          GridFunction &u, GridFunction &p, int ref)
{
   std::ofstream out(file);
   out.precision(8);
   mesh.PrintVTK(out, ref);
   u.SaveVTK(out, "velocity", ref);
   p.SaveVTK(out, "pressure", ref);
}

// ============================================================
// Lid-driven cavity
// ============================================================
static int RunCavity(const Options &o)
{
   const int n = o.n > 0 ? o.n : 64;
   const double t_final = o.t_final > 0 ? o.t_final : 60.0;

   Mesh mesh = MakeSquareMesh(n, 1.0, Element::QUADRILATERAL, o.edge_refs);

   VectorFunctionCoefficient u_bc(2, lid);
   ProjectionNS ns(mesh, o.order, 1.0 / o.Re, o.dt, u_bc);

   Vector zero(2);
   zero = 0.0;
   VectorConstantCoefficient u0(zero);
   ConstantCoefficient p0(0.0);
   ns.SetInitialCondition(u0, p0);

   // All frames of this run in one folder: proc0001.vtk, proc0002.vtk, ...
   const std::string run_dir = o.out_dir + "/ldc_n" + std::to_string(n) +
                               "_er" + std::to_string(o.edge_refs);
   mkdir(o.out_dir.c_str(), 0755);
   mkdir(run_dir.c_str(), 0755);

   std::ofstream times(run_dir + "/frames.csv");
   times << "frame,step,time\n";
   int frame = 0;
   auto save = [&](int step, double t)
   {
      char name[32];
      std::snprintf(name, sizeof(name), "/proc%04d.vtk", ++frame);
      WriteVTKFrame(run_dir + name, mesh, ns.Velocity(), ns.Pressure(),
                    o.order);
      times << frame << ',' << step << ',' << t << '\n';
   };

   std::printf("Cavity: Re = %g, Q%d/Q%d, %d elements (n = %d, edge refs = %d),"
               " dt = %g, T = %g\n", o.Re, o.order, o.order - 1, mesh.GetNE(),
               n, o.edge_refs, o.dt, t_final);

   double t = 0.0;
   int k = 0;
   while (t < t_final - 1e-12)
   {
      k++;
      t = std::min(k * o.dt, t_final);
      ns.Step(t);
      if (k % o.frame_every == 0) { save(k, t); }
   }
   if (k % o.frame_every != 0) { save(k, t); }   // final state

   std::printf("Wrote %d frames to %s\n", frame, run_dir.c_str());
   return 0;
}

// ============================================================
// Taylor-Green vortex
// ============================================================
struct Errors { int n; double h, u_l2, u_h1, p_l2; };

static int RunTaylorGreen(const Options &o)
{
   const int n0 = o.n > 0 ? o.n : 8;
   const double t_final = o.t_final > 0 ? o.t_final : 1.0;
   const double L = 2.0 * M_PI;
   const int nt = (int) std::lround(t_final / o.dt);
   const int order = o.order;

   TaylorGreen tg{1.0 / o.Re};

   VectorFunctionCoefficient u_exact(2, [&](const Vector &x, real_t t, Vector &u)
   { tg.Velocity(x, t, u); });
   FunctionCoefficient p_exact([&](const Vector &x, real_t t)
   { return tg.Pressure(x, t); });
   VectorFunctionCoefficient du_exact[2] =
   {
      VectorFunctionCoefficient(2, [&](const Vector &x, real_t t, Vector &g)
      { tg.VelocityGrad(0, x, t, g); }),
      VectorFunctionCoefficient(2, [&](const Vector &x, real_t t, Vector &g)
      { tg.VelocityGrad(1, x, t, g); })
   };

   mkdir(o.out_dir.c_str(), 0755);
   std::vector<Errors> errs;

   for (int l = 0; l < o.levels; l++)
   {
      const int n = n0 << l;
      Mesh mesh = MakeSquareMesh(n, L, Element::TRIANGLE, o.edge_refs);

      ProjectionNS ns(mesh, order, 1.0 / o.Re, o.dt, u_exact);
      u_exact.SetTime(0.0);
      p_exact.SetTime(0.0);
      ns.SetInitialCondition(u_exact, p_exact);

      for (int s = 1; s <= nt; s++) { ns.Step(s * o.dt); }

      // Errors at t_final.
      const double t = nt * o.dt;
      u_exact.SetTime(t);
      p_exact.SetTime(t);
      for (auto &c : du_exact) { c.SetTime(t); }

      GridFunction &u = ns.Velocity();
      const double u_l2 = u.ComputeL2Error(u_exact);

      double h1sq = 0.0;
      const int nsv = ns.ScalarVelocitySpace().GetVSize();
      for (int i = 0; i < 2; i++)
      {
         GridFunction u_i;
         u_i.MakeRef(&ns.ScalarVelocitySpace(), u, i * nsv);
         const double e = u_i.ComputeGradError(&du_exact[i]);
         h1sq += e * e;
      }

      // Pressure is defined up to a constant: remove its mean value
      // (the exact pressure has zero mean on [0, 2pi]^2).
      GridFunction p = ns.Pressure();
      ConstantCoefficient one(1.0);
      LinearForm mean_form(&ns.PressureSpace());
      mean_form.AddDomainIntegrator(new DomainLFIntegrator(one));
      mean_form.Assemble();
      p -= (mean_form * p) / (L * L);
      const double p_l2 = p.ComputeL2Error(p_exact);

      // h is the coarse cell size; with edge refinement the wall cells are
      // smaller, so the rates refer to the coarse (interior) cell size.
      errs.push_back({n, L / n, u_l2, std::sqrt(h1sq), p_l2});
      std::printf("n = %4d (%d steps) done\n", n, nt);

      if (l == o.levels - 1)
      {
         WriteSampledSolution(o.out_dir + "/tg_solution.csv", mesh, u,
                              ns.Pressure(), L, o.samples);

         if (o.paraview)
         {
            ParaViewDataCollection pv("TaylorGreen", &mesh);
            pv.SetPrefixPath("ParaView");
            pv.SetLevelsOfDetail(order);
            pv.SetHighOrderOutput(true);
            pv.RegisterField("velocity", &u);
            pv.RegisterField("pressure", &ns.Pressure());
            pv.SetTime(t);
            pv.Save();
         }
      }
   }

   std::printf("\nTaylor-Green, Re = %g, P%d/P%d, dt = %g, T = %g\n",
               o.Re, order, order - 1, o.dt, nt * o.dt);
   std::printf("%10s %12s %6s %12s %6s %12s %6s\n",
               "h", "|u|_L2", "rate", "|u|_H1", "rate", "|p|_L2", "rate");
   for (size_t i = 0; i < errs.size(); i++)
   {
      const Errors &e = errs[i];
      auto rate = [&](double Errors::*f)
      {
         return i == 0 ? 0.0 : std::log(errs[i - 1].*f / e.*f) /
                std::log(errs[i - 1].h / e.h);
      };
      std::printf("%10.4e %12.4e %6.2f %12.4e %6.2f %12.4e %6.2f\n",
                  e.h, e.u_l2, rate(&Errors::u_l2), e.u_h1, rate(&Errors::u_h1),
                  e.p_l2, rate(&Errors::p_l2));
   }
   std::printf("Expected for P%d/P%d: %d, %d, %d\n",
               order, order - 1, order + 1, order, order);

   const std::string csv_name =
      o.out_dir + "/tg_convergence_k=" + std::to_string(order) + ".csv";
   std::ofstream csv(csv_name);
   csv.precision(10);
   csv << "n,h,u_l2,u_h1,p_l2\n";
   for (const Errors &e : errs)
   {
      csv << e.n << ',' << e.h << ',' << e.u_l2 << ',' << e.u_h1 << ','
          << e.p_l2 << '\n';
   }
   std::printf("\nWrote %s and %s/tg_solution.csv\n", csv_name.c_str(),
               o.out_dir.c_str());
   return 0;
}

int main(int argc, char *argv[])
{
   Options o;
   const char *experiment = "tgv";
   const char *out_dir = "results";

   OptionsParser args(argc, argv);
   args.AddOption(&experiment, "-e", "--experiment", "tgv | cavity.");
   args.AddOption(&o.order, "-k", "--order", "Velocity order (pressure k-1).");
   args.AddOption(&o.Re, "-Re", "--reynolds", "Reynolds number (nu = 1/Re).");
   args.AddOption(&o.dt, "-dt", "--time-step", "Time step.");
   args.AddOption(&o.t_final, "-T", "--final-time",
                  "Final time (default: TGV 1, cavity 60).");
   args.AddOption(&o.n, "-n", "--elements",
                  "Elements per side (TGV: coarsest mesh; default TGV 8, "
                  "cavity 64).");
   args.AddOption(&o.edge_refs, "-er", "--edge-refine",
                  "Times the cells touching the walls are refined "
                  "(0 = uniform mesh).");
   args.AddOption(&o.levels, "-l", "--levels", "TGV: number of meshes.");
   args.AddOption(&o.samples, "-s", "--samples",
                  "TGV: grid points per side of the sampled solution CSV.");
   args.AddOption(&o.paraview, "-pv", "--paraview", "-no-pv", "--no-paraview",
                  "TGV: save the finest solution in ParaView format.");
   args.AddOption(&o.frame_every, "-fe", "--frame-every",
                  "Cavity: time steps between output frames.");
   args.AddOption(&out_dir, "-o", "--output", "Output directory.");
   args.Parse();
   if (!args.Good()) { args.PrintUsage(std::cout); return 1; }
   args.PrintOptions(std::cout);

   o.experiment = experiment;
   o.out_dir = out_dir;

   if (o.experiment == "cavity") { return RunCavity(o); }
   if (o.experiment == "tgv")    { return RunTaylorGreen(o); }

   std::cerr << "Unknown experiment '" << o.experiment
             << "' (use tgv or cavity)\n";
   return 1;
}

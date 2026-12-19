#pragma once
#include "mfem.hpp"
#include <cmath>

// 2D Taylor-Green vortex on [0, 2pi]^2 (unit density, no forcing):
//   u =  sin(x) cos(y) F(t)
//   v = -cos(x) sin(y) F(t)
//   p =  1/4 (cos(2x) + cos(2y)) F(t)^2,     F(t) = exp(-2 nu t)

struct TaylorGreen
{
   double nu;

   double F(double t) const { return std::exp(-2.0 * nu * t); }

   void Velocity(const mfem::Vector &x, double t, mfem::Vector &u) const
   {
      u(0) =  std::sin(x(0)) * std::cos(x(1)) * F(t);
      u(1) = -std::cos(x(0)) * std::sin(x(1)) * F(t);
   }

   // Gradient of the velocity component `comp` (0 = u, 1 = v).
   void VelocityGrad(int comp, const mfem::Vector &x, double t,
                     mfem::Vector &g) const
   {
      const double sx = std::sin(x(0)), cx = std::cos(x(0));
      const double sy = std::sin(x(1)), cy = std::cos(x(1));
      if (comp == 0) { g(0) =  cx * cy; g(1) = -sx * sy; }
      else           { g(0) =  sx * sy; g(1) = -cx * cy; }
      g *= F(t);
   }

   double Pressure(const mfem::Vector &x, double t) const
   {
      return 0.25 * (std::cos(2.0 * x(0)) + std::cos(2.0 * x(1))) * F(t) * F(t);
   }
};

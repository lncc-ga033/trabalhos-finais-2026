#pragma once
#include "mfem.hpp"
#include <string>

inline void lid(const mfem::Vector &x, double t, mfem::Vector &v)
{
   v = 0.0;
   if (x(1) > 1.0 - 1e-10)
   {
      v(0) = 1.0;                                  
   }
}
#include "pluto.h"

/* *************************************************************** */
void CalculateGravAcceleration(Data *d, MGGrid *grd)
/*!
 ***************************************************************** */
{
  #if GEOMETRY == CARTESIAN
    CalculateGravAccelerationCart(d, grd);
  #elif GEOMETRY == SPHERICAL
    CalculateGravAccelerationSph(d, grd);
  #elif GEOMETRY == POLAR
    CalculateGravAccelerationPol(d, grd);
  #endif
}

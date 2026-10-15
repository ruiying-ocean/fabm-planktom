#include "fabm_driver.h"

module uea_particles

   use fabm_types, only: rk
   use uea_shared, only: ntracer, jpdoc, jpsfe, jppoc, jpgoc, rtrn

   implicit none

   private

   public :: particle_aggregation

contains

   subroutine particle_aggregation(tr, rn_turbf, rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, &
      rn_ag5doc, rn_ag6doc, rn_ag7doc, xagg, xaggfe, xaggdoc, xaggdoc2)
      real(rk), intent(in)  :: tr(ntracer)
      real(rk), intent(in)  :: rn_turbf, rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc
      real(rk), intent(in)  :: rn_ag5doc, rn_ag6doc, rn_ag7doc
      real(rk), intent(out) :: xagg, xaggfe, xaggdoc, xaggdoc2

      real(rk) :: xagg_turb

      ! rn_turbf is NEMO's turbulence factor min(avt/5e-4, 1), supplied by the caller.
      xagg_turb = rn_turbf
      xagg = (rn_ag1poc * xagg_turb + rn_ag4poc) * tr(jppoc) ** 2 &
           + (rn_ag2poc * xagg_turb + rn_ag3poc) * tr(jppoc) * tr(jpgoc)
      xaggfe = xagg * tr(jpsfe) / (tr(jppoc) + rtrn)
      xaggdoc = (rn_ag5doc * tr(jpdoc) + rn_ag7doc * tr(jppoc)) * xagg_turb * tr(jpdoc)
      xaggdoc2 = rn_ag6doc * tr(jpgoc) * xagg_turb * tr(jpdoc)
   end subroutine particle_aggregation

end module uea_particles

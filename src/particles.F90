#include "fabm_driver.h"

module uea_particles

   use fabm_types, only: rk
   use uea_shared, only: ntracer, jpfer, jpdoc, jpdsi, jpcal, jpara, jpsfe, jppoc, jpgoc, jphoc, &
      rtrn, deg_kelvin

   implicit none

   private

   public :: particle_aggregation
   public :: iron_scavenging

contains

   subroutine particle_aggregation(tr, rn_turbf, rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc, &
      rn_ag5doc, rn_ag6doc, rn_ag7doc, xagg, xaggfe, xaggdoc, xaggdoc2)
      real(rk), intent(in)  :: tr(ntracer)
      real(rk), intent(in)  :: rn_turbf, rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc
      real(rk), intent(in)  :: rn_ag5doc, rn_ag6doc, rn_ag7doc
      real(rk), intent(out) :: xagg, xaggfe, xaggdoc, xaggdoc2

      real(rk) :: xagg_turb

      ! rn_turbf approximates min(avt/5e-4, 1) when host-supplied avt is unavailable.
      xagg_turb = rn_turbf
      xagg = (rn_ag1poc * xagg_turb + rn_ag4poc) * tr(jppoc) ** 2 &
           + (rn_ag2poc * xagg_turb + rn_ag3poc) * tr(jppoc) * tr(jpgoc)
      xaggfe = xagg * tr(jpsfe) / (tr(jppoc) + rtrn)
      xaggdoc = (rn_ag5doc * tr(jpdoc) + rn_ag7doc * tr(jppoc)) * xagg_turb * tr(jpdoc)
      xaggdoc2 = rn_ag6doc * tr(jpgoc) * xagg_turb * tr(jpdoc)
   end subroutine particle_aggregation

   subroutine iron_scavenging(tr, temp, rn_ligfer, rn_scmfer, rn_scofer, xscave)
      real(rk), intent(in)  :: tr(ntracer), temp, rn_ligfer, rn_scmfer, rn_scofer
      real(rk), intent(out) :: xscave

      real(rk) :: xkeq, xfeequi, xlam1b, totprt, lig_b

      ! Constant ligand: rn_ligfer substitutes for the 3-D ligfer field in NEMO.
      xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
      lig_b = 1.0_rk + rn_ligfer * xkeq - xkeq * tr(jpfer)
      xfeequi = (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) / (2.0_rk * xkeq)
      totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
      xlam1b = rn_scmfer + rn_scofer * totprt * 1.0e6_rk
      xscave = xfeequi * xlam1b
   end subroutine iron_scavenging

end module uea_particles

#include "fabm_driver.h"

module uea_sinking

   use fabm_types, only: rk
   use uea_shared, only: rday, rtrn, moworg, mowco3, mwsio2, rhoorg, rhoco3, rhsio2

   implicit none

   private

   public :: particle_sinking_speeds

contains

   subroutine particle_sinking_speeds(goc, cal, ara, dsi, dens, variable_sinking, &
      rn_snkpoc, rn_snkgoc, rn_snkhoc, rn_sisgoc, rn_siegoc, rn_snkmax, &
      ws_poc, ws_goc, ws_hoc)
      ! Returns sinking speeds in m s-1, positive magnitude (downward).
      ! Callers using the FABM "negative = downward" convention must negate.
      ! When variable_sinking is true, GOC class follows the Buitenhuis et al.
      ! 2001/2013 ballast scheme (NEMO bgcsnk.F90:74-105) using aggregated
      ! mineral-density contrast with seawater; otherwise it falls back to the
      ! constant rn_snkgoc. POC and HOC classes are always constant.
      real(rk), intent(in)  :: goc, cal, ara, dsi, dens
      logical,  intent(in)  :: variable_sinking
      real(rk), intent(in)  :: rn_snkpoc, rn_snkgoc, rn_snkhoc, rn_sisgoc, rn_siegoc, rn_snkmax
      real(rk), intent(out) :: ws_poc, ws_goc, ws_hoc

      real(rk) :: xdens_num, xdens_den, xdens, dnsmin, xvsink

      if (variable_sinking) then
         xdens_num = (goc * moworg + cal * mowco3 + ara * mowco3 + dsi * mwsio2) * 1.0e6_rk
         xdens_den = goc * moworg / rhoorg + cal * mowco3 / rhoco3 &
                   + ara * mowco3 / rhoco3 + dsi * mwsio2 / rhsio2
         if (xdens_den > rtrn) then
            xdens = xdens_num / xdens_den - max(dens, rtrn)
         else
            xdens = 0.0_rk
         end if

         dnsmin = (rn_snkpoc / max(rn_sisgoc, rtrn)) ** (1.0_rk / max(rn_siegoc, rtrn))
         xvsink = min(rn_sisgoc * max(xdens, dnsmin) ** rn_siegoc, rn_snkmax)
      else
         xvsink = rn_snkgoc
      end if

      ws_poc = rn_snkpoc / rday
      ws_goc = xvsink / rday
      ws_hoc = rn_snkhoc / rday
   end subroutine particle_sinking_speeds

end module uea_sinking

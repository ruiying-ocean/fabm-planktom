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
      ws_poc, ws_goc, ws_hoc, ws_max)
      ! Returns sinking speeds in m s-1, positive magnitude (downward).
      ! Callers using the FABM "negative = downward" convention must negate.
      ! When variable_sinking is true, GOC class follows the Buitenhuis et al.
      ! 2001/2013 ballast scheme (NEMO bgcsnk.F90:74-105) using aggregated
      ! mineral-density contrast with seawater; otherwise it falls back to the
      ! constant rn_snkgoc. POC and HOC classes are always constant.
      !
      ! ws_max (m s-1, positive) is an optional CFL ceiling applied to every
      ! returned speed, mirroring NEMO snkmax in trcini_planktom.F90:426
      ! (snkmax = min(0.9 * e3t * rday / rfact, rn_snkmax)). The cap exists
      ! because the host's first-order upwind vertical advection plus FABM
      ! repair_state can manufacture mass when |ws|*dt/dz > 1: the negatives
      ! the upwind step leaves behind get clamped to zero, and the spurious
      ! mass remineralises into the nutrient pools and feeds a runaway. NEMO
      ! only caps the variable-density GOC branch because its e3t at HOC
      ! depths comfortably exceeds rn_snkhoc * rfact / rday; in this FABM
      ! port the host's vertical resolution is unknown so we cap all classes.
      real(rk), intent(in)  :: goc, cal, ara, dsi, dens
      logical,  intent(in)  :: variable_sinking
      real(rk), intent(in)  :: rn_snkpoc, rn_snkgoc, rn_snkhoc, rn_sisgoc, rn_siegoc, rn_snkmax
      real(rk), intent(out) :: ws_poc, ws_goc, ws_hoc
      real(rk), intent(in), optional :: ws_max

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

      if (present(ws_max)) then
         if (ws_max > 0.0_rk) then
            ws_poc = min(ws_poc, ws_max)
            ws_goc = min(ws_goc, ws_max)
            ws_hoc = min(ws_hoc, ws_max)
         end if
      end if
   end subroutine particle_sinking_speeds

end module uea_sinking

#include "fabm_driver.h"

module uea_iron

   ! Iron scavenging and the joint dissolved-iron limiter of NEMO PlankTOM,
   ! branch feature/iron-cycle-fixes (bgcsnk.F90 and bgcnul.F90).

   use fabm_types, only: rk
   use uea_shared, only: ntracer, jpfer, jpdsi, jpcal, jppoc, jpgoc, jphoc, &
      rtrn, deg_kelvin

   implicit none

   private

   public :: iron_scavenging_redistribution
   public :: limit_iron_fluxes

contains

   subroutine iron_scavenging_redistribution(tr, temp, ligand, rn_scmfer, rn_scofer, rn_scaveff, &
      xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe)
      ! Scavenging of Parekh et al. (2005) as implemented by Aumont & Bopp (2006),
      ! NEMO PlankTOM bgcsnk.F90 on branch feature/iron-cycle-fixes. xscave leaves
      ! the dissolved pool. A fraction rn_scaveff of it is retained on the large,
      ! fast-sinking particles (bfe), so that it returns at depth instead of
      ! remineralising shallow on the slow small particles; the rest is a
      ! permanent sink. rn_scaveff = 0 reproduces the original PlankTOM scheme,
      ! in which all scavenged iron is lost.
      real(rk), intent(in)  :: tr(ntracer), temp, ligand, rn_scmfer, rn_scofer, rn_scaveff
      real(rk), intent(out) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe

      real(rk) :: xkeq, xfeequi, xlam1b, totprt, lig_b

      xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
      lig_b = 1.0_rk + ligand * xkeq - xkeq * tr(jpfer)
      ! free Fe' from the ligand equilibrium, clamped at zero
      xfeequi = max(0.0_rk, (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) / (2.0_rk * xkeq))
      totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
      xlam1b = rn_scmfer + rn_scofer * totprt * 1.0e6_rk
      xscave = xfeequi * xlam1b

      xscave_to_sfe = 0.0_rk
      xscave_to_bfe = rn_scaveff * xscave
      xscave_to_ufe = 0.0_rk
   end subroutine iron_scavenging_redistribution

   subroutine limit_iron_fluxes(fer, limiter_dt_days, zoo_fe_regen, rbafer, ubafer, &
      xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, fer_extra_loss, ln_scavlim)
      ! Joint dissolved-Fe limiter (nullity test for iron, NEMO PlankTOM
      ! bgcnul.F90). By default bacterial uptake and the chemistry losses are
      ! scaled together against dissolved Fe plus bacterial and zooplankton
      ! regeneration. With ln_scavlim, bacterial uptake has priority
      ! and scavenging, with its retained fraction, is limited to the dissolved
      ! Fe that remains.
      real(rk), intent(in)    :: fer, limiter_dt_days, zoo_fe_regen, rbafer
      real(rk), intent(inout) :: ubafer, xscave
      real(rk), intent(inout) :: xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk), intent(inout) :: fer_extra_loss
      logical,  intent(in), optional :: ln_scavlim

      real(rk) :: nutrient_demand, nutrient_available, limiter_scale
      logical :: scavlim

      scavlim = .false.
      if (present(ln_scavlim)) scavlim = ln_scavlim

      nutrient_available = max(0.0_rk, (fer - 1.0e-13_rk) / max(limiter_dt_days, rtrn) &
         + rbafer + zoo_fe_regen)
      if (scavlim) then
         limiter_scale = max(0.0_rk, min(1.0_rk, nutrient_available / (ubafer + rtrn)))
         ubafer = ubafer * limiter_scale
         nutrient_available = max(0.0_rk, nutrient_available - ubafer)
         nutrient_demand = xscave + fer_extra_loss
      else
         nutrient_demand = ubafer + xscave + fer_extra_loss
      end if
      if (nutrient_demand > nutrient_available) then
         limiter_scale = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
         if (.not. scavlim) ubafer = ubafer * limiter_scale
         xscave = xscave * limiter_scale
         xscave_to_sfe = xscave_to_sfe * limiter_scale
         xscave_to_bfe = xscave_to_bfe * limiter_scale
         xscave_to_ufe = xscave_to_ufe * limiter_scale
         fer_extra_loss = fer_extra_loss * limiter_scale
      end if
   end subroutine limit_iron_fluxes

end module uea_iron

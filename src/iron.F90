#include "fabm_driver.h"

module uea_iron

   ! Iron scavenging and the joint dissolved-iron limiter of NEMO PlankTOM,
   ! branch feature/iron-budget (bgcsnk.F90 and bgcnul.F90).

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
      ! NEMO PlankTOM bgcsnk.F90 on branch feature/iron-budget. xscave leaves the
      ! dissolved pool. A fraction rn_scaveff of what each particle scavenges
      ! stays on it and returns to dissolved iron where the particle is
      ! remineralised: POC on sfe, HOC on ufe, and GOC with the calcite and opal
      ! it carries on bfe. NEMO loses the calcite and opal share, which made
      ! them the main deep-ocean iron sink. What the minimum rate rn_scmfer
      ! scavenges has no particle and stays a permanent sink, and so is all of
      ! it when rn_scaveff = 0, as in the original PlankTOM scheme.
      real(rk), intent(in)  :: tr(ntracer), temp, ligand, rn_scmfer, rn_scofer, rn_scaveff
      real(rk), intent(out) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe

      real(rk) :: xkeq, xfeequi, xlam1b, xlamfc, totprt, lig_b

      xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
      lig_b = 1.0_rk + ligand * xkeq - xkeq * tr(jpfer)
      ! free Fe' from the ligand equilibrium. NEMO does not clamp it; here a
      ! host may pass a slightly negative fer, which would reverse scavenging.
      xfeequi = max(0.0_rk, (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) / (2.0_rk * xkeq))
      totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
      xlam1b = rn_scmfer + rn_scofer * totprt * 1.0e6_rk
      xscave = xfeequi * xlam1b

      xlamfc = rn_scaveff * rn_scofer * 1.0e6_rk * xfeequi
      xscave_to_sfe = xlamfc * tr(jppoc)
      xscave_to_bfe = xlamfc * (tr(jpgoc) + tr(jpcal) + tr(jpdsi))
      xscave_to_ufe = xlamfc * tr(jphoc)
   end subroutine iron_scavenging_redistribution

   subroutine limit_iron_fluxes(fer, limiter_dt_days, zoo_fe_regen, rbafer, ubafer, &
      xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, fer_extra_loss)
      ! Joint dissolved-Fe limiter (nullity test for iron, NEMO PlankTOM
      ! bgcnul.F90). Bacterial uptake and the chemistry losses are scaled
      ! together against dissolved Fe plus bacterial and zooplankton
      ! regeneration. NEMO leaves scavenging unscaled; here it is scaled too,
      ! with its retained share, so that dissolved iron stays positive.
      real(rk), intent(in)    :: fer, limiter_dt_days, zoo_fe_regen, rbafer
      real(rk), intent(inout) :: ubafer, xscave
      real(rk), intent(inout) :: xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk), intent(inout) :: fer_extra_loss

      real(rk) :: nutrient_demand, nutrient_available, limiter_scale

      nutrient_demand = ubafer + xscave + fer_extra_loss
      nutrient_available = max(0.0_rk, (fer - 1.0e-13_rk) / max(limiter_dt_days, rtrn) &
         + rbafer + zoo_fe_regen)
      if (nutrient_demand > nutrient_available) then
         limiter_scale = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
         ubafer = ubafer * limiter_scale
         xscave = xscave * limiter_scale
         xscave_to_sfe = xscave_to_sfe * limiter_scale
         xscave_to_bfe = xscave_to_bfe * limiter_scale
         xscave_to_ufe = xscave_to_ufe * limiter_scale
         fer_extra_loss = fer_extra_loss * limiter_scale
      end if
   end subroutine limit_iron_fluxes

end module uea_iron

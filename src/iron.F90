#include "fabm_driver.h"

module uea_iron

   use fabm_types, only: rk
   use uea_shared, only: ntracer, jpfer, jpdsi, jpcal, jppoc, jpgoc, jphoc, &
      rtrn, deg_kelvin

   implicit none

   private

   public :: iron_scavenging_redistribution
   public :: limit_iron_fluxes

contains

   subroutine iron_scavenging_redistribution(tr, temp, ligand, rn_scmfer, rn_scofer, &
      xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe)
      ! Mass-conserving scavenging (mirrors PISCES iron.F90:174-198).
      ! Total fer loss is xscave; the poc/goc/hoc fractions are returned to
      ! sfe/bfe/ufe. The cal/dsi (and rn_scmfer constant) fractions remain
      ! unaccounted-for — they represent irreversible binding to mineral
      ! particles, matching PISCES behaviour where scavenging onto cal/gsi/dust
      ! is a true sink.
      !
      ! NEMO PlankTOM scavenging is an irreversible loss with no destination
      ! (bgcbio.F90:481-483). FABMOS-PlankTOM previously copied that, but the
      ! TMM transport step injects spurious sfe/bfe each macro cycle whose
      ! sediment remineralisation re-enters fer; without a counterbalancing
      ! sink-with-destination on the dissolved side, fer accumulates without
      ! bound. Redirecting xscave to particles closes the dissolved budget
      ! and breaks the runaway feedback loop.
      real(rk), intent(in)  :: tr(ntracer), temp, ligand, rn_scmfer, rn_scofer
      real(rk), intent(out) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe

      real(rk) :: xkeq, xfeequi, xlam1b, totprt, lig_b, organic_total

      xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
      lig_b = 1.0_rk + ligand * xkeq - xkeq * tr(jpfer)
      xfeequi = (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) / (2.0_rk * xkeq)
      totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
      xlam1b = rn_scmfer + rn_scofer * totprt * 1.0e6_rk
      xscave = xfeequi * xlam1b

      ! Redistribute ALL xscave proportionally to poc/goc/hoc. cal/dsi (and
      ! the rn_scmfer constant) act as catalysts for the scavenging rate via
      ! totprt in xlam1b, but the scavenged Fe lands on organic particles only
      ! — no mass is lost to mineral binding. This makes scavenging
      ! mass-conservative on total_iron (paired with the implicit-Fe
      ! registration on bac + zoo). When poc+goc+hoc ≈ 0 we skip
      ! redistribution; the xscave rate is still tiny in that limit.
      organic_total = tr(jppoc) + tr(jpgoc) + tr(jphoc)
      if (organic_total > rtrn) then
         xscave_to_sfe = xscave * tr(jppoc) / organic_total
         xscave_to_bfe = xscave * tr(jpgoc) / organic_total
         xscave_to_ufe = xscave * tr(jphoc) / organic_total
      else
         xscave_to_sfe = 0.0_rk
         xscave_to_bfe = 0.0_rk
         xscave_to_ufe = 0.0_rk
      end if
   end subroutine iron_scavenging_redistribution

   subroutine limit_iron_fluxes(fer, limiter_dt_days, zoo_fe_regen, rbafer, ubafer, &
      xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, fer_extra_loss, fer_photolysis_gain)
      ! Joint dissolved-Fe limiter formerly owned by uea/planktom. Bacterial
      ! uptake and chemistry losses are scaled together against dissolved Fe
      ! plus bacterial, photolytic, and zooplankton regeneration.
      real(rk), intent(in)    :: fer, limiter_dt_days, zoo_fe_regen, rbafer, fer_photolysis_gain
      real(rk), intent(inout) :: ubafer, xscave
      real(rk), intent(inout) :: xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk), intent(inout) :: fer_extra_loss

      real(rk) :: nutrient_demand, nutrient_available, limiter_scale

      nutrient_demand = ubafer + xscave + fer_extra_loss
      nutrient_available = max(0.0_rk, (fer - 1.0e-13_rk) / max(limiter_dt_days, rtrn) &
         + rbafer + fer_photolysis_gain + zoo_fe_regen)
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

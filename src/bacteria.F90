#include "fabm_driver.h"

module uea_bacteria

   use fabm_types, only: rk
   use uea_shared, only: rtrn, minfer

   implicit none

   private

   public :: bacterial_remineralisation

contains

   subroutine bacterial_remineralisation(doc, poc, goc, hoc, sfe, bfe, ufe, gon, fer, oxy, bac, temp, tgf_bac, &
      ferat3, rn_grabac, rn_rembac, rn_kmobac, rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon, &
      rn_ggebac, rn_ggtbac, rn_kmfbac, rn_resbac, rn_retbac, remdoc, rempoc, remgoc, remhoc, remsfe, &
      rembfe, remufe, bactge, resbac, ubafer, rbafer, consum_total, remgon)
      real(rk), intent(in)  :: doc, poc, goc, hoc, sfe, bfe, ufe, gon, fer, oxy, bac, temp, tgf_bac, ferat3
      real(rk), intent(in)  :: rn_grabac, rn_rembac, rn_kmobac, rn_gbadoc, rn_gbapoc, rn_gbagoc
      real(rk), intent(in)  :: rn_gbahoc, rn_gbagon, rn_ggebac, rn_ggtbac, rn_kmfbac, rn_resbac, rn_retbac
      real(rk), intent(out) :: remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe
      real(rk), intent(out) :: bactge, resbac, ubafer, rbafer, consum_total
      real(rk), intent(out), optional :: remgon

      real(rk) :: o2fac, remik_doc, remik_part, denom_bac, demand_fe, avail_fe, eff_demand_fe

      o2fac = (oxy + 3.0e-6_rk) / (10.0e-6_rk + oxy + rtrn)
      remik_doc = rn_grabac * tgf_bac * o2fac * bac
      remik_part = rn_grabac * tgf_bac * o2fac * max(bac, rn_rembac)
      denom_bac = rn_kmobac + rn_gbadoc * doc + rn_gbapoc * poc + rn_gbagoc * goc + rn_gbahoc * hoc
      remdoc = remik_doc * rn_gbadoc * doc / (denom_bac + rtrn)
      rempoc = remik_part * rn_gbapoc * poc / (denom_bac + rtrn)
      remgoc = remik_part * rn_gbagoc * goc / (denom_bac + rtrn)
      remhoc = remik_part * rn_gbahoc * hoc / (denom_bac + rtrn)
      remsfe = remik_part * rn_gbapoc * sfe / (denom_bac + rtrn)
      rembfe = remik_part * rn_gbagoc * bfe / (denom_bac + rtrn)
      remufe = remik_part * rn_gbahoc * ufe / (denom_bac + rtrn)
      if (present(remgon)) remgon = remik_part * rn_gbagon * gon / (denom_bac + rtrn)

      bactge = max(0.0_rk, rn_ggebac - rn_ggtbac * temp)
      demand_fe = bactge * ferat3 * (remdoc + rempoc + remgoc + remhoc)
      avail_fe = remsfe + rembfe + remufe + fer / (fer + rn_kmfbac + rtrn) * demand_fe
      if (demand_fe > minfer) bactge = min(bactge, avail_fe / max(demand_fe, minfer))
      bactge = max(bactge, 0.0_rk)
      resbac = rn_resbac * (rn_retbac ** temp) * max(bac - 1.0e-10_rk, 0.0_rk)
      ! Compute Fe transfers from the POST-CLAMP demand. With implicit bac Fe
      ! registered in total_iron at ferat3 (Phase 2 PISCES convention), the bac
      ! biomass gains exactly ferat3 * bac_growth = eff_demand_fe each step.
      ! Setting ubafer/rbafer so the explicit drains match this keeps total_iron
      ! conservative for the bacterial pathway.
      eff_demand_fe = bactge * ferat3 * (remdoc + rempoc + remgoc + remhoc)
      ubafer = max(eff_demand_fe - (remsfe + rembfe + remufe), 0.0_rk)
      ! Respiration also releases the Fe carried by the lost bacterial biomass.
      rbafer = max(-(eff_demand_fe - (remsfe + rembfe + remufe)), 0.0_rk) + resbac * ferat3
      consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
   end subroutine bacterial_remineralisation

end module uea_bacteria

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
      rn_ggebac, rn_ggtbac, rn_kmfbac, rn_resbac, rn_retbac, rn_q10rembac, rn_trefbac, rn_attbac, remdoc, rempoc, &
      remgoc, remhoc, remsfe, rembfe, remufe, bactge, resbac, ubafer, rbafer, consum_total, remgon)
      real(rk), intent(in)  :: doc, poc, goc, hoc, sfe, bfe, ufe, gon, fer, oxy, bac, temp, tgf_bac, ferat3
      real(rk), intent(in)  :: rn_grabac, rn_rembac, rn_kmobac, rn_gbadoc, rn_gbapoc, rn_gbagoc
      real(rk), intent(in)  :: rn_gbahoc, rn_gbagon, rn_ggebac, rn_ggtbac, rn_kmfbac, rn_resbac, rn_retbac
      real(rk), intent(in)  :: rn_q10rembac, rn_trefbac, rn_attbac
      real(rk), intent(out) :: remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe
      real(rk), intent(out) :: bactge, resbac, ubafer, rbafer, consum_total
      real(rk), intent(out), optional :: remgon

      real(rk) :: o2fac, remik_doc, remik_part, denom_bac, demand_fe, avail_fe, floor_bac

      o2fac = (oxy + 3.0e-6_rk) / (10.0e-6_rk + oxy + rtrn)
      remik_doc = rn_grabac * tgf_bac * o2fac * bac
      ! The floor stands for particle-attached bacteria that are not simulated. rn_attbac scales
      ! them with particle carbon (second-order decay, Martin-like tail) and rn_q10rembac with
      ! temperature; rn_attbac 0 and rn_q10rembac 1 give NEMO PlankTOM's constant floor
      floor_bac = rn_q10rembac ** ((temp - rn_trefbac) / 10.0_rk) * max(rn_rembac, rn_attbac * (poc + goc + hoc))
      remik_part = rn_grabac * tgf_bac * o2fac * max(bac, floor_bac)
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
      ! NEMO bgcsnk.F90:197-213: Fe demand at the unlimited GGE minus particle
      ! Fe supply; the shortfall is taken from dissolved Fe at Michaelis-Menten
      ! efficiency, and GGE drops to what particle + dissolved supply sustains.
      ! The limited bac Fe gain bactge*ferat3*sum(rem) then equals
      ! ubafer + particle supply exactly, so implicit bac Fe stays conservative.
      demand_fe = bactge * ferat3 * (remdoc + rempoc + remgoc + remhoc)
      avail_fe = remsfe + rembfe + remufe
      ubafer = max((demand_fe - avail_fe) * fer / (fer + rn_kmfbac + rtrn), 0.0_rk)
      bactge = min(bactge, (ubafer + avail_fe) / max(ferat3 * (remdoc + rempoc + remgoc + remhoc), minfer))
      resbac = rn_resbac * (rn_retbac ** temp) * max(bac - 1.0e-10_rk, 0.0_rk)
      ! Respiration also releases the Fe carried by the lost bacterial biomass
      ! (ln_bacfer in NEMO PlankTOM bgcbio.F90; always on here).
      rbafer = max(avail_fe - demand_fe, 0.0_rk) + resbac * ferat3
      consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
   end subroutine bacterial_remineralisation

end module uea_bacteria

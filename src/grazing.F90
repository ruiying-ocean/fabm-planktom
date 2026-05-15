#include "fabm_driver.h"

module uea_grazing

   use fabm_types, only: rk
   use uea_shared, only: nzoo, nphy, npft, nfood, rtrn, minfer, redfield_nc

   implicit none

   private

   public :: zooplankton_grazing, update_grazing_fluxes

contains

   subroutine zooplankton_grazing(poc, goc, hoc, bac, sfe, bfe, ufe, gon, zoo, phy, phy_fe, temp, tgf, &
      ferat3, nn_morsqu, rn_prfzoo, rn_ggezoo, rn_unazoo, rn_grazoo, rn_grkzoo, rn_reszoo, rn_retzoo, &
      rn_morgel, rn_morcru, rn_motgel, rn_motcru, rn_gramin, rn_holexp, graze, grazoc, grazof, &
      reszoo_c, mgezoo, grapoc, grarem, grafer, torgel, torcru, grazon)
      ! Food index layout (nfood=15):
      !   1=poc, 2=goc, 3=hoc, 4=bac,
      !   5=pro, 6=pte, 7=mes, 8=gel, 9=cru,
      !   10=dia, 11=mix, 12=coc, 13=pic, 14=pha, 15=fix.
      real(rk), intent(in)  :: poc, goc, hoc, bac, sfe, bfe, ufe, gon
      real(rk), intent(in)  :: zoo(nzoo), phy(nphy), phy_fe(nphy), temp, tgf(npft), ferat3
      integer,  intent(in)  :: nn_morsqu
      real(rk), intent(in)  :: rn_prfzoo(nfood, nzoo), rn_ggezoo(nzoo), rn_unazoo(nzoo)
      real(rk), intent(in)  :: rn_grazoo(nzoo), rn_grkzoo(nzoo), rn_reszoo(nzoo), rn_retzoo(nzoo)
      real(rk), intent(in)  :: rn_morgel, rn_morcru, rn_motgel, rn_motcru, rn_gramin, rn_holexp
      real(rk), intent(out) :: graze(nfood, nzoo), grazoc(nzoo), grazof(nzoo)
      real(rk), intent(out) :: reszoo_c(nzoo), mgezoo(nzoo), grapoc(nzoo), grarem(nzoo), grafer(nzoo)
      real(rk), intent(out) :: torgel, torcru
      real(rk), intent(out), optional :: grazon(nzoo)

      integer :: iz, ifood
      real(rk) :: food(nfood), cmp_food(nfood), fec_food(nfood), n_food(nfood)
      real(rk) :: denom, zprozoo, compabio, cmp_gel, cmp_cru

      food = 0.0_rk
      food(1) = poc
      food(2) = goc
      food(3) = hoc
      food(4) = bac
      do iz = 1, nzoo
         food(4 + iz) = zoo(iz)
      end do
      do ifood = 1, nphy
         food(9 + ifood) = phy(ifood)
      end do
      cmp_food = max(food - rn_gramin, 0.0_rk)

      graze = 0.0_rk
      do iz = 1, nzoo
         if (rn_holexp == 0.0_rk) then
            denom = 1.0_rk
         else
            denom = rn_grkzoo(iz) ** rn_holexp
            do ifood = 1, nfood
               denom = denom + (rn_prfzoo(ifood, iz) * food(ifood)) ** rn_holexp
            end do
         end if
         zprozoo = rn_grazoo(iz) * tgf(1 + iz) * zoo(iz) / (denom + rtrn)
         do ifood = 1, nfood
            if (rn_holexp > 1.0_rk) then
               graze(ifood, iz) = zprozoo * (rn_prfzoo(ifood, iz) * cmp_food(ifood)) ** rn_holexp
            else
               graze(ifood, iz) = zprozoo * rn_prfzoo(ifood, iz) * cmp_food(ifood)
            end if
         end do
      end do

      do iz = 1, nzoo
         reszoo_c(iz) = rn_reszoo(iz) * (rn_retzoo(iz) ** temp) * max(zoo(iz) - rn_gramin, 0.0_rk)
      end do
      call update_grazing_fluxes(poc, goc, hoc, sfe, bfe, ufe, gon, phy, phy_fe, ferat3, &
         rn_ggezoo, rn_unazoo, reszoo_c, graze, grazoc, grazof, mgezoo, grapoc, grarem, &
         grafer, grazon=grazon)

      compabio = sum(phy) + sum(zoo)
      cmp_gel = max(zoo(4) - rn_gramin, 0.0_rk)
      cmp_cru = max(zoo(5) - rn_gramin, 0.0_rk)
      if (nn_morsqu == 1) then
         torgel = rn_morgel * (rn_motgel ** temp) * cmp_gel ** 2
         torcru = rn_morcru * (rn_motcru ** temp) * cmp_cru ** 2
      else
         torgel = rn_morgel * (rn_motgel ** temp) * cmp_gel / (20.0e-6_rk + cmp_gel + rtrn) * compabio
         torcru = rn_morcru * (rn_motcru ** temp) * cmp_cru / (20.0e-6_rk + cmp_cru + rtrn) * compabio
      end if
   end subroutine zooplankton_grazing

   subroutine update_grazing_fluxes(poc, goc, hoc, sfe, bfe, ufe, gon, phy, phy_fe, ferat3, &
      rn_ggezoo, rn_unazoo, reszoo_c, graze, grazoc, grazof, mgezoo, grapoc, grarem, grafer, grazon)
      real(rk), intent(in)  :: poc, goc, hoc, sfe, bfe, ufe, gon
      real(rk), intent(in)  :: phy(nphy), phy_fe(nphy), ferat3
      real(rk), intent(in)  :: rn_ggezoo(nzoo), rn_unazoo(nzoo), reszoo_c(nzoo)
      real(rk), intent(in)  :: graze(nfood, nzoo)
      real(rk), intent(out) :: grazoc(nzoo), grazof(nzoo)
      real(rk), intent(out) :: mgezoo(nzoo), grapoc(nzoo), grarem(nzoo), grafer(nzoo)
      real(rk), intent(out), optional :: grazon(nzoo)

      integer :: iz, ifood
      real(rk) :: fec_food(nfood), n_food(nfood)

      fec_food = 0.0_rk
      fec_food(1) = sfe / (poc + rtrn)
      fec_food(2) = bfe / (goc + rtrn)
      fec_food(3) = ufe / (hoc + rtrn)
      fec_food(4:9) = ferat3
      do ifood = 1, nphy
         fec_food(9 + ifood) = phy_fe(ifood) / (phy(ifood) + rtrn)
      end do

      if (present(grazon)) then
         ! GOC food N treated at Redfield, not at variable gon/goc. The variable-
         ! N:C signal cannot close against the Redfield-implicit zoo-biomass
         ! aggregate (creates N when gon/goc < redfield_nc). limit_goc_grazing in
         ! planktom.F90 caps graze(2,:) so the Redfield N demand on GON stays
         ! within the pool. Bac-GOC path keeps the variable-N signal via the
         ! consump swap (it's conservative on its own).
         n_food = redfield_nc
      end if

      do iz = 1, nzoo
         grazoc(iz) = sum(graze(:, iz))
         grazof(iz) = sum(graze(:, iz) * fec_food(:))
         if (present(grazon)) grazon(iz) = sum(graze(:, iz) * n_food(:))
         mgezoo(iz) = min(1.0_rk - rn_unazoo(iz), rn_ggezoo(iz) + reszoo_c(iz) / (grazoc(iz) + rtrn))
         mgezoo(iz) = min(mgezoo(iz), grazof(iz) * (1.0_rk - rn_unazoo(iz)) / max(grazoc(iz) * ferat3, minfer))
         mgezoo(iz) = max(mgezoo(iz), 0.0_rk)
         grapoc(iz) = grazoc(iz) * rn_unazoo(iz)
         grarem(iz) = grazoc(iz) * (1.0_rk - mgezoo(iz) - rn_unazoo(iz))
         grafer(iz) = grazof(iz) * (1.0_rk - rn_unazoo(iz)) - ferat3 * mgezoo(iz) * grazoc(iz)
      end do
   end subroutine update_grazing_fluxes

end module uea_grazing

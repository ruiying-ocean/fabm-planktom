#include "fabm_driver.h"

module uea_growth

   use fabm_types, only: rk
   use uea_shared, only: ntracer, nphy, npft, jpdin, jpsil, jppo4, jpfer, rday, rtrn

   implicit none

   private

   public :: phytoplankton_growth

contains

   subroutine phytoplankton_growth(tr, phy, phy_fe, phy_chl, temp, par, rn_mutpft, rn_mudpft, &
      rn_kmpphy, rn_kmnphy, rn_sildia, rn_munfix, rn_qmiphy, rn_qmaphy, rn_qopphy, rn_rhfphy, &
      rn_kmfphy, rn_mumpft, rn_resphy, rn_alpphy, rn_thmphy, rn_docphy, rn_domphy, rn_ferbsi, &
      rn_silbsi, rn_kmsbsi, rn_bsidia, tgf, xlim6, quota_chl, growth_c, growth_fe, growth_chl, &
      docphy, resphy_c, resphy_fe, resphy_chl, si_uptake)
      real(rk), intent(in)  :: tr(ntracer), phy(nphy), phy_fe(nphy), phy_chl(nphy)
      real(rk), intent(in)  :: temp, par, rn_sildia, rn_munfix, rn_ferbsi, rn_silbsi, rn_kmsbsi, rn_bsidia
      real(rk), intent(in)  :: rn_mutpft(npft), rn_mudpft(npft)
      real(rk), intent(in)  :: rn_kmpphy(nphy), rn_kmnphy(nphy), rn_qmiphy(nphy), rn_qmaphy(nphy)
      real(rk), intent(in)  :: rn_qopphy(nphy), rn_rhfphy(nphy), rn_kmfphy(nphy), rn_mumpft(nphy)
      real(rk), intent(in)  :: rn_resphy(nphy), rn_alpphy(nphy), rn_thmphy(nphy)
      real(rk), intent(in)  :: rn_docphy(nphy), rn_domphy(nphy)
      real(rk), intent(out) :: tgf(npft), xlim6(nphy), quota_chl(nphy)
      real(rk), intent(out) :: growth_c(nphy), growth_fe(nphy), growth_chl(nphy), docphy(nphy)
      real(rk), intent(out) :: resphy_c(nphy), resphy_fe(nphy), resphy_chl(nphy), si_uptake

      integer :: i
      real(rk) :: xlim4(nphy), xlim5(nphy), xlim3(nphy), xlim2(nphy), xlim1(nphy), xlimpft(nphy)
      real(rk) :: quota_fe(nphy), pcmax(nphy), pctnut(nphy), pcphot(nphy), perfrm(nphy)
      real(rk) :: xlim8(nphy), rhochl(nphy), docpro(nphy)
      real(rk) :: silpot1, silpot2, ysopt

      do i = 1, npft
         tgf(i) = exp(-((temp - rn_mutpft(i)) ** 2) / max(rn_mudpft(i) ** 2, rtrn))
      end do

      do i = 1, nphy
         ! tr(jppo4) and rn_kmpphy are both mol P/L (port convention; original PlankTOM used C-equivalent).
         xlim4(i) = tr(jppo4) / (tr(jppo4) + rn_kmpphy(i) + rtrn)
         xlim6(i) = tr(jpdin) / (tr(jpdin) + rn_kmnphy(i) + rtrn)
         xlim5(i) = 1.0_rk
      end do
      xlim6(6) = xlim6(6) + rn_munfix * (1.0_rk - xlim6(6))
      xlim5(1) = tr(jpsil) / (tr(jpsil) + rn_sildia + rtrn)

      do i = 1, nphy
         quota_fe(i) = min(max(phy_fe(i) / (phy(i) + rtrn), rn_qmiphy(i)), rn_qmaphy(i))
         quota_chl(i) = max(phy_chl(i) / (phy(i) + rtrn), rtrn)
         xlim3(i) = min((quota_fe(i) - rn_qmiphy(i)) / (rn_qopphy(i) - rn_qmiphy(i) + rtrn), 1.0_rk)
         xlim1(i) = ((rn_rhfphy(i) * rn_qmaphy(i) - rn_qmaphy(i)) &
            * (rn_qmaphy(i) - quota_fe(i)) / (rn_qmaphy(i) - rn_qmiphy(i) + rtrn) + rn_qmaphy(i))
         xlim2(i) = tr(jpfer) / (tr(jpfer) + rn_kmfphy(i) + rtrn)
         xlimpft(i) = min(min(xlim4(i), xlim5(i)), min(xlim6(i), xlim3(i)))
         pcmax(i) = rn_mumpft(i) * (1.0_rk + rn_resphy(i))
         pctnut(i) = pcmax(i) * xlimpft(i) * tgf(6 + i)
         perfrm(i) = rn_alpphy(i) * quota_chl(i) * 4.6_rk * par * rday
         xlim8(i) = 1.0_rk - exp(-perfrm(i) / (pctnut(i) + rtrn))
         pcphot(i) = pctnut(i) * xlim8(i)
         rhochl(i) = rn_thmphy(i) * pcphot(i) / (perfrm(i) + rtrn)
         growth_c(i) = pcphot(i) * phy(i)
         growth_fe(i) = rn_mumpft(i) * (1.0_rk + rn_resphy(i)) * xlim1(i) &
            * min(min(xlim4(i), xlim5(i)), min(xlim6(i), xlim2(i))) * xlim8(i) * tgf(6 + i) * phy(i)
         growth_chl(i) = rhochl(i) * growth_c(i)
         docpro(i) = rn_docphy(i) + (1.0_rk - xlimpft(i)) * rn_domphy(i)
         docphy(i) = growth_c(i) * docpro(i)
         resphy_c(i) = rn_resphy(i) * rn_mumpft(i) * tgf(6 + i) * phy(i)
         resphy_fe(i) = resphy_c(i) * phy_fe(i) / (phy(i) + rtrn)
         resphy_chl(i) = resphy_c(i) * phy_chl(i) / (phy(i) + rtrn)
      end do

      silpot1 = rn_ferbsi * min(1.0_rk, tr(jpsil) / (rn_sildia + rtrn)) &
         * (1.0_rk - min(tr(jpfer) / (rn_kmfphy(1) + rtrn), 1.0_rk))
      silpot2 = rn_silbsi * tr(jpsil) / (tr(jpsil) + rn_kmsbsi + rtrn)
      ysopt = min(rn_bsidia * max(silpot1, silpot2), 0.5_rk)
      si_uptake = growth_c(1) * ysopt
   end subroutine phytoplankton_growth

end module uea_growth

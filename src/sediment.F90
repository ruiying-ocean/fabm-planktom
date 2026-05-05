#include "fabm_driver.h"

module uea_sediment

   use fabm_types, only: rk
   use uea_shared, only: ntracer, jptal, jpoxy, jpdic, jpdin, jpsil, jppo4, jpfer, &
      jpdsi, jpcal, jpara, jpgon, jpsfe, jpbfe, jpufe, jppoc, jpgoc, jphoc, jpbac, &
      rday, rtrn, deg_kelvin, redfield_nc, redfield_pc, rato2c, alknut
   use uea_carbonate, only: carbonate_speciation

   implicit none

   private

   public :: sediment_remineralisation
   public :: limit_sediment_remineralisation
   public :: sediment_water_fluxes

contains

   subroutine sediment_remineralisation(tr, sed_conc, temp, sal, pres, dens, rn_mutbac, rn_mudbac, &
      rn_grabac, rn_rembac, rn_kmobac, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon, rn_remdsi, &
      rn_lyscal, rn_lysara, rn_lyoco3, rem)
      real(rk), intent(in)  :: tr(ntracer), sed_conc(ntracer)
      real(rk), intent(in)  :: temp, sal, pres, dens, rn_mutbac, rn_mudbac
      real(rk), intent(in)  :: rn_grabac, rn_rembac, rn_kmobac, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon
      real(rk), intent(in)  :: rn_remdsi, rn_lyscal, rn_lysara, rn_lyoco3
      real(rk), intent(out) :: rem(ntracer)

      real(rk) :: tgf_bac, o2fac, remik, zdenom
      real(rk) :: zsi_eq, zsi_sat, si_remin_rate
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk) :: ak13, ak23, akb3, akw3, aksp, aksara, borat

      rem = 0.0_rk

      tgf_bac = exp(-((temp - rn_mutbac) ** 2) / max(rn_mudbac ** 2, rtrn))
      o2fac = (tr(jpoxy) + 3.0e-6_rk) / (10.0e-6_rk + tr(jpoxy) + rtrn)
      remik = rn_grabac * tgf_bac * o2fac * max(tr(jpbac), rn_rembac)
      zdenom = rn_kmobac + rn_gbapoc * sed_conc(jppoc) + rn_gbagoc * sed_conc(jpgoc) &
             + rn_gbahoc * sed_conc(jphoc) + rtrn

      rem(jppoc) = remik * rn_gbapoc * sed_conc(jppoc) / zdenom
      rem(jpgoc) = remik * rn_gbagoc * sed_conc(jpgoc) / zdenom
      rem(jphoc) = remik * rn_gbahoc * sed_conc(jphoc) / zdenom
      rem(jpgon) = remik * rn_gbagon * sed_conc(jpgon) / zdenom
      rem(jpsfe) = remik * rn_gbapoc * sed_conc(jpsfe) / zdenom
      rem(jpbfe) = remik * rn_gbagoc * sed_conc(jpbfe) / zdenom
      rem(jpufe) = remik * rn_gbahoc * sed_conc(jpufe) / zdenom

      zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
      zsi_sat = max(0.0_rk, (zsi_eq - tr(jpsil) * 1.0e6_rk) / zsi_eq)
      si_remin_rate = rn_remdsi * ( &
         0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
         + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
      rem(jpdsi) = si_remin_rate * sed_conc(jpdsi)

      call carbonate_speciation(tr(jptal), tr(jpdic), temp, max(sal, 0.0_rk), max(pres, 0.0_rk), &
         max(dens, rtrn), hi, ph, co3, hco3, omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)
      ! NEMO bgclys.F90:171 / bgcsnk.F90:359 puts /rjjss INSIDE the exponentiation; our
      ! per-day convention requires *rday once after **rn_lyoco3 to compensate.
      rem(jpcal) = (max(sed_conc(jpcal) * rn_lyscal / rday * max(1.0_rk - omega_cal, 0.0_rk), 0.0_rk) &
                   ** rn_lyoco3) * rday
      rem(jpara) = (max(sed_conc(jpara) * rn_lysara / rday * max(1.0_rk - omega_ara, 0.0_rk), 0.0_rk) &
                   ** rn_lyoco3) * rday
   end subroutine sediment_remineralisation

   subroutine limit_sediment_remineralisation(sed, dep_area, h, max_dt, sediment_floor_conc, rem, sediment_source)
      real(rk), intent(in)    :: sed(ntracer), dep_area(ntracer), h, max_dt, sediment_floor_conc
      real(rk), intent(inout) :: rem(ntracer)
      real(rk), intent(out)   :: sediment_source(ntracer)

      integer  :: i
      real(rk) :: sediment_floor, rem_area, max_rem_area

      sediment_source = 0.0_rk
      sediment_floor = sediment_floor_conc * 1000.0_rk * h

      do i = jpdsi, jphoc
         rem_area = rem(i) / rday * 1000.0_rk * h
         max_rem_area = max(sed(i) - sediment_floor, 0.0_rk) / max_dt + dep_area(i)
         rem_area = min(max(rem_area, 0.0_rk), max_rem_area)
         rem(i) = rem_area * rday / (1000.0_rk * h)
         sediment_source(i) = dep_area(i) - rem_area
      end do
   end subroutine limit_sediment_remineralisation

   subroutine sediment_water_fluxes(tr, max_dt, rem, fer_target, sil_flux, po4_flux, oxy_flux, &
      din_flux, fer_flux, dic_flux, tal_flux)
      real(rk), intent(in)  :: tr(ntracer), max_dt, rem(ntracer), fer_target
      real(rk), intent(out) :: sil_flux, po4_flux, oxy_flux, din_flux, fer_flux, dic_flux, tal_flux

      real(rk) :: rem_c, rem_caco3, o2_sink, max_o2_sink, fer_flux_cap

      rem_c = rem(jppoc) + rem(jpgoc) + rem(jphoc)
      rem_caco3 = rem(jpcal) + rem(jpara)
      max_o2_sink = tr(jpoxy) * rday / max_dt
      o2_sink = min(rem_c * rato2c, max_o2_sink)

      sil_flux = rem(jpdsi)
      po4_flux = (rem(jppoc) + rem(jphoc)) * redfield_pc + rem(jpgon) * (redfield_pc / redfield_nc)
      oxy_flux = -o2_sink
      din_flux = 0.8_rk * (o2_sink - rem_c * rato2c) + (rem(jppoc) + rem(jphoc)) * redfield_nc + rem(jpgon)

      ! fer_flux from sediment remineralisation can bootstrap a runaway under
      ! repair-state mass injection (TMM matrix overshoots inject spurious bfe/sfe
      ! that sinks, accumulates in sediment, returns here as fer_flux, feeds biology,
      ! makes more bfe/sfe — loop gain >1). Cap the dissolved-Fe replenishment rate
      ! so that the bottom cell can't grow above fer_target faster than one BGC step.
      ! Excess sediment iron stays buried; mass-non-conservative on the upside, but
      ! mirrors physical "permanent burial" when bioavailable Fe is already saturated.
      fer_flux_cap = max(0.0_rk, fer_target - tr(jpfer)) * rday / max_dt
      fer_flux = min(rem(jpsfe) + rem(jpbfe) + rem(jpufe), fer_flux_cap)

      dic_flux = rem_c + rem_caco3
      tal_flux = -alknut * rem_c + 2.0_rk * rem_caco3
   end subroutine sediment_water_fluxes

end module uea_sediment

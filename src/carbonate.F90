#include "fabm_driver.h"

module uea_carbonate

   use fabm_types, only: rk
   use uea_shared, only: rtrn, temzer

   implicit none

   private

   public :: carbonate_speciation
   public :: co2_solubility
   public :: o2_solubility
   public :: gas_transfer_velocity

   real(rk), parameter :: third = 1.0_rk / 3.0_rk
   real(rk), parameter :: salchl = 1.0_rk / 1.80655_rk
   real(rk), parameter :: calcon = 1.03e-2_rk
   real(rk), parameter :: rgas = 83.143_rk
   real(rk), parameter :: co2_solubility_scale = 1.0e-6_rk
   real(rk), parameter :: o2_solubility_scale = 1.0_rk / 22.4144_rk

   real(rk), parameter :: c00 = -58.0931_rk, c01 = 90.5069_rk
   real(rk), parameter :: c02 = 22.2940_rk, c03 = 0.027766_rk
   real(rk), parameter :: c04 = -0.025888_rk, c05 = 0.0050578_rk
   real(rk), parameter :: akcc1 = -34.452_rk, akcc2 = -39.866_rk
   real(rk), parameter :: akcc3 = 110.21_rk, akcc4 = -7.5752e-6_rk
   real(rk), parameter :: devk1 = 24.2_rk, devk2 = 16.4_rk, devkb = 27.5_rk
   real(rk), parameter :: devk1t = 0.085_rk, devk2t = 0.04_rk, devkbt = 0.095_rk
   real(rk), parameter :: devks = 35.4_rk, devkst = 0.23_rk
   real(rk), parameter :: bor1 = 0.00023_rk, bor2 = 1.0_rk / 10.82_rk

   real(rk), parameter :: c10 = -2307.1266_rk, c11 = 2.83655_rk
   real(rk), parameter :: c12 = -1.5529413_rk, c13 = -4.0484_rk
   real(rk), parameter :: c14 = -0.20760841_rk, c15 = 0.08468345_rk
   real(rk), parameter :: c16 = -0.00654208_rk, c17 = -0.001005_rk
   real(rk), parameter :: c20 = -3351.6106_rk, c21 = -9.226508_rk
   real(rk), parameter :: c22 = -0.2005743_rk, c23 = -23.9722_rk
   real(rk), parameter :: c24 = -0.106901773_rk, c25 = 0.1130822_rk
   real(rk), parameter :: c26 = -0.00846934_rk, c27 = -0.001005_rk

   real(rk), parameter :: cb0 = -8966.90_rk, cb1 = -2890.53_rk
   real(rk), parameter :: cb2 = -77.942_rk, cb3 = 1.728_rk
   real(rk), parameter :: cb4 = -0.0996_rk, cb5 = 148.0248_rk
   real(rk), parameter :: cb6 = 137.1942_rk, cb7 = 1.62142_rk
   real(rk), parameter :: cb8 = -24.4344_rk, cb9 = -25.085_rk
   real(rk), parameter :: cb10 = -0.2474_rk, cb11 = 0.053105_rk
   real(rk), parameter :: cw0 = -13847.26_rk, cw1 = 148.9652_rk
   real(rk), parameter :: cw2 = -23.6521_rk, cw3 = 118.67_rk
   real(rk), parameter :: cw4 = -5.977_rk, cw5 = 1.0495_rk, cw6 = -0.01615_rk
   real(rk), parameter :: ox0 = -58.3877_rk, ox1 = 85.8079_rk
   real(rk), parameter :: ox2 = 23.8439_rk, ox3 = -0.034892_rk
   real(rk), parameter :: ox4 = 0.015568_rk, ox5 = -0.0019387_rk

contains

   subroutine carbonate_speciation(tal, dic, temp, sal, pres, dens, hi, ph, co3, hco3, &
      omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)
      real(rk), intent(in) :: tal, dic, temp, sal, pres, dens
      real(rk), intent(out) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk), intent(out) :: ak13, ak23, akb3, akw3, aksp, aksara, borat

      integer :: iter
      real(rk) :: salt, tkel, zsqrt, sal15, zlogt, ztr, cl, tc, pres_bar
      real(rk) :: ckb, ck1, ck2, ckw, ak1, ak2, akb, aksp0, cpexp
      real(rk) :: h, carbonate_alkalinity, discriminant, h_next

      salt = max(sal, 1.0e-6_rk)
      tkel = max(temp + temzer, 250.0_rk)
      zsqrt = sqrt(salt)
      sal15 = salt ** 1.5_rk
      zlogt = log(tkel)
      ztr = 1.0_rk / tkel
      cl = salt * salchl
      tc = temp
      pres_bar = max(pres, 0.0_rk) / 10.0_rk

      ckb = (cb0 + cb1 * zsqrt + cb2 * salt + cb3 * sal15 + cb4 * salt ** 2) * ztr &
         + (cb5 + cb6 * zsqrt + cb7 * salt) &
         + (cb8 + cb9 * zsqrt + cb10 * salt) * zlogt + cb11 * zsqrt * tkel
      ck1 = c10 * ztr + c11 + c12 * zlogt + (c13 * ztr + c14) * zsqrt &
         + c15 * salt + c16 * sal15 + log(max(1.0_rk + c17 * salt, rtrn))
      ck2 = c20 * ztr + c21 + c22 * zlogt + (c23 * ztr + c24) * zsqrt &
         + c25 * salt + c26 * sal15 + log(max(1.0_rk + c27 * salt, rtrn))
      ckw = cw0 * ztr + cw1 + cw2 * zlogt + (cw3 * ztr + cw4 + cw5 * zlogt) * zsqrt + cw6 * salt

      ak1 = exp(ck1)
      ak2 = exp(ck2)
      akb = exp(ckb)
      akw3 = exp(ckw)

      aksp0 = 1.0e-7_rk * (akcc1 + akcc2 * salt ** third + akcc3 * log10(salt) + akcc4 * tkel ** 2)
      cpexp = pres_bar / (rgas * tkel)
      akb3 = akb * exp(cpexp * (devkb - devkbt * tc))
      ak13 = ak1 * exp(cpexp * (devk1 - devk1t * tc))
      ak23 = ak2 * exp(cpexp * (devk2 - devk2t * tc))
      aksp = aksp0 * exp(cpexp * (devks - devkst * tc))
      aksara = 1.45_rk * aksp0 * exp(cpexp * (32.8_rk - devkst * tc))
      borat = bor1 * max(dens, rtrn) * 1.0e-3_rk * cl * bor2

      h = 1.0e-8_rk
      do iter = 1, 10
         carbonate_alkalinity = tal - (akw3 / h - h + borat / (1.0_rk + h / akb3))
         carbonate_alkalinity = max(carbonate_alkalinity, rtrn)
         discriminant = (dic - carbonate_alkalinity) ** 2 &
            + 4.0_rk * (carbonate_alkalinity * ak23 / ak13) * (2.0_rk * dic - carbonate_alkalinity)
         discriminant = max(discriminant, 0.0_rk)
         h_next = 0.5_rk * ak13 / carbonate_alkalinity * ((dic - carbonate_alkalinity) + sqrt(discriminant))
         if (h_next > 0.0_rk) h = min(max(h_next, 1.0e-12_rk), 1.0e-3_rk)
      end do

      hi = h
      carbonate_alkalinity = tal - (akw3 / hi - hi + borat / (1.0_rk + hi / akb3))
      carbonate_alkalinity = max(carbonate_alkalinity, 0.0_rk)
      co3 = max(carbonate_alkalinity / (2.0_rk + hi / ak23), 0.0_rk)
      hco3 = max(carbonate_alkalinity / (1.0_rk + 2.0_rk * ak23 / hi), 0.0_rk)
      omega_cal = co3 * calcon / max(aksp, rtrn)
      omega_ara = co3 * calcon / max(aksara, rtrn)
      ph = -log10(max(hi, rtrn))
   end subroutine carbonate_speciation

   elemental real(rk) function co2_solubility(temp, sal)
      real(rk), intent(in) :: temp, sal

      real(rk) :: tkel, qtt, qtt2

      tkel = max(temp + temzer, 250.0_rk)
      qtt = 0.01_rk * tkel
      qtt2 = qtt ** 2
      co2_solubility = exp(c00 + c01 / qtt + c02 * log(qtt) &
         + max(sal, 0.0_rk) * (c03 + c04 * qtt + c05 * qtt2)) * co2_solubility_scale
   end function co2_solubility

   elemental real(rk) function o2_solubility(temp, sal)
      real(rk), intent(in) :: temp, sal

      real(rk) :: tkel, qtt, qtt2

      tkel = max(temp + temzer, 250.0_rk)
      qtt = 0.01_rk * tkel
      qtt2 = qtt ** 2
      o2_solubility = exp(ox0 + ox1 / qtt + ox2 * log(qtt) &
         + max(sal, 0.0_rk) * (ox3 + ox4 * qtt + ox5 * qtt2)) * o2_solubility_scale
   end function o2_solubility

   elemental subroutine gas_transfer_velocity(temp, wind, ice, kgco2, kgo2)
      real(rk), intent(in)  :: temp, wind, ice
      real(rk), intent(out) :: kgco2, kgo2

      real(rk) :: ttc, ttc2, ttc3, ttc4, kgwan, schmico2, schmio2

      ttc = min(39.0_rk, temp)
      ttc2 = ttc ** 2
      ttc3 = ttc ** 3
      ttc4 = ttc ** 4
      kgwan = 0.251_rk * wind * wind / 100.0_rk / 3600.0_rk * (1.0_rk - ice)
      schmico2 = 2116.8_rk - 136.25_rk * ttc + 4.7353_rk * ttc2 - 0.092307_rk * ttc3 + 0.0007555_rk * ttc4
      schmio2 = 1920.4_rk - 135.6_rk * ttc + 5.2122_rk * ttc2 - 0.10939_rk * ttc3 + 0.00093777_rk * ttc4
      kgco2 = kgwan * sqrt(660.0_rk / max(schmico2, rtrn))
      kgo2 = kgwan * sqrt(660.0_rk / max(schmio2, rtrn))
   end subroutine gas_transfer_velocity

end module uea_carbonate

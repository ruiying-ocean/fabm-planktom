#include "fabm_driver.h"

module uea_iron

   use fabm_types, only: rk
   use uea_shared, only: ntracer, jpfer, jpdsi, jpcal, jpsfe, jpbfe, jpufe, jppoc, jpgoc, jphoc, &
      rtrn, deg_kelvin

   implicit none

   private

   public :: iron_scavenging
   public :: iron_scavenging_redistribution
   public :: iron_demand
   public :: iron_particle_dy

contains

   subroutine iron_scavenging(tr, temp, ligand, rn_scmfer, rn_scofer, xscave)
      ! Free-iron scavenging onto particles. Returns the total fer loss rate
      ! (xscave). NEMO PlankTOM bgcsnk.F90:236-256 deletes this mass; see
      ! iron_scavenging_redistribution for the mass-conserving variant.
      real(rk), intent(in)  :: tr(ntracer), temp, ligand, rn_scmfer, rn_scofer
      real(rk), intent(out) :: xscave

      real(rk) :: xkeq, xfeequi, xlam1b, totprt, lig_b

      xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
      lig_b = 1.0_rk + ligand * xkeq - xkeq * tr(jpfer)
      xfeequi = (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) / (2.0_rk * xkeq)
      totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
      xlam1b = rn_scmfer + rn_scofer * totprt * 1.0e6_rk
      xscave = xfeequi * xlam1b
   end subroutine iron_scavenging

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

      real(rk) :: xkeq, xfeequi, xlam1b, totprt, lig_b, organic_share

      xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
      lig_b = 1.0_rk + ligand * xkeq - xkeq * tr(jpfer)
      xfeequi = (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) / (2.0_rk * xkeq)
      totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
      xlam1b = rn_scmfer + rn_scofer * totprt * 1.0e6_rk
      xscave = xfeequi * xlam1b

      ! Fraction of xlam1b attributable to poc/goc/hoc respectively.
      ! cal/dsi and the rn_scmfer constant are absorbed without redistribution.
      organic_share = rn_scofer * 1.0e6_rk / max(xlam1b, rtrn)
      xscave_to_sfe = xscave * organic_share * tr(jppoc)
      xscave_to_bfe = xscave * organic_share * tr(jpgoc)
      xscave_to_ufe = xscave * organic_share * tr(jphoc)
   end subroutine iron_scavenging_redistribution

   subroutine iron_demand(tr, temp, ligand, rn_scmfer, rn_scofer, limiter_dt_days, &
      fe_uptake, ubafer, fe_regen, xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, limiter_scale)
      ! Computes fer scavenging and the BGC iron-availability limiter scale
      ! in one place. xscave/xscave_to_sfe/xscave_to_bfe/xscave_to_ufe are
      ! scaled by limiter before return; the caller is responsible for applying
      ! limiter_scale to growth_c/growth_fe/growth_chl/docphy/si_uptake/ubafer
      ! (these aren't iron-specific so they stay in the caller's BGC do-loop).
      !
      ! The 1e-13 mol/L floor matches NEMO PlankTOM bgcnul.F90:152-159 zprotec
      ! for fer. xscave is scaled because it's an Euler-discretised first-order
      ! sink on tr(jpfer); without scaling, large dt values can drain fer past
      ! its floor in one step and trigger FABMOS check_state repair-injection.
      real(rk), intent(in)    :: tr(ntracer), temp, ligand, rn_scmfer, rn_scofer
      real(rk), intent(in)    :: limiter_dt_days, fe_uptake, fe_regen
      real(rk), intent(inout) :: ubafer
      real(rk), intent(out)   :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, limiter_scale

      real(rk) :: nutrient_demand, nutrient_available

      call iron_scavenging_redistribution(tr, temp, ligand, rn_scmfer, rn_scofer, &
         xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe)

      nutrient_demand    = fe_uptake + ubafer + xscave
      nutrient_available = max(0.0_rk, (tr(jpfer) - 1.0e-13_rk) / max(limiter_dt_days, rtrn) + fe_regen)
      if (nutrient_demand > nutrient_available) then
         limiter_scale = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
         xscave        = xscave        * limiter_scale
         xscave_to_sfe = xscave_to_sfe * limiter_scale
         xscave_to_bfe = xscave_to_bfe * limiter_scale
         xscave_to_ufe = xscave_to_ufe * limiter_scale
         ubafer        = ubafer        * limiter_scale
      else
         limiter_scale = 1.0_rk
      end if
   end subroutine iron_demand

   subroutine iron_particle_dy(tr, limiter_dt_days, ferat3, sfe_in, bfe_in, ufe_in, &
      remsfe, rembfe, remufe, xaggfe, torgel, torcru, poc_grazed, goc_grazed, hoc_grazed, &
      xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, dy_sfe, dy_bfe, dy_ufe)
      ! Assembles the right-hand side for the small/big/huge particle iron pools
      ! and applies the floor-on-Fe:C-ratio guard from NEMO bgcnul.F90:152-159.
      ! The guard prevents dy from drawing the iron-to-carbon ratio below
      ! 1e-10 mol Fe / mol C in one step (typical floor; protects against
      ! Euler overshoot when scavenging+grazing+remin all fire simultaneously).
      ! Gel/cru mortality iron flows to UFE (its carbon flows to HOC), matching
      ! NEMO bgcbio.F90:496-503.
      real(rk), intent(in)    :: tr(ntracer), limiter_dt_days, ferat3
      real(rk), intent(in)    :: sfe_in, bfe_in, ufe_in, remsfe, rembfe, remufe, xaggfe
      real(rk), intent(in)    :: torgel, torcru, poc_grazed, goc_grazed, hoc_grazed
      real(rk), intent(in)    :: xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk), intent(inout) :: dy_sfe, dy_bfe, dy_ufe

      real(rk) :: sfe_grazed, bfe_grazed, ufe_grazed
      real(rk), parameter :: feratc_floor = 1.0e-10_rk

      sfe_grazed = poc_grazed * tr(jpsfe) / (tr(jppoc) + rtrn)
      bfe_grazed = goc_grazed * tr(jpbfe) / (tr(jpgoc) + rtrn)
      ufe_grazed = hoc_grazed * tr(jpufe) / (tr(jphoc) + rtrn)

      dy_sfe = dy_sfe + sfe_in - remsfe - sfe_grazed - xaggfe + xscave_to_sfe
      dy_bfe = dy_bfe + bfe_in - rembfe - bfe_grazed + xaggfe + xscave_to_bfe
      dy_ufe = dy_ufe + ufe_in + (torgel + torcru) * ferat3 - remufe - ufe_grazed + xscave_to_ufe

      dy_sfe = max(dy_sfe, &
         -tr(jpsfe) * feratc_floor / (max(tr(jppoc), feratc_floor) * max(limiter_dt_days, rtrn)))
      dy_bfe = max(dy_bfe, &
         -tr(jpbfe) * feratc_floor / (max(tr(jpgoc), feratc_floor) * max(limiter_dt_days, rtrn)))
      dy_ufe = max(dy_ufe, &
         -tr(jpufe) * feratc_floor / (max(tr(jphoc), feratc_floor) * max(limiter_dt_days, rtrn)))
   end subroutine iron_particle_dy

end module uea_iron

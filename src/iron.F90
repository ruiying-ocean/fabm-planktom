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
   public :: iron_pisces_chemistry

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

   subroutine iron_particle_dy(tr, ferat3, sfe_in, bfe_in, ufe_in, &
      remsfe, rembfe, remufe, xaggfe, torgel, torcru, poc_grazed, goc_grazed, hoc_grazed, &
      xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, dy_sfe, dy_bfe, dy_ufe)
      ! Assembles the right-hand side for the small/big/huge particle iron pools.
      ! Gel/cru mortality iron flows to UFE (its carbon flows to HOC), matching
      ! NEMO bgcbio.F90:496-503.
      real(rk), intent(in)    :: tr(ntracer), ferat3
      real(rk), intent(in)    :: sfe_in, bfe_in, ufe_in, remsfe, rembfe, remufe, xaggfe
      real(rk), intent(in)    :: torgel, torcru, poc_grazed, goc_grazed, hoc_grazed
      real(rk), intent(in)    :: xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk), intent(inout) :: dy_sfe, dy_bfe, dy_ufe

      real(rk) :: sfe_grazed, bfe_grazed, ufe_grazed

      sfe_grazed = poc_grazed * tr(jpsfe) / (tr(jppoc) + rtrn)
      bfe_grazed = goc_grazed * tr(jpbfe) / (tr(jpgoc) + rtrn)
      ufe_grazed = hoc_grazed * tr(jpufe) / (tr(jphoc) + rtrn)

      dy_sfe = dy_sfe + sfe_in - remsfe - sfe_grazed - xaggfe + xscave_to_sfe
      dy_bfe = dy_bfe + bfe_in - rembfe - bfe_grazed + xaggfe + xscave_to_bfe
      dy_ufe = dy_ufe + ufe_in + (torgel + torcru) * ferat3 - remufe - ufe_grazed + xscave_to_ufe
   end subroutine iron_particle_dy

   subroutine iron_pisces_chemistry(tr, fer, doc, hi, temp, sal, etot_ndcy, fr_i, &
      cell_lat, cell_depth, xdiss, zdust, &
      ligand_total, xlam1, xlamdust, kfep, light_par, &
      xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, &
      fer_extra_loss, fer_photolysis_gain, &
      dy_sfe_coll, dy_bfe_coll, dy_ufe_coll, &
      diag_fe3, diag_fel1, diag_scav, diag_coll, diag_precip)
      ! PISCES-style iron chemistry, ported from fabm-pisces/src/iron.F90.
      ! Computes:
      !   * Free Fe' from total-ligand equilibrium (Aumont & Bopp 2006, eq 65)
      !   * Scavenging onto poc/goc/hoc/cal/dsi + dust (xlam1 + xlamdust*zdust + 3e-5)
      !   * Colloidal pumping of FeL by shear via DOC/POC (sfe-bound) and GOC/HOC (bfe-, ufe-bound)
      !   * Nanoparticle precipitation when Fe' > Fe3+ solubility (Liu & Millero 1999)
      !   * Coastal extra scavenging (latitude- and depth-dependent zcoag)
      !   * Photolysis of organic Fe complexes (zsoufer)
      ! Mass routing:
      !   * Scavenging onto organic particles (poc/goc/hoc): routed to sfe/bfe/ufe by proportion (xscave_to_*)
      !   * Scavenging onto cal/dsi/dust/baseline: irreversible (lost from accounting)
      !   * Colloidal pumping: routed to sfe/bfe/ufe (added via dy_*_coll)
      !   * Precipitation, zcoag: irreversible (fer_extra_loss, no destination)
      !   * Photolysis: non-conservative source on fer (fer_photolysis_gain)
      ! All rates are per day (caller divides dy by rday before _ADD_SOURCE_).
      real(rk), intent(in)  :: tr(ntracer), fer, doc, hi, temp, sal
      real(rk), intent(in)  :: etot_ndcy, fr_i, cell_lat, cell_depth, xdiss, zdust
      real(rk), intent(in)  :: ligand_total, xlam1, xlamdust, kfep, light_par
      real(rk), intent(out) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk), intent(out) :: fer_extra_loss, fer_photolysis_gain
      real(rk), intent(out) :: dy_sfe_coll, dy_bfe_coll, dy_ufe_coll
      real(rk), intent(out) :: diag_fe3, diag_fel1, diag_scav, diag_coll, diag_precip

      real(rk) :: ztkel, zsal, zis, fekeq, ztkel1, fesol1, fesol2, fesol3, fesol4, fesol5
      real(rk) :: zhplus, fe3sol, zFe3, zFeL1, zfeequi, zfecoll
      real(rk) :: ztrc, totprt_org, xlam_total, zscave_dust, zscave_min
      real(rk) :: zlam1a, zlam1b_goc, zlam1b_hoc
      real(rk) :: zaggdfea, zaggdfeb, zaggdfec, precip
      real(rk) :: zlamfac, zdep, zcoag, zlight, zsoufer
      real(rk) :: lig_b, denom_total, hoc_share

      ztkel = temp + deg_kelvin
      zsal  = max(sal, 0.0_rk)
      zis   = 19.924_rk * zsal / max(1000.0_rk - 1.005_rk * zsal, rtrn)

      ! Iron-ligand equilibrium constant (Aumont & Bopp 2006). Same as PlankTOM xkeq.
      fekeq  = 10.0_rk ** (17.27_rk - 1565.7_rk / max(ztkel, rtrn))

      ! Fe(III) solubility coefficients (Liu & Millero 1999), valid T > 5 degC.
      ztkel1 = max(5.0_rk, temp) + deg_kelvin
      fesol1 = 10.0_rk ** (-13.486_rk - 0.1856_rk * sqrt(zis) + 0.3073_rk * zis + 5254.0_rk / ztkel1)
      fesol2 = 10.0_rk ** (2.517_rk - 0.8885_rk * sqrt(zis) + 0.2139_rk * zis - 1320.0_rk / ztkel1)
      fesol3 = 10.0_rk ** (0.4511_rk - 0.3305_rk * sqrt(zis) - 1996.0_rk / ztkel1)
      fesol4 = 10.0_rk ** (-0.2965_rk - 0.7881_rk * sqrt(zis) - 4086.0_rk / ztkel1)
      fesol5 = 10.0_rk ** (4.4466_rk - 0.8505_rk * sqrt(zis) - 7980.0_rk / ztkel1)

      ! Free inorganic Fe' (zFe3) from quadratic; FeL1 is the remainder.
      lig_b = 1.0_rk + ligand_total * fekeq - fekeq * fer
      zFe3  = (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * fer * fekeq)) / (2.0_rk * fekeq)
      zfeequi = zFe3
      zFeL1   = max(0.0_rk, fer - zFe3)
      zfecoll = 0.5_rk * zFeL1                              ! colloidal fraction of FeL1

      diag_fe3  = zFe3
      diag_fel1 = zFeL1

      ! Scavenging onto particles. xlam_total includes 3e-5 baseline + dust + organic-particle term.
      ! totprt_org is in umol/L (multiplied by 1e6); zdust is in g/m3 (PISCES convention).
      ! Cal/dsi/dust scavenging is irreversible (no redistribution destination).
      totprt_org = (tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)) * 1.0e6_rk
      zscave_dust = xlamdust * max(zdust, 0.0_rk)
      zscave_min  = 3.0e-5_rk
      xlam_total  = zscave_min + zscave_dust + xlam1 * totprt_org
      xscave      = zfeequi * xlam_total

      ! Redistribute the organic-particle fraction back to sfe/bfe/ufe.
      ! cal/dsi/dust/baseline absorb the remainder irreversibly (matches PISCES behaviour).
      denom_total = max(xlam_total, rtrn)
      xscave_to_sfe = xscave * xlam1 * tr(jppoc) * 1.0e6_rk / denom_total
      xscave_to_bfe = xscave * xlam1 * tr(jpgoc) * 1.0e6_rk / denom_total
      xscave_to_ufe = xscave * xlam1 * tr(jphoc) * 1.0e6_rk / denom_total

      ! Coastal extra scavenging (PISCES iron.F90:180-183). Hardcoded latitude band
      ! (55 S to 25 S) and bottom-tapered with depth — irreversible loss.
      zlamfac = max(0.0_rk, min(1.0_rk, (cell_lat + 55.0_rk) / 30.0_rk))
      zdep    = min(1.0_rk, 1000.0_rk / max(cell_depth, 1.0_rk))
      zcoag   = 1.0e-4_rk * (1.0_rk - zlamfac) * zdep * fer

      ! Colloidal pumping of FeL by shear. PISCES eq 61a/b:
      !   sfe: (0.369*0.3*doc + 102.4*poc)*xdiss + 114*0.3*doc           [DOC + POC sources, with Brownian DOC]
      !   bfe: 3.53e3 * goc * xdiss                                       [GOC source]
      ! Extending to ufe with the same coefficient as goc.
      zlam1a     = (0.369_rk * 0.3_rk * doc + 102.4_rk * tr(jppoc)) * xdiss &
                   + 114.0_rk * 0.3_rk * doc
      zlam1b_goc = 3.53e3_rk * tr(jpgoc) * xdiss
      zlam1b_hoc = 3.53e3_rk * tr(jphoc) * xdiss
      zaggdfea   = zlam1a * zfecoll
      zaggdfeb   = zlam1b_goc * zfecoll
      zaggdfec   = zlam1b_hoc * zfecoll

      dy_sfe_coll = zaggdfea
      dy_bfe_coll = zaggdfeb
      dy_ufe_coll = zaggdfec
      diag_coll   = zaggdfea + zaggdfeb + zaggdfec

      ! Nanoparticle precipitation: Fe' above its inorganic-Fe3+ solubility (pH/T/S-dependent).
      ! Irreversible loss from fer; no destination pool.
      zhplus = max(rtrn, hi)
      fe3sol = fesol1 * (zhplus ** 3 + fesol2 * zhplus ** 2 &
                         + fesol3 * zhplus + fesol4 + fesol5 / zhplus)
      precip = max(0.0_rk, zFe3 - fe3sol) * kfep
      diag_precip = precip

      ! Photolysis of organic Fe complexes (light-driven Fe regeneration to fer).
      ! Reduced by ice cover; saturates at low fer (zsoufer -> 1 when fer << 2e-11).
      ! Non-conservative source.
      zlight  = (1.0_rk - exp(-max(etot_ndcy, 0.0_rk) / max(light_par, rtrn))) &
                * (1.0_rk - min(max(fr_i, 0.0_rk), 1.0_rk))
      zsoufer = zlight * 2.0e-11_rk / (2.0e-11_rk + max(fer, 0.0_rk))
      ! 0.002 * 4e-10 is the PISCES photolysis rate constant (mol Fe L-1 d-1 at zsoufer=1).
      fer_photolysis_gain = 0.002_rk * 4.0e-10_rk * zsoufer

      fer_extra_loss = precip + zcoag
      diag_scav      = xscave
   end subroutine iron_pisces_chemistry

end module uea_iron

!=======================================================================
! Routine cloudtrans
! Calcule la transmittance directe (t_dir) et diffuse (t_diff) a travers
! une couche nuageuse [cloudbase, cloudtop] pour tout trajet z1 -> z2
! (montant ou descendant) - Calibree sur Shapiro (1982) Table 10
!=======================================================================
      subroutine cloudtrans(z1,z2,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
      implicit none
      real*8 z1,z2,zenith,cloudbase,cloudtop,cloudfrac,t_dir,t_diff
      integer cloudt
      real*8 tau_c,dz_cloud,z_min,z_max,z_low,z_high,frac_path,tau_eff
      real*8 cos_z,cf,rcloud,t_tot_full,t_tot_part,t_beam,t_scat

      t_dir  = 1.D0
      t_diff = 0.D0

      if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return

      z_min = min(z1, z2)
      z_max = max(z1, z2)
      if (z_max .le. cloudbase) return
      if (z_min .ge. cloudtop) return
      ! Nominal vertical cloud optical depths (tau_c) derived by two-stream
      ! Delta-Eddington inversion (Joseph et al. 1976, JAS 33, 2452-2459)
      ! of the zenith cloud albedos R_cloud(0) from Shapiro (1982, AFGL-TR-82-0039, Table 10)
      ! as implemented in cloudreflectance.f, assuming conservative scattering (omega_0 = 1)
      ! and standard cloud droplet asymmetry factor g = 0.85:
      !   tau_c = R_cloud(0) / [ 0.75 * (1 - g) * (1 - R_cloud(0)) ]
      select case (cloudt)
         case (1) ! Thin Cirrus / Cirrostratus
            tau_c = 1.1D0
         case (2) ! Thick Cirrus / Cirrostratus
            tau_c = 3.1D0
         case (3) ! Altostratus / Altocumulus
            tau_c = 11.5D0
         case (4) ! Stratocumulus / Stratus
            tau_c = 13.8D0
         case (5) ! Cumulus / Cumulonimbus
            tau_c = 9.6D0
      end select

      dz_cloud = max(1.D0, cloudtop - cloudbase)
      z_low    = max(z_min, cloudbase)
      z_high   = min(z_max, cloudtop)
      if (z_high .le. z_low) return

      frac_path = (z_high - z_low) / dz_cloud
      tau_eff   = tau_c * frac_path

      call cloudreflectance(dacos(min(1.D0, dabs(dcos(zenith)))), cloudt, rcloud)

      rcloud = max(0.D0, min(0.99D0, rcloud))
      t_tot_full = 1.D0 - rcloud

      t_tot_part = t_tot_full ** frac_path

      cos_z  = max(0.05D0, dabs(dcos(zenith)))
      t_beam = min(t_tot_part, dexp(-tau_eff / cos_z))
      t_scat = max(0.D0, t_tot_part - t_beam)

      cf     = max(0.D0, min(1.D0, cloudfrac / 100.D0))
      t_dir  = (1.D0 - cf) + cf * t_beam
      t_diff = cf * t_scat

      return
      end


!=======================================================================
! Routine compute_cloudtop_rad
! Computes the upward diffuse radiance emerging from the cloud top at
! impact point (rx_ct, ry_ct, cloudtop) for a downward-looking observer
! above the clouds (z_obs > cloudtop, angvis < 0 deg).
!=======================================================================
      subroutine compute_cloudtop_rad(x_ct, y_ct, rx_ct, ry_ct, cloudtop, cloudbase, cloudt, cloudfrac, &
           rx_obs, ry_obs, z_obs, nbx, nby, dx, dy, nsrc_act, src_x, src_y, src_stype, src_rx, src_ry, src_z, &
           nrefl_act, refl_isrc, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl, &
           lamplu, pvalno, altsol, drefle, ofill, obsH, tranam, tabs, tranaa, haer, tranal, hlay, &
           omefov, diamobj, fctcld, src_fctcld)
      implicit none
      integer width, nzon
      real*8 pi
      parameter (width=512, nzon=256)
      parameter (pi=3.141592653589793D0)

      integer x_ct, y_ct, cloudt, nbx, nby, nsrc_act, nrefl_act
      integer src_x(max(1, nsrc_act)), src_y(max(1, nsrc_act)), src_stype(max(1, nsrc_act))
      integer refl_isrc(max(1, nrefl_act)), refl_x(max(1, nrefl_act)), refl_y(max(1, nrefl_act))

      real*8 rx_ct, ry_ct, cloudtop, cloudbase, cloudfrac, rx_obs, ry_obs, z_obs, dx, dy
      real*8 src_rx(max(1, nsrc_act)), src_ry(max(1, nsrc_act)), src_z(max(1, nsrc_act))
      real*8 refl_rx(max(1, nrefl_act)), refl_ry(max(1, nrefl_act)), refl_z(max(1, nrefl_act))
      real*8 refl_irefl(max(1, nrefl_act))
      real*8 lamplu(width, width, nzon), pvalno(181, nzon)
      real*8 altsol(width, width), drefle(width, width), ofill(width, width), obsH(width, width)
      real*8 tranam, tabs, tranaa, haer, tranal, hlay, omefov, diamobj
      real*8 fctcld, src_fctcld(max(1, nsrc_act))

      integer isrc, irefl_idx, x_s, y_s, x_sr, y_sr, stype, anglez
      real*8 rx_s, ry_s, z_s, rx_sr, ry_sr, z_sr
      real*8 tau_c, dz_cloud, dz_eff, tau_eff, sigma_ct, r_max2, r_horiz2
      real*8 gauss_norm, w_gauss, cf, rad2deg, arg_exp
      real*8 dist2, distd, zenith, cos_z, transm, transa, transl
      real*8 hh, ff1, ff2, block_fac, p_dir, t_dir, t_diff, t_cld_scat, rcloud
      real*8 fl_contrib, dist_obs_ct, zen_obs, att_obs_ct, scale_flux

      fctcld = 0.D0
      src_fctcld = 0.D0

      if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return
      cf = max(0.D0, min(1.D0, cloudfrac / 100.D0))
      if (cf .le. 0.D0) return

      rad2deg = 180.D0 / pi
      dz_cloud = max(1.D0, cloudtop - cloudbase)

      ! Nominal vertical cloud optical depths calibrated on Shapiro (1982) Table 10 (g = 0.85)
      select case (cloudt)
         case (1)
            tau_c = 1.1D0
         case (2)
            tau_c = 3.1D0
         case (3)
            tau_c = 11.5D0
         case (4)
            tau_c = 13.8D0
         case (5)
            tau_c = 9.6D0
      end select

      ! Atmospheric transmittance from cloud-top impact point to observer
      dist_obs_ct = dsqrt((rx_obs - rx_ct)**2 + (ry_obs - ry_ct)**2 + (z_obs - cloudtop)**2)
      if (dist_obs_ct .le. 0.D0) return
      call anglezenithal(rx_ct, ry_ct, cloudtop, rx_obs, ry_obs, z_obs, zen_obs)
      call transmitm(zen_obs, cloudtop, z_obs, dist_obs_ct, transm, tranam, tabs)
      call transmita(zen_obs, cloudtop, z_obs, dist_obs_ct, haer, transa, tranaa)
      call transmita(zen_obs, cloudtop, z_obs, dist_obs_ct, hlay, transl, tranal)
      att_obs_ct = transm * transa * transl

      ! Conversion factor from Lambertian radiance [W/sr/m^2/nm] to ILLUMINA flux units
      scale_flux = omefov * pi * (diamobj / 2.D0)**2 * att_obs_ct

      ! --- 1. Direct lamps below, inside, or above the cloud layer ---
      do isrc = 1, nsrc_act
         x_s   = src_x(isrc)
         y_s   = src_y(isrc)
         stype = src_stype(isrc)
         rx_s  = src_rx(isrc)
         ry_s  = src_ry(isrc)
         z_s   = src_z(isrc)

         if (z_s .le. cloudtop) then
            ! Source below or inside cloud: lamplu is already spatially blurred at cloud top in illumina.f90
            if ((x_s .ne. x_ct) .or. (y_s .ne. y_ct)) cycle

            call blocking(x_s, y_s, z_s, x_ct, y_ct, cloudtop, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            dist2 = (cloudtop - z_s)**2
            distd = max(1.D0, dsqrt(dist2))
            call anglezenithal(rx_s, ry_s, z_s, rx_ct, ry_ct, cloudtop, zenith)

            call transmitm(zenith, z_s, cloudtop, distd, transm, tranam, tabs)
            call transmita(zenith, z_s, cloudtop, distd, haer, transa, tranaa)
            call transmita(zenith, z_s, cloudtop, distd, hlay, transl, tranal)

            anglez = idnint(rad2deg * zenith) + 1
            p_dir = pvalno(anglez, stype)

            call cloudtrans(z_s, cloudtop, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
            t_cld_scat = t_dir + t_diff
            if (t_cld_scat .le. 0.D0) cycle

            fl_contrib = (lamplu(x_s, y_s, stype) / (dx * dy)) * (2.D0 * pi * p_dir) * transm * transa * transl * &
                         block_fac * t_cld_scat * cf
            src_fctcld(isrc) = src_fctcld(isrc) + (fl_contrib / pi) * scale_flux
         else
            ! Source strictly above cloud top (z_s > cloudtop): downward illumination reflected off cloud top
            r_horiz2 = (rx_ct - rx_s)**2 + (ry_ct - ry_s)**2
            dist2 = r_horiz2 + (z_s - cloudtop)**2
            if (dist2 .lt. max(100.D0, 0.25D0 * dx * dx)) cycle

            call blocking(x_s, y_s, z_s, x_ct, y_ct, cloudtop, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            distd = dsqrt(dist2)
            call anglezenithal(rx_s, ry_s, z_s, rx_ct, ry_ct, cloudtop, zenith)
            cos_z = max(0.05D0, dabs(dcos(zenith)))

            call transmitm(zenith, z_s, cloudtop, distd, transm, tranam, tabs)
            call transmita(zenith, z_s, cloudtop, distd, haer, transa, tranaa)
            call transmita(zenith, z_s, cloudtop, distd, hlay, transl, tranal)
            anglez = idnint(rad2deg * zenith) + 1
            p_dir = pvalno(anglez, stype)
            call cloudreflectance(pi - zenith, cloudt, rcloud)

            fl_contrib = lamplu(x_s, y_s, stype) * p_dir * (cos_z / dist2) * transm * transa * transl * &
                         block_fac * rcloud * cf
            src_fctcld(isrc) = src_fctcld(isrc) + (fl_contrib / pi) * scale_flux


         endif
      enddo

      ! --- 2. Ground reflections below or above the cloud layer ---
      do irefl_idx = 1, nrefl_act
         isrc = refl_isrc(irefl_idx)
         x_sr = refl_x(irefl_idx)
         y_sr = refl_y(irefl_idx)
         rx_sr = refl_rx(irefl_idx)
         ry_sr = refl_ry(irefl_idx)
         z_sr = refl_z(irefl_idx)

         if (z_sr .le. cloudtop) then
            dz_eff = max(1.D0, min(dz_cloud, cloudtop - z_sr))
            tau_eff = tau_c * (dz_eff / dz_cloud)
            sigma_ct = max(0.5D0 * dx, dz_eff / dsqrt(max(1.D0, 3.D0 * tau_eff * (1.D0 - 0.85D0))))
            r_max2 = (3.5D0 * sigma_ct)**2

            r_horiz2 = (rx_ct - rx_sr)**2 + (ry_ct - ry_sr)**2
            if (r_horiz2 .gt. r_max2) cycle

            call blocking(x_sr, y_sr, z_sr, x_ct, y_ct, cloudtop, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            dist2 = r_horiz2 + (cloudtop - z_sr)**2
            distd = dsqrt(dist2)
            call anglezenithal(rx_sr, ry_sr, z_sr, rx_ct, ry_ct, cloudtop, zenith)

            call transmitm(zenith, z_sr, cloudtop, distd, transm, tranam, tabs)
            call transmita(zenith, z_sr, cloudtop, distd, haer, transa, tranaa)
            call transmita(zenith, z_sr, cloudtop, distd, hlay, transl, tranal)

            call cloudtrans(z_sr, cloudtop, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
            t_cld_scat = t_dir + t_diff
            if (t_cld_scat .le. 0.D0) cycle

            arg_exp = -0.5D0 * r_horiz2 / (sigma_ct * sigma_ct)
            if (arg_exp .lt. -50.D0) cycle
            gauss_norm = 1.D0 / (2.D0 * pi * sigma_ct * sigma_ct)
            w_gauss = gauss_norm * dexp(arg_exp)

            fl_contrib = refl_irefl(irefl_idx) * pi * (dx * dy) * transm * transa * transl * block_fac * &
                         t_cld_scat * w_gauss * cf
            src_fctcld(isrc) = src_fctcld(isrc) + (fl_contrib / pi) * scale_flux
         else
            ! Ground pixel above cloud top (z_sr > cloudtop) reflecting onto cloud top
            r_horiz2 = (rx_ct - rx_sr)**2 + (ry_ct - ry_sr)**2
            dist2 = r_horiz2 + (z_sr - cloudtop)**2
            if (dist2 .lt. max(100.D0, 0.25D0 * dx * dx)) cycle

            call blocking(x_sr, y_sr, z_sr, x_ct, y_ct, cloudtop, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            distd = dsqrt(dist2)
            call anglezenithal(rx_sr, ry_sr, z_sr, rx_ct, ry_ct, cloudtop, zenith)
            cos_z = max(0.05D0, dabs(dcos(zenith)))
            call transmitm(zenith, z_sr, cloudtop, distd, transm, tranam, tabs)
            call transmita(zenith, z_sr, cloudtop, distd, haer, transa, tranaa)
            call transmita(zenith, z_sr, cloudtop, distd, hlay, transl, tranal)
            call cloudreflectance(pi - zenith, cloudt, rcloud)

            fl_contrib = refl_irefl(irefl_idx) * (dx * dy) * (cos_z / dist2) * transm * transa * transl * &
                         block_fac * rcloud * cf
            src_fctcld(isrc) = src_fctcld(isrc) + (fl_contrib / pi) * scale_flux


         endif
      enddo



      fctcld = sum(src_fctcld)
      return
      end


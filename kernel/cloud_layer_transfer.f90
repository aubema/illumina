!=======================================================================
! Routine cloud_layer_transfer
! Computes exact 3D clear-sky illumination on the entry cloud boundary
! (cloudbase if z_obs > cloudtop; cloudtop if z_obs < cloudbase) from all
! visible sources on the opposite side, followed by bidirectional cloud
! transmittance (cloudtrans) and Davis et al. (1997) Gaussian diffusion
! broadening onto the exit cloud boundary.
!=======================================================================
      subroutine cloud_layer_transfer(z_obs, cloudt, cloudbase, cloudtop, cloudfrac, &
           nbx, nby, dx, dy, ntype, totlu, lamplu, lampal, pvalno, altsol, &
           drefle, ofill, obsH, tranam, tabs, tranaa, haer, tranal, hlay, &
           nrefl_act, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl, &
           fl_cloud_exit, src_cloud_exit)
      implicit none
      integer width, nzon
      real*8 pi
      parameter (width=512, nzon=256)
      parameter (pi=3.141592653589793D0)

      real*8 z_obs, cloudbase, cloudtop, cloudfrac, dx, dy
      integer cloudt, nbx, nby, ntype, nrefl_act
      real*8 totlu(nzon), lamplu(width, width, nzon), lampal(width, width)
      real*8 pvalno(181, nzon), altsol(width, width)
      real*8 drefle(width, width), ofill(width, width), obsH(width, width)
      real*8 tranam, tabs, tranaa, haer, tranal, hlay
      integer refl_x(max(1, nrefl_act)), refl_y(max(1, nrefl_act))
      real*8 refl_rx(max(1, nrefl_act)), refl_ry(max(1, nrefl_act)), refl_z(max(1, nrefl_act))
      real*8 refl_irefl(max(1, nrefl_act))
      real*8 fl_cloud_exit(width, width), src_cloud_exit(width, width)

      integer irefl_idx, x_sr, y_sr
      real*8 irefl_val, rx_sr, ry_sr, z_sr


      integer stype, i, j, ib, jb, ii, jj, rad_ill, rad_pix, anglez
      integer ib_min, ib_max, jb_min, jb_max, i_min_b, i_max_b, j_min_b, j_max_b
      real*8 cf_blur, lu_orig, z_s, rx_s, ry_s, rx_b, ry_b, z_entry, z_exit
      real*8 dz_clear, r_max_ill, r_max_ill2, r_horiz2, dist2, distd
      real*8 zenith, cos_z, transm, transa, transl, hh, ff1, ff2, block_fac
      real*8 p_dir, t_dir, t_diff, t_cld_tot, fl_entry_pix
      real*8 tau_c_blur, dz_cloud, dz_eff_blur, tau_eff_blur, sigma_cld
      real*8 r_blur, dist2_blur, w_sum, w_blur, rad2deg
      real*8 fl_entry_grid(width, width)

      fl_cloud_exit(1:nbx, 1:nby)  = 0.D0
      src_cloud_exit(1:nbx, 1:nby) = 0.D0

      if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return
      if (cloudfrac .le. 0.D0) return

      cf_blur  = max(0.D0, min(1.D0, cloudfrac / 100.D0))
      rad2deg  = 180.D0 / pi
      dz_cloud = max(1.D0, cloudtop - cloudbase)

      select case (cloudt)
         case (1)
            tau_c_blur = 1.1D0
         case (2)
            tau_c_blur = 3.1D0
         case (3)
            tau_c_blur = 11.5D0
         case (4)
            tau_c_blur = 13.8D0
         case (5)
            tau_c_blur = 9.6D0
         case default
            tau_c_blur = 10.0D0
      end select

      ! Determine cloud entry and exit boundaries according to observer side
      if (z_obs .gt. cloudtop) then
         z_entry = cloudbase
         z_exit  = cloudtop
      elseif (z_obs .lt. cloudbase) then
         z_entry = cloudtop
         z_exit  = cloudbase
      else
         return
      endif

      ! Full-thickness Gaussian diffusion radius for rays traversing [z_entry -> z_exit]
      sigma_cld = dz_cloud / dsqrt(max(1.D0, 3.D0 * tau_c_blur * (1.D0 - 0.85D0)))

      ! ------------------------------------------------------------------
      ! STEP 1: Clear-sky illumination onto cloud entry boundary (z_entry)
      !         from sources on the opposite side of the cloud layer
      ! ------------------------------------------------------------------
      fl_entry_grid(1:nbx, 1:nby) = 0.D0

      do stype = 1, ntype
         if (totlu(stype) .eq. 0.D0) cycle
         do j = 1, nby
            do i = 1, nbx
               lu_orig = lamplu(i, j, stype)
               if (lu_orig .le. 0.D0) cycle
               z_s = altsol(i, j) + lampal(i, j)

               ! Only sources strictly on the opposite side illuminate z_entry in clear air
               if ((z_obs .gt. cloudtop) .and. (z_s .ge. cloudbase)) cycle
               if ((z_obs .lt. cloudbase) .and. (z_s .le. cloudtop)) cycle

               rx_s = dble(i) * dx
               ry_s = dble(j) * dy
               dz_clear = dabs(z_entry - z_s)
               ! Cut off clear-sky illumination beyond ~78 deg zenith (5 * dz_clear)
               r_max_ill  = max(2.D0 * dx, 5.D0 * dz_clear)
               r_max_ill2 = r_max_ill * r_max_ill
               rad_ill    = min(nbx, idnint(r_max_ill / dx))

               ib_min = max(1, i - rad_ill)
               ib_max = min(nbx, i + rad_ill)
               jb_min = max(1, j - rad_ill)
               jb_max = min(nby, j + rad_ill)

               do jb = jb_min, jb_max
                  ry_b = dble(jb) * dy
                  do ib = ib_min, ib_max
                     if (z_entry .le. altsol(ib, jb)) cycle
                     rx_b = dble(ib) * dx
                     r_horiz2 = (rx_b - rx_s)**2 + (ry_b - ry_s)**2
                     if (r_horiz2 .gt. r_max_ill2) cycle

                     call blocking(i, j, z_s, ib, jb, z_entry, dx, dy, nbx, nby, &
                                   altsol, drefle, ofill, obsH, hh, ff1, ff2)
                     block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
                     if (block_fac .le. 0.D0) cycle

                     dist2 = r_horiz2 + dz_clear * dz_clear
                     distd = max(1.D0, dsqrt(dist2))
                     call anglezenithal(rx_s, ry_s, z_s, rx_b, ry_b, z_entry, zenith)
                     cos_z = max(0.05D0, dabs(dcos(zenith)))

                     call transmitm(zenith, z_s, z_entry, distd, transm, tranam, tabs)
                     call transmita(zenith, z_s, z_entry, distd, haer, transa, tranaa)
                     call transmita(zenith, z_s, z_entry, distd, hlay, transl, tranal)

                     anglez = idnint(rad2deg * zenith) + 1
                     p_dir  = pvalno(anglez, stype)

                     ! Transmittance through full cloud thickness [z_entry -> z_exit]
                     call cloudtrans(z_entry, z_exit, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
                     t_cld_tot = t_dir + t_diff
                     if (t_cld_tot .le. 0.D0) cycle

                     ! Radiant flux [W/nm] transmitted through cloud pixel (ib, jb) of area dx*dy
                     fl_entry_pix = lu_orig * p_dir * (cos_z / dist2) * (dx * dy) * &
                                    transm * transa * transl * block_fac * t_cld_tot
                     fl_entry_grid(ib, jb) = fl_entry_grid(ib, jb) + fl_entry_pix
                  enddo
               enddo
            enddo
         enddo
      enddo

      ! ------------------------------------------------------------------
      ! STEP 1B: Clear-sky illumination onto z_entry from ground reflections
      ! ------------------------------------------------------------------
      do irefl_idx = 1, nrefl_act
         irefl_val = refl_irefl(irefl_idx)
         if (irefl_val .le. 0.D0) cycle
         x_sr  = refl_x(irefl_idx)
         y_sr  = refl_y(irefl_idx)
         rx_sr = refl_rx(irefl_idx)
         ry_sr = refl_ry(irefl_idx)
         z_sr  = refl_z(irefl_idx)

         ! Only ground reflections strictly on the opposite side illuminate z_entry
         if ((z_obs .gt. cloudtop) .and. (z_sr .ge. cloudbase)) cycle
         if ((z_obs .lt. cloudbase) .and. (z_sr .le. cloudtop)) cycle

         dz_clear   = dabs(z_entry - z_sr)
         r_max_ill  = max(2.D0 * dx, 5.D0 * dz_clear)
         r_max_ill2 = r_max_ill * r_max_ill
         rad_ill    = min(nbx, idnint(r_max_ill / dx))

         ib_min = max(1, x_sr - rad_ill)
         ib_max = min(nbx, x_sr + rad_ill)
         jb_min = max(1, y_sr - rad_ill)
         jb_max = min(nby, y_sr + rad_ill)

         do jb = jb_min, jb_max
            ry_b = dble(jb) * dy
            do ib = ib_min, ib_max
               if (z_entry .le. altsol(ib, jb)) cycle
               rx_b = dble(ib) * dx
               r_horiz2 = (rx_b - rx_sr)**2 + (ry_b - ry_sr)**2
               if (r_horiz2 .gt. r_max_ill2) cycle

               call blocking(x_sr, y_sr, z_sr, ib, jb, z_entry, dx, dy, nbx, nby, &
                             altsol, drefle, ofill, obsH, hh, ff1, ff2)
               block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
               if (block_fac .le. 0.D0) cycle

               dist2 = r_horiz2 + dz_clear * dz_clear
               distd = max(1.D0, dsqrt(dist2))
               call anglezenithal(rx_sr, ry_sr, z_sr, rx_b, ry_b, z_entry, zenith)
               cos_z = max(0.05D0, dabs(dcos(zenith)))

               call transmitm(zenith, z_sr, z_entry, distd, transm, tranam, tabs)
               call transmita(zenith, z_sr, z_entry, distd, haer, transa, tranaa)
               call transmita(zenith, z_sr, z_entry, distd, hlay, transl, tranal)

               call cloudtrans(z_entry, z_exit, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
               t_cld_tot = t_dir + t_diff
               if (t_cld_tot .le. 0.D0) cycle

               ! Lambertian ground pixel flux = irefl_val * pi * (dx*dy), with P(zenith) = cos_z / pi
               fl_entry_pix = irefl_val * (dx * dy) * cos_z * (cos_z / dist2) * (dx * dy) * &
                              transm * transa * transl * block_fac * t_cld_tot
               fl_entry_grid(ib, jb) = fl_entry_grid(ib, jb) + fl_entry_pix
            enddo
         enddo
      enddo

      ! ------------------------------------------------------------------
      ! STEP 2: Gaussian diffusion broadening of fl_entry_grid -> fl_cloud_exit

      do jb = 1, nby
         do ib = 1, nbx
            lu_orig = fl_entry_grid(ib, jb)
            if (lu_orig .le. 0.D0) cycle
            if (sigma_cld .gt. 0.5D0 * dx) then
               r_blur  = 2.5D0 * sigma_cld
               rad_pix = min(35, idnint(r_blur / dx))
               i_min_b = max(1, ib - rad_pix)
               i_max_b = min(nbx, ib + rad_pix)
               j_min_b = max(1, jb - rad_pix)
               j_max_b = min(nby, jb + rad_pix)
               w_sum   = 0.D0
               do jj = j_min_b, j_max_b
                  do ii = i_min_b, i_max_b
                     dist2_blur = (dble(ii - ib)*dx)**2 + (dble(jj - jb)*dy)**2
                     w_sum = w_sum + dexp(-0.5D0 * dist2_blur / (sigma_cld * sigma_cld))
                  enddo
               enddo
               do jj = j_min_b, j_max_b
                  do ii = i_min_b, i_max_b
                     dist2_blur = (dble(ii - ib)*dx)**2 + (dble(jj - jb)*dy)**2
                     w_blur = dexp(-0.5D0 * dist2_blur / (sigma_cld * sigma_cld)) / w_sum
                     fl_cloud_exit(ii, jj) = fl_cloud_exit(ii, jj) + cf_blur * lu_orig * w_blur
                  enddo
               enddo
            else
               fl_cloud_exit(ib, jb) = fl_cloud_exit(ib, jb) + cf_blur * lu_orig
            endif
         enddo
      enddo

      ! ------------------------------------------------------------------
      ! STEP 3: Sources embedded INSIDE the cloud layer [cloudbase, cloudtop]
      ! ------------------------------------------------------------------
      do stype = 1, ntype
         if (totlu(stype) .eq. 0.D0) cycle
         do j = 1, nby
            do i = 1, nbx
               lu_orig = lamplu(i, j, stype)
               if (lu_orig .le. 0.D0) cycle
               z_s = altsol(i, j) + lampal(i, j)
               if ((z_s .ge. cloudbase) .and. (z_s .le. cloudtop)) then
                  if (z_obs .lt. cloudbase) then
                     dz_eff_blur = max(1.D0, z_s - cloudbase)
                     call cloudtrans(z_s, cloudbase, pi, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
                  else
                     dz_eff_blur = max(1.D0, cloudtop - z_s)
                     call cloudtrans(z_s, cloudtop, 0.D0, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
                  endif
                  t_cld_tot    = t_dir + t_diff
                  tau_eff_blur = tau_c_blur * (dz_eff_blur / dz_cloud)
                  sigma_cld    = dz_eff_blur / dsqrt(max(1.D0, 3.D0 * tau_eff_blur * (1.D0 - 0.85D0)))

                  if (sigma_cld .gt. 0.5D0 * dx) then
                     r_blur  = 2.5D0 * sigma_cld
                     rad_pix = min(35, idnint(r_blur / dx))
                     i_min_b = max(1, i - rad_pix)
                     i_max_b = min(nbx, i + rad_pix)
                     j_min_b = max(1, j - rad_pix)
                     j_max_b = min(nby, j + rad_pix)
                     w_sum   = 0.D0
                     do jj = j_min_b, j_max_b
                        do ii = i_min_b, i_max_b
                           dist2_blur = (dble(ii - i)*dx)**2 + (dble(jj - j)*dy)**2
                           w_sum = w_sum + dexp(-0.5D0 * dist2_blur / (sigma_cld * sigma_cld))
                        enddo
                     enddo
                     do jj = j_min_b, j_max_b
                        do ii = i_min_b, i_max_b
                           dist2_blur = (dble(ii - i)*dx)**2 + (dble(jj - j)*dy)**2
                           w_blur = dexp(-0.5D0 * dist2_blur / (sigma_cld * sigma_cld)) / w_sum
                           fl_cloud_exit(ii, jj) = fl_cloud_exit(ii, jj) + cf_blur * lu_orig * t_cld_tot * w_blur
                        enddo
                     enddo
                  else
                     fl_cloud_exit(i, j) = fl_cloud_exit(i, j) + cf_blur * lu_orig * t_cld_tot
                  endif
               endif
            enddo
         enddo
      enddo

      return
      end


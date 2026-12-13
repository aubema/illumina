! ======================================================================================================================
! Routine cloud_layer_transfer
! Calcul du flux lumineux diffus emergent de la couche nuageuse (fl_cloud_exit) par transfert radiatif en 3 etapes :
!   1. Eclairement en ciel clair sur la frontiere d'entree (z_entry) par les lampes directes et les reflexions au sol.
!   2. Elargissement spatial gaussien (noyau 2D precalcule, theorie de Green de Davis et al., 1997) sur la sortie.
!   3. Contribution des sources lumineuses immergees directement a l'interieur de la couche [cloudbase, cloudtop].
! ======================================================================================================================
subroutine cloud_layer_transfer(z_obs, cloudt, cloudbase, cloudtop, cloudfrac, &
                                nbx, nby, dx, dy, ntype, totlu, lamplu, lampal, pvalno, altsol, &
                                drefle, ofill, obsH, tranam, tabs, tranaa, haer, tranal, hlay, &
                                nrefl_act, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl, &
                                fl_cloud_exit, src_cloud_exit)
   implicit none

   ! Dimensions de grille et constantes mathematiques
   integer width, nzon
   real*8 pi
   parameter (width=512, nzon=256)
   parameter (pi=3.141592653589793D0)

   ! Arguments d'entree : observateur, geometrie nuageuse, domaine, sources et reflexions au sol
   real*8 z_obs, cloudbase, cloudtop, cloudfrac, dx, dy
   integer cloudt, nbx, nby, ntype, nrefl_act
   real*8 totlu(nzon), lamplu(width, width, nzon), lampal(width, width)
   real*8 pvalno(181, nzon), altsol(width, width)
   real*8 drefle(width, width), ofill(width, width), obsH(width, width)
   real*8 tranam, tabs, tranaa, haer, tranal, hlay
   integer refl_x(max(1, nrefl_act)), refl_y(max(1, nrefl_act))
   real*8 refl_rx(max(1, nrefl_act)), refl_ry(max(1, nrefl_act)), refl_z(max(1, nrefl_act))
   real*8 refl_irefl(max(1, nrefl_act))

   ! Arguments de sortie : flux diffus sortant par pixel (fl_cloud_exit)
   real*8 fl_cloud_exit(width, width), src_cloud_exit(width, width)

   ! Variables locales de transfert radiatif et d'etalement gaussien 2D
   integer irefl_idx, x_sr, y_sr
   real*8 irefl_val, rx_sr, ry_sr, z_sr
   integer stype, i, j, ib, jb, ii, jj, di, dj, rad_ill, rad_pix, anglez
   integer ib_min, ib_max, jb_min, jb_max, i_min_b, i_max_b, j_min_b, j_max_b
   real*8 cf_blur, lu_orig, z_s, rx_s, ry_s, rx_b, ry_b, z_entry, z_exit
   real*8 dz_clear, dz_clear2, r_max_ill, r_max_ill2, r_horiz2, dist2, distd
   real*8 zenith, cos_z, transm, transa, transl, hh, ff1, ff2, block_fac
   real*8 p_dir, t_dir, t_diff, t_cld_tot, fl_entry_pix, dx_dy, z_max_terr
   real*8 tau_c_blur, dz_cloud, dz_eff_blur, tau_eff_blur, sigma_cld, inv_2sig2
   real*8 r_blur, dist2_blur, w_sum, w_blur, rad2deg
   real*8 fl_entry_grid(width, width)
   real*8 w_kern(-35:35, -35:35)

   fl_cloud_exit(1:nbx, 1:nby)  = 0.D0
   src_cloud_exit(1:nbx, 1:nby) = 0.D0

   ! Verification de presence d'un nuage actif (type 1..5 et fraction > 0)
   if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return
   if (cloudfrac .le. 0.D0) return

   cf_blur    = max(0.D0, min(1.D0, cloudfrac / 100.D0))
   rad2deg    = 180.D0 / pi
   dz_cloud   = max(1.D0, cloudtop - cloudbase)
   dx_dy      = dx * dy
   z_max_terr = maxval(altsol(1:nbx, 1:nby) + obsH(1:nbx, 1:nby)) + 1.D0

   ! Epaisseur optique caracteristique selon le type de nuage (1=cirrus fin .. 5=cumulonimbus/stratus epais)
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

   ! Determination des frontieres d'entree (z_entry) et de sortie (z_exit) selon la position de l'observateur
   if (z_obs .gt. cloudtop) then
      z_entry = cloudbase
      z_exit  = cloudtop
   elseif (z_obs .lt. cloudbase) then
      z_entry = cloudtop
      z_exit  = cloudbase
   else
      return
   endif

   ! Rayon caracteristique d'elargissement diffusif (facteur d'asymetrie g = 0.85)
   sigma_cld = dz_cloud / dsqrt(max(1.D0, 3.D0 * tau_c_blur * (1.D0 - 0.85D0)))

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 1A : Eclairement en ciel clair sur la frontiere d'entree (z_entry) par les lampes directes
   ! -------------------------------------------------------------------------------------------------------------------
   fl_entry_grid(1:nbx, 1:nby) = 0.D0

   do stype = 1, ntype
      if (totlu(stype) .eq. 0.D0) cycle
      do j = 1, nby
         ry_s = dble(j) * dy
         do i = 1, nbx
            lu_orig = lamplu(i, j, stype)
            if (lu_orig .le. 0.D0) cycle
            z_s = altsol(i, j) + lampal(i, j)

            ! Ne retenir que les sources situees du cote oppose a l'observateur par rapport au nuage
            if ((z_obs .gt. cloudtop) .and. (z_s .ge. cloudbase)) cycle
            if ((z_obs .lt. cloudbase) .and. (z_s .le. cloudtop)) cycle

            rx_s       = dble(i) * dx
            dz_clear   = dabs(z_entry - z_s)
            dz_clear2  = dz_clear * dz_clear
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
                  rx_b     = dble(ib) * dx
                  r_horiz2 = (rx_b - rx_s)**2 + (ry_b - ry_s)**2
                  if (r_horiz2 .gt. r_max_ill2) cycle

                  if ((z_s .gt. z_max_terr) .and. (z_entry .gt. z_max_terr)) then
                     block_fac = 1.D0
                  else
                     call blocking(i, j, z_s, ib, jb, z_entry, dx, dy, nbx, nby, &
                                   altsol, drefle, ofill, obsH, hh, ff1, ff2)
                     block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
                     if (block_fac .le. 0.D0) cycle
                  endif

                  dist2  = r_horiz2 + dz_clear2
                  distd  = max(1.D0, dsqrt(dist2))
                  zenith = dacos(max(-1.D0, min(1.D0, (z_entry - z_s) / distd)))
                  cos_z  = max(0.05D0, dz_clear / distd)

                  call transmitm(zenith, z_s, z_entry, distd, transm, tranam, tabs)
                  call transmita(zenith, z_s, z_entry, distd, haer, transa, tranaa)
                  call transmita(zenith, z_s, z_entry, distd, hlay, transl, tranal)

                  anglez = idnint(rad2deg * zenith) + 1
                  p_dir  = pvalno(anglez, stype)

                  ! Transmittance diffuse a travers la couche nuageuse (a 100 % avant ponderation par cf_blur)
                  call cloudtrans(z_entry, z_exit, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
                  if (t_diff .le. 0.D0) cycle

                  fl_entry_pix          = lu_orig * p_dir * (cos_z / dist2) * dx_dy * &
                                          transm * transa * transl * block_fac * t_diff
                  fl_entry_grid(ib, jb) = fl_entry_grid(ib, jb) + fl_entry_pix
               enddo
            enddo
         enddo
      enddo
   enddo

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 1B : Eclairement en ciel clair sur z_entry par les facettes de reflexion lambertienne au sol
   ! -------------------------------------------------------------------------------------------------------------------
   do irefl_idx = 1, nrefl_act
      irefl_val = refl_irefl(irefl_idx)
      if (irefl_val .le. 0.D0) cycle
      x_sr  = refl_x(irefl_idx)
      y_sr  = refl_y(irefl_idx)
      rx_sr = refl_rx(irefl_idx)
      ry_sr = refl_ry(irefl_idx)
      z_sr  = refl_z(irefl_idx)

      ! Ne retenir que les facettes situees du cote oppose a l'observateur par rapport au nuage
      if ((z_obs .gt. cloudtop) .and. (z_sr .ge. cloudbase)) cycle
      if ((z_obs .lt. cloudbase) .and. (z_sr .le. cloudtop)) cycle

      dz_clear   = dabs(z_entry - z_sr)
      dz_clear2  = dz_clear * dz_clear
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
            rx_b     = dble(ib) * dx
            r_horiz2 = (rx_b - rx_sr)**2 + (ry_b - ry_sr)**2
            if (r_horiz2 .gt. r_max_ill2) cycle

            if ((z_sr .gt. z_max_terr) .and. (z_entry .gt. z_max_terr)) then
               block_fac = 1.D0
            else
               call blocking(x_sr, y_sr, z_sr, ib, jb, z_entry, dx, dy, nbx, nby, &
                             altsol, drefle, ofill, obsH, hh, ff1, ff2)
               block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
               if (block_fac .le. 0.D0) cycle
            endif

            dist2  = r_horiz2 + dz_clear2
            distd  = max(1.D0, dsqrt(dist2))
            zenith = dacos(max(-1.D0, min(1.D0, (z_entry - z_sr) / distd)))
            cos_z  = max(0.05D0, dz_clear / distd)

            call transmitm(zenith, z_sr, z_entry, distd, transm, tranam, tabs)
            call transmita(zenith, z_sr, z_entry, distd, haer, transa, tranaa)
            call transmita(zenith, z_sr, z_entry, distd, hlay, transl, tranal)

            call cloudtrans(z_entry, z_exit, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
            if (t_diff .le. 0.D0) cycle

            ! Flux lambertien (irefl_val * dx_dy * cos_z) projete sur le pixel de nuage (cos_z / dist2)
            fl_entry_pix          = irefl_val * dx_dy * cos_z * (cos_z / dist2) * dx_dy * &
                                    transm * transa * transl * block_fac * t_diff
            fl_entry_grid(ib, jb) = fl_entry_grid(ib, jb) + fl_entry_pix
         enddo
      enddo
   enddo

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 2 : Elargissement diffusif gaussien 2D (noyau precalcule w_kern) vers la frontiere de sortie z_exit
   ! -------------------------------------------------------------------------------------------------------------------
   if (sigma_cld .gt. 0.5D0 * dx) then
      r_blur    = 2.5D0 * sigma_cld
      rad_pix   = min(35, idnint(r_blur / dx))
      inv_2sig2 = -0.5D0 / (sigma_cld * sigma_cld)
      do dj = -rad_pix, rad_pix
         do di = -rad_pix, rad_pix
            dist2_blur     = (dble(di) * dx)**2 + (dble(dj) * dy)**2
            w_kern(di, dj) = dexp(inv_2sig2 * dist2_blur)
         enddo
      enddo

      do jb = 1, nby
         j_min_b = max(1, jb - rad_pix)
         j_max_b = min(nby, jb + rad_pix)
         do ib = 1, nbx
            lu_orig = fl_entry_grid(ib, jb)
            if (lu_orig .le. 0.D0) cycle
            i_min_b = max(1, ib - rad_pix)
            i_max_b = min(nbx, ib + rad_pix)

            ! Normalisation locale aux bords du domaine pour conserver l'energie du noyau gaussien
            w_sum = 0.D0
            do jj = j_min_b, j_max_b
               do ii = i_min_b, i_max_b
                  w_sum = w_sum + w_kern(ii - ib, jj - jb)
               enddo
            enddo
            w_blur = (cf_blur * lu_orig) / w_sum
            do jj = j_min_b, j_max_b
               do ii = i_min_b, i_max_b
                  fl_cloud_exit(ii, jj) = fl_cloud_exit(ii, jj) + w_blur * w_kern(ii - ib, jj - jb)
               enddo
            enddo
         enddo
      enddo
   else
      ! Si le rayon de diffusion est inferieur a un demi-pixel, transfert direct sur place
      do jb = 1, nby
         do ib = 1, nbx
            if (fl_entry_grid(ib, jb) .gt. 0.D0) then
               fl_cloud_exit(ib, jb) = fl_cloud_exit(ib, jb) + cf_blur * fl_entry_grid(ib, jb)
            endif
         enddo
      enddo
   endif

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 3 : Contribution des sources situees directement A L'INTERIEUR de la couche nuageuse [cloudbase, cloudtop]
   ! -------------------------------------------------------------------------------------------------------------------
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

               tau_eff_blur = tau_c_blur * (dz_eff_blur / dz_cloud)
               sigma_cld    = dz_eff_blur / dsqrt(max(1.D0, 3.D0 * tau_eff_blur * (1.D0 - 0.85D0)))
               t_cld_tot    = t_diff

               if (sigma_cld .gt. 0.5D0 * dx) then
                  r_blur    = 2.5D0 * sigma_cld
                  rad_pix   = min(35, idnint(r_blur / dx))
                  inv_2sig2 = -0.5D0 / (sigma_cld * sigma_cld)
                  i_min_b   = max(1, i - rad_pix)
                  i_max_b   = min(nbx, i + rad_pix)
                  j_min_b   = max(1, j - rad_pix)
                  j_max_b   = min(nby, j + rad_pix)
                  w_sum     = 0.D0
                  do jj = j_min_b, j_max_b
                     do ii = i_min_b, i_max_b
                        dist2_blur             = (dble(ii - i) * dx)**2 + (dble(jj - j) * dy)**2
                        w_kern(ii - i, jj - j) = dexp(inv_2sig2 * dist2_blur)
                        w_sum                  = w_sum + w_kern(ii - i, jj - j)
                     enddo
                  enddo
                  w_blur = (cf_blur * lu_orig * t_cld_tot) / w_sum
                  do jj = j_min_b, j_max_b
                     do ii = i_min_b, i_max_b
                        fl_cloud_exit(ii, jj) = fl_cloud_exit(ii, jj) + w_blur * w_kern(ii - i, jj - j)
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
end subroutine cloud_layer_transfer



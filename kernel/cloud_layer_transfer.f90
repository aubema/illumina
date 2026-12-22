! ======================================================================================================================
! Routine cloud_layer_transfer
! Calcul du flux lumineux diffus emergent de la couche nuageuse (fl_cloud_exit) par transfert radiatif en 3 etapes :
!   1. Eclairement en ciel clair sur la frontiere d'entree (z_entry) par les lampes directes et les reflexions au sol.
!   2. Elargissement spatial gaussien (noyau 2D precalcule, theorie de Green de Davis et al., 1997) sur la sortie.
!   3. Contribution des sources lumineuses immergees directement a l'interieur de la couche [cloudbase, cloudtop].
! [NOUVEAU] Separation en deux faces (fl_cld_up sur cloudtop, fl_cld_dn sur cloudbase) pour lampes et facettes,
!           avec garde stricte sur cloudt=0 (meme si cloudbase/cloudtop sont non nuls dans illumina.in).
! ======================================================================================================================
subroutine cloud_layer_transfer(z_obs, cloudt, cloudbase, cloudtop, cloudfrac, &
                                nbx, nby, dx, dy, ntype, totlu, lamplu, lampal, pvalno, altsol, &
                                drefle, ofill, obsH, tranam, tabs, tranaa, haer, tranal, hlay, &
                                nrefl_act, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl, &
                                fl_cloud_exit, src_cloud_exit)
   use cloud_exit_mod, only: fl_cld_up, fl_cld_dn, cld_exit_active, init_cloud_exit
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
   real*8 fl_entry_up(width, width), fl_entry_dn(width, width) ! [NOUVEAU] Entrees separees vers top et base
   real*8 w_kern(-35:35, -35:35)

   fl_cloud_exit(1:nbx, 1:nby)  = 0.D0
   src_cloud_exit(1:nbx, 1:nby) = 0.D0
   cld_exit_active              = .false. ! [NOUVEAU] Desactive par defaut

   ! Verification de presence d'un nuage actif (type 1..5 et fraction > 0)
   if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return
   if (cloudfrac .le. 0.D0) return
   if (cloudtop .le. cloudbase) return ! [NOUVEAU] Protection supplementaire si base/top invalides

   if (.not. allocated(fl_cld_up) .or. .not. allocated(fl_cld_dn)) then ! [NOUVEAU]
      call init_cloud_exit(nbx, nby, 1)
   endif
   fl_cld_up(1:nbx, 1:nby) = 0.D0 ! [NOUVEAU]
   fl_cld_dn(1:nbx, 1:nby) = 0.D0 ! [NOUVEAU]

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

   ! Rayon caracteristique d'elargissement diffusif (facteur d'asymetrie g = 0.85)
   sigma_cld = dz_cloud / dsqrt(max(1.D0, 3.D0 * tau_c_blur * (1.D0 - 0.85D0)))

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 1A : Eclairement en ciel clair sur la frontiere opposee par les lampes directes
   ! [NOUVEAU] Traite les 3 regimes : sous le nuage -> cloudtop, au-dessus -> cloudbase, dans le nuage -> les 2 faces
   ! -------------------------------------------------------------------------------------------------------------------
   fl_entry_grid(1:nbx, 1:nby) = 0.D0
   fl_entry_up(1:nbx, 1:nby)   = 0.D0
   fl_entry_dn(1:nbx, 1:nby)   = 0.D0

   do stype = 1, ntype
      if (totlu(stype) .eq. 0.D0) cycle
      do j = 1, nby
         ry_s = dble(j) * dy
         do i = 1, nbx
            lu_orig = lamplu(i, j, stype)
            if (lu_orig .le. 0.D0) cycle
            z_s  = altsol(i, j) + lampal(i, j)
            rx_s = dble(i) * dx

            ! [NOUVEAU] Cas particulier : lampe dans le nuage -> diffusion sur les 2 faces, aucune reflexion
            if ((z_s .ge. cloudbase) .and. (z_s .le. cloudtop)) then
               dz_eff_blur = max(1.D0, cloudtop - z_s)
               call cloudtrans(z_s, cloudtop, 0.D0, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
               if (t_diff .gt. 0.D0) then
                  call spread_gauss_cell(i, j, lu_orig * t_diff, dz_eff_blur, dz_cloud, tau_c_blur, cf_blur, &
                                         dx, dy, nbx, nby, fl_cld_up)
               endif
               dz_eff_blur = max(1.D0, z_s - cloudbase)
               call cloudtrans(z_s, cloudbase, pi, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
               if (t_diff .gt. 0.D0) then
                  call spread_gauss_cell(i, j, lu_orig * t_diff, dz_eff_blur, dz_cloud, tau_c_blur, cf_blur, &
                                         dx, dy, nbx, nby, fl_cld_dn)
               endif
               cycle
            endif

            ! [NOUVEAU] Frontiere d'entree et de sortie selon la position de la lampe (et non z_obs)
            if (z_s .lt. cloudbase) then
               z_entry = cloudbase
               z_exit  = cloudtop
            else
               z_entry = cloudtop
               z_exit  = cloudbase
            endif

            dz_clear   = dabs(z_entry - z_s)
            dz_clear2  = dz_clear * dz_clear
            r_max_ill  = max(2.D0 * dx, 5.D0 * dz_clear)
            r_max_ill2 = r_max_ill * r_max_ill
            rad_ill    = min(nbx, idnint(r_max_ill / dx))

            ib_min = max(1, i - rad_ill); ib_max = min(nbx, i + rad_ill)
            jb_min = max(1, j - rad_ill); jb_max = min(nby, j + rad_ill)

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
                  anglez = max(1, min(181, anglez))
                  p_dir  = pvalno(anglez, stype)

                  ! Transmittance diffuse a travers la couche nuageuse (a 100 % avant ponderation par cf_blur)
                  call cloudtrans(z_entry, z_exit, zenith, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
                  if (t_diff .le. 0.D0) cycle

                  fl_entry_pix = lu_orig * p_dir * (cos_z / dist2) * dx_dy * &
                                 transm * transa * transl * block_fac * t_diff
                  fl_entry_grid(ib, jb) = fl_entry_grid(ib, jb) + fl_entry_pix
                  if (z_s .lt. cloudbase) then ! [NOUVEAU]
                     fl_entry_up(ib, jb) = fl_entry_up(ib, jb) + fl_entry_pix
                  else
                     fl_entry_dn(ib, jb) = fl_entry_dn(ib, jb) + fl_entry_pix
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 1B : Eclairement en ciel clair sur la frontiere opposee par les facettes de reflexion lambertienne au sol
   ! [NOUVEAU] Applique les memes 3 regimes aux facettes de sol (refl_irefl)
   ! -------------------------------------------------------------------------------------------------------------------
   do irefl_idx = 1, nrefl_act
      irefl_val = refl_irefl(irefl_idx)
      if (irefl_val .le. 0.D0) cycle
      x_sr  = refl_x(irefl_idx);  y_sr  = refl_y(irefl_idx)
      rx_sr = refl_rx(irefl_idx); ry_sr = refl_ry(irefl_idx); z_sr = refl_z(irefl_idx)

      ! [NOUVEAU] Cas particulier : facette dans le nuage -> diffusion sur les 2 faces, aucune reflexion
      if ((z_sr .ge. cloudbase) .and. (z_sr .le. cloudtop)) then
         dz_eff_blur = max(1.D0, cloudtop - z_sr)
         call cloudtrans(z_sr, cloudtop, 0.D0, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
         if (t_diff .gt. 0.D0) then
            call spread_gauss_cell(x_sr, y_sr, irefl_val * dx_dy * pi * t_diff, dz_eff_blur, dz_cloud, &
                                   tau_c_blur, cf_blur, dx, dy, nbx, nby, fl_cld_up)
         endif
         dz_eff_blur = max(1.D0, z_sr - cloudbase)
         call cloudtrans(z_sr, cloudbase, pi, cloudt, cloudbase, cloudtop, 100.D0, t_dir, t_diff)
         if (t_diff .gt. 0.D0) then
            call spread_gauss_cell(x_sr, y_sr, irefl_val * dx_dy * pi * t_diff, dz_eff_blur, dz_cloud, &
                                   tau_c_blur, cf_blur, dx, dy, nbx, nby, fl_cld_dn)
         endif
         cycle
      endif

      if (z_sr .lt. cloudbase) then ! [NOUVEAU]
         z_entry = cloudbase
         z_exit  = cloudtop
      else
         z_entry = cloudtop
         z_exit  = cloudbase
      endif

      dz_clear   = dabs(z_entry - z_sr)
      dz_clear2  = dz_clear * dz_clear
      r_max_ill  = max(2.D0 * dx, 5.D0 * dz_clear)
      r_max_ill2 = r_max_ill * r_max_ill
      rad_ill    = min(nbx, idnint(r_max_ill / dx))

      ib_min = max(1, x_sr - rad_ill); ib_max = min(nbx, x_sr + rad_ill)
      jb_min = max(1, y_sr - rad_ill); jb_max = min(nby, y_sr + rad_ill)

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
            fl_entry_pix = irefl_val * dx_dy * cos_z * (cos_z / dist2) * dx_dy * &
                           transm * transa * transl * block_fac * t_diff
            fl_entry_grid(ib, jb) = fl_entry_grid(ib, jb) + fl_entry_pix
            if (z_sr .lt. cloudbase) then ! [NOUVEAU]
               fl_entry_up(ib, jb) = fl_entry_up(ib, jb) + fl_entry_pix
            else
               fl_entry_dn(ib, jb) = fl_entry_dn(ib, jb) + fl_entry_pix
            endif
         enddo
      enddo
   enddo

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 2 : Elargissement diffusif gaussien 2D (noyau precalcule w_kern) vers les frontieres de sortie
   ! [NOUVEAU] Applique l'etalement separement sur fl_entry_up -> fl_cld_up et fl_entry_dn -> fl_cld_dn
   ! -------------------------------------------------------------------------------------------------------------------
   call spread_gauss_grid(fl_entry_up, sigma_cld, cf_blur, dx, dy, nbx, nby, fl_cld_up)
   call spread_gauss_grid(fl_entry_dn, sigma_cld, cf_blur, dx, dy, nbx, nby, fl_cld_dn)

   if (z_obs .gt. cloudtop) then
      fl_cloud_exit(1:nbx, 1:nby) = fl_cld_up(1:nbx, 1:nby)
   elseif (z_obs .lt. cloudbase) then
      fl_cloud_exit(1:nbx, 1:nby) = fl_cld_dn(1:nbx, 1:nby)
   endif
   cld_exit_active = .true. ! [NOUVEAU]

   return

contains

   subroutine spread_gauss_grid(grid_in, sig, cf, dx_l, dy_l, nx, ny, grid_out)
      real*8, intent(in)    :: grid_in(width, width), sig, cf, dx_l, dy_l
      integer, intent(in)   :: nx, ny
      real*8, intent(inout) :: grid_out(width, width)
      integer :: r_p, ii_l, jj_l, di_l, dj_l, i_min, i_max, j_min, j_max
      real*8  :: inv2s2, d2b, wsum, wbl, lu_o
      real*8  :: kern(-35:35, -35:35)

      if (sig .gt. 0.5D0 * dx_l) then
         r_p    = min(35, idnint(2.5D0 * sig / dx_l))
         inv2s2 = -0.5D0 / (sig * sig)
         do dj_l = -r_p, r_p
            do di_l = -r_p, r_p
               d2b = (dble(di_l) * dx_l)**2 + (dble(dj_l) * dy_l)**2
               kern(di_l, dj_l) = dexp(inv2s2 * d2b)
            enddo
         enddo
         do jj_l = 1, ny
            j_min = max(1, jj_l - r_p); j_max = min(ny, jj_l + r_p)
            do ii_l = 1, nx
               lu_o = grid_in(ii_l, jj_l)
               if (lu_o .le. 0.D0) cycle
               i_min = max(1, ii_l - r_p); i_max = min(nx, ii_l + r_p)
               ! Normalisation locale aux bords du domaine pour conserver l'energie du noyau gaussien
               wsum = 0.D0
               do dj_l = j_min, j_max
                  do di_l = i_min, i_max
                     wsum = wsum + kern(di_l - ii_l, dj_l - jj_l)
                  enddo
               enddo
               wbl = (cf * lu_o) / max(1.D-30, wsum)
               do dj_l = j_min, j_max
                  do di_l = i_min, i_max
                     grid_out(di_l, dj_l) = grid_out(di_l, dj_l) + wbl * kern(di_l - ii_l, dj_l - jj_l)
                  enddo
               enddo
            enddo
         enddo
      else
         ! Si le rayon de diffusion est inferieur a un demi-pixel, transfert direct sur place
         do jj_l = 1, ny
            do ii_l = 1, nx
               if (grid_in(ii_l, jj_l) .gt. 0.D0) then
                  grid_out(ii_l, jj_l) = grid_out(ii_l, jj_l) + cf * grid_in(ii_l, jj_l)
               endif
            enddo
         enddo
      endif
   end subroutine spread_gauss_grid

   subroutine spread_gauss_cell(ic, jc, flux_val, dz_eff, dz_tot, tau_tot, cf, dx_l, dy_l, nx, ny, grid_out)
      integer, intent(in)   :: ic, jc, nx, ny
      real*8, intent(in)    :: flux_val, dz_eff, dz_tot, tau_tot, cf, dx_l, dy_l
      real*8, intent(inout) :: grid_out(width, width)
      real*8 :: tau_eff, sig_l
      real*8 :: tmp_grid(width, width)

      tau_eff = tau_tot * (dz_eff / dz_tot)
      sig_l   = dz_eff / dsqrt(max(1.D0, 3.D0 * tau_eff * (1.D0 - 0.85D0)))
      tmp_grid(1:nx, 1:ny) = 0.D0
      tmp_grid(ic, jc) = flux_val
      call spread_gauss_grid(tmp_grid, sig_l, cf, dx_l, dy_l, nx, ny, grid_out)
   end subroutine spread_gauss_cell
end subroutine cloud_layer_transfer

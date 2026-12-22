! ======================================================================================================================
! Routine compute_cloudtop_rad
! Calcul de la radiance artificielle (W/sr/m^2/nm) au point d'intersection (x_ct, y_ct, cloudtop) de la ligne de visee
! descendante avec le sommet du nuage (z_obs > cloudtop). Combine 3 composantes :
!   1. Flux diffus ascendant emergeant de la couche nuageuse (fl_cloud_exit, attribue aux sources sous cloudtop).
!   2. Reflexion directe sur le sommet du nuage des lampes situees strictement au-dessus de cloudtop.
!   3. Reflexion directe sur le sommet du nuage des facettes de relief situees strictement au-dessus de cloudtop.
! ======================================================================================================================
subroutine compute_cloudtop_rad(x_ct, y_ct, rx_ct, ry_ct, cloudtop, cloudbase, cloudt, cloudfrac, &
                                rx_obs, ry_obs, z_obs, nbx, nby, dx, dy, nsrc_act, src_x, src_y, src_stype, &
                                src_rx, src_ry, src_z, src_lu_orig, nrefl_act, refl_isrc, refl_x, refl_y, &
                                refl_rx, refl_ry, refl_z, refl_irefl, lamplu, pvalno, altsol, drefle, ofill, &
                                obsH, tranam, tabs, tranaa, haer, tranal, hlay, fl_cloud_exit, omefov, &
                                diamobj, fctcld, src_fctcld)
   implicit none

   ! Dimensions de grille et constantes mathematiques
   integer width, nzon
   real*8 pi
   parameter (width=512, nzon=256)
   parameter (pi=3.141592653589793D0)

   ! Arguments d'entree : point d'impact au sommet du nuage, geometrie, sources et optique
   integer x_ct, y_ct, cloudt, nbx, nby, nsrc_act, nrefl_act
   integer src_x(max(1, nsrc_act)), src_y(max(1, nsrc_act)), src_stype(max(1, nsrc_act))
   integer refl_isrc(max(1, nrefl_act)), refl_x(max(1, nrefl_act)), refl_y(max(1, nrefl_act))
   real*8 rx_ct, ry_ct, cloudtop, cloudbase, cloudfrac, rx_obs, ry_obs, z_obs, dx, dy
   real*8 src_rx(max(1, nsrc_act)), src_ry(max(1, nsrc_act)), src_z(max(1, nsrc_act)), src_lu_orig(max(1, nsrc_act))
   real*8 refl_rx(max(1, nrefl_act)), refl_ry(max(1, nrefl_act)), refl_z(max(1, nrefl_act))
   real*8 refl_irefl(max(1, nrefl_act))
   real*8 lamplu(width, width, nzon), pvalno(181, nzon)
   real*8 altsol(width, width), drefle(width, width), ofill(width, width), obsH(width, width)
   real*8 tranam, tabs, tranaa, haer, tranal, hlay
   real*8 fl_cloud_exit(width, width)
   real*8 omefov, diamobj

   ! Arguments de sortie : flux nuageux total (fctcld) et ventile par source (src_fctcld)
   real*8 fctcld, src_fctcld(max(1, nsrc_act))

   ! Variables locales de transfert radiatif
   integer isrc, irefl_idx, x_s, y_s, x_sr, y_sr, stype, anglez
   real*8 rx_s, ry_s, z_s, rx_sr, ry_sr, z_sr
   real*8 cf, rad2deg, r_horiz2, dist2, distd, zenith, zen_inc, cos_z
   real*8 transm, transa, transl, hh, ff1, ff2, block_fac, p_dir, rcloud
   real*8 fl_contrib, dist_obs_ct, zen_obs, att_obs_ct, scale_flux
   integer n_sub_matched
   real*8 fctcld_trans, tot_lu_sub, w_sub, dx_dy, min_dist2

   fctcld     = 0.D0
   src_fctcld = 0.D0

   ! Verification de presence d'un nuage actif (type 1..5 et fraction > 0)
   if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return
   cf = max(0.D0, min(1.D0, cloudfrac / 100.D0))
   if (cf .le. 0.D0) return

   rad2deg   = 180.D0 / pi
   dx_dy     = dx * dy
   min_dist2 = max(100.D0, 0.25D0 * dx * dx)

   ! Attenuation atmospherique entre le sommet du nuage (x_ct, y_ct, cloudtop) et l'observateur
   dist_obs_ct = dsqrt((rx_obs - rx_ct)**2 + (ry_obs - ry_ct)**2 + (z_obs - cloudtop)**2)
   if (dist_obs_ct .le. 0.D0) return
   call anglezenithal(rx_ct, ry_ct, cloudtop, rx_obs, ry_obs, z_obs, zen_obs)
   call transmitm(zen_obs, cloudtop, z_obs, dist_obs_ct, transm, tranam, tabs)
   call transmita(zen_obs, cloudtop, z_obs, dist_obs_ct, haer, transa, tranaa)
   call transmita(zen_obs, cloudtop, z_obs, dist_obs_ct, hlay, transl, tranal)
   att_obs_ct = transm * transa * transl

   ! Facteur de conversion radiance lambertienne (L = E / pi) vers flux collecte par l'instrument
   scale_flux = omefov * pi * (diamobj / 2.D0)**2 * att_obs_ct

   ! --- 1. Flux diffus ascendant emergeant du sommet du nuage (fl_cloud_exit) ---
   fl_contrib    = fl_cloud_exit(x_ct, y_ct) / dx_dy
   fctcld_trans  = (fl_contrib / pi) * scale_flux
   tot_lu_sub    = 0.D0
   n_sub_matched = 0
   if (fctcld_trans .gt. 0.D0) then
      do isrc = 1, nsrc_act
         if ((src_z(isrc) .le. cloudtop) .and. (src_stype(isrc) .gt. 0)) then
            r_horiz2   = (rx_ct - src_rx(isrc))**2 + (ry_ct - src_ry(isrc))**2
            tot_lu_sub = tot_lu_sub + src_lu_orig(isrc) / max(dx_dy, r_horiz2 + (cloudtop - src_z(isrc))**2)
         endif
      enddo
      ! Ventilation du flux transmis entre les lampes sous-nuageuses selon leur poids en 1 / d^2
      if (tot_lu_sub .gt. 0.D0) then
         do isrc = 1, nsrc_act
            if ((src_z(isrc) .le. cloudtop) .and. (src_stype(isrc) .gt. 0)) then
               r_horiz2         = (rx_ct - src_rx(isrc))**2 + (ry_ct - src_ry(isrc))**2
               w_sub            = (src_lu_orig(isrc) / max(dx_dy, r_horiz2 + (cloudtop - src_z(isrc))**2)) / tot_lu_sub
               src_fctcld(isrc) = src_fctcld(isrc) + fctcld_trans * w_sub
               n_sub_matched    = n_sub_matched + 1
            endif
         enddo
      endif
   endif

   ! --- 2. Reflexion directe sur cloudtop des lampes situees strictement AU-DESSUS du nuage (z_s > cloudtop) ---
   do isrc = 1, nsrc_act
      z_s = src_z(isrc)
      if (z_s .le. cloudtop) cycle

      x_s   = src_x(isrc)
      y_s   = src_y(isrc)
      stype = src_stype(isrc)
      rx_s  = src_rx(isrc)
      ry_s  = src_ry(isrc)

      r_horiz2 = (rx_ct - rx_s)**2 + (ry_ct - ry_s)**2
      dist2    = r_horiz2 + (z_s - cloudtop)**2
      if (dist2 .lt. min_dist2) cycle

      call blocking(x_s, y_s, z_s, x_ct, y_ct, cloudtop, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
      block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
      if (block_fac .le. 0.D0) cycle

      distd = dsqrt(dist2)
      call anglezenithal(rx_s, ry_s, z_s, rx_ct, ry_ct, cloudtop, zenith)
      cos_z   = max(0.05D0, dabs(dcos(zenith)))
      zen_inc = dacos(min(1.D0, dabs(dcos(zenith))))

      call transmitm(zenith, z_s, cloudtop, distd, transm, tranam, tabs)
      call transmita(zenith, z_s, cloudtop, distd, haer, transa, tranaa)
      call transmita(zenith, z_s, cloudtop, distd, hlay, transl, tranal)

      anglez = idnint(rad2deg * zenith) + 1
      anglez = max(1, min(181, anglez))
      p_dir  = pvalno(anglez, stype)
      call cloudreflectance(zen_inc, cloudt, rcloud)

      fl_contrib       = lamplu(x_s, y_s, stype) * p_dir * (cos_z / dist2) * transm * transa * transl * &
                         block_fac * rcloud
      src_fctcld(isrc) = src_fctcld(isrc) + (fl_contrib / pi) * scale_flux
   enddo

   ! --- 3. Reflexion directe sur cloudtop des facettes de relief situees strictement AU-DESSUS (z_sr > cloudtop) ---
   do irefl_idx = 1, nrefl_act
      z_sr = refl_z(irefl_idx)
      if (z_sr .le. cloudtop) cycle

      isrc  = refl_isrc(irefl_idx)
      x_sr  = refl_x(irefl_idx)
      y_sr  = refl_y(irefl_idx)
      rx_sr = refl_rx(irefl_idx)
      ry_sr = refl_ry(irefl_idx)

      r_horiz2 = (rx_ct - rx_sr)**2 + (ry_ct - ry_sr)**2
      dist2    = r_horiz2 + (z_sr - cloudtop)**2
      if (dist2 .lt. min_dist2) cycle

      call blocking(x_sr, y_sr, z_sr, x_ct, y_ct, cloudtop, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
      block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
      if (block_fac .le. 0.D0) cycle

      distd = dsqrt(dist2)
      call anglezenithal(rx_sr, ry_sr, z_sr, rx_ct, ry_ct, cloudtop, zenith)
      cos_z   = max(0.05D0, dabs(dcos(zenith)))
      zen_inc = dacos(min(1.D0, dabs(dcos(zenith))))

      call transmitm(zenith, z_sr, cloudtop, distd, transm, tranam, tabs)
      call transmita(zenith, z_sr, cloudtop, distd, haer, transa, tranaa)
      call transmita(zenith, z_sr, cloudtop, distd, hlay, transl, tranal)
      call cloudreflectance(zen_inc, cloudt, rcloud)
      fl_contrib       = refl_irefl(irefl_idx) * dx_dy * (cos_z / dist2) * transm * transa * transl * &
                         block_fac * rcloud
      src_fctcld(isrc) = src_fctcld(isrc) + (fl_contrib / pi) * scale_flux
   enddo

   ! Somme totale des contributions nuageuses au sommet du nuage
   fctcld = sum(src_fctcld)
   if ((fctcld_trans .gt. 0.D0) .and. (n_sub_matched .eq. 0)) fctcld = fctcld + fctcld_trans

   return
end subroutine compute_cloudtop_rad


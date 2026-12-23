! ======================================================================================================================
! Routine firstscat
! Calcul de la 1re diffusion atmospherique (Source S ou facette sr -> Voxel cible C -> Observateur)
! ainsi que de la reflexion directe sous la base du nuage (icloud) lorsque la ligne de visee approche cloudbase.
! ======================================================================================================================
subroutine firstscat(rho, x_s, y_s, z_s, x_c, y_c,rx_c,ry_c, z_c, x_sr, y_sr, z_sr, x_obs, y_obs, z_obs, iz, &
                     lamplu, ofill, srefl, drefle, reflsiz, obsH, altsol, inclix, incliy, pvalno, stype, &
                     tranam, tabs, tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, &
                     dx, dy, nbx, nby, cloudt, cloudbase, cloudtop, cloudfrac, &
                     omefov, scal, portio, idif, icloud, irefl_in, fl_cloud_exit)
   use cloud_exit_mod, only: fl_cld_up, fl_cld_dn, cld_exit_active
   implicit none

   ! Dimensions de grille et constantes mathematiques
   integer width, nzon
   real*8 pi
   parameter (width=512, nzon=256)
   parameter (pi=3.141592653589793D0)

   ! Arguments d'entree : mode (rho=0 source directe, rho=1 reflexion sol), coordonnees, grilles et optique
   integer rho, x_s, y_s, x_c, y_c, x_sr, y_sr, stype, cloudt, x_obs, y_obs, nbx, nby
   real*8 z_s, z_c, z_sr, lamplu(width, width, nzon), tranam, tranaa, tranal, secdif, secdil
   real*8 haer, hlay, dx, dy, cloudbase, cloudtop, cloudfrac
   real*8 ofill(width, width), drefle(width, width), obsH(width, width)
   real*8 altsol(width, width), fdifan(181), fdifl(181), pvalno(181, nzon)
   real*8 inclix(width, width), incliy(width, width), reflsiz, iz, omefov
   real*8 rx_obs, ry_obs, z_obs, srefl, scal, portio, irefl_in, fl_cloud_exit(width, width)

   ! Arguments de sortie : flux de 1re diffusion (idif) et contribution de reflexion sous nuage (icloud)
   real*8 idif, icloud

   ! Variables locales de geometrie et de transfert radiatif
   integer anglez
   real*8 un, rx_sr, ry_sr, rx_s, ry_s, rx_c, ry_c, distd, transm, tabs, transa
   real*8 transl, P_dif, angdif, zenith, rcloud, doc2, azcl1, azcl2
   real*8 flux, pdif, irefl, omega, hh, ff1, ff2, dist_sq, block_fac, rad2deg
   real*8 t_dir, t_diff, p_eff, min_dist2, dist_eff2, z_max_terr
   real*8 ux_in, uy_in, uz_in, d_co, ux_co, uy_co, uz_co, cos_ang
   common /terrain_bounds/ z_max_terr

   un        = 1.D0
   rad2deg   = 180.D0 / pi
   ! Plancher de distance lie a la taille de maille (evite la singularite 1/d^2 en visee verticale)
   min_dist2 = max(100.D0, 0.05D0 * dx * dy)

   icloud = 0.D0
   idif   = 0.D0

   ! Coordonnees metriques de la source S, du voxel cible C et de l'observateur
   rx_s   = dble(x_s) * dx
   ry_s   = dble(y_s) * dy
   rx_obs = dble(x_obs) * dx
   ry_obs = dble(y_obs) * dy

   ! Distance et vecteur unitaire directeur du voxel cible C vers l'observateur
   doc2 = (rx_c - rx_obs)**2 + (ry_c - ry_obs)**2 + (z_c - z_obs)**2
   d_co = dsqrt(doc2)
   if (d_co .le. 0.D0) return
   ux_co = (rx_obs - rx_c) / d_co
   uy_co = (ry_obs - ry_c) / d_co
   uz_co = (z_obs - z_c) / d_co

   if (rho .eq. 0) then
      ! --- Cas A : Lumiere directe de la source S vers le voxel cible C ---
      dist_sq = (rx_c - rx_s)**2 + (ry_c - ry_s)**2 + (z_c - z_s)**2
      if (dist_sq .le. 0.D0) return

      ! Verification d'obstruction par le terrain et les obstacles sous-maille
      if ((z_s .gt. z_max_terr) .and. (z_c .gt. z_max_terr)) then
         block_fac = 1.D0
      else
         call blocking(x_s, y_s, z_s, x_c, y_c, z_c, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
         block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
         if (block_fac .le. 0.D0) return
      endif

      dist_eff2 = max(dist_sq, min_dist2)
      distd     = dsqrt(dist_eff2)
      ux_in     = (rx_c - rx_s) / dsqrt(dist_sq)
      uy_in     = (ry_c - ry_s) / dsqrt(dist_sq)
      uz_in     = (z_c - z_s) / dsqrt(dist_sq)
      zenith    = dacos(max(-1.D0, min(1.D0, uz_in)))

      ! Transmittances moleculaire et aerosolaire (2 couches) sur le trajet S -> C
      call transmitm(zenith, z_s, z_c, distd, transm, tranam, tabs)
      call transmita(zenith, z_s, z_c, distd, haer, transa, tranaa)
      call transmita(zenith, z_s, z_c, distd, hlay, transl, tranal)

      omega = 1.D0 / dist_eff2
      
      if (stype .eq. 0) then
         ! [NOUVEAU] Garde stricte cloudt=0 et filtrage hemispherique des sources secondaires nuageuses
         if ((cloudt .lt. 1) .or. (cloudt .gt. 5) .or. (cloudfrac .le. 0.D0)) return
         if (dabs(z_s - cloudtop) .le. dabs(z_s - cloudbase)) then
            if (uz_in .le. 0.D0) return
            p_eff = uz_in / pi
            if (cld_exit_active) then
               flux = fl_cld_up(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
            else
               flux = fl_cloud_exit(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
            endif
         else
            if (uz_in .ge. 0.D0) return
            p_eff = (-uz_in) / pi
            if (cld_exit_active) then
               flux = fl_cld_dn(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
            else
               flux = fl_cloud_exit(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
            endif
         endif
      else
         ! Lampe ponctuelle avec indicatrice photometrique P_dif et transmission nuageuse eventuelle
         anglez = idnint(rad2deg * zenith) + 1
         P_dif  = pvalno(anglez, stype)
         call cloudtrans(z_s, z_c, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
         if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
             ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
            t_diff = 0.D0
         endif
         p_eff = t_dir * P_dif + t_diff * (dabs(uz_in) / pi)
         flux  = lamplu(x_s, y_s, stype) * p_eff * omega * transm * transa * transl * block_fac
      endif

      ! Fonction de phase de diffusion en C entre le rayon incident (S -> C) et la ligne de visee (C -> Obs)
      cos_ang = max(-1.D0, min(1.D0, ux_in * ux_co + uy_in * uy_co + uz_in * uz_co))
      angdif  = dacos(cos_ang)
      call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif, z_c)
      idif = flux * pdif * scal * portio

      ! Reflexion directe sous la base du nuage si la ligne de visee approche cloudbase par en dessous
      if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
          (z_obs .lt. cloudbase) .and. (z_s .lt. cloudbase)) then
         if (cloudbase - z_c .le. 1.2D0 * iz * scal) then
            azcl1 = dacos(max(-1.D0, min(1.D0, uz_co)))
            azcl2 = dacos(max(-1.D0, min(1.D0, -uz_in)))
            call cloudreflectance(zenith, cloudt, rcloud)
            icloud = (flux / omega) * rcloud * doc2 * omefov * dabs(dcos(azcl2) / dcos(azcl1)) / dist_eff2 / pi
         endif
      endif
   else
      ! --- Cas B : Lumiere reflechie par la facette de sol sr vers le voxel cible C (rho = 1) ---
      irefl = irefl_in
      if (irefl .le. 0.D0) return

      rx_sr = dble(x_sr) * dx
      ry_sr = dble(y_sr) * dy

      ! Verifier que le voxel cible C est du cote visible (face avant eclairee) de la facette inclinee sr
      if (-(rx_c - rx_sr) * dtan(inclix(x_sr, y_sr)) - (ry_c - ry_sr) * dtan(incliy(x_sr, y_sr)) + &
          z_c - z_sr .le. 0.D0) return

      dist_sq = (rx_c - rx_sr)**2 + (ry_c - ry_sr)**2 + (z_c - z_sr)**2
      if (dist_sq .le. 0.D0) return

      ! Verification d'obstruction par le terrain et les obstacles sous-maille
      if ((z_sr .gt. z_max_terr) .and. (z_c .gt. z_max_terr)) then
         block_fac = 1.D0
      else
         call blocking(x_sr, y_sr, z_sr, x_c, y_c, z_c, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
         block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
         if (block_fac .le. 0.D0) return
      endif

      dist_eff2 = max(dist_sq, min_dist2)
      distd     = dsqrt(dist_eff2)
      ux_in     = (rx_c - rx_sr) / dsqrt(dist_sq)
      uy_in     = (ry_c - ry_sr) / dsqrt(dist_sq)
      uz_in     = (z_c - z_sr) / dsqrt(dist_sq)
      zenith    = dacos(max(-1.D0, min(1.D0, uz_in)))

      ! Transmittances moleculaire, aerosolaire et nuageuse sur le trajet sr -> C
      call transmitm(zenith, z_sr, z_c, distd, transm, tranam, tabs)
      call transmita(zenith, z_sr, z_c, distd, haer, transa, tranaa)
      call transmita(zenith, z_sr, z_c, distd, hlay, transl, tranal)
      call cloudtrans(z_sr, z_c, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
      if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
          ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
         t_diff = 0.D0
      endif

      omega = 1.D0 / dist_eff2
      
      flux  = irefl * (t_dir + t_diff) * omega * transm * transa * transl * block_fac

      ! Fonction de phase de diffusion en C entre le rayon incident (sr -> C) et la ligne de visee (C -> Obs)
      cos_ang = max(-1.D0, min(1.D0, ux_in * ux_co + uy_in * uy_co + uz_in * uz_co))
      angdif  = dacos(cos_ang)
      call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif, z_c)
      idif = flux * pdif * scal * portio

      ! Reflexion directe sous la base du nuage si la ligne de visee approche cloudbase par en dessous
      if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
          (z_obs .lt. cloudbase) .and. (z_sr .lt. cloudbase)) then
         if (cloudbase - z_c .le. 1.2D0 * iz * scal) then
            azcl1 = dacos(max(-1.D0, min(1.D0, uz_co)))
            azcl2 = dacos(max(-1.D0, min(1.D0, -uz_in)))
            call cloudreflectance(zenith, cloudt, rcloud)
            icloud = (flux / omega) * rcloud * doc2 * omefov * dabs(dcos(azcl2) / dcos(azcl1)) / dist_eff2 / pi
         endif
      endif
   endif

   return
end subroutine firstscat

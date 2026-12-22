! ======================================================================================================================
! Routine thirdscat
! Calcul de la 3e diffusion (Source S ou facette sr -> Voxel A -> Voxel B -> Voxel cible C -> Observateur).
! Architecture en 3 etapes :
!   1. Filtrage des voxels valides (plafond 35 km, couche nuageuse, domaine DEM et relief altsol).
!   2. Precalcul O(N) des flux entrants (S/sr -> A) et des gains sortants (B -> C -> Obs).
!   3. Double boucle O(N^2) sur les paires de voxels (A, B) avec court-circuit topographique et produits scalaires.
! ======================================================================================================================
subroutine thirdscat(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, x_obs, y_obs, z_obs, iz, &
                     lamplu, ofill, srefl, drefle, reflsiz, obsH, altsol, inclix, incliy, pvalno, stype, &
                     zondif, siz, ndif, tranam, tabs, tranaa, tranal, secdif, secdil, &
                     fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, cloudt, cloudbase, cloudtop, cloudfrac, &
                     omefov, scal, portio, idift, icloud, irefl_in, fl_cloud_exit)
   use cloud_exit_mod, only: fl_cld_up, fl_cld_dn, cld_exit_active
   implicit none

   ! Dimensions de grille et constantes mathematiques
   integer width, nzon
   real*8 pi
   parameter (width=512, nzon=256)
   parameter (pi=3.141592653589793D0)

   ! Arguments d'entree : mode (rho=0 source directe, rho=1 reflexion sol), geometrie, grilles et optique
   integer rho, x_s, y_s, x_c, y_c, x_sr, y_sr, ndif, stype, cloudt, x_obs, y_obs, nbx, nby
   real*8 rx_c, ry_c, z_s, z_c, z_sr, lamplu(width, width, nzon), zondif(:,:), siz
   real*8 tranam, tranaa, tranal, secdif, secdil, haer, hlay, dx, dy
   real*8 cloudbase, cloudtop, cloudfrac, ofill(width, width), drefle(width, width), obsH(width, width)
   real*8 altsol(width, width), fdifan(181), fdifl(181), pvalno(181, nzon)
   real*8 inclix(width, width), incliy(width, width), reflsiz, iz, omefov
   real*8 rx_obs,ry_obs,z_obs, srefl, scal, portio, irefl_in, fl_cloud_exit(width, width)

   ! Arguments de sortie : flux integre de 3e diffusion (idift) et contribution nuageuse (icloud)
   real*8 idift, icloud

   ! Variables locales et tableaux dynamiques de voxels valides (1..nvalid)
   integer is3a, is3b, jda, jdb, ida, idb, anglez, nvalid, iv, cap_vox, new_cap, istat
   real*8 un, pdif_a, pdif_b, omega, hh, ff1, ff2, zenith, rx_difa, ry_difa, rx_difb, ry_difb, z_difa, z_difb
   real*8 idif, rx_sr, ry_sr, rx_s, ry_s, distd, inv_distd, transm, tabs, transa
   real*8 transl, P_dif, angdif, irefl, rcloud, doc2, azcl1, azcl2
   real*8 rad2deg, t_dir, t_diff, p_eff, min_dist2, min_ds2_a, z_max_terr
   real*8 ds1_sq, ds2_sq, ds3_sq, ds4_sq, block_fac, flux_b, fl_b_to_c
   real*8 ux_in, uy_in, uz_in, ux_ab, uy_ab, uz_ab, cos_ang
   real*8 tan_ix_sr, tan_iy_sr
   logical is_cloud
   real*8, allocatable :: vx(:), vy(:), vz(:), vvol(:), vdss_sq(:)
   real*8, allocatable :: flux_a(:), gain_b(:), cld_gain_b(:)
   real*8, allocatable :: ux_sa(:), uy_sa(:), uz_sa(:)
   real*8, allocatable :: ux_ac(:), uy_ac(:), uz_ac(:)
   integer, allocatable :: vi(:), vj(:)
   common /terrain_bounds/ z_max_terr
   un        = 1.D0
   rad2deg   = 180.D0 / pi
   min_dist2 = 100.D0

   rx_s   = dble(x_s) * dx
   ry_s   = dble(y_s) * dy
   rx_obs = dble(x_obs) * dx
   ry_obs = dble(y_obs) * dy

   icloud = 0.D0
   idif   = 0.D0
   idift  = 0.D0
   irefl  = 0.D0

   ! En mode reflexion au sol (rho = 1), verifier que l'intensite reflechie par la facette sr est positive
   ! precalcul des tangentes
   tan_ix_sr = 0.D0
   tan_iy_sr = 0.D0
   if (rho .eq. 1) then
      irefl = irefl_in
      if (irefl .le. 0.D0) return
      rx_sr     = dble(x_sr) * dx
      ry_sr     = dble(y_sr) * dy
      tan_ix_sr = dtan(inclix(x_sr, y_sr))
      tan_iy_sr = dtan(incliy(x_sr, y_sr))
   endif

   ! Activation du terme de reflexion sous la base du nuage si l'observateur, la source et C sont sous cloudbase
   if (rho .eq. 0) then
      is_cloud = (cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
                 (z_obs .lt. cloudbase) .and. (z_s .lt. cloudbase) .and. &
                 (cloudbase - z_c .le. 1.2D0 * iz * scal)
   else
      is_cloud = (cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
                 (z_obs .lt. cloudbase) .and. (z_sr .lt. cloudbase) .and. &
                 (cloudbase - z_c .le. 1.2D0 * iz * scal)
   endif
   if (is_cloud) then
      call anglezenithal(rx_c, ry_c, z_c, rx_obs, ry_obs, z_obs, azcl1)
      doc2 = (rx_c - rx_obs)**2 + (ry_c - ry_obs)**2 + (z_c - z_obs)**2
   endif   
   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 1 : Filtrage et compactage des voxels atmospheriques valides (1..nvalid)
   ! -------------------------------------------------------------------------------------------------------------------
   cap_vox = min(max(1024, ndif), 65536)
   allocate(vx(cap_vox), vy(cap_vox), vz(cap_vox), vvol(cap_vox), vdss_sq(cap_vox), vi(cap_vox), vj(cap_vox), stat=istat)
   if (istat .ne. 0) then
      print*, 'ERROR: initial allocation failed in thirdscat'
      stop
   endif

   nvalid = 0
   do iv = 1, ndif
      rx_difa = zondif(iv, 1)
      ry_difa = zondif(iv, 2)
      z_difa  = zondif(iv, 3)

      ! Plafond atmospherique (35 km)
      if (z_difa .gt. 35000.D0) cycle

      ! Filtrage geometrique par la couche nuageuse (uniquement si un nuage actif est present)
      if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0)) then
         if ((z_obs .lt. cloudbase) .and. (z_difa .gt. cloudbase)) cycle
         if ((z_obs .gt. cloudtop) .and. (z_difa .ge. cloudbase) .and. (z_difa .le. cloudtop)) cycle
         if ((z_obs .gt. cloudtop) .and. (cloudfrac .ge. 100.D0) .and. (z_difa .lt. cloudbase)) cycle
      endif

      ! Elimination des voxels hors du domaine DEM ou dont la base touche/passe sous le relief altsol
      ida = idnint(rx_difa / dx)
      jda = idnint(ry_difa / dy)
      if ((ida .lt. 1) .or. (ida .gt. nbx) .or. (jda .lt. 1) .or. (jda .gt. nby)) cycle
      if (z_difa - dsqrt(zondif(iv, 5)) .le. altsol(ida, jda)) cycle

      nvalid = nvalid + 1
      if (nvalid .gt. cap_vox) then
         new_cap = cap_vox * 2
         call grow_real_1d(vx, new_cap, istat)
         if (istat .eq. 0) call grow_real_1d(vy, new_cap, istat)
         if (istat .eq. 0) call grow_real_1d(vz, new_cap, istat)
         if (istat .eq. 0) call grow_real_1d(vvol, new_cap, istat)
         if (istat .eq. 0) call grow_real_1d(vdss_sq, new_cap, istat)
         if (istat .eq. 0) call grow_int_1d(vi, new_cap, istat)
         if (istat .eq. 0) call grow_int_1d(vj, new_cap, istat)
         if (istat .ne. 0) then
            print*, 'ERROR: reallocation failed in thirdscat:', new_cap
            stop
         endif
         cap_vox = new_cap
      endif

      vx(nvalid)      = rx_difa
      vy(nvalid)      = ry_difa
      vz(nvalid)      = z_difa
      vi(nvalid)      = ida
      vj(nvalid)      = jda
      vvol(nvalid)    = zondif(iv, 4)
      vdss_sq(nvalid) = zondif(iv, 5)
   enddo

   allocate(flux_a(max(1, nvalid)), gain_b(max(1, nvalid)), cld_gain_b(max(1, nvalid)), &
            ux_sa(max(1, nvalid)), uy_sa(max(1, nvalid)), uz_sa(max(1, nvalid)), &
            ux_ac(max(1, nvalid)), uy_ac(max(1, nvalid)), uz_ac(max(1, nvalid)), stat=istat)
   if (istat .ne. 0) then
      print*, 'ERROR: secondary array allocation failed in thirdscat'
      stop
   endif  
   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 2 : Precalcul O(N) des flux entrants (Source/Sol -> Voxel A) et des gains sortants (Voxel B -> C -> Obs)
   ! -------------------------------------------------------------------------------------------------------------------
   do is3a = 1, nvalid
      flux_a(is3a)     = 0.D0
      gain_b(is3a)     = 0.D0
      cld_gain_b(is3a) = 0.D0

      rx_difa = vx(is3a)
      ry_difa = vy(is3a)
      z_difa  = vz(is3a)
      ida     = vi(is3a)
      jda     = vj(is3a)

      ! --- 2A. Trajet incident : Source S (rho=0) ou Facette sr (rho=1) -> Voxel A ---
      ds3_sq = (rx_s - rx_difa)**2 + (ry_s - ry_difa)**2 + (z_s - z_difa)**2
      if (rho .eq. 0) then
         if ((ds3_sq .ge. vdss_sq(is3a)) .and. (ds3_sq .ge. min_dist2)) then
            if ((z_s .gt. z_max_terr) .and. (z_difa .gt. z_max_terr)) then
               block_fac = 1.D0
            else
               call blocking(x_s, y_s, z_s, ida, jda, z_difa, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
               block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            endif

            if (block_fac .gt. 0.D0) then
               distd       = dsqrt(ds3_sq)
               ux_sa(is3a) = (rx_difa - rx_s) / distd
               uy_sa(is3a) = (ry_difa - ry_s) / distd
               uz_sa(is3a) = (z_difa - z_s) / distd
               zenith      = dacos(max(-1.D0, min(1.D0, uz_sa(is3a))))

               call transmitm(zenith, z_s, z_difa, distd, transm, tranam, tabs)
               call transmita(zenith, z_s, z_difa, distd, haer, transa, tranaa)
               call transmita(zenith, z_s, z_difa, distd, hlay, transl, tranal)

               omega = 1.D0 / ds3_sq
               if (stype .eq. 0) then
                  ! [NOUVEAU] Garde stricte cloudt=0 et filtrage hemispherique des sources secondaires nuageuses
                  flux_a(is3a) = 0.D0
                  if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0)) then
                     if (dabs(z_s - cloudtop) .le. dabs(z_s - cloudbase)) then
                        if (uz_sa(is3a) .gt. 0.D0) then
                           p_eff = uz_sa(is3a) / pi
                           if (cld_exit_active) then
                              flux_a(is3a) = fl_cld_up(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
                           else
                              flux_a(is3a) = fl_cloud_exit(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
                           endif
                        endif
                     else
                        if (uz_sa(is3a) .lt. 0.D0) then
                           p_eff = (-uz_sa(is3a)) / pi
                           if (cld_exit_active) then
                              flux_a(is3a) = fl_cld_dn(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
                           else
                              flux_a(is3a) = fl_cloud_exit(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
                           endif
                        endif
                     endif
                  endif
               else
                  ! Lampe ponctuelle avec indicatrice photometrique P_dif et transmission nuageuse
                  anglez = idnint(rad2deg * zenith) + 1
                  P_dif  = pvalno(anglez, stype)
                  call cloudtrans(z_s, z_difa, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
                  if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
                      ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
                     t_diff = 0.D0
                  endif
                  p_eff        = t_dir * P_dif + t_diff * (dabs(uz_sa(is3a)) / pi)
                  flux_a(is3a) = lamplu(x_s, y_s, stype) * p_eff * omega * transm * transa * transl * block_fac
               endif
            endif
         endif
      else
         ! Verifier que le voxel A est devant la face avant (eclairee) de la facette inclinee de sol sr
         if (-(rx_difa - rx_sr) * tan_ix_sr - (ry_difa - ry_sr) * tan_iy_sr + z_difa - z_sr .le. 0.D0) cycle

         ds1_sq = (rx_sr - rx_difa)**2 + (ry_sr - ry_difa)**2 + (z_sr - z_difa)**2
         if ((ds1_sq .ge. vdss_sq(is3a)) .and. (ds1_sq .ge. min_dist2) .and. (ds3_sq .ge. vdss_sq(is3a))) then
            if ((z_sr .gt. z_max_terr) .and. (z_difa .gt. z_max_terr)) then
               block_fac = 1.D0
            else
               call blocking(x_sr, y_sr, z_sr, ida, jda, z_difa, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
               block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            endif

            if (block_fac .gt. 0.D0) then
               distd       = dsqrt(ds1_sq)
               ux_sa(is3a) = (rx_difa - rx_sr) / distd
               uy_sa(is3a) = (ry_difa - ry_sr) / distd
               uz_sa(is3a) = (z_difa - z_sr) / distd
               zenith      = dacos(max(-1.D0, min(1.D0, uz_sa(is3a))))

               call transmitm(zenith, z_sr, z_difa, distd, transm, tranam, tabs)
               call transmita(zenith, z_sr, z_difa, distd, haer, transa, tranaa)
               call transmita(zenith, z_sr, z_difa, distd, hlay, transl, tranal)

               call cloudtrans(z_sr, z_difa, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
               if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
                   ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
                  t_diff = 0.D0
               endif

               omega        = 1.D0 / ds1_sq
               flux_a(is3a) = irefl * (t_dir + t_diff) * omega * transm * transa * transl * block_fac
            endif
         endif
      endif

      ! --- 2B. Trajet sortant : Voxel B -> Voxel cible C -> Observateur ---
      ds4_sq = (rx_c - rx_difa)**2 + (ry_c - ry_difa)**2 + (z_c - z_difa)**2
      if ((ds4_sq .ge. vdss_sq(is3a)) .and. (ds4_sq .ge. min_dist2)) then
         if ((z_difa .gt. z_max_terr) .and. (z_c .gt. z_max_terr)) then
            block_fac = 1.D0
         else
            call blocking(ida, jda, z_difa, x_c, y_c, z_c, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
         endif

         if (block_fac .gt. 0.D0) then
            distd       = dsqrt(ds4_sq)
            ux_ac(is3a) = (rx_c - rx_difa) / distd
            uy_ac(is3a) = (ry_c - ry_difa) / distd
            uz_ac(is3a) = (z_c - z_difa) / distd
            zenith      = dacos(max(-1.D0, min(1.D0, uz_ac(is3a))))

            call transmitm(zenith, z_difa, z_c, distd, transm, tranam, tabs)
            call transmita(zenith, z_difa, z_c, distd, haer, transa, tranaa)
            call transmita(zenith, z_difa, z_c, distd, hlay, transl, tranal)
            call cloudtrans(z_difa, z_c, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)

            omega     = 1.D0 / ds4_sq
            fl_b_to_c = (t_dir + t_diff) * omega * transm * transa * transl * block_fac

            ! Diffusion finale au point cible C vers l'observateur
            call angle3points(rx_difa, ry_difa, z_difa, rx_c, ry_c, z_c, rx_obs, ry_obs, z_obs, angdif)
            call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif_b, z_c)
            gain_b(is3a) = fl_b_to_c * pdif_b * scal * portio

            ! Facteur de reflexion sous la base du nuage si C est juste sous cloudbase
            if (is_cloud) then
               call anglezenithal(rx_c, ry_c, z_c, rx_difa, ry_difa, z_difa, azcl2)
               call cloudreflectance(zenith, cloudt, rcloud)
               cld_gain_b(is3a) = (fl_b_to_c / omega) * rcloud * doc2 * omefov * &
                                  dabs(dcos(azcl2) / dcos(azcl1)) / ds4_sq / pi
            endif
         endif
      endif
   enddo 
   if (nvalid .ge. 2) then

   ! -------------------------------------------------------------------------------------------------------------------
   ! ETAPE 3 : Double boucle O(N^2) rapide : transfert entre paires (Voxel A -> Voxel B) et cumul des flux
   ! -------------------------------------------------------------------------------------------------------------------
   do is3a = 1, nvalid
      if (flux_a(is3a) .le. 0.D0) cycle

      rx_difa   = vx(is3a)
      ry_difa   = vy(is3a)
      z_difa    = vz(is3a)
      ida       = vi(is3a)
      jda       = vj(is3a)
      ux_in     = ux_sa(is3a)
      uy_in     = uy_sa(is3a)
      uz_in     = uz_sa(is3a)
      min_ds2_a = max(vdss_sq(is3a), 100.D0)

      do is3b = 1, nvalid
         if (is3a .eq. is3b) cycle
         if ((gain_b(is3b) .le. 0.D0) .and. (cld_gain_b(is3b) .le. 0.D0)) cycle

         rx_difb = vx(is3b)
         ry_difb = vy(is3b)
         z_difb  = vz(is3b)

         ! Filtrage par distance : exclusion du recouvrement de voxels, < 10 m (100 m^2) et > 7 km (4.9e7 m^2)
         ds2_sq = (rx_difb - rx_difa)**2 + (ry_difb - ry_difa)**2 + (z_difb - z_difa)**2
         if ((ds2_sq .lt. max(min_ds2_a, vdss_sq(is3b))) .or. (ds2_sq .gt. 4.9D7)) cycle

         ! Court-circuit topographique : aucun blocage possible si A et B sont au-dessus du relief maximal
         if ((z_difa .gt. z_max_terr) .and. (z_difb .gt. z_max_terr)) then
            block_fac = 1.D0
         else
            idb = vi(is3b)
            jdb = vj(is3b)
            call blocking(ida, jda, z_difa, idb, jdb, z_difb, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle
         endif

         distd     = dsqrt(ds2_sq)
         inv_distd = 1.D0 / distd
         ux_ab     = (rx_difb - rx_difa) * inv_distd
         uy_ab     = (ry_difb - ry_difa) * inv_distd
         uz_ab     = (z_difb - z_difa) * inv_distd

         ! Filtrage amont : evaluer pdif_a et pdif_b avant tout appel a transmitm / transmita / cloudtrans
         cos_ang = max(-1.D0, min(1.D0, ux_in * ux_ab + uy_in * uy_ab + uz_in * uz_ab))
         angdif  = dacos(cos_ang)
         call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif_a, z_difa)
         if (pdif_a .le. 0.D0) cycle

         cos_ang = max(-1.D0, min(1.D0, ux_ab * ux_ac(is3b) + uy_ab * uy_ac(is3b) + uz_ab * uz_ac(is3b)))
         angdif  = dacos(cos_ang)
         call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif_b, z_difb)
         if (pdif_b .le. 0.D0) cycle

         idif = flux_a(is3a) * pdif_a * vvol(is3a)

         ! Transmittances atmospherique et nuageuse sur le segment Voxel A -> Voxel B
         zenith = dacos(max(-1.D0, min(1.D0, uz_ab)))
         call transmitm(zenith, z_difa, z_difb, distd, transm, tranam, tabs)
         call transmita(zenith, z_difa, z_difb, distd, haer, transa, tranaa)
         call transmita(zenith, z_difa, z_difb, distd, hlay, transl, tranal)
         call cloudtrans(z_difa, z_difb, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)

         omega  = 1.D0 / ds2_sq
         flux_b = idif * (t_dir + t_diff) * omega * transm * transa * transl * block_fac
         idif   = flux_b * pdif_b * vvol(is3b)

         ! Cumul dans la radiance de 3e diffusion et la contribution nuageuse eventuelle
         idift = idift + idif * gain_b(is3b)
         if (is_cloud) then
            icloud = icloud + idif * cld_gain_b(is3b)
         endif
      enddo
   enddo
   endif
   if (allocated(vx)) deallocate(vx, vy, vz, vvol, vdss_sq, vi, vj)
   if (allocated(flux_a)) deallocate(flux_a, gain_b, cld_gain_b, ux_sa, uy_sa, uz_sa, ux_ac, uy_ac, uz_ac)
   return

contains

   subroutine grow_real_1d(arr, new_size, ierr)
      real*8, allocatable, intent(inout) :: arr(:)
      integer, intent(in) :: new_size
      integer, intent(out) :: ierr
      real*8, allocatable :: tmp(:)
      integer :: old_n
      allocate(tmp(new_size), stat=ierr)
      if (ierr .ne. 0) return
      old_n = size(arr)
      tmp(1:old_n) = arr(1:old_n)
      call move_alloc(tmp, arr)
   end subroutine grow_real_1d

   subroutine grow_int_1d(arr, new_size, ierr)
      integer, allocatable, intent(inout) :: arr(:)
      integer, intent(in) :: new_size
      integer, intent(out) :: ierr
      integer, allocatable :: tmp(:)
      integer :: old_n
      allocate(tmp(new_size), stat=ierr)
      if (ierr .ne. 0) return
      old_n = size(arr)
      tmp(1:old_n) = arr(1:old_n)
      call move_alloc(tmp, arr)
   end subroutine grow_int_1d

end subroutine thirdscat

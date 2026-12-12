!-----------------------------------------------------------------------
! Precalcul du troncon Voxel A -> Cible C -> Observateur (invariant sur S/sr)
!-----------------------------------------------------------------------
      subroutine precompute_c2_cache(x_c,y_c,z_c,x_obs,y_obs,z_obs,zondifa,ndif, &
      tranam,tabs,tranaa,tranal,secdif,secdil,fdifan,fdifl,haer,hlay,dx,dy,nbx,nby, &
      altsol,drefle,ofill,obsH,cloudt,cloudbase,cloudtop,cloudfrac,omefov,is_cloud, &
      c2_valid,c2_ds2,c2_dist,c2_ux,c2_uy,c2_uz,c2_atten,c2_pdif,c2_cld_fac)
      implicit none
      integer width
      parameter (width=512)
      integer x_c,y_c,x_obs,y_obs,nbx,nby,ndif,cloudt
      integer is3a,ida,jda
      real*8 z_c,z_obs,zondifa(3000000,5),dx,dy,cloudbase,cloudtop,cloudfrac,omefov
      real*8 altsol(width,width),drefle(width,width),ofill(width,width),obsH(width,width)
      real*8 fdifan(181),fdifl(181),tranam,tabs,tranaa,tranal,secdif,secdil,haer,hlay
      real*8 rx_c,ry_c,rx_obs,ry_obs,doc2,d_co,ux_co,uy_co,uz_co,azcl1
      real*8 rx_difa,ry_difa,z_difa,dss,half_siz,ds2,dist_ac
      real*8 ux_ac,uy_ac,uz_ac,hh,ff1,ff2,block_fac,zenith_ac
      real*8 transm,transa,transl,t_dir,t_diff,cos_ang2,angdif2,pdif2,rcloud,azcl2
      real*8 z_max_terr,un,pi
      parameter (un=1.D0, pi=3.141592653589793D0)
      logical is_cloud
      logical c2_valid(*)
      real*8 c2_ds2(*),c2_dist(*),c2_ux(*),c2_uy(*),c2_uz(*)
      real*8 c2_atten(*),c2_pdif(*),c2_cld_fac(*)
      common /terrain_bounds/ z_max_terr

      rx_c   = dble(x_c) * dx
      ry_c   = dble(y_c) * dy
      rx_obs = dble(x_obs) * dx
      ry_obs = dble(y_obs) * dy

      doc2 = (rx_c - rx_obs)**2 + (ry_c - ry_obs)**2 + (z_c - z_obs)**2
      if (doc2 .le. 0.D0) then
         c2_valid(1:ndif) = .false.
         return
      endif
      d_co  = dsqrt(doc2)
      ux_co = (rx_obs - rx_c) / d_co
      uy_co = (ry_obs - ry_c) / d_co
      uz_co = (z_obs  - z_c)  / d_co

      if (is_cloud) then
         azcl1 = dacos(max(-1.D0, min(1.D0, uz_co)))
      endif

      do is3a = 1, ndif
         c2_valid(is3a) = .false.
         rx_difa  = zondifa(is3a,1)
         ry_difa  = zondifa(is3a,2)
         z_difa   = zondifa(is3a,3)
         dss      = zondifa(is3a,5)
         half_siz = dsqrt(dss)
         if (z_difa .gt. 35000.D0) cycle
         if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0)) then
            if ((z_obs .lt. cloudbase) .and. (z_difa .gt. cloudbase)) cycle
            if ((z_obs .gt. cloudtop) .and. (z_difa .ge. cloudbase) .and. (z_difa .le. cloudtop)) cycle
            if ((z_obs .gt. cloudtop) .and. (cloudfrac .ge. 100.D0) .and. (z_difa .lt. cloudbase)) cycle
         endif
         ida = max(1, min(width, idnint(rx_difa/dx)))
         jda = max(1, min(width, idnint(ry_difa/dy)))
         if (z_difa - half_siz .le. altsol(ida,jda)) cycle

         ds2 = (rx_c - rx_difa)**2 + (ry_c - ry_difa)**2 + (z_c - z_difa)**2
         if (ds2 .le. 0.D0) cycle

         if ((z_difa .gt. z_max_terr) .and. (z_c .gt. z_max_terr)) then
            block_fac = 1.D0
         else
            call blocking(ida,jda,z_difa,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle
         endif

         dist_ac = dsqrt(ds2)
         ux_ac = (rx_c - rx_difa) / dist_ac
         uy_ac = (ry_c - ry_difa) / dist_ac
         uz_ac = (z_c  - z_difa)  / dist_ac

         zenith_ac = dacos(max(-1.D0, min(1.D0, uz_ac)))
         call transmitm(zenith_ac,z_difa,z_c,dist_ac,transm,tranam,tabs)
         call transmita(zenith_ac,z_difa,z_c,dist_ac,haer,transa,tranaa)
         call transmita(zenith_ac,z_difa,z_c,dist_ac,hlay,transl,tranal)
         call cloudtrans(z_difa,z_c,zenith_ac,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)

         cos_ang2 = max(-1.D0, min(1.D0, ux_ac * ux_co + uy_ac * uy_co + uz_ac * uz_co))
         angdif2  = dacos(cos_ang2)
         call diffusion(angdif2,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif2,z_c)

         c2_valid(is3a) = .true.
         c2_ds2(is3a)   = ds2
         c2_dist(is3a)  = dist_ac
         c2_ux(is3a)    = ux_ac
         c2_uy(is3a)    = uy_ac
         c2_uz(is3a)    = uz_ac
         c2_atten(is3a) = block_fac * (t_dir + t_diff) * transm * transa * transl / ds2
         c2_pdif(is3a)  = pdif2

         if (is_cloud) then
            azcl2 = dacos(max(-1.D0, min(1.D0, -uz_ac)))
            call cloudreflectance(zenith_ac,cloudt,rcloud)
            c2_cld_fac(is3a) = rcloud * doc2 * omefov * dabs(dcos(azcl2) / dcos(azcl1)) / (ds2 * pi)
         else
            c2_cld_fac(is3a) = 0.D0
         endif
      enddo

      return
      end

!-----------------------------------------------------------------------
! secondscat utilisant le cache (A -> C -> obs) + filtre stride longue distance
!-----------------------------------------------------------------------
      subroutine secondscat_cached(rho,x_s,y_s,z_s,x_c,y_c,z_c,x_sr,y_sr,z_sr,x_obs,y_obs,z_obs,iz, &
      lamplu,ofill,srefl,drefle,reflsiz,obsH,altsol,inclix,incliy,pvalno,stype, &
      zondifa,siz,ndif,tranam,tabs,tranaa,tranal,secdif,secdil,fdifan,fdifl,haer,hlay,dx,dy,nbx,nby, &
      cloudt,cloudbase,cloudtop,cloudfrac,omefov,scal,portio,idift,icloud,irefl_in,fl_cloud_exit, &
      c2_valid,c2_ds2,c2_dist,c2_ux,c2_uy,c2_uz,c2_atten,c2_pdif,c2_cld_fac, &
      d_far,stride_far)
      implicit none
      integer width,nzon
      parameter (width=512,nzon=256)
      real*8 pi
      parameter (pi=3.141592653589793D0)
      integer rho,x_s,y_s,x_c,y_c,x_sr,y_sr,stype,ndif,anglez,cloudt
      integer x_obs,y_obs,nbx,nby,is3a,ida,jda,stride_far,step_cur,next_is3a,rem_span
      real*8 z_s,z_c,z_sr,lamplu(width,width,nzon),zondifa(3000000,5)
      real*8 vol_a,vol_eff,half_siz,haer,hlay,dx,dy,cloudbase,cloudtop,cloudfrac
      real*8 ofill(width,width),drefle(width,width),obsH(width,width),altsol(width,width)
      real*8 fdifan(181),fdifl(181),pvalno(181,nzon),un,rx_difa,ry_difa,z_difa
      real*8 rx_sr,ry_sr,rx_s,ry_s,rx_c,ry_c,dss,ds1,ds2,ds3,angdif
      real*8 inclix(width,width),incliy(width,width),reflsiz,iz,omefov
      real*8 rx_obs,ry_obs,z_obs,zenith,idift,idif,flux,pdif,icloud,irefl,irefl_in
      real*8 fl_cloud_exit(width,width),omega,hh,ff1,ff2,distd,transm,tabs,transa
      real*8 transl,P_dif,srefl,scal,portio,siz,tranam,tranaa,tranal,secdif,secdil
      real*8 rad2deg,block_fac,t_dir,t_diff,p_eff,min_dist2,z_max_terr
      real*8 ux_in,uy_in,uz_in,cos_ang,flux_c,d_far,d_far2,dist_ref2
      logical is_cloud
      logical c2_valid(*)
      real*8 c2_ds2(*),c2_dist(*),c2_ux(*),c2_uy(*),c2_uz(*)
      real*8 c2_atten(*),c2_pdif(*),c2_cld_fac(*)
      common /terrain_bounds/ z_max_terr
      real*8 cell_max, relief_ref
      real*8 rx0, ry0, z0, dist_seg, up_margin
      cell_max   = max(dx, dy)
      relief_ref = max(0.D0, z_max_terr)      
      up_margin  = max(200.D0, min(2000.D0, 0.25D0 * cell_max + 0.05D0 * relief_ref))
      un        = 1.D0
      rad2deg   = 180.D0 / pi
      min_dist2 = 100.D0
      d_far2    = d_far * d_far
      rx_s   = dble(x_s) * dx
      ry_s   = dble(y_s) * dy
      rx_c   = dble(x_c) * dx
      ry_c   = dble(y_c) * dy
      rx_obs = dble(x_obs) * dx
      ry_obs = dble(y_obs) * dy
      icloud = 0.D0
      idift  = 0.D0
      irefl  = 0.D0
      if (rho .eq. 1) then
         irefl = irefl_in
         if (irefl .le. 0.D0) return
         rx_sr = dble(x_sr) * dx
         ry_sr = dble(y_sr) * dy
      endif
      if (rho .eq. 0) then
         is_cloud = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_s .lt. cloudbase) .and. &
                    (cloudbase - z_c .le. 1.2D0 * iz * scal)
      else
         is_cloud = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_sr .lt. cloudbase) .and. &
                    (cloudbase - z_c .le. 1.2D0 * iz * scal)
      endif
      is3a = 1
      do while (is3a .le. ndif)
         step_cur = 1
         if (.not. c2_valid(is3a)) then
            is3a = is3a + 1
            cycle
         endif
         ds2 = c2_ds2(is3a)
         rx_difa  = zondifa(is3a,1)
         ry_difa  = zondifa(is3a,2)
         z_difa   = zondifa(is3a,3)
         vol_a    = zondifa(is3a,4)
         dss      = zondifa(is3a,5)
         half_siz = dsqrt(dss)
         if ((ds2 .lt. dss) .or. (ds2 .lt. min_dist2)) then
            is3a = is3a + 1
            cycle
         endif
         ds3 = (rx_s - rx_difa)**2 + (ry_s - ry_difa)**2 + (z_s - z_difa)**2
         ! Distance de reference pour le seuil longue distance (source->voxel ou voxel->cible)
         if (rho .eq. 0) then
            dist_ref2 = max(ds3, ds2)
         else
            ds1 = (rx_sr - rx_difa)**2 + (ry_sr - ry_difa)**2 + (z_sr - z_difa)**2
            dist_ref2 = max(ds1, ds2)
         endif
         if ((stride_far .gt. 1) .and. (d_far .gt. 0.D0) .and. (dist_ref2 .gt. d_far2)) then
            next_is3a = is3a + stride_far
            if (next_is3a .le. ndif) then
               step_cur = stride_far
            else
               rem_span = ndif - is3a + 1
               step_cur = max(1, rem_span)
            endif
         endif
         vol_eff = vol_a * dble(step_cur)
         ida = max(1, min(width, idnint(rx_difa/dx)))
         jda = max(1, min(width, idnint(ry_difa/dy)))
         if (rho .eq. 0) then
            if ((ds3 .lt. dss) .or. (ds3 .lt. min_dist2)) then
               is3a = is3a + step_cur
               cycle
            endif
            rx0 = rx_s
            ry0 = ry_s
            z0  = z_s
            if ((z0 .gt. z_max_terr) .and. (z_difa .gt. z_max_terr)) then
               block_fac = 1.D0
            else
               dist_seg = dsqrt((rx_difa - rx0)**2 + (ry_difa - ry0)**2 + (z_difa - z0)**2)
               if ((z_difa .gt. z0) .and. (z_difa .gt. z_max_terr + up_margin) .and. &
                   (dist_seg .gt. 0.D0) .and. ((z_difa - z0) .gt. 0.25D0 * dist_seg)) then
                  block_fac = 1.D0
               else
                  call blocking(x_s,y_s,z_s,ida,jda,z_difa,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
                  block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
               endif
               if (block_fac .le. 0.D0) then
                  is3a = is3a + step_cur
                  cycle
               endif
            endif
            distd  = dsqrt(ds3)
            ux_in  = (rx_difa - rx_s) / distd
            uy_in  = (ry_difa - ry_s) / distd
            uz_in  = (z_difa  - z_s)  / distd
            zenith = dacos(max(-1.D0, min(1.D0, uz_in))) ! zenithal angle from source to scattering cell A
            call transmitm(zenith,z_s,z_difa,distd,transm,tranam,tabs)
            call transmita(zenith,z_s,z_difa,distd,haer,transa,tranaa)
            call transmita(zenith,z_s,z_difa,distd,hlay,transl,tranal)
            omega = 1.D0 / ds3
            if (stype .eq. 0) then
               p_eff = dabs(uz_in) / pi
               flux  = fl_cloud_exit(x_s,y_s) * p_eff * omega * transm * transa * transl * block_fac
            else
               anglez = idnint(rad2deg * zenith) + 1
               P_dif  = pvalno(anglez,stype)

               call cloudtrans(z_s,z_difa,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
               if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
                   ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
                  t_diff = 0.D0
               endif
               p_eff = t_dir * P_dif + t_diff * (dabs(uz_in) / pi)
               flux  = lamplu(x_s,y_s,stype) * p_eff * omega * transm * transa * transl * block_fac
            endif
         else
            if (-(rx_difa - rx_sr)*dtan(inclix(x_sr,y_sr)) - (ry_difa - ry_sr)*dtan(incliy(x_sr,y_sr)) + z_difa - z_sr .le. 0.D0) then
               is3a = is3a + step_cur
               cycle
            endif
            if ((ds1 .lt. dss) .or. (ds1 .lt. min_dist2) .or. (ds3 .lt. dss)) then
               is3a = is3a + step_cur
               cycle
            endif
            rx0 = rx_sr
            ry0 = ry_sr
            z0  = z_sr
            if ((z0 .gt. z_max_terr) .and. (z_difa .gt. z_max_terr)) then
               block_fac = 1.D0
            else
               dist_seg = dsqrt((rx_difa - rx0)**2 + (ry_difa - ry0)**2 + (z_difa - z0)**2)
               if ((z_difa .gt. z0) .and. (z_difa .gt. z_max_terr + up_margin) .and. &
                   (dist_seg .gt. 0.D0) .and. ((z_difa - z0) .gt. 0.25D0 * dist_seg)) then
                  block_fac = 1.D0
               else
                  call blocking(x_sr,y_sr,z_sr,ida,jda,z_difa,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
                  block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
               endif
               if (block_fac .le. 0.D0) then
                  is3a = is3a + step_cur
                  cycle
               endif
            endif
            distd  = dsqrt(ds1)
            ux_in  = (rx_difa - rx_sr) / distd
            uy_in  = (ry_difa - ry_sr) / distd
            uz_in  = (z_difa  - z_sr)  / distd
            zenith = dacos(max(-1.D0, min(1.D0, uz_in)))
            call transmitm(zenith,z_sr,z_difa,distd,transm,tranam,tabs)
            call transmita(zenith,z_sr,z_difa,distd,haer,transa,tranaa)
            call transmita(zenith,z_sr,z_difa,distd,hlay,transl,tranal)
            call cloudtrans(z_sr,z_difa,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
            if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
                ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
               t_diff = 0.D0
            endif
            omega = 1.D0 / ds1
            flux  = irefl * (t_dir + t_diff) * omega * transm * transa * transl * block_fac
         endif
         if (flux .le. 0.D0) then
            is3a = is3a + step_cur
            cycle
         endif
         cos_ang = max(-1.D0, min(1.D0, ux_in * c2_ux(is3a) + uy_in * c2_uy(is3a) + uz_in * c2_uz(is3a)))
         angdif  = dacos(cos_ang)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_difa)
         idif = flux * pdif * vol_eff
         if (idif .le. 0.D0) then
            is3a = is3a + step_cur
            cycle
         endif
         flux_c = idif * c2_atten(is3a)
         idift  = idift + flux_c * c2_pdif(is3a) * scal * portio
         if (is_cloud) then
            icloud = icloud + (flux_c * ds2) * c2_cld_fac(is3a)
         endif
         is3a = is3a + step_cur
      enddo
      return
      end

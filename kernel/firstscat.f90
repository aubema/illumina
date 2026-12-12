!-----------------------------------------------------------------------
! Routine firstscat (Fast Terrain Bypass + Inline Vector Algebra)
!-----------------------------------------------------------------------
      subroutine firstscat(rho,x_s,y_s,z_s,x_c,y_c,z_c,x_sr,y_sr,z_sr,x_obs,y_obs,z_obs,iz,lamplu,ofill,srefl,drefle, &
      reflsiz,obsH,altsol,inclix,incliy,pvalno,stype,tranam,tabs,tranaa,tranal,secdif,secdil,fdifan,fdifl,haer,hlay, &
      dx,dy,nbx,nby,cloudt,cloudbase,cloudtop,cloudfrac,omefov,scal,portio,idif,icloud,irefl_in,fl_cloud_exit)
      implicit none
      integer width,nzon
      real*8 pi                                                 
      parameter (width=512,nzon=256)
      parameter (pi=3.141592653589793D0)
      integer rho,x_s,y_s,x_c,y_c,x_sr,y_sr,stype,anglez,cloudt
      integer x_obs,y_obs,nbx,nby
      real*8 z_s,z_c,z_sr,lamplu(width,width,nzon),tranam,tranaa,tranal,secdif,secdil
      real*8 haer,hlay,dx,dy,cloudbase,cloudtop,cloudfrac,ofill(width,width),drefle(width,width),obsH(width,width)
      real*8 altsol(width,width),fdifan(181),fdifl(181),pvalno(181,nzon)
      real*8 un,rx_sr,ry_sr,rx_s,ry_s,rx_c,ry_c,distd,transm,tabs,transa
      real*8 transl,P_dif,angdif,inclix(width,width),incliy(width,width),reflsiz
      real*8 iz,rcloud,doc2,omefov,azcl1,azcl2
      real*8 rx_obs,ry_obs,z_obs,zenith,srefl,scal,portio
      real*8 idif,flux,pdif,icloud,irefl,irefl_in
      real*8 omega,hh,ff1,ff2,dist_sq,block_fac,rad2deg
      real*8 t_dir,t_diff,p_eff,min_dist2,z_max_terr
      real*8 ux_in,uy_in,uz_in,d_co,ux_co,uy_co,uz_co,cos_ang
      real*8 fl_cloud_exit(width, width)
      common /terrain_bounds/ z_max_terr

      un         = 1.D0
      rad2deg    = 180.D0 / pi
 !     min_dist2  = max(100.D0, 0.25D0 * dx * dx)
      min_dist2 = 100.D0


      icloud = 0.D0
      idif   = 0.D0

      rx_s   = dble(x_s) * dx
      ry_s   = dble(y_s) * dy
      rx_c   = dble(x_c) * dx
      ry_c   = dble(y_c) * dy
      rx_obs = dble(x_obs) * dx
      ry_obs = dble(y_obs) * dy

      doc2 = (rx_c - rx_obs)**2 + (ry_c - ry_obs)**2 + (z_c - z_obs)**2
      d_co = dsqrt(doc2)
      if (d_co .le. 0.D0) return
      ux_co = (rx_obs - rx_c) / d_co
      uy_co = (ry_obs - ry_c) / d_co
      uz_co = (z_obs  - z_c)  / d_co

      if (rho .eq. 0) then
         dist_sq = (rx_c - rx_s)**2 + (ry_c - ry_s)**2 + (z_c - z_s)**2
         if (dist_sq .lt. min_dist2) return

         if ((z_s .gt. z_max_terr) .and. (z_c .gt. z_max_terr)) then
            block_fac = 1.D0
         else
            call blocking(x_s,y_s,z_s,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) return
         endif

         distd  = dsqrt(dist_sq)
         ux_in  = (rx_c - rx_s) / distd
         uy_in  = (ry_c - ry_s) / distd
         uz_in  = (z_c  - z_s)  / distd
         zenith = dacos(max(-1.D0, min(1.D0, uz_in)))

         call transmitm(zenith,z_s,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_s,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_s,z_c,distd,hlay,transl,tranal)

         omega = 1.D0 / dist_sq
         if (stype .eq. 0) then
            p_eff = dabs(uz_in) / pi
            flux  = fl_cloud_exit(x_s,y_s) * p_eff * omega * transm * transa * transl * block_fac
         else
            anglez = idnint(rad2deg * zenith) + 1
            P_dif  = pvalno(anglez,stype)

            call cloudtrans(z_s,z_c,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
            if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
                ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
               t_diff = 0.D0
            endif
            p_eff = t_dir * P_dif + t_diff * (dabs(uz_in) / pi)
            flux  = lamplu(x_s,y_s,stype) * p_eff * omega * transm * transa * transl * block_fac
         endif

         cos_ang = max(-1.D0, min(1.D0, ux_in * ux_co + uy_in * uy_co + uz_in * uz_co))
         angdif  = dacos(cos_ang)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idif = flux * pdif * scal * portio

         if ((cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_s .lt. cloudbase)) then
            if (cloudbase - z_c .le. 1.2D0 * iz * scal) then
               azcl1 = dacos(max(-1.D0, min(1.D0, uz_co)))
               azcl2 = dacos(max(-1.D0, min(1.D0, -uz_in)))
               call cloudreflectance(zenith,cloudt,rcloud)
               icloud = (flux / omega) * rcloud * doc2 * omefov * dabs(dcos(azcl2) / dcos(azcl1)) / dist_sq / pi
            endif
         endif

      else
         irefl = irefl_in
         if (irefl .le. 0.D0) return

         rx_sr = dble(x_sr) * dx
         ry_sr = dble(y_sr) * dy

         ! Verifier que le voxel cible C est du cote visible (face avant) de la facette de sol
         if (-(rx_c - rx_sr)*dtan(inclix(x_sr,y_sr)) - (ry_c - ry_sr)*dtan(incliy(x_sr,y_sr)) + z_c - z_sr .le. 0.D0) return

         dist_sq = (rx_c - rx_sr)**2 + (ry_c - ry_sr)**2 + (z_c - z_sr)**2
         if (dist_sq .lt. min_dist2) return


         if ((z_sr .gt. z_max_terr) .and. (z_c .gt. z_max_terr)) then
            block_fac = 1.D0
         else
            call blocking(x_sr,y_sr,z_sr,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) return
         endif

         distd  = dsqrt(dist_sq)
         ux_in  = (rx_c - rx_sr) / distd
         uy_in  = (ry_c - ry_sr) / distd
         uz_in  = (z_c  - z_sr)  / distd
         zenith = dacos(max(-1.D0, min(1.D0, uz_in)))

         call transmitm(zenith,z_sr,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_sr,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_sr,z_c,distd,hlay,transl,tranal)

         call cloudtrans(z_sr,z_c,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
         if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
             ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
            t_diff = 0.D0
         endif
         omega = 1.D0 / dist_sq
         flux  = irefl * (t_dir + t_diff) * omega * transm * transa * transl * block_fac

         cos_ang = max(-1.D0, min(1.D0, ux_in * ux_co + uy_in * uy_co + uz_in * uz_co))
         angdif  = dacos(cos_ang)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idif = flux * pdif * scal * portio

         if ((cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_sr .lt. cloudbase)) then
            if (cloudbase - z_c .le. 1.2D0 * iz * scal) then
               azcl1 = dacos(max(-1.D0, min(1.D0, uz_co)))
               azcl2 = dacos(max(-1.D0, min(1.D0, -uz_in)))
               call cloudreflectance(zenith,cloudt,rcloud)
               icloud = (flux / omega) * rcloud * doc2 * omefov * dabs(dcos(azcl2) / dcos(azcl1)) / dist_sq / pi
            endif
         endif
      endif

      return
      end


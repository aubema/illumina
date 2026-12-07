!-----------------------------------------------------------------------
! Routine firstscat (Optimized + precomputed irefl_in + cloudtrans)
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
      real*8 t_dir,t_diff,p_eff
      real*8 fl_cloud_exit(width, width)
      un=1.D0
      rad2deg=180.D0/pi

      icloud=0.D0
      idif=0.D0

      rx_s=dble(x_s)*dx
      ry_s=dble(y_s)*dy
      rx_c=dble(x_c)*dx
      ry_c=dble(y_c)*dy
      rx_obs=dble(x_obs)*dx
      ry_obs=dble(y_obs)*dy

      if (rho.eq.0) then
         dist_sq=(rx_c-rx_s)*(rx_c-rx_s)+(ry_c-ry_s)*(ry_c-ry_s)+(z_c-z_s)*(z_c-z_s)
         if (dist_sq.lt.max(100.D0,0.25D0*dx*dx)) return

         call blocking(x_s,y_s,z_s,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
         block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
         if (block_fac.le.0.D0) return

         call anglezenithal(rx_s,ry_s,z_s,rx_c,ry_c,z_c,zenith)
         distd=dsqrt(dist_sq)
         call transmitm(zenith,z_s,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_s,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_s,z_c,distd,hlay,transl,tranal)

         omega=1.D0/dist_sq
         if (stype.eq.0) then
            p_eff=dabs(dcos(zenith))/pi
            flux=fl_cloud_exit(x_s,y_s)*p_eff*omega*transm*transa*transl*block_fac
         else
            anglez=idnint(rad2deg*zenith)+1
            P_dif=pvalno(anglez,stype)

            call cloudtrans(z_s,z_c,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
            if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
                ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
               t_diff = 0.D0
            endif
            p_eff=t_dir*P_dif+t_diff*(dabs(dcos(zenith))/pi)
            flux=lamplu(x_s,y_s,stype)*p_eff*omega*transm*transa*transl*block_fac
         endif



         call angle3points(rx_s,ry_s,z_s,rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,angdif)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idif=flux*pdif*scal*portio

         if ((cloudt.ne.0).and.(z_obs.lt.cloudbase).and.(z_s.lt.cloudbase)) then
            if (cloudbase-z_c.le.1.2D0*iz*scal) then
               call anglezenithal(rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,azcl1)
               call anglezenithal(rx_c,ry_c,z_c,rx_s,ry_s,z_s,azcl2)
               doc2=(rx_c-rx_obs)*(rx_c-rx_obs)+(ry_c-ry_obs)*(ry_c-ry_obs)+(z_c-z_obs)*(z_c-z_obs)
               call cloudreflectance(zenith,cloudt,rcloud)
               icloud=(flux/omega)*rcloud*doc2*omefov*dabs(dcos(azcl2)/dcos(azcl1))/dist_sq/pi
            endif
         endif

      else
         irefl=irefl_in
         if (irefl.le.0.D0) return

         rx_sr=dble(x_sr)*dx
         ry_sr=dble(y_sr)*dy

         dist_sq=(rx_c-rx_sr)*(rx_c-rx_sr)+(ry_c-ry_sr)*(ry_c-ry_sr)+(z_c-z_sr)*(z_c-z_sr)
         if (dist_sq.lt.max(100.D0,0.25D0*dx*dx)) return

         call blocking(x_sr,y_sr,z_sr,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
         block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
         if (block_fac.le.0.D0) return

         call anglezenithal(rx_sr,ry_sr,z_sr,rx_c,ry_c,z_c,zenith)
         distd=dsqrt(dist_sq)
         call transmitm(zenith,z_sr,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_sr,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_sr,z_c,distd,hlay,transl,tranal)

         call cloudtrans(z_sr,z_c,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
         if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
             ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
            t_diff = 0.D0
         endif
         omega=1.D0/dist_sq
         flux=irefl*(t_dir+t_diff)*omega*transm*transa*transl*block_fac

         call angle3points(rx_sr,ry_sr,z_sr,rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,angdif)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idif=flux*pdif*scal*portio

         if ((cloudt.ne.0).and.(z_obs.lt.cloudbase).and.(z_sr.lt.cloudbase)) then
            if (cloudbase-z_c.le.1.2D0*iz*scal) then
               call anglezenithal(rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,azcl1)
               call anglezenithal(rx_c,ry_c,z_c,rx_sr,ry_sr,z_sr,azcl2)
               doc2=(rx_c-rx_obs)*(rx_c-rx_obs)+(ry_c-ry_obs)*(ry_c-ry_obs)+(z_c-z_obs)*(z_c-z_obs)
               call cloudreflectance(zenith,cloudt,rcloud)
               icloud=(flux/omega)*rcloud*doc2*omefov*dabs(dcos(azcl2)/dcos(azcl1))/dist_sq/pi
            endif
         endif
      endif

      return
      end


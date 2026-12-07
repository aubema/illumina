!-----------------------------------------------------------------------
! Routine secondscat (Adaptive Grid + Precomputed irefl_in + cloudtrans)
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
! Routine secondscat (Adaptive Grid + Precomputed irefl_in + cloudtrans)
!-----------------------------------------------------------------------
      subroutine secondscat(rho,x_s,y_s,z_s,x_c,y_c,z_c,x_sr,y_sr,z_sr,x_obs,y_obs,z_obs,iz,lamplu,ofill,srefl,drefle, &
      reflsiz,obsH,altsol,inclix,incliy,pvalno,stype,zondifa,siz,ndif,tranam,tabs,tranaa,tranal,secdif,secdil, &
      fdifan,fdifl,haer,hlay,dx,dy,nbx,nby,cloudt,cloudbase,cloudtop,cloudfrac,omefov,scal,portio,idift,icloud,irefl_in,&
      fl_cloud_exit)
      implicit none
      integer width,nzon
      real*8 pi                                                 
      parameter (width=512,nzon=256)
      parameter (pi=3.141592653589793D0)
      integer rho,x_s,y_s,x_c,y_c,x_sr,y_sr,stype,ndif,is3a,jda,ida,anglez,cloudt
      integer x_obs,y_obs,nbx,nby
      real*8 z_s,z_c,z_sr,lamplu(width,width,nzon),zondifa(3000000,5)
      real*8 vol_a,half_siz
      real*8 haer,hlay,dx,dy,cloudbase,cloudtop,cloudfrac,ofill(width,width),drefle(width,width),obsH(width,width)
      real*8 altsol(width,width),fdifan(181),fdifl(181),pvalno(181,nzon)
      real*8 un,rx_difa,ry_difa,z_difa
      real*8 rx_sr,ry_sr,rx_s,ry_s,rx_c,ry_c,dss,ds1,ds2,ds3
      real*8 angdif,inclix(width,width),incliy(width,width),reflsiz
      real*8 iz,rcloud,doc2,omefov,azcl1,azcl2
      real*8 rx_obs,ry_obs,z_obs,zenith
      real*8 idift,idif,flux,pdif
      real*8 icloud,irefl,irefl_in,fl_cloud_exit(width,width)

      real*8 omega,hh,ff1,ff2,distd,transm,tabs,transa
      real*8 transl,P_dif,srefl,scal,portio,siz 
      real*8 tranam,tranaa,tranal,secdif,secdil
      real*8 rad2deg,block_fac,t_dir,t_diff,p_eff
      logical is_cloud

      un=1.D0
      rad2deg=180.D0/pi

      rx_s=dble(x_s)*dx
      ry_s=dble(y_s)*dy
      rx_c=dble(x_c)*dx
      ry_c=dble(y_c)*dy
      rx_obs=dble(x_obs)*dx
      ry_obs=dble(y_obs)*dy     

      icloud=0.D0
      idif=0.D0
      idift=0.D0
      irefl=0.D0

      if (rho .eq. 1) then
         irefl=irefl_in
         if (irefl .le. 0.D0) return
         rx_sr=dble(x_sr)*dx
         ry_sr=dble(y_sr)*dy
      endif

      if (rho .eq. 0) then
         is_cloud = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_s .lt. cloudbase) .and. &
                    (cloudbase - z_c .le. 1.2D0 * iz * scal)
      else
         is_cloud = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_sr .lt. cloudbase) .and. &
                    (cloudbase - z_c .le. 1.2D0 * iz * scal)
      endif
      if (is_cloud) then
         call anglezenithal(rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,azcl1)
         doc2=(rx_c-rx_obs)*(rx_c-rx_obs)+(ry_c-ry_obs)*(ry_c-ry_obs)+(z_c-z_obs)*(z_c-z_obs)
      endif


      do is3a=1,ndif
         rx_difa=zondifa(is3a,1)
         ry_difa=zondifa(is3a,2)
         z_difa=zondifa(is3a,3)
         vol_a=zondifa(is3a,4)
         dss=zondifa(is3a,5)
         half_siz=dsqrt(dss)

         if (z_difa .gt. 35000.D0) cycle
         if ((z_obs .lt. cloudbase) .and. (z_difa .gt. cloudbase)) cycle
         if ((z_obs .gt. cloudtop) .and. (z_difa .ge. cloudbase) .and. (z_difa .le. cloudtop)) cycle
         if ((z_obs .gt. cloudtop) .and. (cloudfrac .ge. 100.D0) .and. (z_difa .lt. cloudbase)) cycle


         ida=idnint(rx_difa/dx)
         jda=idnint(ry_difa/dy)
         if (ida.gt.width) ida=width
         if (ida.lt.1) ida=1
         if (jda.gt.width) jda=width
         if (jda.lt.1) jda=1
         if (z_difa - half_siz .le. altsol(ida,jda)) cycle

         ds2=(rx_c-rx_difa)*(rx_c-rx_difa)+(ry_c-ry_difa)*(ry_c-ry_difa)+(z_c-z_difa)*(z_c-z_difa)
         if ((ds2.lt.dss) .or. (ds2.lt.max(100.D0,0.25D0*dx*dx))) cycle

         ds3=(rx_s-rx_difa)*(rx_s-rx_difa)+(ry_s-ry_difa)*(ry_s-ry_difa)+(z_s-z_difa)*(z_s-z_difa)

         if (rho.eq.0) then
            if ((ds3.lt.dss) .or. (ds3.lt.max(100.D0,0.25D0*dx*dx))) cycle

            call blocking(x_s,y_s,z_s,ida,jda,z_difa,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
            if (block_fac.le.0.D0) cycle

            call anglezenithal(rx_s,ry_s,z_s,rx_difa,ry_difa,z_difa,zenith)
            distd=dsqrt(ds3)
            call transmitm(zenith,z_s,z_difa,distd,transm,tranam,tabs)
            call transmita(zenith,z_s,z_difa,distd,haer,transa,tranaa)
            call transmita(zenith,z_s,z_difa,distd,hlay,transl,tranal)

            omega=1.D0/ds3
            if (stype.eq.0) then
               p_eff=dabs(dcos(zenith))/pi
               flux=fl_cloud_exit(x_s,y_s)*p_eff*omega*transm*transa*transl*block_fac
            else
               anglez=idnint(rad2deg*zenith)+1
               P_dif=pvalno(anglez,stype)

               call cloudtrans(z_s,z_difa,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
               if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
                   ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
                  t_diff = 0.D0
               endif
               p_eff=t_dir*P_dif+t_diff*(dabs(dcos(zenith))/pi)
               flux=lamplu(x_s,y_s,stype)*p_eff*omega*transm*transa*transl*block_fac
            endif



            call angle3points(rx_s,ry_s,z_s,rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,angdif)
            call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_difa)
            idif=flux*pdif*vol_a

         else
            ds1=(rx_sr-rx_difa)*(rx_sr-rx_difa)+(ry_sr-ry_difa)*(ry_sr-ry_difa)+(z_sr-z_difa)*(z_sr-z_difa)
            if ((ds1.lt.dss) .or. (ds1.lt.max(100.D0,0.25D0*dx*dx)) .or. (ds3.lt.dss)) cycle

            call blocking(x_sr,y_sr,z_sr,ida,jda,z_difa,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
            if (block_fac.le.0.D0) cycle

            call anglezenithal(rx_sr,ry_sr,z_sr,rx_difa,ry_difa,z_difa,zenith)
            distd=dsqrt(ds1)
            call transmitm(zenith,z_sr,z_difa,distd,transm,tranam,tabs)
            call transmita(zenith,z_sr,z_difa,distd,haer,transa,tranaa)
            call transmita(zenith,z_sr,z_difa,distd,hlay,transl,tranal)

            call cloudtrans(z_sr,z_difa,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
            if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
                ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
               t_diff = 0.D0
            endif
            omega=1.D0/ds1
            flux=irefl*(t_dir+t_diff)*omega*transm*transa*transl*block_fac


            call angle3points(rx_sr,ry_sr,z_sr,rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,angdif)
            call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_difa)
            idif=flux*pdif*vol_a
         endif

         if (idif.le.0.D0) cycle

         call blocking(ida,jda,z_difa,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
         block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
         if (block_fac.le.0.D0) cycle

         call anglezenithal(rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,zenith)
         distd=dsqrt(ds2)
         call transmitm(zenith,z_difa,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_difa,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_difa,z_c,distd,hlay,transl,tranal)

         call cloudtrans(z_difa,z_c,zenith,cloudt,cloudbase,cloudtop,cloudfrac,t_dir,t_diff)
         omega=1.D0/ds2
         flux=idif*(t_dir+t_diff)*omega*transm*transa*transl*block_fac

         call angle3points(rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,angdif)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idift=idift+flux*pdif*scal*portio

         if (is_cloud) then
            call anglezenithal(rx_c,ry_c,z_c,rx_difa,ry_difa,z_difa,azcl2)
            call cloudreflectance(zenith,cloudt,rcloud)
            icloud=icloud+(flux/omega)*rcloud*doc2*omefov*dabs(dcos(azcl2)/dcos(azcl1))/ds2/pi
         endif
      enddo

      return
      end


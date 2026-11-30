!-----------------------------------------------------------------------
!
!=======================================================================
! Routine secondscat
! Calculation of the second scattering 
! part of Illumina v3 (Optimized: Adaptive Grid + Precomputed irefl_in)
!-----------------------------------------------------------------------
!   
!    Copyright (C) 2024  Martin Aube
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see <http://gnu.org>.
!
!    Contact: aubema@gmail.com
!
      subroutine secondscat(rho,x_s,y_s,z_s,x_c,y_c,z_c,x_sr,y_sr,z_sr,x_obs,y_obs,z_obs,iz,lamplu,ofill,srefl,drefle, &
      reflsiz,obsH,altsol,inclix,incliy,pvalno,stype,zondifa,siz,volu,ndif,tranam,tabs,tranaa,tranal,secdif,secdil, &
      fdifan,fdifl,haer,hlay,dx,dy,nbx,nby,cloudt,cloudbase,omefov,scal,portio,idift,icloud,irefl_in)
      implicit none
      integer width,nzon
      real*8 pi                                                 
      parameter (width=512,nzon=256)
      parameter (pi=3.141592653589793D0)
      integer rho,x_s,y_s,x_c,y_c,x_sr,y_sr,stype,ndif,is3a,jda,ida,anglez,cloudt
      integer x_obs,y_obs,nbx,nby
      real*8 z_s,z_c,z_sr,lamplu(width,width,nzon),zondifa(3000000,5)
      real*8 vol_a,half_siz
      real*8 haer,hlay,dx,dy,cloudbase,ofill(width,width),drefle(width,width),obsH(width,width)
      real*8 altsol(width,width),fdifan(181),fdifl(181),pvalno(181,nzon)
      real*8 un,rx_difa,ry_difa,z_difa
      real*8 rx_sr,ry_sr,rx_s,ry_s,rx_c,ry_c,dss,ds1,ds2,ds3
      real*8 angdif,inclix(width,width),incliy(width,width),reflsiz
      real*8 iz,rcloud,doc2,omefov,azcl1,azcl2
      real*8 rx_obs,ry_obs,z_obs,zenith
      real*8 idift,idif,flux,pdif
      real*8 icloud,irefl,irefl_in
      real*8 omega,omemax,hh,ff1,ff2,distd,transm,tabs,transa
      real*8 transl,P_dif,srefl,scal,portio,volu,siz 
      real*8 tranam,tranaa,tranal,secdif,secdil
      real*8 rad2deg,block_fac
      logical is_cloud

      un=1.D0
      omemax=0.01D0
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

      is_cloud = (cloudt .ne. 0) .and. (cloudbase - z_c .le. 1.2D0 * iz * scal)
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

         if ((z_difa .gt. 35000.D0) .or. (z_difa .gt. cloudbase)) cycle
         ida=idnint(rx_difa/dx)
         jda=idnint(ry_difa/dy)
         if (ida.gt.width) ida=width
         if (ida.lt.1) ida=1
         if (jda.gt.width) jda=width
         if (jda.lt.1) jda=1
         if (z_difa - half_siz .le. altsol(ida,jda)) cycle

         ds2=(rx_c-rx_difa)*(rx_c-rx_difa)+(ry_c-ry_difa)*(ry_c-ry_difa)+(z_c-z_difa)*(z_c-z_difa)
         if ((ds2.lt.dss) .or. (ds2.lt.100.D0)) cycle

         ds3=(rx_s-rx_difa)*(rx_s-rx_difa)+(ry_s-ry_difa)*(ry_s-ry_difa)+(z_s-z_difa)*(z_s-z_difa)

         if (rho.eq.0) then ! from source
            if ((ds3.lt.dss) .or. (ds3.lt.100.D0)) cycle

            call blocking(x_s,y_s,z_s,ida,jda,z_difa,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
            if (block_fac.le.0.D0) cycle

            call anglezenithal(rx_s,ry_s,z_s,rx_difa,ry_difa,z_difa,zenith)
            distd=dsqrt(ds3)
            call transmitm(zenith,z_s,z_difa,distd,transm,tranam,tabs)
            call transmita(zenith,z_s,z_difa,distd,haer,transa,tranaa)
            call transmita(zenith,z_s,z_difa,distd,hlay,transl,tranal)

            omega=1.D0/ds3
            anglez=idnint(rad2deg*zenith)+1
            P_dif=pvalno(anglez,stype)
            flux=lamplu(x_s,y_s,stype)*P_dif*omega*transm*transa*transl*block_fac

            call angle3points(rx_s,ry_s,z_s,rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,angdif)
            call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_difa)
            idif=flux*pdif*vol_a

         else ! from ground
            ds1=(rx_sr-rx_difa)*(rx_sr-rx_difa)+(ry_sr-ry_difa)*(ry_sr-ry_difa)+(z_sr-z_difa)*(z_sr-z_difa)
            if ((ds1.lt.dss) .or. (ds1.lt.100.D0) .or. (ds3.lt.dss)) cycle

            call blocking(x_sr,y_sr,z_sr,ida,jda,z_difa,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
            block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
            if (block_fac.le.0.D0) cycle

            call anglezenithal(rx_sr,ry_sr,z_sr,rx_difa,ry_difa,z_difa,zenith)
            distd=dsqrt(ds1)
            call transmitm(zenith,z_sr,z_difa,distd,transm,tranam,tabs)
            call transmita(zenith,z_sr,z_difa,distd,haer,transa,tranaa)
            call transmita(zenith,z_sr,z_difa,distd,hlay,transl,tranal)

            omega=1.D0/ds1
            flux=irefl*omega*transm*transa*transl*block_fac

            call angle3points(rx_sr,ry_sr,z_sr,rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,angdif)
            call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_difa)
            idif=flux*pdif*vol_a
         endif

         if (idif.le.0.D0) cycle

         ! Propagation from scattering voxel to line-of-sight voxel
         call blocking(ida,jda,z_difa,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
         block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
         if (block_fac.le.0.D0) cycle

         call anglezenithal(rx_difa,ry_difa,z_difa,rx_c,ry_c,z_c,zenith)
         distd=dsqrt(ds2)
         call transmitm(zenith,z_difa,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_difa,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_difa,z_c,distd,hlay,transl,tranal)

         omega=1.D0/ds2
         flux=idif*omega*transm*transa*transl*block_fac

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


!-----------------------------------------------------------------------
!
!=======================================================================
! Routine firstscat
! Calculation of the first scattering 
! part of Illumina v3 (Optimized with precomputed irefl_in)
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
      subroutine firstscat(rho,x_s,y_s,z_s,x_c,y_c,z_c,x_sr,y_sr,z_sr,x_obs,y_obs,z_obs,iz,lamplu,ofill,srefl,drefle, &
      reflsiz,obsH,altsol,inclix,incliy,pvalno,stype,tranam,tabs,tranaa,tranal,secdif,secdil,fdifan,fdifl,haer,hlay, &
      dx,dy,nbx,nby,cloudt,cloudbase,omefov,scal,portio,idif,icloud,irefl_in)
      implicit none
      integer width,nzon
      real*8 pi                                                 
      parameter (width=512,nzon=256)
      parameter (pi=3.141592653589793D0)
      integer rho,x_s,y_s,x_c,y_c,x_sr,y_sr,stype,anglez,cloudt
      integer x_obs,y_obs,nbx,nby
      real*8 z_s,z_c,z_sr,lamplu(width,width,nzon),tranam,tranaa,tranal,secdif,secdil
      real*8 haer,hlay,dx,dy,cloudbase,ofill(width,width),drefle(width,width),obsH(width,width)
      real*8 altsol(width,width),fdifan(181),fdifl(181),pvalno(181,nzon)
      real*8 un,rx_sr,ry_sr,rx_s,ry_s,rx_c,ry_c,distd,transm,tabs,transa
      real*8 transl,P_dif,angdif,inclix(width,width),incliy(width,width),reflsiz
      real*8 iz,rcloud,doc2,omefov,azcl1,azcl2
      real*8 rx_obs,ry_obs,z_obs,zenith,srefl,scal,portio
      real*8 idif,flux,pdif,icloud,irefl,irefl_in
      real*8 omega,omemax,hh,ff1,ff2,dist_sq,block_fac,rad2deg

      un=1.D0
      omemax=0.01D0
      rad2deg=180.D0/pi

      icloud=0.D0
      idif=0.D0

      rx_s=dble(x_s)*dx
      ry_s=dble(y_s)*dy
      rx_c=dble(x_c)*dx
      ry_c=dble(y_c)*dy
      rx_obs=dble(x_obs)*dx
      ry_obs=dble(y_obs)*dy

      if (rho.eq.0) then ! from source
         dist_sq=(rx_c-rx_s)*(rx_c-rx_s)+(ry_c-ry_s)*(ry_c-ry_s)+(z_c-z_s)*(z_c-z_s)
         if (dist_sq.lt.100.D0) return

         call blocking(x_s,y_s,z_s,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
         block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
         if (block_fac.le.0.D0) return

         call anglezenithal(rx_s,ry_s,z_s,rx_c,ry_c,z_c,zenith)
         distd=dsqrt(dist_sq)
         call transmitm(zenith,z_s,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_s,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_s,z_c,distd,hlay,transl,tranal)

         omega=1.D0/dist_sq
         anglez=idnint(rad2deg*zenith)+1
         P_dif=pvalno(anglez,stype)
         flux=lamplu(x_s,y_s,stype)*P_dif*omega*transm*transa*transl*block_fac

         call angle3points(rx_s,ry_s,z_s,rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,angdif)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idif=flux*pdif*scal*portio

         if (cloudt.ne.0) then
            if (cloudbase-z_c.le.1.2D0*iz*scal) then
               call anglezenithal(rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,azcl1)
               call anglezenithal(rx_c,ry_c,z_c,rx_s,ry_s,z_s,azcl2)
               doc2=(rx_c-rx_obs)*(rx_c-rx_obs)+(ry_c-ry_obs)*(ry_c-ry_obs)+(z_c-z_obs)*(z_c-z_obs)
               call cloudreflectance(zenith,cloudt,rcloud)
               icloud=(flux/omega)*rcloud*doc2*omefov*dabs(dcos(azcl2)/dcos(azcl1))/dist_sq/pi
            endif
         endif

      else ! from ground (utilisant irefl_in precalcule)
         irefl=irefl_in
         if (irefl.le.0.D0) return

         rx_sr=dble(x_sr)*dx
         ry_sr=dble(y_sr)*dy

         dist_sq=(rx_c-rx_sr)*(rx_c-rx_sr)+(ry_c-ry_sr)*(ry_c-ry_sr)+(z_c-z_sr)*(z_c-z_sr)
         if (dist_sq.lt.100.D0) return

         call blocking(x_sr,y_sr,z_sr,x_c,y_c,z_c,dx,dy,nbx,nby,altsol,drefle,ofill,obsH,hh,ff1,ff2)
         block_fac=(1.D0-ff1)*(1.D0-ff2)*hh
         if (block_fac.le.0.D0) return

         call anglezenithal(rx_sr,ry_sr,z_sr,rx_c,ry_c,z_c,zenith)
         distd=dsqrt(dist_sq)
         call transmitm(zenith,z_sr,z_c,distd,transm,tranam,tabs)
         call transmita(zenith,z_sr,z_c,distd,haer,transa,tranaa)
         call transmita(zenith,z_sr,z_c,distd,hlay,transl,tranal)

         omega=1.D0/dist_sq
         flux=irefl*omega*transm*transa*transl*block_fac

         call angle3points(rx_sr,ry_sr,z_sr,rx_c,ry_c,z_c,rx_obs,ry_obs,z_obs,angdif)
         call diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,fdifan,fdifl,haer,hlay,pdif,z_c)
         idif=flux*pdif*scal*portio

         if (cloudt.ne.0) then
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


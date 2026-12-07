!-----------------------------------------------------------------------
! Routine thirdscat (Adaptive Grid + Precomputed irefl_in + cloudtrans)
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
! Routine thirdscat (Adaptive Grid + Precomputed irefl_in + cloudtrans)
!-----------------------------------------------------------------------
      subroutine thirdscat(rho,x_s,y_s,z_s,x_c,y_c,z_c,x_sr,y_sr,z_sr,x_obs,y_obs,z_obs,iz,lamplu,ofill,srefl,drefle, &
      reflsiz,obsH,altsol,inclix,incliy,pvalno,stype,zondif,siz,ndif,tranam,tabs,tranaa,tranal,secdif,secdil, &
      fdifan,fdifl,haer,hlay,dx,dy,nbx,nby,cloudt,cloudbase,cloudtop,cloudfrac,omefov,scal,portio,idift,icloud,irefl_in, &
      fl_cloud_exit)
      implicit none
      integer width,nzon,max_vox
      real*8 pi                                                 
      parameter (width=512,nzon=256,max_vox=50000)
      parameter (pi=3.141592653589793D0)
      integer rho,x_s,y_s,x_c,y_c,x_sr,y_sr,ndif,is3a,is3b,jda,jdb,ida,idb,stype,anglez,cloudt
      integer x_obs,y_obs,nbx,nby,nvalid,iv
      real*8 z_s,z_c,z_sr,lamplu(width,width,nzon),zondif(3000000,5),siz,tranam,tranaa,tranal,secdif,secdil
      real*8 haer,hlay,dx,dy,cloudbase,cloudtop,cloudfrac,icloud,ofill(width,width),drefle(width,width),obsH(width,width)
      real*8 altsol(width,width),fdifan(181),fdifl(181),pvalno(181,nzon)
      real*8 un,pdif,omega,hh,ff1,ff2,zenith,flux,rx_difa,ry_difa,rx_difb,ry_difb,z_difa,z_difb
      real*8 idif,idift,rx_sr,ry_sr,rx_s,ry_s,rx_c,ry_c,distd,transm,tabs,transa
      real*8 transl,P_dif,angdif,inclix(width,width),incliy(width,width),reflsiz
      real*8 irefl,irefl_in,fl_cloud_exit(width,width),iz,rcloud,doc2,omefov,azcl1,azcl2
      real*8 rx_obs,ry_obs,z_obs,srefl,scal,portio
      real*8 rad2deg,t_dir,t_diff,p_eff
      real*8 ds1_sq,ds2_sq,ds3_sq,ds4_sq
      real*8 block_fac,flux_b
      logical is_cloud
      real*8 vx(max_vox), vy(max_vox), vz(max_vox), vvol(max_vox), vdss_sq(max_vox), flux_a(max_vox)
      integer vi(max_vox), vj(max_vox)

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
         irefl = irefl_in
         if (irefl .le. 0.D0) return
         rx_sr = dble(x_sr) * dx
         ry_sr = dble(y_sr) * dy
      endif

      nvalid = 0
      do iv = 1, ndif
         rx_difa = zondif(iv, 1)
         ry_difa = zondif(iv, 2)
         z_difa  = zondif(iv, 3)
         if (z_difa .gt. 35000.D0) cycle
         if ((z_obs .lt. cloudbase) .and. (z_difa .gt. cloudbase)) cycle
         if ((z_obs .gt. cloudtop) .and. (z_difa .ge. cloudbase) .and. (z_difa .le. cloudtop)) cycle
         if ((z_obs .gt. cloudtop) .and. (cloudfrac .ge. 100.D0) .and. (z_difa .lt. cloudbase)) cycle


         ida = idnint(rx_difa / dx)
         jda = idnint(ry_difa / dy)
         if (ida .gt. width) ida = width
         if (ida .lt. 1) ida = 1
         if (jda .gt. width) jda = width
         if (jda .lt. 1) jda = 1
         if (z_difa - dsqrt(zondif(iv, 5)) .le. altsol(ida, jda)) cycle

         nvalid = nvalid + 1
         if (nvalid .gt. max_vox) then
            print*, 'ERROR: max_vox exceeded in thirdscat:', nvalid
            stop
         endif
         vx(nvalid)      = rx_difa
         vy(nvalid)      = ry_difa
         vz(nvalid)      = z_difa
         vi(nvalid)      = ida
         vj(nvalid)      = jda
         vvol(nvalid)    = zondif(iv, 4)
         vdss_sq(nvalid) = zondif(iv, 5)
      enddo

      if (nvalid .lt. 2) return

      do is3a = 1, nvalid
         flux_a(is3a) = 0.D0
         rx_difa = vx(is3a)
         ry_difa = vy(is3a)
         z_difa  = vz(is3a)
         ida     = vi(is3a)
         jda     = vj(is3a)

         ds3_sq = (rx_s - rx_difa)*(rx_s - rx_difa) + (ry_s - ry_difa)*(ry_s - ry_difa) + (z_s - z_difa)*(z_s - z_difa)

         if (rho .eq. 0) then
            if ((ds3_sq .lt. vdss_sq(is3a)) .or. (ds3_sq .lt. max(100.D0,0.25D0*dx*dx))) cycle
            call blocking(x_s, y_s, z_s, ida, jda, z_difa, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            call anglezenithal(rx_s, ry_s, z_s, rx_difa, ry_difa, z_difa, zenith)
            distd = dsqrt(ds3_sq)
            call transmitm(zenith, z_s, z_difa, distd, transm, tranam, tabs)
            call transmita(zenith, z_s, z_difa, distd, haer, transa, tranaa)
            call transmita(zenith, z_s, z_difa, distd, hlay, transl, tranal)

            omega = 1.D0 / ds3_sq
            if (stype .eq. 0) then
               p_eff = dabs(dcos(zenith)) / pi
               flux_a(is3a) = fl_cloud_exit(x_s, y_s) * p_eff * omega * transm * transa * transl * block_fac
            else
               anglez = idnint(rad2deg * zenith) + 1
               P_dif = pvalno(anglez, stype)
               call cloudtrans(z_s, z_difa, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
               if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
                   ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
                  t_diff = 0.D0
               endif
               p_eff = t_dir * P_dif + t_diff * (dabs(dcos(zenith)) / pi)
               flux_a(is3a) = lamplu(x_s, y_s, stype) * p_eff * omega * transm * transa * transl * block_fac
            endif



         else
            ds1_sq = (rx_sr - rx_difa)*(rx_sr - rx_difa) + (ry_sr - ry_difa)*(ry_sr - ry_difa) + (z_sr - z_difa)*(z_sr - z_difa)
            if ((ds1_sq.lt.vdss_sq(is3a)).or.(ds1_sq.lt.max(100.D0,0.25D0*dx*dx)).or.(ds3_sq.lt.vdss_sq(is3a))) cycle

            call blocking(x_sr, y_sr, z_sr, ida, jda, z_difa, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            call anglezenithal(rx_sr, ry_sr, z_sr, rx_difa, ry_difa, z_difa, zenith)
            distd = dsqrt(ds1_sq)
            call transmitm(zenith, z_sr, z_difa, distd, transm, tranam, tabs)
            call transmita(zenith, z_sr, z_difa, distd, haer, transa, tranaa)
            call transmita(zenith, z_sr, z_difa, distd, hlay, transl, tranal)

            call cloudtrans(z_sr, z_difa, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
            if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
                ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
               t_diff = 0.D0
            endif
            omega = 1.D0 / ds1_sq
            flux_a(is3a) = irefl * (t_dir + t_diff) * omega * transm * transa * transl * block_fac

         endif
      enddo
      if (rho .eq. 0) then
         is_cloud = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_s .lt. cloudbase) .and. &
                    (cloudbase - z_c .le. 1.2D0 * iz * scal)
      else
         is_cloud = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. (z_sr .lt. cloudbase) .and. &
                    (cloudbase - z_c .le. 1.2D0 * iz * scal)
      endif
      if (is_cloud) then
         call anglezenithal(rx_c, ry_c, z_c, rx_obs, ry_obs, z_obs, azcl1)
         doc2 = (rx_c - rx_obs)*(rx_c - rx_obs) + (ry_c - ry_obs)*(ry_c - ry_obs) + (z_c - z_obs)*(z_c - z_obs)
      endif

      do is3a = 1, nvalid
         if (flux_a(is3a) .le. 0.D0) cycle

         rx_difa = vx(is3a)
         ry_difa = vy(is3a)
         z_difa  = vz(is3a)
         ida     = vi(is3a)
         jda     = vj(is3a)

         do is3b = 1, nvalid
            if (is3a .eq. is3b) cycle

            rx_difb = vx(is3b)
            ry_difb = vy(is3b)
            z_difb  = vz(is3b)

            ds2_sq = (rx_difb - rx_difa)*(rx_difb - rx_difa) + (ry_difb - ry_difa)*(ry_difb - ry_difa) + (z_difb - z_difa)*(z_difb - z_difa)
            if ((ds2_sq .lt. max(vdss_sq(is3a), vdss_sq(is3b))) .or. (ds2_sq .lt. 100.D0) .or. (ds2_sq .gt. 4.9D7)) cycle

            ds4_sq = (rx_c - rx_difb)*(rx_c - rx_difb) + (ry_c - ry_difb)*(ry_c - ry_difb) + (z_c - z_difb)*(z_c - z_difb)
            if ((ds4_sq .lt. vdss_sq(is3b)) .or. (ds4_sq .lt. max(100.D0,0.25D0*dx*dx))) cycle

            idb = vi(is3b)
            jdb = vj(is3b)

            call blocking(ida, jda, z_difa, idb, jdb, z_difb, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            if (rho .eq. 0) then
               call angle3points(rx_s, ry_s, z_s, rx_difa, ry_difa, z_difa, rx_difb, ry_difb, z_difb, angdif)
            else
               call angle3points(rx_sr, ry_sr, z_sr, rx_difa, ry_difa, z_difa, rx_difb, ry_difb, z_difb, angdif)
            endif
            call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif, z_difa)
            idif = flux_a(is3a) * pdif * vvol(is3a)
            if (idif .le. 0.D0) cycle

            call anglezenithal(rx_difa, ry_difa, z_difa, rx_difb, ry_difb, z_difb, zenith)
            distd = dsqrt(ds2_sq)
            call transmitm(zenith, z_difa, z_difb, distd, transm, tranam, tabs)
            call transmita(zenith, z_difa, z_difb, distd, haer, transa, tranaa)
            call transmita(zenith, z_difa, z_difb, distd, hlay, transl, tranal)

            call cloudtrans(z_difa, z_difb, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
            omega = 1.D0 / ds2_sq
            flux_b = idif * (t_dir + t_diff) * omega * transm * transa * transl * block_fac
            call angle3points(rx_difa, ry_difa, z_difa, rx_difb, ry_difb, z_difb, rx_c, ry_c, z_c, angdif)
            call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif, z_difb)
            idif = flux_b * pdif * vvol(is3b)
            if (idif .le. 0.D0) cycle

            call blocking(idb, jdb, z_difb, x_c, y_c, z_c, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
            block_fac = (1.D0 - ff1) * (1.D0 - ff2) * hh
            if (block_fac .le. 0.D0) cycle

            call anglezenithal(rx_difb, ry_difb, z_difb, rx_c, ry_c, z_c, zenith)
            distd = dsqrt(ds4_sq)
            call transmitm(zenith, z_difb, z_c, distd, transm, tranam, tabs)
            call transmita(zenith, z_difb, z_c, distd, haer, transa, tranaa)
            call transmita(zenith, z_difb, z_c, distd, hlay, transl, tranal)

            call cloudtrans(z_difb, z_c, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
            omega = 1.D0 / ds4_sq
            flux = idif * (t_dir + t_diff) * omega * transm * transa * transl * block_fac
            call angle3points(rx_difb, ry_difb, z_difb, rx_c, ry_c, z_c, rx_obs, ry_obs, z_obs, angdif)
            call diffusion(angdif, tranam, tranaa, tranal, un, secdif, secdil, fdifan, fdifl, haer, hlay, pdif, z_c)
            idift = idift + flux * pdif * scal * portio

            if (is_cloud) then
               call anglezenithal(rx_c, ry_c, z_c, rx_difb, ry_difb, z_difb, azcl2)
               call cloudreflectance(zenith, cloudt, rcloud)
               icloud = icloud + (flux / omega) * rcloud * doc2 * omefov * dabs(dcos(azcl2) / dcos(azcl1)) / ds4_sq / pi
            endif
         enddo
      enddo

      return
      end


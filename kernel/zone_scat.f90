!=======================================================================
!  Routine zone_scat_dual (Mutualized Near-Focus Adaptive Octree)
!  Builds both fine (zondif2, siz_min2) and coarse (zondif3, siz_min3)
!  adaptive voxel grids in a single ellipsoidal traversal, concentrating
!  deep refinement near the foci (S, C) and below 10 km altitude.
!=======================================================================
      subroutine zone_scat_dual(xi,yi,zi,xf,yf,zf,effet, &
                 zondif2,ncell2,siz2,siz_min2, &
                 zondif3,ncell3,siz3,siz_min3, siz_0)
       implicit none
       integer i,j,k
       integer ncell2,ncell3,neffet,imin,imax,jmin,jmax,kmin,kmax,max_lvl
       real*8 x0,y0,z0,xi,yi,zi,xf,yf,zf
       real*8 effet,dmax,dist_sc,siz2,siz3,siz_0,siz_min2,siz_min3,half_diag,d1,d2
       real*8 xmin,xmax,ymin,ymax,zmin,zmax
       real*8 zondif2(3000000,5), zondif3(3000000,5)

       dist_sc = dsqrt((xf-xi)*(xf-xi) + (yf-yi)*(yf-yi) + (zf-zi)*(zf-zi))
       siz2 = siz_0 * (((4.D0*effet**3)/3.D0 + dist_sc*effet**2) / ((4.D0*effet**3)/3.D0))**(1.D0/3.D0)
       siz3 = siz2
       dmax = dist_sc + effet

       max_lvl = 5

       xmin = min(xi, xf)
       xmax = max(xi, xf)
       ymin = min(yi, yf)
       ymax = max(yi, yf)
       zmin = min(zi, zf)
       zmax = max(zi, zf)

       neffet = idnint(1.2D0 * effet / siz2)

       imin = idnint(xmin / siz2) - neffet
       imax = idnint(xmax / siz2) + neffet
       jmin = idnint(ymin / siz2) - neffet
       jmax = idnint(ymax / siz2) + neffet
       kmin = max(-2, idnint(zmin / siz2) - neffet)
       kmax = idnint(min(36000.D0, zmax + 1.2D0 * effet) / siz2) + 1

       ncell2 = 0
       ncell3 = 0
       half_diag = 0.8660254D0 * siz2

       do i = imin, imax
         x0 = dble(i) * siz2
         do j = jmin, jmax
           y0 = dble(j) * siz2
           do k = kmin, kmax
             z0 = dble(k) * siz2
             if (z0 + half_diag .lt. 0.D0) cycle
             d1 = dsqrt((x0-xi)*(x0-xi) + (y0-yi)*(y0-yi) + (z0-zi)*(z0-zi))
             d2 = dsqrt((x0-xf)*(x0-xf) + (y0-yf)*(y0-yf) + (z0-zf)*(z0-zf))
             if (d1 + d2 .le. dmax + half_diag) then
               call subdivide_cell_dual(x0, y0, z0, siz2, 0, max_lvl, &
                    siz_min2, siz_min3, .false., &
                    xi, yi, zi, xf, yf, zf, effet, dmax, &
                    zondif2, ncell2, zondif3, ncell3)
             endif
           enddo
         enddo
       enddo

       return
      end subroutine zone_scat_dual
!-----------------------------------------------------------------------
! Sous-routine recursive mutualisee (raffinement pres des foyers + z <= 10 km)
!-----------------------------------------------------------------------
      recursive subroutine subdivide_cell_dual(xc, yc, zc, h, lvl, max_lvl, &
                           siz_min2, siz_min3, done3, &
                           xi, yi, zi, xf, yf, zf, effet, dmax, &
                           zondif2, ncell2, zondif3, ncell3)
       implicit none
       real*8 xc, yc, zc, h, siz_min2, siz_min3, xi, yi, zi, xf, yf, zf, effet, dmax
       integer lvl, max_lvl, ncell2, ncell3
       logical done3, done3_next
       real*8 zondif2(3000000,5), zondif3(3000000,5)
       real*8 d1, d2, d_near, loc_min2, loc_min3
       real*8 vx1, vy1, vz1, vx2, vy2, vz2, cos_fwd, cos_thresh
       real*8 h_half, q, sx, sy, sz, half_diag, vol_h, dss_h
       integer ix, iy, iz
       logical want_split, can_split2, can_split3

       half_diag = 0.8660254D0 * h
       if (zc + half_diag .lt. 0.D0) return

       d1 = dsqrt((xc-xi)*(xc-xi) + (yc-yi)*(yc-yi) + (zc-zi)*(zc-zi))
       d2 = dsqrt((xc-xf)*(xc-xf) + (yc-yf)*(yc-yf) + (zc-zf)*(zc-zf))

       if (d1 + d2 .gt. dmax + half_diag) return

       ! Taille minimale locale : fine pres des foyers (<= 3.0*effet), progressive au-dela et > 15 km
       d_near   = min(d1, d2)
       loc_min2 = siz_min2
       loc_min3 = siz_min3
       if (d_near .gt. 3.0D0 * effet) then
          loc_min2 = max(loc_min2, min(1800.D0, 0.08D0 * d_near))
          loc_min3 = max(loc_min3, min(3500.D0, 0.20D0 * d_near))
       endif
       if (zc .gt. 15000.D0) then
          loc_min2 = max(loc_min2, 1500.D0)
          loc_min3 = max(loc_min3, 3000.D0)
       endif


       want_split = .false.
       if (lvl .lt. max_lvl) then
          if ((d1 .lt. 0.9D0 * h) .or. (d2 .lt. 0.9D0 * h)) then
             want_split = .true.
          elseif ((d1 .gt. 0.D0) .and. (d2 .gt. 0.D0)) then
             vx1 = xc - xi
             vy1 = yc - yi
             vz1 = zc - zi
             vx2 = xf - xc
             vy2 = yf - yc
             vz2 = zf - zc
             cos_fwd = (vx1*vx2 + vy1*vy2 + vz1*vz2) / (d1 * d2)

             select case (lvl)
                case (0)
                   cos_thresh = 0.82D0
                case (1)
                   cos_thresh = 0.94D0
                case (2)
                   cos_thresh = 0.98D0
                case default
                   cos_thresh = 0.994D0
             end select

             if (cos_fwd .ge. cos_thresh) want_split = .true.
          endif
       endif

       can_split3 = want_split .and. (h * 0.5D0 .ge. loc_min3)
       can_split2 = want_split .and. (h * 0.5D0 .ge. loc_min2)

       vol_h = h * h * h
       dss_h = (0.5D0 * h) * (0.5D0 * h)

       done3_next = done3
       if ((.not. done3) .and. (.not. can_split3)) then
          if (d1 + d2 .le. dmax) then
             ncell3 = ncell3 + 1
             if (ncell3 .gt. 3000000) then
                print*, 'ERROR: zondif3 overflow (> 3000000 cells)'
                stop
             endif
             zondif3(ncell3, 1) = xc
             zondif3(ncell3, 2) = yc
             zondif3(ncell3, 3) = zc
             zondif3(ncell3, 4) = vol_h
             zondif3(ncell3, 5) = dss_h
          endif
          done3_next = .true.
       endif

       if (can_split2) then
          h_half = 0.5D0 * h
          q = 0.25D0 * h
          do ix = -1, 1, 2
             sx = xc + dble(ix) * q
             do iy = -1, 1, 2
                sy = yc + dble(iy) * q
                do iz = -1, 1, 2
                   sz = zc + dble(iz) * q
                   call subdivide_cell_dual(sx, sy, sz, h_half, lvl + 1, max_lvl, &
                        siz_min2, siz_min3, done3_next, &
                        xi, yi, zi, xf, yf, zf, effet, dmax, &
                        zondif2, ncell2, zondif3, ncell3)
                enddo
             enddo
          enddo
       else
          if (d1 + d2 .le. dmax) then
             ncell2 = ncell2 + 1
             if (ncell2 .gt. 3000000) then
                print*, 'ERROR: zondif2 overflow (> 3000000 cells)'
                stop
             endif
             zondif2(ncell2, 1) = xc
             zondif2(ncell2, 2) = yc
             zondif2(ncell2, 3) = zc
             zondif2(ncell2, 4) = vol_h
             zondif2(ncell2, 5) = dss_h
          endif
       endif

      end subroutine subdivide_cell_dual

!-----------------------------------------------------------------------
! Wrapper retrocompatible zone_scat (allocatable, anti stack-overflow)
!-----------------------------------------------------------------------
      subroutine zone_scat(xi,yi,zi,xf,yf,zf,effet,zondif,ncell,siz,siz_0,siz_min)
       implicit none
       real*8 xi,yi,zi,xf,yf,zf,effet,siz,siz_0,siz_min
       integer ncell, ncell_dummy
       real*8 zondif(3000000,5), siz_dummy
       real*8, allocatable :: zondif_dummy(:,:)

       allocate(zondif_dummy(3000000,5))
       call zone_scat_dual(xi,yi,zi,xf,yf,zf,effet, &
            zondif,ncell,siz,siz_min, &
            zondif_dummy,ncell_dummy,siz_dummy,siz_min, siz_0)
       deallocate(zondif_dummy)
       return
      end subroutine zone_scat


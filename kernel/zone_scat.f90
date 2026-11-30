!=======================================================================
!  Routine zone scattering 2024 (Adaptive Octree Refinement)
!
!  Determine les cellules se trouvant dans la zone de diffusion (effet)
!  des cellules (xi,yi,zi) et (xf,yf,zf) avec raffinement adaptatif
!  le long de l'axe de forward scattering et pres des foyers.
!
!  zondif(ncell, 1:3) = coordonnees (x, y, z) du centre du voxel (m)
!  zondif(ncell, 4)   = volume exact dV = h^3 du voxel (m^3)
!  zondif(ncell, 5)   = demi-cote au carre (0.5*h)^2 pour exclusion
!------------------------------------------------------------------------
      subroutine zone_scat(xi,yi,zi,xf,yf,zf,effet,zondif,ncell,siz,siz_0,siz_min)
       implicit none
       integer i,j,k
       integer ncell,neffet,imin,imax,jmin,jmax,kmin,kmax,max_lvl
       real*8 x0,y0,z0,xi,yi,zi,xf,yf,zf
       real*8 effet,dmax,dist_sc,siz,siz_0,siz_min,half_diag,d1,d2
       real*8 xmin,xmax,ymin,ymax,zmin,zmax
       real*8 zondif(3000000,5)

       dist_sc = dsqrt((xf-xi)*(xf-xi) + (yf-yi)*(yf-yi) + (zf-zi)*(zf-zi))
       siz = siz_0 * (((4.D0*effet**3)/3.D0 + dist_sc*effet**2) / ((4.D0*effet**3)/3.D0))**(1.D0/3.D0)
       dmax = dist_sc + effet

       ! siz_min est maintenant recu en parametre (ex: 150.D0 pour 2e scat, 600.D0 pour 3e scat)
       max_lvl = 5


       xmin = min(xi, xf)
       xmax = max(xi, xf)
       ymin = min(yi, yf)
       ymax = max(yi, yf)
       zmin = min(zi, zf)
       zmax = max(zi, zf)

       neffet = idnint(1.2D0 * effet / siz)

       imin = idnint(xmin / siz) - neffet
       imax = idnint(xmax / siz) + neffet
       jmin = idnint(ymin / siz) - neffet
       jmax = idnint(ymax / siz) + neffet
       kmin = idnint(zmin / siz) - neffet
       kmax = idnint(zmax / siz) + neffet

       ncell = 0
       half_diag = 0.8660254D0 * siz  ! sqrt(3)/2 * siz pour englober les coins

       do i = imin, imax
         x0 = dble(i) * siz
         do j = jmin, jmax
           y0 = dble(j) * siz
           do k = kmin, kmax
             z0 = dble(k) * siz
             d1 = dsqrt((x0-xi)*(x0-xi) + (y0-yi)*(y0-yi) + (z0-zi)*(z0-zi))
             d2 = dsqrt((x0-xf)*(x0-xf) + (y0-yf)*(y0-yf) + (z0-zf)*(z0-zf))
             ! Verifier si la cellule mere ou l'un de ses octants touche l'ellipsoide
             if (d1 + d2 .le. dmax + half_diag) then
               call subdivide_cell(x0, y0, z0, siz, 0, max_lvl, siz_min, &
                                   xi, yi, zi, xf, yf, zf, dmax, zondif, ncell)
             endif
           enddo
         enddo
       enddo

       return
      end subroutine zone_scat

!-----------------------------------------------------------------------
! Sous-routine recursive de subdivision octree d'une cellule cubique
!-----------------------------------------------------------------------
      recursive subroutine subdivide_cell(xc, yc, zc, h, lvl, max_lvl, siz_min, &
                                          xi, yi, zi, xf, yf, zf, dmax, zondif, ncell)
       implicit none
       real*8 xc, yc, zc, h, siz_min, xi, yi, zi, xf, yf, zf, dmax
       integer lvl, max_lvl, ncell
       real*8 zondif(3000000,5)
       real*8 d1, d2, vx1, vy1, vz1, vx2, vy2, vz2, cos_fwd, cos_thresh
       real*8 h_half, q, sx, sy, sz, half_diag
       integer ix, iy, iz
       logical need_split

       d1 = dsqrt((xc-xi)*(xc-xi) + (yc-yi)*(yc-yi) + (zc-zi)*(zc-zi))
       d2 = dsqrt((xc-xf)*(xc-xf) + (yc-yf)*(yc-yf) + (zc-zf)*(zc-zf))
       half_diag = 0.8660254D0 * h

       ! Rejeter immediatement si entierement hors de l'ellipsoide
       if (d1 + d2 .gt. dmax + half_diag) return

       need_split = .false.

       ! Evaluer le critere de raffinement si on peut encore subdiviser
       if ((lvl .lt. max_lvl) .and. (h * 0.5D0 .ge. siz_min)) then
          ! 1. Proximite immediate de la source S ou du voxel de visee C (gradient 1/r^2)
          if ((d1 .lt. 0.9D0 * h) .or. (d2 .lt. 0.9D0 * h)) then
             need_split = .true.
          elseif ((d1 .gt. 0.D0) .and. (d2 .gt. 0.D0)) then
             ! 2. Cone de forward scattering (angle entre S->V et V->C)
             vx1 = xc - xi
             vy1 = yc - yi
             vz1 = zc - zi
             vx2 = xf - xc
             vy2 = yf - yc
             vz2 = zf - zc
             cos_fwd = (vx1*vx2 + vy1*vy2 + vz1*vz2) / (d1 * d2)

             ! Seuil angulaire de plus en plus etroit a chaque niveau :
             ! lvl 0: ~35 deg (0.82), lvl 1: ~20 deg (0.94), lvl 2: ~11 deg (0.98), lvl 3+: ~6 deg (0.994)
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

             if (cos_fwd .ge. cos_thresh) need_split = .true.
          endif
       endif

       if (need_split) then
          h_half = 0.5D0 * h
          q = 0.25D0 * h
          do ix = -1, 1, 2
             sx = xc + dble(ix) * q
             do iy = -1, 1, 2
                sy = yc + dble(iy) * q
                do iz = -1, 1, 2
                   sz = zc + dble(iz) * q
                   call subdivide_cell(sx, sy, sz, h_half, lvl + 1, max_lvl, siz_min, &
                                       xi, yi, zi, xf, yf, zf, dmax, zondif, ncell)
                enddo
             enddo
          enddo
       else
          ! Feuille de l'octree : ajouter uniquement si le centre est dans l'ellipsoide
          if (d1 + d2 .le. dmax) then
             ncell = ncell + 1
             if (ncell .gt. 3000000) then
                print*, 'ERROR: zondif overflow (> 3000000 cells) in zone_scat'
                stop
             endif
             zondif(ncell, 1) = xc
             zondif(ncell, 2) = yc
             zondif(ncell, 3) = zc
             zondif(ncell, 4) = h * h * h
             zondif(ncell, 5) = (0.5D0 * h) * (0.5D0 * h)
          endif
       endif

      end subroutine subdivide_cell


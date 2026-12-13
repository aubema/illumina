      subroutine blocking(x_1,y_1,z_1,x_2,y_2,z_2,dx,dy,nbx,nby,
     +altsol,drefle,ofill,obsH,hh,ff1,ff2)
      implicit none

c     Dimensions de grille et constantes mathematiques
      integer width
      parameter (width=512)
      real*8 pi,two_pi,cot_pi8,half_pi
      parameter (pi=3.141592653589793D0)
      parameter (two_pi=2.D0*pi)
      parameter (cot_pi8=2.414213562373095D0)
      parameter (half_pi=0.5D0*pi)

c     Arguments d'entree : indices, altitudes, pas de grille et cartes
      integer nbx,nby,x_1,x_2,y_1,y_2
      real*8 dx,dy,z_1,z_2
      real*8 altsol(width,width),drefle(width,width)
      real*8 ofill(width,width),obsH(width,width)

c     Arguments de sortie : visibilite terrain hh et blocages ff1, ff2
      real*8 hh,ff1,ff2

c     Variables locales geometriques
      real*8 rx_1,rx_2,ry_1,ry_2,dho,dho_sq,dz
      real*8 angazi,zhoriz,dh,azen,azen_12,azen_21,h_obs1,h_obs2

      ff1 = 0.D0
      ff2 = 0.D0
      hh  = 1.D0

      rx_1   = dble(x_1)*dx
      ry_1   = dble(y_1)*dy
      rx_2   = dble(x_2)*dx
      ry_2   = dble(y_2)*dy
      dho_sq = (rx_2-rx_1)*(rx_2-rx_1)+(ry_2-ry_1)*(ry_2-ry_1)
      if (dho_sq.le.0.D0) return

      dho = dsqrt(dho_sq)
      dz  = z_2-z_1

c     Angle zenithal (0 = zenith, pi/2 = horizontal, pi = nadir) pour 1 -> 2 et 2 -> 1
      if (dz.ne.0.D0) then
         azen_12 = datan(dho/dabs(dz))
         if (dz.lt.0.D0) azen_12 = pi - azen_12
         azen_21 = pi - azen_12
      else
         azen_12 = half_pi
         azen_21 = half_pi
      endif

c     1. Obstacles sous-maille autour du point 1 (uniquement si obsH > 0)
      if ((x_1.ge.1).and.(x_1.le.nbx).and.(y_1.ge.1).and.
     +(y_1.le.nby)) then
         if (obsH(x_1,y_1).gt.0.D0) then
            if (dho.gt.drefle(x_1,y_1)) then
               h_obs1 = altsol(x_1,y_1)+obsH(x_1,y_1)-z_1
               if (dz*drefle(x_1,y_1).le.h_obs1*dho) then
                  ff1 = ofill(x_1,y_1)
                  if (ff1.ge.1.D0) then
                     ff1 = 1.D0
                     return
                  endif
               endif
            endif
         endif
      endif

c     2. Obstacles sous-maille autour du point 2 (uniquement si obsH > 0)
      if ((x_2.ge.1).and.(x_2.le.nbx).and.(y_2.ge.1).and.
     +(y_2.le.nby)) then
         if (obsH(x_2,y_2).gt.0.D0) then
            if (dho.gt.drefle(x_2,y_2)) then
               h_obs2 = altsol(x_2,y_2)+obsH(x_2,y_2)-z_2
               if (-dz*drefle(x_2,y_2).le.h_obs2*dho) then
                  ff2 = ofill(x_2,y_2)
                  if (ff2.ge.1.D0) then
                     ff2 = 1.D0
                     return
                  endif
               endif
            endif
         endif
      endif

c     3. Masquage par le relief (uniquement si zenith > pi/8 = 22.5 deg)
      if (dz.lt.dho*cot_pi8) then
         azen = azen_12
         angazi = datan2(ry_2-ry_1,rx_2-rx_1)
         if (angazi.lt.0.D0) angazi = angazi+two_pi
         call horizon(x_1,y_1,z_1,dx,dy,altsol,angazi,zhoriz,dh)
         if ((dho.le.dh).or.((dho.gt.dh).and.(azen.lt.zhoriz))) then
            hh = 1.D0
         else
            hh = 0.D0
         endif
      endif

      return
      end

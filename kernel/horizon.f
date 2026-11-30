c=======================================================================
c  Routine horizon (Martin Aube 2017 - Fast Exact No-Atan Loop)
c
c  Determine si la lumiere est bloquee par l'horizon
c=======================================================================
      subroutine horizon(x,y,z,dx,dy,altsol,anga,zhoriz,d)
      implicit none
      integer width
      parameter (width=512)
      integer x,y,nx,ny,prev_nx,prev_ny
      real*8 dx,dy,altsol(width,width),anga,pi,angaz1,ix,iy
      real*8 hcur,distc,distc_sq,posx,posy,scalef,zhoriz,z,d
      real*8 step_x,step_y,max_x,max_y,max_slope,slope,dz_eff

      parameter (pi=3.141592653589793D0)

      angaz1=anga
      ix=dcos(angaz1)
      iy=dsin(angaz1)
      scalef=dx/3.D0
      step_x=ix*scalef
      step_y=iy*scalef

      posx=dble(x)*dx
      posy=dble(y)*dy
      max_x=dble(width)*dx
      max_y=dble(width)*dy

      zhoriz=pi
      d=dble(width)*dx*100.D0
      max_slope=-1.D30
      prev_nx=-999
      prev_ny=-999

      do while ((posx.le.max_x).and.(posx.ge.dx).and.
     +(posy.le.max_y).and.(posy.ge.dy))
        posx=posx+step_x
        posy=posy+step_y
        nx=idnint(posx/dx)
        ny=idnint(posy/dy)

c Sauter si le rayon est encore sur le meme pixel (evite 2/3 des calculs)
        if ((nx.eq.prev_nx).and.(ny.eq.prev_ny)) cycle
        prev_nx=nx
        prev_ny=ny

        if ((nx.eq.x).and.(ny.eq.y)) then
          d=0.D0
        else
          distc_sq=(dx*dble(nx-x))**2+(dy*dble(ny-y))**2
          distc=dsqrt(distc_sq)
          call curvature(distc,hcur)
          dz_eff=altsol(nx,ny)-hcur-z
          if (dz_eff.eq.0.D0) then
            slope=1.74532925199433D-6
          else
            slope=dz_eff/distc
          endif
          if (slope.gt.max_slope) then
            max_slope=slope
            d=distc
          endif
        endif
      enddo

c Un seul appel a datan a la fin sur la pente maximale rencontree
      if (max_slope.gt.-1.D29) then
        zhoriz=pi*0.5D0-datan(max_slope)
      endif

      return
      end


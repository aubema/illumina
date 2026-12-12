c=======================================================================
c  Routine horizon (Martin Aube 2017 - Fast No-Atan + Lazy Sqrt)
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
      real*8 step_x,step_y,max_x,max_y,max_slope,max_slope_sq
      real*8 slope,dz_eff,inv_2rearth

      parameter (pi=3.141592653589793D0)
      parameter (inv_2rearth=1.D0/(2.D0*6371000.D0))

      angaz1=anga
      ix=dcos(angaz1)
      iy=dsin(angaz1)
      scalef=0.5D0*min(dx,dy)
      step_x=ix*scalef
      step_y=iy*scalef

      posx=dble(x)*dx
      posy=dble(y)*dy
      max_x=dble(width)*dx
      max_y=dble(width)*dy

      zhoriz=pi
      d=dble(width)*dx*100.D0
      max_slope=-1.D30
      max_slope_sq=0.D0
      prev_nx=x
      prev_ny=y

      do while ((posx.le.max_x).and.(posx.ge.dx).and.
     +(posy.le.max_y).and.(posy.ge.dy))
        posx=posx+step_x
        posy=posy+step_y
        nx=idnint(posx/dx)
        ny=idnint(posy/dy)

        if ((nx.eq.prev_nx).and.(ny.eq.prev_ny)) cycle
        prev_nx=nx
        prev_ny=ny

        if ((nx.lt.1).or.(nx.gt.width)) cycle
        if ((ny.lt.1).or.(ny.gt.width)) cycle

        distc_sq=(dx*dble(nx-x))**2+(dy*dble(ny-y))**2
        if (distc_sq.le.0.D0) then
          d=0.D0
          cycle
        endif

        hcur=-distc_sq*inv_2rearth
        dz_eff=altsol(nx,ny)-hcur-z

        if (max_slope.gt.0.D0) then
          if (dz_eff.le.0.D0) cycle
          if (dz_eff*dz_eff .le. max_slope_sq*distc_sq) cycle
          distc=dsqrt(distc_sq)
          slope=dz_eff/distc
          if (slope.gt.max_slope) then
            max_slope=slope
            max_slope_sq=slope*slope
            d=distc
          endif
        else
          distc=dsqrt(distc_sq)
          if (dz_eff.eq.0.D0) then
            slope=1.74532925199433D-6
          else
            slope=dz_eff/distc
          endif
          if (slope.gt.max_slope) then
            max_slope=slope
            if (max_slope.gt.0.D0) max_slope_sq=max_slope*max_slope
            d=distc
          endif
        endif
      enddo

      if (max_slope.gt.-1.D29) then
        zhoriz=pi*0.5D0-datan(max_slope)
      endif

      return
      end

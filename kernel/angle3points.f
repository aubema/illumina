c=======================================================================
c  Routine angle3points (Optimized - Single dsqrt, no pow)
c=======================================================================
      subroutine angle3points(x1,y1,z1,x2,y2,z2,x3,y3,z3,an3pts)
      implicit none
      real*8 x1,y1,z1,x2,y2,z2,x3,y3,z3,an3pts,argume
      real*8 xu,yu,zu,xv,yv,zv,nu2,nv2,denom,pi
      parameter (pi=3.141592653589793D0)

      xu=x2-x1
      yu=y2-y1
      zu=z2-z1
      nu2=xu*xu+yu*yu+zu*zu
      if (nu2.le.0.D0) then
         print*,'ERREUR vecteur d entree nul'
         print*,x1,y1,z1,x2,y2,z2,x3,y3,z3
         stop
      endif

      xv=x3-x2
      yv=y3-y2
      zv=z3-z2
      nv2=xv*xv+yv*yv+zv*zv
      if (nv2.le.0.D0) then
         print*,'ERREUR vecteur sortie nul'
         print*,x1,y1,z1,x2,y2,z2,x3,y3,z3
         stop
      endif

      denom=dsqrt(nu2*nv2)
      argume=(xu*xv+yu*yv+zu*zv)/denom

      if (argume.ge.1.D0) then
         an3pts=0.D0
      elseif (argume.le.-1.D0) then
         an3pts=pi
      else
         an3pts=dacos(argume)
      endif
      return
      end


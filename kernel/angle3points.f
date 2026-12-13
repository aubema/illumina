c=======================================================================
c  Routine angle3points
c  Calcule l'angle de deviation an3pts (en radians, dans [0, pi]) entre
c  le vecteur entrant (P1 -> P2) et le vecteur sortant (P2 -> P3).
c=======================================================================
      subroutine angle3points(x1,y1,z1,x2,y2,z2,x3,y3,z3,an3pts)
      implicit none

c     Constante mathematique
      real*8 pi
      parameter (pi=3.141592653589793D0)

c     Arguments d'entree : coordonnees 3D des trois points P1, P2, P3
      real*8 x1,y1,z1,x2,y2,z2,x3,y3,z3

c     Argument de sortie : angle entre (P1 -> P2) et (P2 -> P3) (rad)
      real*8 an3pts

c     Variables locales : composantes des vecteurs u et v et normes^2
      real*8 xu,yu,zu,xv,yv,zv,nu2,nv2,denom,argume

      xu  = x2-x1
      yu  = y2-y1
      zu  = z2-z1
      nu2 = xu*xu+yu*yu+zu*zu
      if (nu2.le.0.D0) then
         print*,'ERREUR vecteur d entree nul'
         print*,x1,y1,z1,x2,y2,z2,x3,y3,z3
         stop
      endif

      xv  = x3-x2
      yv  = y3-y2
      zv  = z3-z2
      nv2 = xv*xv+yv*yv+zv*zv
      if (nv2.le.0.D0) then
         print*,'ERREUR vecteur sortie nul'
         print*,x1,y1,z1,x2,y2,z2,x3,y3,z3
         stop
      endif

c     Produit scalaire normalise : cos(theta) = (u . v) / (||u||*||v||)
      denom  = dsqrt(nu2*nv2)
      argume = (xu*xv+yu*yv+zu*zv)/denom

      if (argume.ge.1.D0) then
         an3pts = 0.D0
      elseif (argume.le.-1.D0) then
         an3pts = pi
      else
         an3pts = dacos(argume)
      endif

      return
      end




c=======================================================================
c  Routine anglesolide
c  Calcule l'angle solide omega (en steradians) sous-tendu par une
c  facette quadrilaterale (sommets r1, r2, r3, r4 relatifs au point
c  d'observation), en la decomposant en deux triangles spheriques
c  (1-2-3 et 2-3-4) evalues par le theoreme de L'Huilier.
c=======================================================================
      subroutine anglesolide(omega,r1x,r1y,r1z,
     +             r2x,r2y,r2z,r3x,r3y,r3z,r4x,r4y,r4z)
      implicit none

c     Arguments d'entree : vecteurs des 4 sommets de la facette
      real*8 r1x,r1y,r1z,r2x,r2y,r2z,r3x,r3y,r3z,r4x,r4y,r4z

c     Argument de sortie : angle solide total omega (sr)
      real*8 omega

c     Variables locales : normes, arcs spheriques et exces spheriques
      real*8 r1,r2,r3,r4,tet12,tet23,tet13,tet34,tet24
      real*8 a,b,c,s,a123,a234,arg,prod

      r1 = dsqrt(r1x*r1x+r1y*r1y+r1z*r1z)
      r2 = dsqrt(r2x*r2x+r2y*r2y+r2z*r2z)
      r3 = dsqrt(r3x*r3x+r3y*r3y+r3z*r3z)
      r4 = dsqrt(r4x*r4x+r4y*r4y+r4z*r4z)
      if ((r1.eq.0.D0).or.(r2.eq.0.D0).or.
     +    (r3.eq.0.D0).or.(r4.eq.0.D0)) then
         print*,'ERREUR vecteur nul dans anglesolide'
         stop
      endif

c     Angles au sommet entre les aretes des deux triangles spheriques
      arg   = max(-1.D0,min(1.D0,(r1x*r2x+r1y*r2y+r1z*r2z)/(r1*r2)))
      tet12 = dacos(arg)

      arg   = max(-1.D0,min(1.D0,(r2x*r3x+r2y*r3y+r2z*r3z)/(r2*r3)))
      tet23 = dacos(arg)

      arg   = max(-1.D0,min(1.D0,(r3x*r1x+r3y*r1y+r3z*r1z)/(r3*r1)))
      tet13 = dacos(arg)

      arg   = max(-1.D0,min(1.D0,(r3x*r4x+r3y*r4y+r3z*r4z)/(r3*r4)))
      tet34 = dacos(arg)

      arg   = max(-1.D0,min(1.D0,(r2x*r4x+r2y*r4y+r2z*r4z)/(r2*r4)))
      tet24 = dacos(arg)

c     Exces spherique a123 du triangle (1-2-3) par formule de L'Huilier
      a    = tet23
      b    = tet13
      c    = tet12
      s    = 0.5D0*(a+b+c)
      prod = dtan(0.5D0*s)*dtan(0.5D0*(s-a))*dtan(0.5D0*(s-b))*
     +       dtan(0.5D0*(s-c))
      if (prod.le.0.D0) then
         a123 = 0.D0
      else
         a123 = 4.D0*datan(dsqrt(prod))
      endif

c     Exces spherique a234 du triangle (2-3-4) par formule de L'Huilier
      a    = tet23
      b    = tet34
      c    = tet24
      s    = 0.5D0*(a+b+c)
      prod = dtan(0.5D0*s)*dtan(0.5D0*(s-a))*dtan(0.5D0*(s-b))*
     +       dtan(0.5D0*(s-c))
      if (prod.le.0.D0) then
         a234 = 0.D0
      else
         a234 = 4.D0*datan(dsqrt(prod))
      endif

      omega = a123+a234

      return
      end




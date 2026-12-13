c=======================================================================
c  Routine anglezenithal (Andre Morin 2004, corrigee Martin Aube 2004)
c  Determine l'angle zenithal angzen (en radians, dans [0, pi]) du
c  segment allant de (x1, y1, z1) vers (x2, y2, z2) :
c    angzen = 0   -> zenith (verticale ascendante)
c    angzen = pi/2 -> horizon
c    angzen = pi   -> nadir (verticale descendante)
c
c  Copyright (C) 2009 Martin Aube - GNU General Public License v3
c  Contact: martin.aube@cegepsherbrooke.qc.ca
c=======================================================================
      subroutine anglezenithal(x1,y1,z1,x2,y2,z2,angzen)
      implicit none

c     Constante mathematique
      real*8 pi
      parameter (pi=3.141592653589793D0)

c     Arguments d'entree et de sortie
      real*8 x1,y1,z1,x2,y2,z2,angzen

c     Variable locale : distance horizontale entre les deux points
      real*8 hdist

      hdist = dsqrt((x2-x1)**2+(y2-y1)**2)
      if ((z2-z1).ne.0.D0) then
         angzen = datan(hdist/dabs(z2-z1))
         if ((z2-z1).lt.0.D0) angzen = pi-angzen
      else
         angzen = pi/2.D0
      endif

      if ((angzen.lt.0.D0).or.(angzen.gt.pi)) then
         print*,'ERREUR angzen2=',angzen
         stop
      endif

      return
      end




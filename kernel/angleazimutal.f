c=======================================================================
c  Routine angleazimutal (Martin Aube 2010)
c  Determine l'angle azimutal angazi (en radians, dans [0, 2*pi]) du
c  vecteur horizontal allant de (x1, y1) vers (x2, y2), mesure dans
c  le sens trigonometrique depuis l'axe +x (Est).
c
c  Copyright (C) 2010 Martin Aube - GNU General Public License v3
c  Contact: martin.aube@cegepsherbrooke.qc.ca
c=======================================================================
      subroutine angleazimutal(x1,y1,x2,y2,angazi)
      implicit none

c     Constante mathematique
      real*8 pi
      parameter (pi=3.141592653589793D0)

c     Arguments d'entree et de sortie
      real*8 x1,y1,x2,y2,angazi

      if ((x2-x1).ne.0.D0) angazi = dabs(datan((y2-y1)/(x2-x1)))

      if (((x2-x1).eq.0.D0).and.((y2-y1).eq.0.D0)) then
         angazi = 0.D0
      else
         if ((x2-x1).gt.0.D0) then
            if ((y2-y1).lt.0.D0) then
               angazi = 2.D0*pi-angazi
            endif
         elseif ((x2-x1).lt.0.D0) then
            if ((y2-y1).lt.0.D0) then
               angazi = angazi+pi
            else
               angazi = pi-angazi
            endif
         else
            if (y2.gt.y1) angazi = pi/2.D0
            if (y2.lt.y1) angazi = 3.D0*pi/2.D0
         endif

         if ((angazi.lt.0.D0).or.(angazi.gt.2.D0*pi)) then
            print*,'ERREUR angazi=',angazi,x1,y1,x2,y2
            stop
         endif
      endif

      return
      end




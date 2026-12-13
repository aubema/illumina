c **      http://cegepsherbrooke.qc.ca  **
c **                                                                                                                  **
c **********************************************************************************************************************
c
c    Copyright (C) 2015 Martin Aube
c
c    This program is free software: you can redistribute it and/or modify
c    it under the terms of the GNU General Public License as published by
c    the Free Software Foundation, either version 3 of the License, or
c    (at your option) any later version.
c
c    This program is distributed in the hope that it will be useful,
c    but WITHOUT ANY WARRANTY; without even the implied warranty of
c    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
c    GNU General Public License for more details.
c
c    You should have received a copy of the GNU General Public License
c    along with this program.  If not, see <http://gnu.org>.
c
c    Contact: martin.aube@cegepsherbrooke.qc.ca
c
c
c=======================================================================
c     Routine cloudreflectance
c     Calcule la reflectance directionnelle (albedo) rcloud d'une couche
c     nuageuse selon l'angle zenithal d'incidence angzen (rad) et le type
c     de nuage cloudt (1..5), par evaluation polynomiale de Horner sur
c     mu = cos(angzen).
c=======================================================================
      subroutine cloudreflectance(angzen, cloudt, rcloud)
      implicit none

c     Arguments d'entree et de sortie
      integer cloudt
      real*8 angzen, rcloud

c     Variables locales et coefficients polynomiaux par type de nuage (1..5)
      real*8 mu
      real*8 a0(5), a1(5), a2(5), a3(5)

      data a0 /0.25674D0,0.60540D0,0.66152D0,0.71214D0,0.67072D0/
      data a1 /-0.18077D0,-0.55142D0,-0.14863D0,-0.15033D0,-0.13805D0/
      data a2 /-0.21961D0,-0.23389D0,-0.08193D0,0.00696D0,-0.10895D0/
      data a3 /0.25272D0,0.43648D0,0.13442D0,0.03904D0,0.09460D0/


c     Protection contre un indice de type de nuage hors limites
      if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) then
         rcloud = 0.D0
         return
      endif

c     Evaluation de Horner : rcloud = a0 + mu*(a1 + mu*(a2 + mu*a3))
      mu     = dcos(angzen)
      rcloud = a0(cloudt) + mu * (a1(cloudt) + mu * (a2(cloudt)
     +         + mu * a3(cloudt)))

      return
      end


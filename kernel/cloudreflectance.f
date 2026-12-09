c **      http://cegepsherbrooke.qc.ca/~aubema/index.php/Prof/IllumEn?action=download&upname=intensite_lumineuse.pdf  **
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
c    along with this program.  If not, see <http://www.gnu.org/licenses/>.
c
c    Contact: martin.aube@cegepsherbrooke.qc.ca
c
c
c=======================================================================
c     Routine cloudreflectance (Optimized Horner + Double Precision)
c=======================================================================
      subroutine cloudreflectance(angzen,cloudt,rcloud)
      implicit none
      integer cloudt
      real*8 angzen,rcloud,mu
      real*8 a0(5),a1(5),a2(5),a3(5)

      parameter (a0=(/0.25674D0, 0.60540D0, 0.66152D0, 0.71214D0, 0.67072D0/))
      parameter (a1=(/-0.18077D0, -0.55142D0, -0.14863D0, -0.15033D0, -0.13805D0/))
      parameter (a2=(/-0.21961D0, -0.23389D0, -0.08193D0, 0.00696D0, -0.10895D0/))
      parameter (a3=(/0.25272D0, 0.43648D0, 0.13442D0, 0.03904D0, 0.09460D0/))

      mu = dcos(angzen)
      rcloud = a0(cloudt) + mu * (a1(cloudt) + mu * (a2(cloudt) + mu * a3(cloudt)))

      return
      end


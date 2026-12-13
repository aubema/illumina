c=======================================================================
c  Routine molabs
c  Calcule la transmittance d'absorption moleculaire moyenne tabs sur la
c  bande spectrale [lambda - bandw/2, lambda + bandw/2] (en nm) par
c  moyenne ponderee sur les intervalles spectraux bwa lus dans le
c  fichier 'MolecularAbs.txt'.
c=======================================================================
      subroutine molabs(lambda,bandw,tabs)
      implicit none

c     Arguments d'entree (longueur d'onde centrale et largeur de bande)
      real*8 lambda,bandw

c     Argument de sortie : transmittance moleculaire moyenne tabs
      real*8 tabs

c     Variables locales de lecture spectrale
      real*8 wmax,wmin,wla,ta,bwa,bwabs

      wmin  = lambda-bandw/2.D0
      wmax  = lambda+bandw/2.D0
      tabs  = 0.D0
      wla   = 0.D0
      bwabs = 0.D0

      open(unit=1,file='MolecularAbs.txt',status='old')
      read(1,*)
      do while (wla.lt.wmax)
         read(1,*) wla,ta,bwa
         if (wla.gt.wmin) then
            tabs  = tabs+ta*bwa
            bwabs = bwabs+bwa
         endif
      enddo
      if (bwabs.gt.0.D0) tabs = tabs/bwabs
      close(unit=1)

      return
      end




c=======================================================================
c  Routine curvature
c  Calcule l'abaissement apparent d'altitude hcur (en metres, negatif)
c  a la distance horizontale distc (m) du a la courbure de la Terre
c  (rayon moyen terrestre Rearth = 6 371 000 m).
c=======================================================================
      subroutine curvature(distc,hcur)
      implicit none

c     Rayon moyen de la Terre (m)
      real*8 Rearth
      parameter (Rearth=6371000.D0)

c     Argument d'entree (distance horizontale) et sortie (hcur <= 0)
      real*8 distc,hcur

      hcur = Rearth-dsqrt(Rearth**2-distc**2)
      hcur = -1.D0*hcur

      return
      end

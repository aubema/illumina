c=======================================================================
c  Routine diffusion (Thread-Safe pour OpenMP - Aucun SAVE/DATA)
c  Calcule la probabilite volumique de diffusion (en m^-1 sr^-1) a
c  l'altitude altit et sous l'angle de diffusion angdif (rad), en
c  sommant les contributions de 3 especes atmospheriques :
c    1. Aerosols de fond (echelle haer, fonction de phase fonc_a)
c    2. Seconde couche d'aerosols (echelle hlay, fonction fonc_l)
c    3. Molecules d'air (Rayleigh, hauteur d'echelle 8000 m)
c=======================================================================
      subroutine diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,
     +   fonc_a,fonc_l,haer,hlay,pdif,altit)
      implicit none

c     Constantes mathematiques et hauteur d'echelle moleculaire (8 km)
      real*8 pi,rad2deg,mol_norm,inv_8000
      parameter (pi=3.141592653589793D0)
      parameter (rad2deg=180.D0/pi)
      parameter (mol_norm=0.75D0/(4.D0*pi))
      parameter (inv_8000=1.D0/8000.D0)

c     Arguments d'entree : angle, transmittances verticales, sections et phase
      real*8 angdif,secdif,secdil,tranam,tranaa,tranal
      real*8 fonc_a(181),fonc_l(181),altit,un,hlay,haer

c     Argument de sortie : coefficient de diffusion angulaire total pdif
      real*8 pdif

c     Variables locales
      real*8 ang_use,fctmol,angdeg,prob_a,prob_m,prob_l
      real*8 cos_ang,inv_haer,inv_hlay,c_a,c_l,c_m
      integer rang

c     Indice angulaire entier entre 1 (0 deg) et 181 (180 deg)
      ang_use = dabs(angdif)
      if (ang_use.gt.pi) ang_use = pi
      angdeg = ang_use*rad2deg
      rang   = idnint(angdeg)+1
      if (rang.gt.181) rang = 181
      if (rang.lt.1) rang = 1

      inv_haer = 1.D0/haer
      inv_hlay = 1.D0/hlay

c     1. Diffusion par la premiere couche d'aerosols (profil exponentiel)
      if ((tranaa.le.1.D0).and.(tranaa.gt.0.D0)) then
         c_a    = dlog(tranaa)*inv_haer*un
         prob_a = (1.D0-dexp(c_a*dexp(-altit*inv_haer)))
     +            *secdif*fonc_a(rang)
      else
         prob_a = 0.D0
      endif

c     2. Diffusion par la seconde couche d'aerosols (profil exponentiel)
      if ((tranal.le.1.D0).and.(tranal.gt.0.D0)) then
         c_l    = dlog(tranal)*inv_hlay*un
         prob_l = (1.D0-dexp(c_l*dexp(-altit*inv_hlay)))
     +            *secdil*fonc_l(rang)
      else
         prob_l = 0.D0
      endif

c     3. Diffusion moleculaire de Rayleigh : P(theta) = 3/(16*pi)*(1+cos^2)
      cos_ang = dcos(ang_use)
      fctmol  = mol_norm*(1.D0+cos_ang*cos_ang)
      c_m     = dlog(tranam)*inv_8000*un
      prob_m  = (1.D0-dexp(c_m*dexp(-altit*inv_8000)))*fctmol

      pdif = prob_a+prob_m+prob_l

      if (pdif.gt.1.D0) pdif = 1.D0
      if (pdif.lt.0.D0) pdif = 0.D0

      return
      end


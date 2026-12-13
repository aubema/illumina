c=======================================================================
c  Routine transtoa (Transmittance verticale totale au sommet TOA)
c  Calcule separement les transmittances verticales depuis le niveau de
c  la mer jusqu'au sommet de l'atmosphere pour :
c    - tranam : diffusion moleculaire Rayleigh (Bodhaine et al., 1999)
c    - tabs   : absorption moleculaire dans la bande bandw (molabs.f)
c    - tranaa : premiere couche d'aerosols (epaisseur optique taua)
c    - tranal : seconde couche d'aerosols (epaisseur optique layaod)
c
c  Copyright (C) 2021 Martin Aube - GNU General Public License v3
c  Contact: martin.aube@cegepsherbrooke.qc.ca
c=======================================================================
      subroutine transtoa(lambm,bandw,taua,layaod,pressi,tranam,tranaa,
     +tranal,tabs)
      implicit none

c     Arguments d'entree : longueur d'onde (nm), bande (nm), AOD, pression
      real*8 lambm,bandw,taua,layaod,pressi

c     Arguments de sortie : transmittances verticales au TOA
      real*8 tranam,tranaa,tranal,tabs

c     Variables locales : masse d'air relative m et longueur d'onde en um
      real*8 m,lam_um

c     Rapport de pression atmospherique par rapport a 101.325 kPa
      m      = pressi/101.325D0
      lam_um = lambm/1000.D0

c     Section efficace de diffusion Rayleigh selon Bodhaine et al. (1999)
      tranam = dexp(-1.D0*m*0.0021520D0*(1.0455996D0
     +         -341.29061D0*(lam_um**(-2))-0.90230850D0*(lam_um**2))
     +         /(1.D0+0.0027059889D0*(lam_um**(-2))
     +         -85.968563D0*(lam_um**2)))

c     Absorption moleculaire (ozone, O2, H2O...) et extinction aerosolaire
      call molabs(lambm,bandw,tabs)
      tranaa = dexp(-1.D0*taua)
      tranal = dexp(-1.D0*layaod)

      return
      end



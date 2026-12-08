c=======================================================================
c  Routine diffusion (Thread-Safe for OpenMP - No SAVE/DATA)
c=======================================================================
      subroutine diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,
     +   fonc_a,fonc_l,haer,hlay,pdif,altit)
      implicit none
      real*8 angdif,secdif,secdil,ang_use
      real*8 fctmol,pi,rad2deg,mol_norm,inv_8000
      real*8 fonc_a(181),fonc_l(181)
      real*8 angdeg,tranam,tranaa,tranal
      real*8 altit,un,hlay,haer
      real*8 pdif,prob_a,prob_m,prob_l
      real*8 cos_ang,inv_haer,inv_hlay
      real*8 c_a,c_l,c_m
      integer rang

      parameter (pi=3.141592653589793D0)
      parameter (rad2deg=180.D0/pi)
      parameter (mol_norm=0.75D0/(4.D0*pi))
      parameter (inv_8000=1.D0/8000.D0)

      ang_use = dabs(angdif)
      if (ang_use.gt.pi) ang_use=pi
      angdeg=ang_use*rad2deg
      rang=idnint(angdeg)+1
      if (rang.gt.181) rang=181
      if (rang.lt.1) rang=1

      inv_haer=1.D0/haer
      inv_hlay=1.D0/hlay

      if ((tranaa.le.1.D0).and.(tranaa.gt.0.D0)) then
        c_a=dlog(tranaa)*inv_haer*un
        prob_a=(1.D0-dexp(c_a*dexp(-altit*inv_haer)))
     +         *secdif*fonc_a(rang)
      else
        prob_a=0.D0
      endif

      if ((tranal.le.1.D0).and.(tranal.gt.0.D0)) then
        c_l=dlog(tranal)*inv_hlay*un
        prob_l=(1.D0-dexp(c_l*dexp(-altit*inv_hlay)))
     +         *secdil*fonc_l(rang)
      else
        prob_l=0.D0
      endif

      cos_ang=dcos(ang_use)
      fctmol=mol_norm*(1.D0+cos_ang*cos_ang)
      c_m=dlog(tranam)*inv_8000*un
      prob_m=(1.D0-dexp(c_m*dexp(-altit*inv_8000)))*fctmol

      pdif=prob_a+prob_m+prob_l

      if (pdif.gt.1.D0) pdif=1.D0
      if (pdif.lt.0.D0) pdif=0.D0

      return
      end


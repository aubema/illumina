c=======================================================================
c  Routine diffusion (Optimized - Cached logs, precomputed constants)
c=======================================================================
      subroutine diffusion(angdif,tranam,tranaa,tranal,un,secdif,secdil,
     +   fonc_a,fonc_l,haer,hlay,pdif,altit)
      implicit none
      real*8 angdif,secdif,secdil
      real*8 fctmol,pi,rad2deg,mol_norm,inv_8000
      real*8 fonc_a(181),fonc_l(181)
      real*8 angdeg,tranam,tranaa,tranal
      real*8 altit,un,hlay,haer
      real*8 pdif,prob_a,prob_m,prob_l
      real*8 cos_ang,inv_haer,inv_hlay
      real*8 c_a,c_l,c_m
      real*8 prev_ta,prev_tl,prev_tm,prev_ha,prev_hl
      real*8 ln_ta,ln_tl,ln_tm,sav_inv_ha,sav_inv_hl
      integer rang

      parameter (pi=3.141592653589793D0)
      parameter (rad2deg=180.D0/pi)
      parameter (mol_norm=0.75D0/(4.D0*pi))
      parameter (inv_8000=1.D0/8000.D0)

      save prev_ta,prev_tl,prev_tm,prev_ha,prev_hl
      save ln_ta,ln_tl,ln_tm,sav_inv_ha,sav_inv_hl
      data prev_ta /-1.D0/, prev_tl /-1.D0/, prev_tm /-1.D0/
      data prev_ha /-1.D0/, prev_hl /-1.D0/
      data ln_ta /0.D0/, ln_tl /0.D0/, ln_tm /0.D0/
      data sav_inv_ha /0.D0/, sav_inv_hl /0.D0/

      if (angdif.lt.0.D0) angdif=-angdif
      if (angdif.gt.pi) angdif=pi
      angdeg=angdif*rad2deg
      rang=idnint(angdeg)+1
      if (rang.gt.181) rang=181
      if (rang.lt.1) rang=1

      if (haer.ne.prev_ha) then
        prev_ha=haer
        sav_inv_ha=1.D0/haer
      endif
      inv_haer=sav_inv_ha

      if (hlay.ne.prev_hl) then
        prev_hl=hlay
        sav_inv_hl=1.D0/hlay
      endif
      inv_hlay=sav_inv_hl

      if ((tranaa.le.1.D0).and.(tranaa.gt.0.D0)) then
        if (tranaa.ne.prev_ta) then
          prev_ta=tranaa
          ln_ta=dlog(tranaa)
        endif
        c_a=ln_ta*inv_haer*un
        prob_a=(1.D0-dexp(c_a*dexp(-altit*inv_haer)))
     +         *secdif*fonc_a(rang)
      else
        prob_a=0.D0
      endif

      if ((tranal.le.1.D0).and.(tranal.gt.0.D0)) then
        if (tranal.ne.prev_tl) then
          prev_tl=tranal
          ln_tl=dlog(tranal)
        endif
        c_l=ln_tl*inv_hlay*un
        prob_l=(1.D0-dexp(c_l*dexp(-altit*inv_hlay)))
     +         *secdil*fonc_l(rang)
      else
        prob_l=0.D0
      endif

      if (tranam.ne.prev_tm) then
        prev_tm=tranam
        ln_tm=dlog(tranam)
      endif
      cos_ang=dcos(angdif)
      fctmol=mol_norm*(1.D0+cos_ang*cos_ang)
      c_m=ln_tm*inv_8000*un
      prob_m=(1.D0-dexp(c_m*dexp(-altit*inv_8000)))*fctmol

      pdif=prob_a+prob_m+prob_l

      if (prob_a.gt.1.D0) then
        print*,'prob_a>1.'
        stop
      endif
      if (prob_a.lt.0.D0) then
        print*,'prob_a<0..'
        stop
      endif
      if (prob_m.gt.1.D0) then
        print*,'prob_m>1.'
        stop
      endif
      if (prob_m.lt.0.D0) then
        print*,'prob_m<0..'
        stop
      endif
      if (prob_l.gt.1.D0) then
        print*,'prob_l>1.'
        stop
      endif
      if (prob_l.lt.0.D0) then
        print*,'prob_l<0.'
        stop
      endif

      if (pdif.gt.1.D0) pdif=1.D0
      if (pdif.lt.0.D0) pdif=0.D0

      return
      end


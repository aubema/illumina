c=======================================================================
c Routine transmitm (Optimized - No trig, cached log, fast scaling)
c=======================================================================
      subroutine transmitm(angz,z_i,z_f,distd,transm,tranam,tabs)
      implicit none
      real*8 transm,tranam,tabs,angz,distd,z_i,z_f,z1,z2,dz
      real*8 ln_tot,prev_prod,prod
      real*8 inv_h
      parameter (inv_h=1.D0/8000.D0)
      save prev_prod,ln_tot
      data prev_prod /-1.D0/, ln_tot /0.D0/

      if (distd.le.0.D0) then
        transm=1.D0
        return
      endif

      prod=tranam*tabs
      if (prod.ne.prev_prod) then
        prev_prod=prod
        ln_tot=dlog(prod)
      endif

      if (z_i.gt.z_f) then
        z2=z_i
        z1=z_f
      else
        z1=z_i
        z2=z_f
      endif

      dz=z2-z1
      if (dz.gt.0.D0) then
        transm=dexp(ln_tot*(distd/dz)*(dexp(-z1*inv_h)-dexp(-z2*inv_h)))
      else
        transm=dexp(ln_tot*dexp(-z1*inv_h)*distd*inv_h)
      endif

      if ((transm.lt.0.D0).or.(transm.gt.1.D0)) then
        print*,'ERREUR avec transm',transm,tranam,z_f,z_i,distd,angz
        stop
      endif
      return
      end


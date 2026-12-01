c=======================================================================
c Routine transmita (Optimized - No trig, cached log & 1/haer)
c=======================================================================
      subroutine transmita(angz,z_i,z_f,distd,haer,transa,tranaa)
      implicit none
      real*8 transa,tranaa,angz,haer,z_i,z_f,z1,z2,distd,dz
      real*8 prev_t1,prev_t2,ln_t1,ln_t2,ln_t
      real*8 prev_h1,prev_h2,inv_h1,inv_h2,inv_h
      save prev_t1,prev_t2,ln_t1,ln_t2,prev_h1,prev_h2,inv_h1,inv_h2
      data prev_t1 /-1.D0/, prev_t2 /-1.D0/
      data ln_t1 /0.D0/, ln_t2 /0.D0/
      data prev_h1 /-1.D0/, prev_h2 /-1.D0/
      data inv_h1 /0.D0/, inv_h2 /0.D0/

      if (distd.le.0.D0) then
        transa=1.D0
        return
      endif

      if (tranaa.eq.prev_t1) then
        ln_t=ln_t1
      elseif (tranaa.eq.prev_t2) then
        ln_t=ln_t2
      else
        ln_t=dlog(tranaa)
        prev_t2=prev_t1
        ln_t2=ln_t1
        prev_t1=tranaa
        ln_t1=ln_t
      endif

      if (haer.eq.prev_h1) then
        inv_h=inv_h1
      elseif (haer.eq.prev_h2) then
        inv_h=inv_h2
      else
        inv_h=1.D0/haer
        prev_h2=prev_h1
        inv_h2=inv_h1
        prev_h1=haer
        inv_h1=inv_h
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
        transa=dexp(ln_t*(distd/dz)
     +         *(dexp(-z1*inv_h)-dexp(-z2*inv_h)))
      else
        transa=dexp(ln_t*dexp(-z1*inv_h)*distd*inv_h)
      endif

      if (transa.eq.0.D0) then
        print*,'ERREUR transa - no transmission',z_i,z_f,angz,tranaa,
     +  distd,haer
        stop
      endif
      if (transa.gt.1.D0) then
        print*,'ERREUR avec transa',transa,z_i,z_f,angz
        stop
      endif
      return
      end


      double precision function qpdecay(a,b,c)
c     Integral of sqrt(c*c-x*x)/x on 0<a<=b<=c. For the analytic
c     primitive use t=sqrt(1-(x/c)**2). Compute atanh(ta)-atanh(tb)
c     with the subtraction formula away from t=1. Near a turning
c     point expand atanh(r)-r to avoid cancellation of leading terms.
      use qpalloc, only: exact_decay
      implicit none
      real*8 a,b,c,ta,tb,dt,r,z,fsimpson
      if(.not.exact_decay)then
        qpdecay=fsimpson(a,b,c)
        return
      endif
      if(a.ge.b)then
        qpdecay=0.d0
        return
      endif
      ta=dsqrt((c-a)*(c+a))/c
      tb=dsqrt(max(0.d0,(c-b)*(c+b)))/c
      dt=(b-a)*(b+a)/(c*c*(ta+tb))
      if(ta*tb.gt.0.95d0)then
        qpdecay=c*(dlog((b/a)*((1.d0+ta)/(1.d0+tb)))-dt)
        return
      endif
      r=dt/(1.d0-ta*tb)
      if(r.lt.0.03d0)then
        z=r*r
        qpdecay=c*r*(ta*tb+z*(1.d0/3+z*(1.d0/5+
     &                    z*(1.d0/7+z*(1.d0/9+z/11)))))
      else if(r.gt.0.9d0)then
        qpdecay=c*(dlog((b/a)*((1.d0+ta)/(1.d0+tb)))-dt)
      else
        qpdecay=c*(atanh(r)-dt)
      endif
      end

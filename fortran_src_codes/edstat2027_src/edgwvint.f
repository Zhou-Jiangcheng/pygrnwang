        subroutine edgwvint(u,r,nr,srate,lambda,mu,itty,isrc,full)
        implicit none
c
c	First implemented in Potsdam, Feb, 1999
c	Last modified: Potsdam, Nov, 2001, by R. Wang
c
        integer nr,itty,isrc
        logical full,force
        double precision, parameter :: cut=1.d-13,tol=1.d-15
        double precision srate,lambda,mu
c
	include 'edgglobal.h'
c
        double precision r(nrmax)
        double precision u(10,nrmax)
c
c       Taylor coefficients for J_m, initialized once per source type.
        double precision bt(0:10,8:maxbess)
        common /bessels/ bt
c
        double precision eps,eps0
        data eps,eps0/1.0d-08,1.0d-03/
	double precision pi,pi2
	data pi,pi2/3.14159265358979d0,6.28318530717959d0/
c
        integer lp,nno(nzmax)
        double precision hp(nzmax)
        common /sublayer/ hp,lp,nno
c
c       zrec: receiver depth
c       lzrec: sublayer no of receiver
c
        integer lzrec
        double precision zrec
        common /receiver/ zrec,lzrec
c
c       model parameter:
c       n0: number of model layers
c
        integer n0
        double precision h(lmax),ro(lmax),vp(lmax),vs(lmax)
        common /model/ h,ro,vp,vs,n0
c
c       source parameters
c
        integer ls,ms,ics
        integer kpower(6)
        double precision zs,r0
        double precision sfct(6)
        common /source/ zs,r0,sfct,ls,ms,ics,kpower
c
c       parameters for hankel integrations
c
        integer i,ir,ir1,ncall,ik,nk,nx
        double precision k,k0,klimit,dk,x
        double precision cs,fps,fsh,fac,yabs,dyabs,ymax
        double precision y(6),y0(6),u0(6),uk0(6),bs(3),bs1(3)
	double precision r00(nrmax)
        logical ps,sh,analytic
c       Replace the first six midpoints with eight off-grid
c       nodes. Their moments through degree 15 are B_(p+1)(6.5)/(p+1)
c       so the remaining midpoint sum has no low-order endpoint terms.
        double precision node(8),weight(8),step
        data node/
     &   .054646399127982733d0,.32834386021381517d0,
     &   .86584487821958622d0,1.6250603796702444d0,
     &   2.5293761528663666d0,3.5039212735505589d0,
     &   4.5002188171165933d0,5.5000027097134673d0/
        data weight/
     &   .14747013687579292d0,.40725118882264573d0,
     &   .65970878981084722d0,.84540432346702931d0,
     &   .95029204406533724d0,.99064996175761636d0,
     &   .99923877766930904d0,.99998477753142218d0/
        integer j,ib,ie,block,nsum
        double precision t2,ev,od,de,dodd
        double precision h0,jm,jp,mx,kr
c
c	ics = 1  when the azmuth-factor is cos(ms*theta) for poloidal mode
c	         (psv) and sin(ms*theta) for the toroidal mode (sh);
c	ics = -1 otherwise.
c
        cs=dble(ics)
	fps=0.d0
	do i=1,4
	  fps=fps+dabs(sfct(i))
	enddo
	if(fps.gt.0.d0)then
	  ps=.true.
	else
	  ps=.false.
	endif
	fsh=0.d0
	do i=5,6
	  fsh=fsh+dabs(sfct(i))
	enddo
	if(fsh.gt.0.d0)then
	  sh=.true.
	else
	  sh=.false.
	endif
c
c	u: 1=uz, 2=ur, 3=ut, 4=ezz, 5=err, 6=ett, 7=ezr, 8=ert, 9=etz
c	  10=duz/dr
c	NOTE: uz, ur, ezz, err, ett, ezr duz/dr have the same azimuth-factor
c	      as the poloidal mode (p-sv);
c	      ut, ert and etz have the same azimuth-factor as the
c	      toroidal mode (sh);
c
        do ir=1,nr
	  r00(ir)=dmax1(r0,1.0d-02*dabs(zs-zrec),1.0d-02*r(ir))
c         The FULL kernel converges to a point as the grid is refined.
c         Retain a small range-based taper for long oscillatory tails.
          if(full)r00(ir)=max(r0,1.d-3*r(ir))
          do i=1,10
            u(i,ir)=0.d0
          enddo
        enddo
	do i=1,6
	  u0(i)=0.d0
	  uk0(i)=0.d0
	enddo
	do i=1,6
	  y0(i)=0.d0
	enddo
c
c	determine wavenumber limit
c
c	determine limits of y(i), i=1,...,6
c
        ncall=0
c       The constant high-k moment asymptote is invalid for
c       forces. Integrate their Gaussian-regularized spectra.
        force=isrc.ge.4
c       A small displacement tail can still dominate a far-field
c       stress after cancellation of the oscillatory Hankel sum.
        if(zs.eq.zrec.and..not.force)then
	  k0=eps0*pi2/(r0+dabs(zs-zrec)+r(nr))
          ymax=0.d0
10        yabs=0.d0
          call edgkern(y,k0,ps,sh,tol)
          ncall=ncall+1
          do i=1,5,2
            yabs=yabs+y(i)*y(i)
          enddo
	  yabs=k0*dsqrt(k0*yabs)*dexp(-(k0*r0)**2)
	  ymax=dmax1(ymax,yabs)
          if(yabs.gt.eps0*ymax)then
            k0=1.25d0*k0
            goto 10
          endif
c
	  analytic=.true.
c
	  k=eps0*pi2/(r0+dabs(zs-zrec)+r(nr))
20	  call edgkern(y,k,ps,sh,tol)
          ncall=ncall+1
	  do i=2,6,2
	    y(i)=y(i)/(k*mu)
	  enddo
	  yabs=0.d0
	  dyabs=0.d0
	  do i=1,6
	    yabs=yabs+y(i)**2
	    dyabs=dyabs+(y(i)-y0(i))**2
	    y0(i)=y(i)
	  enddo
c         A low-k plateau need not be the asymptotic half-space.
          if(dyabs.gt.eps*yabs.or.(full.and.k.lt.k0))then
	    if(k.ge.k0)then
	      analytic=.false.
	      do i=1,6
	        y0(i)=0.d0
	      enddo
	    else
	      k=1.25d0*k
	      goto 20
	    endif
	  endif
	  do i=2,6,2
	    y0(i)=y0(i)*mu
	  enddo
	else
	  analytic=.false.
	endif
c
	klimit=eps*pi2/(r0+dabs(zs-zrec)+r(nr))
        ymax=0.d0
30      yabs=0.d0
        call edgkern(y,klimit,ps,sh,tol)
        ncall=ncall+1
        do i=1,5,2
          yabs=yabs+(y(i)-y0(i))**2
        enddo
	yabs=klimit*dsqrt(klimit*yabs)*dexp(-(klimit*r00(1))**2)
	ymax=dmax1(ymax,yabs)
        if(yabs.gt.cut*ymax)then
          klimit=1.2d0*klimit
          goto 30
        endif
c
c       Avoid extra propagator calls for thinly sampled or complex
c       models. Within a block the largest radius sets the step.
        ir1=1
        if(r(1).eq.0.d0)ir1=2
        block=max(128*min(n0,8),(nr+7)/8)
        nsum=0
        do ib=1,nr,block
          ie=min(nr,ib+block-1)
          dk=pi2/(srate*(r00(1)+r(ie))+dabs(zs-zrec))
          nk=max(500,ceiling(klimit/dk))
          dk=klimit/dble(nk)
          nsum=nsum+nk+2
          do ik=1,nk+2
            step=dk
            if(ik.le.8)then
              k=node(ik)*dk
              step=weight(ik)*dk
            else
              k=(dble(ik)-2.5d0)*dk
            endif
            call edgkern(y,k,ps,sh,tol)
            if(analytic)then
              do i=1,5,2
                y(i)=y(i)-y0(i)
              enddo
              do i=2,6,2
                y(i)=y(i)-y0(i)*k
              enddo
            else if(ib.eq.1.and.ir1.eq.2)then
c           Accumulate the on-axis limits once, in the first block.
              fac=k*dexp(-(k*r00(1))**2)*step
              do i=1,6
                u0(i)=u0(i)+y(i)*fac
                uk0(i)=uk0(i)+y(i)*k*fac
              enddo
            endif
            fac=k*step*dexp(-(k*r00(1))**2)
            do ir=max(ib,ir1),ie
              kr=k*r00(ir)
c             Since a(r) >= .001*r, k*a <= 7 implies k*r <= 7000.
c             Both tapers are nondecreasing. The omitted Gaussian
c             factor beyond this point is smaller than exp(-49).
              if(kr.gt.7.d0)exit
              x=k*r(ir)
              if(x.lt.2.d0)then
                jm=bessel_jn(ms,x)
                mx=ms*jm/x
                jp=mx-bessel_jn(ms+1,x)
              else
                nx=int(4.d0*x+0.5d0)
                h0=x-0.25d0*nx
c               Evaluate even and odd powers in parallel. Differentiate
c               the same polynomial for J'_m and use m*J_m/x exactly.
                t2=h0*h0
                ev=bt(10,nx)
                od=bt(9,nx)
                de=10.d0*ev
                dodd=9.d0*od
                do j=8,2,-2
                  ev=ev*t2+bt(j,nx)
                  od=od*t2+bt(j-1,nx)
                  de=de*t2+j*bt(j,nx)
                  dodd=dodd*t2+(j-1)*bt(j-1,nx)
                enddo
                jm=bt(0,nx)+h0*(od+h0*ev)
                jp=dodd+h0*de
                mx=ms*jm/x
              endif
              if(r00(ir).gt.r00(1))fac=k*step*dexp(-kr*kr)
              bs(1)=fac*jm
              bs(2)=fac*jp
              bs(3)=fac*mx
c
c            u1-3 are displacement components:
c            u4 = normal stress: szz
c            u5 = surface strain: err+ett
c            u6 will be derived later
c            u7 = shear stress: szr
c            u8 = strain component: dut/dr - (dur/dt)/r + ut/r
c            u9 = shear stress: szt
c            u10 = tilt: duz/dr
c
              u(1,ir)=u(1,ir)+y(1)*bs(1)
              u(2,ir)=u(2,ir)+y(3)*bs(2)+cs*y(5)*bs(3)
              u(3,ir)=u(3,ir)-cs*y(3)*bs(3)-y(5)*bs(2)
              u(4,ir)=u(4,ir)+y(2)*bs(1)
              u(5,ir)=u(5,ir)-y(3)*k*bs(1)
              u(7,ir)=u(7,ir)+y(4)*bs(2)+cs*y(6)*bs(3)
              u(8,ir)=u(8,ir)+y(5)*k*bs(1)
              u(9,ir)=u(9,ir)-cs*y(4)*bs(3)-y(6)*bs(2)
              u(10,ir)=u(10,ir)+y(1)*k*bs(2)
            enddo
          enddo
        enddo
c       end of total integral
c
        if(itty.eq.1)then
          write(*,'(a,i7,a,i7)')'   wavenumber samples: ',
     &                          ncall+nsum,
     &                          ', really used: ',nsum
        endif
c
	if(ir1.eq.2.and..not.analytic)then
c
c	  for very small r including r=0
c
	  if(ms.eq.0)then
	    u(1,1)=u0(1)
	    u(4,1)=u0(2)
	    u(5,1)=-0.5d0*uk0(3)
	    u(6,1)=u(5,1)
	  else if(ms.eq.1)then
	    u(2,1)=0.5d0*(u0(3)+cs*u0(5))
	    u(3,1)=-0.5d0*(cs*u0(3)+u0(5))
	    u(7,1)=0.5d0*(u0(4)+cs*u0(6))
	    u(9,1)=-0.5d0*(cs*u0(4)+u0(6))
	    u(10,1)=0.5d0*uk0(1)
	  else if(ms.eq.2)then
	    u(5,1)=0.25d0*(uk0(3)+cs*uk0(5))
	    u(6,1)=-u(5,1)
	    u(8,1)=-0.25d0*(cs*uk0(3)+uk0(5))
	  endif
	endif
	do ir=ir1,nr
	  if(analytic)then
	    if(ms.eq.0)then
	      bs(1)=0.d0
	      bs(2)=-1.d0/r(ir)**2
	      bs(3)=0.d0
	      bs1(1)=-1.d0/r(ir)**3
	      bs1(2)=0.d0
	      bs1(3)=0.d0
	    else if(ms.eq.1)then
	      bs(1)=1.d0/r(ir)**2
	      bs(2)=-1.d0/r(ir)**2
	      bs(3)=1.d0/r(ir)**2
	      bs1(1)=0.d0
	      bs1(2)=-2.d0/r(ir)**3
	      bs1(3)=1.d0/r(ir)**3
	    else if(ms.eq.2)then
	      bs(1)=2.d0/r(ir)**2
	      bs(2)=-1.d0/r(ir)**2
	      bs(3)=2.d0/r(ir)**2
	      bs1(1)=3.d0/r(ir)**3
	      bs1(2)=-4.d0/r(ir)**3
	      bs1(3)=4.d0/r(ir)**3
	    endif
	    u(1,ir)=u(1,ir)+y0(1)*bs(1)
	    u(2,ir)=u(2,ir)+y0(3)*bs(2)+cs*y0(5)*bs(3)
	    u(3,ir)=u(3,ir)-y0(5)*bs(2)-cs*y0(3)*bs(3)
	    u(4,ir)=u(4,ir)+y0(2)*bs1(1)
	    u(5,ir)=u(5,ir)-y0(3)*bs1(1)
	    u(7,ir)=u(7,ir)+y0(4)*bs1(2)+cs*y0(6)*bs1(3)
	    u(8,ir)=u(8,ir)+y0(5)*bs1(1)
	    u(9,ir)=u(9,ir)-y0(6)*bs1(2)-cs*y0(4)*bs1(3)
	    u(10,ir)=u(10,ir)+y0(1)*bs1(2)
	  endif
c
c	  u6 is ett = ur/r + (dut/dt)/r
c
	  u(6,ir)=(u(2,ir)+cs*dble(ms)*u(3,ir))/r(ir)
c
c	  u5 now is err = u5(before) - ett
c
	  u(5,ir)=u(5,ir)-u(6,ir)
c
c	  u8 now is ert = 0.5 * u8(before) + (dur/dt)/r - ut/r
c	                = 0.5 * (dut/dr + (dur/dt)/r - ut/r)
c
	  u(8,ir)=0.5d0*u(8,ir)-(cs*dble(ms)*u(2,ir)+u(3,ir))/r(ir)
	enddo
	do ir=1,nr
	  u(4,ir)=(u(4,ir)-lambda*(u(5,ir)+u(6,ir)))/(lambda+2.d0*mu)
	  u(7,ir)=u(7,ir)/(2.d0*mu)
	  u(9,ir)=u(9,ir)/(2.d0*mu)
	enddo
c
        return
        end

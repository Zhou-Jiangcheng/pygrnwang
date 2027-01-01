      subroutine transfs2t(nf,nr,df,t0,dt,dtout,fi,shift,cy0,samples,
     &                     cswap,dswap,iof,ntcutout,rname,outfile,binary)
      use iso_fortran_env, only: real32
      implicit none
c
      integer*4 nf,nr,iof,ntcutout
      real*8 df,t0,dt,dtout,fi
      logical,intent(in) :: binary
      real*8 shift(nr),dswap(4*nf),samples(ntcutout,merge(1,nr,binary))
      complex*16 cy0(nf,nr),cswap(2*nf)
      character*10 rname(nr)
      character*(*) outfile
c
      real*8 PI2
      data PI2/6.28318530717959d0/
c
      integer*4 ir,lf,mf,it,itout,col
      real*8 t,value,previous,integral,a,b
      complex*16 s
c
      if(iof.lt.0.or.iof.gt.2)error stop 'Bad time operation'
      if(binary)then
c       Replace the final .dat only. Stream access omits record markers.
        open(20,file=outfile(:len_trim(outfile)-4)//'.bin',
     &       action='write',access='stream',form='unformatted',status='replace')
      endif
      do ir=1,nr
        do lf=1,nf
          s=dcmplx(-fi,dble(lf-1)*df)*dcmplx(PI2*shift(ir),0.d0)
          cswap(lf)=cy0(lf,ir)*cdexp(s)
        enddo
c       Complete the Hermitian spectrum. DC is stored at index 1
c       and the Nyquist bin at nf+1 is set to zero.
        mf=1
        do lf=2*nf,nf+2,-1
          mf=mf+1
          cswap(lf)=dconjg(cswap(mf))
        enddo
        cswap(nf+1)=(0.d0,0.d0)
c
c       convention for Fourier transform:
c       f(t)=\int F(f) exp(i2\pi f t) df
c
        call four1w(cswap,dswap,2*nf,+1)
c
c       The inverse FFT is unnormalized. The factor df supplies
c       the integration weight and the exponential removes damping.
        do lf=1,2*nf
          t=dble(lf-1)*dt
          cswap(lf)=cswap(lf)*dcmplx(dexp(-PI2*fi*t)*df,0.d0)
        enddo
c
c       Keep the original sampling convention: the first interpolated
c       value is at dtout, while its output time label is t0.
        col=merge(1,ir,binary)
        integral=0.d0
        previous=0.d0
        do itout=1,ntcutout
          t=dble(itout)*dtout
          it=1+idint(t/dt)
          if(it.ge.2*nf)then
            value=dreal(cswap(2*nf))
          else
            b=dmod(t,dt)/dt
            a=1.d0-b
            value=a*dreal(cswap(it))+b*dreal(cswap(it+1))
          endif
c         Integrate or differentiate before rounding the final sample.
          select case(iof)
          case(0)
            samples(itout,col)=integral
            integral=integral+value*dtout
          case(1)
            samples(itout,col)=value
          case(2)
            if(itout.eq.1)previous=value
            samples(itout,col)=(value-previous)/dtout
            previous=value
          end select
        enddo
c       One contiguous, headerless trace per station, in input order.
        if(binary)write(20)real(samples(:,1),real32)
      enddo
c
      if(.not.binary)then
        open(20,file=outfile,action='write',status='replace')
        write(20,'(a16,$)')' TIME           '
        do ir=1,nr-1
          write(20,'(a16,$)')rname(ir)
        enddo
        write(20,'(a16)')rname(nr)
        do itout=1,ntcutout
          t=t0+dble(itout-1)*dtout
          write(20,1000)real(t,real32),real(samples(itout,:),real32)
        enddo
      endif
      close(20)
c     Nine significant digits round-trip binary32.
 1000 format(*(1x,es15.8e2))
      return
      end

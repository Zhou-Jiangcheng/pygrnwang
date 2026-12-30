      subroutine transfs2t(nf,nr,df,t0,dt,dtout,fi,shift,cy0,cy,
     &                     cswap,dswap,iof,ntcutout,rname,y0,y,outfile)
      implicit none
c
      integer*4 nf,nr,iof,ntcutout
      real*8 df,t0,dt,dtout,fi
      real*8 shift(nr),dswap(4*nf),y0(nr),y(nr)
      complex*16 cy0(nf,nr),cy(nf,nr),cswap(2*nf)
      character*10 rname(nr)
      character*160 outfile
c
      real*8 PI2
      data PI2/6.28318530717959d0/
c
      integer*4 ir,lf,mf,it,itout
      real*8 t,u,v,b
      complex*16 s
c
      if(iof.lt.0.or.iof.gt.2)then
        stop ' Error in transfs2t: bad iof value!'
      endif
      if(ntcutout.lt.1.or.ntcutout.gt.2*nf)then
        stop ' Error in transfs2t: output exceeds FFT record!'
      endif
      do ir=1,nr
        do lf=1,nf
          s=dcmplx(-fi,dble(lf-1)*df)*dcmplx(PI2*shift(ir),0.d0)
          cswap(lf)=cy0(lf,ir)*cdexp(s)
        enddo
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
        do lf=1,2*nf
          t=dble(lf-1)*dt
          cswap(lf)=cswap(lf)*dcmplx(dexp(-PI2*fi*t)*df,0.d0)
        enddo
c
c       Sample k at k*dtout, starting at k=0, as in SPGRN.
c       Use the same quotient for the index and fraction. DMOD
c       can return nearly dt when t/dt rounds to an integer.
        do itout=1,ntcutout
          u=dble(itout-1)*dtout/dt
          it=1+idint(u)
          if(it.ge.2*nf)then
            v=dreal(cswap(2*nf))
          else
            b=u-dble(it-1)
            v=(1.d0-b)*dreal(cswap(it))+b*dreal(cswap(it+1))
          endif
c         Pack successive real samples into the two parts of cy.
          lf=(itout+1)/2
          if(mod(itout,2).eq.1)then
            cy(lf,ir)=dcmplx(v,0.d0)
          else
            cy(lf,ir)=dcmplx(dreal(cy(lf,ir)),v)
          endif
        enddo
      enddo
c
      open(20,file=outfile,status='unknown')
      write(20,'(a,$)')' TIME       '
      do ir=1,nr-1
        write(20,'(a16,$)')rname(ir)
      enddo
      write(20,'(a16)')rname(nr)
c     All observables use the same sample and time label.
c     Integral starts at zero and uses right endpoints. The first
c     backward difference is zero because no prior sample exists.
      do ir=1,nr
        y(ir)=0.d0
        y0(ir)=dreal(cy(1,ir))
      enddo
      do it=1,ntcutout
        t=t0+dble(it-1)*dtout
        lf=(it+1)/2
        do ir=1,nr
          if(mod(it,2).eq.1)then
            v=dreal(cy(lf,ir))
          else
            v=dimag(cy(lf,ir))
          endif
          if(iof.eq.0)then
            if(it.gt.1)y(ir)=y(ir)+v*dtout
          else if(iof.eq.1)then
            y(ir)=v
          else
            y(ir)=(v-y0(ir))/dtout
            y0(ir)=v
          endif
        enddo
        write(20,'(f12.3,$)')t
        do ir=1,nr-1
          write(20,'(E16.8,$)')y(ir)
        enddo
        write(20,'(E16.8)')y(nr)
      enddo
      close(20)
      return
      end
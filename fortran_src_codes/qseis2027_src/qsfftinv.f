      subroutine qsfftinv(icmp,istp,spec,binstem)
      implicit none
c
      integer*4 icmp,istp
      character*(*) binstem
c
      include 'qsglobal.h'
      complex*16,intent(in) :: spec(nf,nr)
c
      integer*4 lf,mf,ir,j,it,ierr
      integer*4 nslot,slot,used,dot
      integer*8 offset
      character*24 binfile
      character*7 disposition
      real*4,allocatable,save :: block(:,:)
      real*8 t,pi,pi2,slw0,omi
      real*8 y0(nr),y(nr)
      real*8,allocatable,save :: f(:)
      complex*16 s
      complex*16,allocatable,save :: cy(:,:),wvf(:)
c
c     All depths, sources and components use the same sampling grid.
      if(.not.allocated(cy))then
        allocate(cy(2*nf,nr),wvf(nf),f(nf),stat=ierr)
        if(ierr.ne.0)error stop 'Cannot allocate FFT workspace'
        do lf=1,nf
          f(lf)=dble(lf-1)*df
        enddo
      endif
c
      pi=4.d0*datan(1.d0)
      pi2=2.d0*pi
c
      if(v0.gt.0.d0)then
        slw0=1.d0/v0
      else
        slw0=0.d0
      endif
c
      if(binstem.ne.' ')then
c       Each distance holds just the enabled bases for this component.
c       Axisymmetric sources have no toroidal entries.
        nslot=count(fsel(icmp,1:6).eq.1)
        slot=count(fsel(icmp,1:istp-1).eq.1)
        dot=index(outfile(icmp,istp),'.',back=.true.)
        binfile=trim(binstem)//'_'//trim(outfile(icmp,istp)(dot+1:))
     &          //'.bin'
        disposition='old'
        if(slot.eq.0)then
          disposition='replace'
          print *,' Output: '//trim(binfile)
        endif
        if(.not.allocated(block))then
          allocate(block(min(nt,4096),nr),stat=ierr)
          if(ierr.ne.0)error stop 'Cannot allocate output block'
        endif
      else
        print *,' Output: '//outfile(icmp,istp)(1:flen(icmp,istp))
      endif
      cy(1:nf,:)=spec
c
      if(v0.gt.0.d0.or.dabs(tstart).gt.0.d0)then
c
c       for time reduction
c
        do lf=1,nf
          do ir=1,nr
            s=dcmplx(-fi,f(lf))
     &         *dcmplx(2.d0*pi*(tstart+r(ir)*slw0),0.d0)
            cy(lf,ir)=cy(lf,ir)*cdexp(s)
          enddo
        enddo
      endif
c
c     seismometer filtering
c
      if(cdabs(asm).ne.1.d0)then
        do lf=1,nf
          do ir=1,nr
            cy(lf,ir)=asm*cy(lf,ir)
          enddo
        enddo
      endif
c
      if(nroot+npole.gt.0)then
        do lf=1,nf
          s=dcmplx(-2.d0*pi*fi,2.d0*pi*f(lf))
          do ir=1,nr
            do j=1,nroot
              cy(lf,ir)=cy(lf,ir)*(s-root(j))
            enddo
            do j=1,npole
              cy(lf,ir)=cy(lf,ir)/(s-pole(j))
            enddo
          enddo
        enddo
      endif
c
c     muliplication with wavelet spectrum
c
      if(iexist.ne.1)then
        call qswavelet(wvf,nf)
        iexist=1
      endif
      do lf=1,nf
        do ir=1,nr
          cy(lf,ir)=cy(lf,ir)*wvf(lf)
        enddo
      enddo
c
c     Eq. (40): reflect positive frequencies and set Nyquist to zero.
      mf=1
      do lf=2*nf,nf+2,-1
        mf=mf+1
        do ir=1,nr
          cy(lf,ir)=dconjg(cy(mf,ir))
        enddo
      enddo
      do ir=1,nr
        cy(nf+1,ir)=(0.d0,0.d0)
      enddo
c
c     convention for Fourier transform:
c     f(t)=\int F(f) exp(i2\pi f t) df
c
      do ir=1,nr
        call four1(cy(1,ir),2*nf,+1)
      enddo
c
      if(binstem.ne.' ')then
        open(20,file=binfile,status=disposition,action='write',
     &       access='stream',form='unformatted')
        used=0
      else
        open(20,file=outfile(icmp,istp),status='replace')
        call qsputheader(20,icmp)
      endif
c
      do ir=1,nr
        y0(ir)=0.d0
      enddo
      omi=2.d0*pi*fi
      do it=1,nt
        t=dble(it-1)*dt
        do ir=1,nr
          y(ir)=df*dreal(cy(it,ir))*dexp(-omi*t)
        enddo
        if(wdeg.eq.2)then
          do ir=1,nr
            y(ir)=y0(ir)+y(ir)*dt
            y0(ir)=y(ir)
          enddo
        endif
        if(binstem.ne.' ')then
c         Stream positions are one-based bytes. Use 64-bit arithmetic
c         even for small FFTs when many distances share a file.
          used=used+1
          block(used,:)=real(y,4)
          if(used.eq.size(block,1).or.it.eq.nt)then
            do ir=1,nr
              offset=((int(ir-1,8)*nslot+slot)*nt+it-used)*4_8
              write(20,pos=offset+1_8)block(1:used,ir)
            enddo
            used=0
          endif
        else
          call qsputrow(20,real(t+tstart,4),real(y,4),nr)
        endif
      enddo
      close(20)
      return
      end
c
      subroutine qsputheader(unit,icmp)
      implicit none
      include 'qsglobal.h'
      integer*4 unit,icmp,ir
c     Use the same field width for the header and the data below.
      write(unit,'(a18,*(12x,a1,a1,a4))')'T_sec',
     &        (varbtxt,comptxt(icmp),rcvtxt(ir),ir=1,nr)
      end
c
      subroutine qsputrow(unit,t,y,n)
      implicit none
      integer*4 unit,n
      real*4 t,y(n)
c     Nine significant digits round-trip finite binary32 values.
c     Write a whole row, including time, in one formatted operation.
      write(unit,'(*(1x,es17.8e3))',round='nearest')t,y
      end

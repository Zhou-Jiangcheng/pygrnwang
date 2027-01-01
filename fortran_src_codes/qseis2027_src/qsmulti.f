      subroutine qsmulti(y,f,k)
      implicit none
c
c     Common model and full wavefield, without path or site filters.
c     For each (f,k) propagate from both boundaries to the source.
c     A saved step maps coefficients at the next node (nearer the
c     source) to the local basis. Compose these maps in reverse order
c     instead of renormalizing every receiver at every layer.
c
      include 'qsglobal.h'
      real*8 f,k
      complex*16 y(6,6,ndepth)
      integer*4 l,m,n,idir,first,last,lo,hi,iz,ia,ib,i,j,key
      logical*4 dynamic,want(nzmax),okp,okt
      real*8 hstep
      complex*16 ck,pwave,swave,cfac
      complex*16 p(4,2),c0(4,2),c1(4,2),orth(2,2)
      complex*16 t(2),hk(2,2),coef(4,4),b(4,6),ts(2,2),bt(2,6)
      complex*16 pbase(4,2,nzmax),tbase(2,nzmax)
      complex*16 step(2,2,nzmax),decay(nzmax)
      complex*16 zero,one
      parameter(zero=(0.d0,0.d0),one=(1.d0,0.d0))
c
      call qswaveno(f,k)
      ck=dcmplx(k,0.d0)
      want(1:lp)=.false.
      lo=ls
      hi=ls
      do iz=1,ndepth
        l=izrec(iz)
        want(l)=.true.
        lo=min(lo,l)
        hi=max(hi,l)
      enddo
c
c     idir = +1 from the surface, -1 from the half-space.
c     ia and ia+2 select the P and SV rows used for normalization.
c
      do idir=1,-1,-2
        if(idir.eq.1)then
          first=1
          ia=1
          ib=2
        else
          first=lp
          ia=2
          ib=1
        endif
        n=nno(first)
        if(idir.eq.1.and.isurf.eq.0)then
          p=zero
          p(1,1)=one
          if(vpair.gt.0.d0)p(2,1)=-accair/kpair
          p(3,2)=one
          t(2)=zero
        else
          p(1,1)=idir*kp(n)
          p(2,1)=wa(n)
          p(3,1)=ck
          p(4,1)=idir*wb(n)*kp(n)
          p(1,2)=ck
          p(2,2)=idir*wb(n)*ks(n)
          p(3,2)=idir*ks(n)
          p(4,2)=wa(n)
          t(2)=idir*cmu(n)*ks(n)
          if(idir.eq.-1.and..not.sh(first))t(2)=zero
        endif
        t(1)=one
c
        do l=first,ls-idir,idir
          m=min(l,l+idir)
          n=nno(m)
          hstep=idir*hp(m)
          dynamic=isurf.ne.0.or.cdabs(kp(n)-ks(n)).gt.0.1d0*k
     &        .or.cdabs(kp(n)-ks(n))*hp(m).gt.0.1d0
     &        .or..not.(svup(m).and.svdw(m))
          call qsve2am(n,ck,0.d0,dynamic,p,c0,2,.false.)
          pwave=cdexp(-kp(n)*dcmplx(hp(m),0.d0))
          swave=cdexp(-ks(n)*dcmplx(hp(m),0.d0))
          cfac=one/(c0(ia+2,2)*c0(ia,1)-c0(ia,2)*c0(ia+2,1))
          orth(1,1)=c0(ia+2,2)*cfac
          orth(1,2)=-c0(ia,2)*cfac
          orth(2,1)=-c0(ia+2,1)*cfac
          orth(2,2)=c0(ia,1)*cfac
c         Eq. (16): normalize the two growing rows before applying decay.
          c1=matmul(c0,orth)
c
c         With partial filters off, both SV directions are masked
c         together in fluid layers. Keep the receiver-side projection
c         separate from the basis propagated towards the source.
c
          if(.not.svup(m))then
            c1(ib,2)=zero
            c1(ib+2,:)=zero
            orth(:,2)=zero
          endif
          if(l.ge.lo.and.l.le.hi)then
            step(:,1,l)=orth(:,1)*pwave
            step(:,2,l)=orth(:,2)*swave
            decay(l)=swave
            if(want(l))then
              pbase(:,:,l)=matmul(p,step(:,:,l))
              if(.not.svup(m))then
                call qsve2am(n,ck,0.d0,dynamic,pbase(1,1,l),
     &                       c0,2,.false.)
                c0(ib+2,:)=zero
                call qsam2ve(n,ck,0.d0,dynamic,pbase(1,1,l),
     &                       c0,2,.false.)
              endif
              if(calsh)tbase(:,l)=t*swave
            endif
          endif
c
          c1(ia+2,1)=zero
          c1(ia,2)=zero
          c1(ib,1)=c1(ib,1)*pwave*pwave
          c1(ib+2,1)=c1(ib+2,1)*pwave*swave
          c1(ib,2)=c1(ib,2)*swave*pwave
          c1(ib+2,2)=c1(ib+2,2)*swave*swave
          call qsam2ve(n,ck,hstep,dynamic,p,c1,2,.false.)
          if(calsh)then
            call qshksh(hk,hstep,n,.false.)
            t=matmul(hk,t)
          endif
        enddo
c
c       As in qspsv and qssh, an equal-depth receiver uses the
c       source's upper limit, even if it is also a model interface.
c
        if(idir.eq.1)then
          coef(:,1:2)=p
          ts(:,1)=t
          pbase(:,:,ls)=p
          tbase(:,ls)=t
        else
          coef(:,3:4)=-p
          ts(:,2)=-t
        endif
      enddo
c
c     Match the source jumps once for all six source mechanisms.
c
      do j=1,6
        do i=1,4
          b(i,j)=dcmplx(sfct0(i,j)+k*sfct1(i,j),0.d0)
        enddo
      enddo
      call cdgemp(coef,b,4,6,0.d0,key)
      okp=key.ne.0
      if(.not.okp)then
        print *,'warning in qsmulti: P-SV source match failed'
        y(1:4,:,:)=zero
      endif
      okt=.false.
      if(calsh)then
        do j=1,6
          do i=1,2
            bt(i,j)=dcmplx(sfct0(i+4,j)+k*sfct1(i+4,j),0.d0)
          enddo
        enddo
        call cdgemp(ts,bt,2,6,0.d0,key)
        okt=key.ne.0
        if(.not.okt)print *,'warning in qsmulti: SH match failed'
      endif
      if(.not.okt)y(5:6,:,:)=zero
c
c     A receiver basis already includes its own step. Accumulate
c     the remaining steps towards each boundary, stopping before
c     the outermost receiver. No inverse or growing exponential.
c
      do idir=1,-1,-2
        last=lo
        if(idir.eq.-1)last=hi
        do l=ls-2*idir,last+idir,-idir
c         Eq. (22): multiplication order follows the receiver-to-source path.
          step(:,:,l)=matmul(step(:,:,l),step(:,:,l+idir))
          decay(l)=decay(l)*decay(l+idir)
        enddo
      enddo
c
c     Gather in input order, including repeated receiver indices.
c
      do iz=1,ndepth
        l=izrec(iz)
        if(l.le.ls)then
          m=l+1
          ia=1
          ib=1
        else
          m=l-1
          ia=3
          ib=2
        endif
        if(iabs(l-ls).gt.1)then
          p=matmul(pbase(:,:,l),step(:,:,m))
          if(calsh)t=tbase(:,l)*decay(m)
        else
          p=pbase(:,:,l)
          if(calsh)t=tbase(:,l)
        endif
        if(okp)y(1:4,:,iz)=matmul(p,b(ia:ia+1,:))
        if(okt)then
          do j=1,6
            y(5:6,j,iz)=bt(ib,j)*t
          enddo
        endif
      enddo
      return
      end

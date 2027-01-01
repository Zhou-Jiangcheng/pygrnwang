      subroutine qswvint(span,bank,ich,nch,idx)
      implicit none
      include 'qsglobal.h'
      integer*4 nch,ich(19,6),idx(ndepth)
      integer*4 ncache,slot(nr,ndepth)
      real*8,allocatable :: bsj(:,:,:),window(:)
      real*8 span
      complex*16 bank(nf,nr,nch,ndepth)
c
c     Limit the wavefield cache to a block plus difference stencils.
      integer*4,parameter :: block=512
      integer*4 id,lo,hi,first,last,lower(ndepth),upper(ndepth)
      integer*4 ik,istp,lf,lf1,i,ir,nbsj,nrs,nrr,overlap
      logical active(6)
      real*8 pi,pi2,dk,fcut,f,rr,rs,delta,fac,k
      real*8 cut0(4,ndepth),cutf(4,ndepth),cut(4,ndepth)
      complex*16,allocatable :: field(:,:,:,:),accum(:,:,:,:)
      complex*16,allocatable :: y(:,:,:),y0(:,:,:),swap(:)
      complex*16 c2dk,cdk2,cfac,cics(6),cm2(9,6)
c
      complex*16 c1,c2,c3
      data c1,c2,c3/(1.d0,0.d0),(2.d0,0.d0),(3.d0,0.d0)/
c
c     ics = 1  when the azmuth-factor is cos(ms*theta) for poloidal mode
c             (psv) and sin(ms*theta) for the toroidal mode (sh);
c     ics = -1 otherwise.
c
c     A separate receiver model is matched at its base, which can
c     be at source depth even when the receiver itself is not.
      if(ndtrans.gt.0)then
        do id=1,ndepth
          if(zrec(id).eq.zs.and.any(ranges(1:nr,idx(id)).eq.0.d0))
     &      error stop 'Zero range at source-depth matching plane: use ndtrans=0'
        enddo
      endif
      active=any(ich.gt.0,dim=1)
      pi=4.d0*datan(1.d0)
      pi2=2.d0*pi
c
      do istp=1,6
        cics(istp)=dcmplx(dble(ics(istp)),0.d0)
        cm2(1,istp)=dcmplx(dble(ms(istp)**2),0.d0)
        cm2(2,istp)=dcmplx(dble((ms(istp)-1)**2),0.d0)
        cm2(3,istp)=dcmplx(dble((ms(istp)+1)**2),0.d0)
        cm2(4,istp)=cm2(1,istp)
        cm2(5,istp)=dcmplx(dble(ms(istp)**2),0.d0)
        cm2(6,istp)=dcmplx(dble((ms(istp)-1)**2),0.d0)
        cm2(7,istp)=dcmplx(dble((ms(istp)+1)**2),0.d0)
        cm2(8,istp)=cm2(1,istp)
        cm2(9,istp)=cm2(1,istp)
      enddo
c
      fcut=dble(nf)*df
      dk=pi/span
      c2dk=dcmplx(2.d0*dk,0.d0)
      cdk2=dcmplx(dk*dk,0.d0)
      cut0=0.d0
      cutf=0.d0
      if(fullwave)then
        call estimate_limits
        lf1=1
      else
        do id=1,ndepth
          cutf(:,id)=pi2*fcut*slw
        enddo
        lf1=2
      endif
      nbsj=2+int(maxval(cutf(4,:))/dk)+ndtrans
      if(nbsj.gt.nbsjmax)error stop 'Increase nbsjmax'
c     All receivers share the physical footprint. Evaluate the
c     signed disk transform once, including the difference halo.
      if(srcwindow.ge.2)then
        allocate(window(nbsj))
        do ik=1,nbsj
          k=dble(ik)*dk*srcwidth
          if(srcwindow.eq.2)then
            window(ik)=dexp(-0.5d0*k**2)
          else if(k.lt.1.d-3)then
            window(ik)=1.d0-k**2/8.d0+k**4/192.d0
          else
            window(ik)=2.d0*bessel_j1(k)/k
          endif
        enddo
      endif
      call cache_bessel
      allocate(field(6,6,ndepth,block+2*ndtrans))
      allocate(y(9,6,nbsj),y0(9,6,nbsj),swap(nbsj))
      allocate(accum(19,nr,6,ndepth))
      if(lf1.eq.2)bank(1,:,:,:)=(0.d0,0.d0)
      do lf=lf1,nf
        f=dble(lf-1)*df
        call qsqmodel(f)
        cut=cut0+(cutf-cut0)*dsqrt(f**2+(pi*fi)**2)/fcut
        do id=1,ndepth
          upper(id)=min(2+int(cut(4,id)/dk),nbsj-ndtrans,
     &                  2+int(cutf(4,id)/dk))
          lower(id)=min(1+int(cut(1,id)/dk),upper(id))+ndtrans
        enddo
        accum=(0.d0,0.d0)
        do lo=minval(lower),maxval(upper),block
          hi=min(lo+block-1,maxval(upper))
          first=lo-ndtrans
          last=hi+ndtrans
c         Reuse the overlap required by the wavenumber differences.
          overlap=0
          if(lo.gt.minval(lower).and.ndtrans.gt.0)then
            overlap=2*ndtrans
            field(:,:,:,1:overlap)=field(:,:,:,block+1:block+overlap)
          endif
          do ik=first+overlap,last
            k=dble(ik)*dk
            call kernel(field(1,1,1,ik-first+1),f,k)
          enddo
          do id=1,ndepth
            if(upper(id).lt.lo.or.lower(id).gt.hi)cycle
            call integrate(id,max(lo,lower(id)),min(hi,upper(id)),
     &                     cut(:,id),accum(1,1,1,id))
          enddo
        enddo
        do id=1,ndepth
          do istp=1,6
            do i=1,19
              if(ich(i,istp).gt.0)bank(lf,:,ich(i,istp),id)
     &                             =accum(i,:,istp,id)
            enddo
          enddo
        enddo
        write(*,'(i10,a,E13.6,a,i7)')lf,'.',f,
     &    'Hz: slowness samples = ',1+maxval(upper)-minval(lower)
      enddo
c
      if(iflat.eq.1)then
        rs=rr0*dexp(-zs/rr0)
        nrs=5-ndens
        nrr=3-ndens
        do id=1,ndepth
          rr=rr0*dexp(-zrec(id)/rr0)
          if(n0rs.gt.0)rr=rr0*dexp(-zrrs/rr0)
          do ir=1,nr
            fac=1.d0
            if(ranges(ir,idx(id)).gt.0.d0)then
              delta=ranges(ir,idx(id))/rr0
              fac=delta/dsin(delta)
            endif
            cfac=dcmplx(dsqrt((rr0/rr)**nrr*(rr0/rs)**nrs*fac),0.d0)
            bank(:,ir,:,id)=bank(:,ir,:,id)*cfac
          enddo
        enddo
      endif
c
      contains
c
      subroutine cache_bessel
c     Reuse equal distances across depths within each trace column.
c     Cache at most 256 MiB. Higher wavenumbers are evaluated on demand.
      integer*4 col,iz,j,ik,prev,nslot
      real*8 dist(nr*ndepth),d
      nslot=0
      do col=1,nr
        prev=nslot
        do iz=1,ndepth
          d=ranges(col,idx(iz))
          do j=prev+1,nslot
            if(dist(j).eq.d)exit
          enddo
          if(j.gt.nslot)then
            nslot=j
            dist(j)=d
          endif
          slot(col,iz)=j
        enddo
      enddo
      ncache=min(nbsj,256*1024*1024/(5*8*nslot))
      allocate(bsj(-1:3,ncache,nslot))
      do j=1,nslot
        do ik=1,ncache
          call qsbsj(dble(ik)*dk*dist(j),bsj(:,ik,j))
        enddo
      enddo
      end subroutine
c
      subroutine kernel(resp,freq,waveno)
      complex*16 resp(6,6,ndepth)
      real*8 freq,waveno
      if(ndepth.eq.1)then
        call qskern(resp(1,1,1),freq,waveno)
      else
        call qsmulti(resp,freq,waveno)
      endif
      end subroutine
c
      subroutine estimate_limits
c     Preserve the original two searches, including the zero-frequency
c     material model in the second probe. Each receiver starts the
c     second search at its own first cutoff and stops independently.
      integer*4 pass,j,m,ii,it,limit,start(ndepth)
      real*8 freq,wave,amp,peak(ndepth),rad(ndepth)
      complex*16 resp(6,6,ndepth)
      logical finished(ndepth)
      call qsqmodel(0.d0)
      start=1
      do pass=1,2
        freq=0.d0
        limit=nk0max
        if(pass.eq.2)then
          freq=fcut
          limit=(nbsjmax+nk0max)/2
        endif
        rad=dsqrt((zrec(1:ndepth)-zs)**2+ranges(1,idx)**2)
        if(pass.eq.2)rad=min(rad,vp(nno(ls))/(freq+df))
        rad=rd2r*rad
c       Use the unwindowed cutoff for a disk. A zero of J1 inside
c       the band is not a bound on the oscillatory tail.
        if(srcwindow.eq.2)rad=srcwidth
        peak=0.d0
        finished=.false.
        do m=minval(start),limit
          wave=dble(m)*dk
          call kernel(resp,freq,wave)
          do j=1,ndepth
            if(finished(j).or.m.lt.start(j))cycle
            amp=0.d0
            do it=1,4
              do ii=1,3
                amp=amp+cdabs(resp(2*ii-1,it,j))**2
              enddo
            enddo
            amp=dsqrt(amp)*wave*dexp(-0.5d0*(wave*rad(j))**2)
            peak(j)=max(peak(j),amp)
            if(amp.gt.epswv*peak(j).and.amp.gt.0.d0.and.
     &         m.lt.limit)cycle
            finished(j)=.true.
            if(pass.eq.1)then
              start(j)=m
              cut0(3:4,j)=(/0.8d0*wave,wave/)
            else
              cutf(3:4,j)=(/0.8d0*wave,wave/)
            endif
          enddo
          if(all(finished))exit
        enddo
      enddo
      end subroutine
c
      subroutine integrate(iz,nk1,nk2,kcut,g)
      integer*4 iz,nk1,nk2,ik,ik1,ik2,idtrans,istp,ir,i,nrec
      real*8 kcut(4),k,zdis,wvlen,rdisk,geom,taper,gauss
      real*8 dist,bj(-1:3)
      complex*16 g(19,nr,6),cy(6,6),yb(11),jmm1,jm0,jmp1
      complex*16 axis_tt,axis_rr,axis_rt
      complex*16 carec,cbrec,clar,cmur,cr,ck,ck2,czdis2,cm,cfac
      zdis=dabs(zrec(iz)-zs)
      czdis2=dcmplx(zdis*zdis,0.d0)
      wvlen=vp(nno(ls))/(f+df)
      nrec=nno(izrec(iz))
      carec=dcmplx(1.d0/(ro(nrec)*vp(nrec)**2),0.d0)
      cbrec=dcmplx(2.d0*(vs(nrec)/vp(nrec))**2,0.d0)
      cmur=dcmplx(ro(nrec)*vs(nrec)**2,0.d0)
      clar=dcmplx(ro(nrec)*vp(nrec)**2,0.d0)-2*cmur
      do ik=nk1-ndtrans,nk2+ndtrans
        ck=dcmplx(dble(ik)*dk,0.d0)
        cy=field(:,:,iz,ik-first+1)
        do istp=1,6
          if(.not.active(istp))cycle
c         Eq. (34): convert U,Z,V,X,W,S into nine cylindrical kernels.
          y0(1,istp,ik)=cy(1,istp)
          y0(2,istp,ik)=( cy(3,istp)+cics(istp)*cy(5,istp))/c2
          y0(3,istp,ik)=( cy(3,istp)-cics(istp)*cy(5,istp))/c2
          y0(4,istp,ik)=carec*cy(2,istp)-cbrec*ck*cy(3,istp)
          y0(5,istp,ik)=cy(2,istp)
          y0(6,istp,ik)=( cy(4,istp)+cics(istp)*cy(6,istp))/c2
          y0(7,istp,ik)=( cy(4,istp)-cics(istp)*cy(6,istp))/c2
          y0(8,istp,ik)=ck*cy(3,istp)
          y0(9,istp,ik)=ck*cy(5,istp)
        enddo
      enddo
c
      do ir=1,nr
        dist=ranges(ir,idx(iz))
        geom=1.d0
        if(ndtrans.gt.0)geom=1.d0/(zdis*zdis+dist*dist)**ndtrans
        rdisk=rd2r*dmin1(dsqrt(zdis*zdis+dist*dist),wvlen)
        cr=dcmplx(dist,0.d0)
        ik1=nk1-ndtrans
        ik2=nk2+ndtrans
        do ik=ik1,ik2
          k=dble(ik)*dk
          if(srcwindow.ge.2)then
            gauss=window(ik)
          else
            gauss=dexp(-0.5d0*(k*rdisk)**2)
          endif
          do istp=1,6
            if(.not.active(istp))cycle
            do i=1,9
              y(i,istp,ik)=y0(i,istp,ik)*gauss
            enddo
          enddo
        enddo
c       Eq. (32): every centred difference consumes one point on each edge.
        do idtrans=1,ndtrans
          ik1=nk1-ndtrans+idtrans
          ik2=nk2+ndtrans-idtrans
          do istp=1,6
            if(.not.active(istp))cycle
            do i=1,9
              do ik=ik1-1,ik2+1
                swap(ik)=y(i,istp,ik)
              enddo
              do ik=ik1,ik2
                ck=dcmplx(dble(ik)*dk,0.d0)
                ck2=ck*ck
                y(i,istp,ik)=swap(ik)*(czdis2+cm2(i,istp)/ck2)
     &              -(swap(ik+1)-swap(ik-1))/c2dk/ck
     &              -(swap(ik+1)-c2*swap(ik)+swap(ik-1))/cdk2
              enddo
            enddo
          enddo
        enddo
c
        ik1=nk1
        ik2=nk2
        do ik=ik1,ik2
          k=dble(ik)*dk
          ck=dcmplx(k,0.d0)
          if(ik.le.ncache)then
            bj=bsj(:,ik,slot(ir,iz))
          else
            call qsbsj(k*dist,bj)
          endif
          cfac=dcmplx(k*dk
     &                 *taper(k,kcut(1),kcut(2),kcut(3),kcut(4)),0.d0)
c
          do istp=1,6
            if(.not.active(istp))cycle
            do i=1,9
              y(i,istp,ik)=y(i,istp,ik)*cfac
            enddo
            jmm1 = dcmplx(bj(ms(istp)-1)*geom,0.d0)
            jm0  = dcmplx(bj(ms(istp))*geom,0.d0)
            jmp1 = dcmplx(bj(ms(istp)+1)*geom,0.d0)
            cm=dcmplx(ms(istp), 0.d0)
c
            yb(1)=y(1,istp,ik)*jm0
            yb(2)=y(2,istp,ik)*jmm1
            yb(3)=y(3,istp,ik)*jmp1
            yb(4)=y(4,istp,ik)*jm0
            yb(5)=y(5,istp,ik)*jm0
            yb(6)=y(6,istp,ik)*jmm1
            yb(7)=y(7,istp,ik)*jmp1
            yb(8)=y(8,istp,ik)*jm0
            yb(9)=y(9,istp,ik)*jm0
            yb(10)=y(1,istp,ik)*jmm1
            yb(11)=y(1,istp,ik)*jmp1
c           Eq. (47): J1(kr)/r tends to k/2. The raw y kernels
c           need geom here, while yb(4) already includes it.
            if(dist.eq.0.d0)then
              select case(ms(istp))
              case(0)
                axis_tt=-ck/c2*(y(2,istp,ik)+y(3,istp,ik))*geom
                axis_rr=-y(8,istp,ik)*geom-axis_tt
                axis_rt=(0.d0,0.d0)
              case(1)
                axis_tt=(0.d0,0.d0)
                axis_rr=(0.d0,0.d0)
                axis_rt=(0.d0,0.d0)
              case(2)
                axis_tt=-ck/c2*y(2,istp,ik)*geom
                axis_rr=-axis_tt
                axis_rt=cics(istp)*axis_tt
              end select
            endif
c
c tz,tr,tt disp
            if(outsel(1).eq.1)then
              g(1,ir,istp)=g(1,ir,istp)+yb(1)
              g(2,ir,istp)=g(2,ir,istp)+yb(2)-yb(3)
              g(3,ir,istp)=g(3,ir,istp)
     &           -cics(istp)*(yb(2)+yb(3))
            endif
c tv volume
            if(outsel(2).eq.1)then
              g(4,ir,istp)=g(4,ir,istp)+yb(4)
            endif
c ezz,ezr,ezt strain
            if(outsel(3).eq.1)then
              g(5,ir,istp)=g(5,ir,istp)
     &           +(yb(5)-clar*yb(4))/(c2*cmur)
              g(6,ir,istp)=g(6,ir,istp)
     &           +(yb(6)-yb(7))/(c2*cmur)
              g(7,ir,istp)=g(7,ir,istp)
     &           -cics(istp)*(yb(6)+yb(7))/(c2*cmur)
c ett, err, ert strain
              if (dist.gt.0.d0)then
                g(8,ir,istp)=g(8,ir,istp)
     &             -((cm-c1)*yb(2)+(cm+c1)*yb(3))/cr
                g(9,ir,istp)=g(9,ir,istp)
     &             -yb(8)+((cm-c1)*yb(2)+(cm+c1)*yb(3))/cr
                g(10,ir,istp)=g(10,ir,istp)+yb(9)/c2
     &                 -(cics(istp)*cm*(yb(2)-yb(3))
     &                 +(-cics(istp))*(yb(2)+yb(3)))/cr
              else
                g(8,ir,istp)=g(8,ir,istp)+axis_tt
                g(9,ir,istp)=g(9,ir,istp)+axis_rr
                g(10,ir,istp)=g(10,ir,istp)+axis_rt
              endif
            endif
c szz,szr,szt stress
            if(outsel(4).eq.1)then
              g(11,ir,istp)=g(11,ir,istp)+yb(5)
              g(12,ir,istp)=g(12,ir,istp)+yb(6)-yb(7)
              g(13,ir,istp)=g(13,ir,istp)
     &           -cics(istp)*(yb(6)+yb(7))
c stt, srr, srt stress
              if (dist.gt.0.d0)then
                g(14,ir,istp)=g(14,ir,istp)+clar*yb(4)
     &             +2*cmur*(-((cm-c1)*yb(2)+(cm+c1)*yb(3))/cr)
                g(15,ir,istp)=g(15,ir,istp)+clar*yb(4)
     &             +2*cmur*(-yb(8)+((cm-c1)*yb(2)+(cm+c1)*yb(3))/cr)
                g(16,ir,istp)=g(16,ir,istp)+2*cmur*(yb(9)/c2
     &              -(cics(istp)*cm*(yb(2)-yb(3))
     &              +(-cics(istp)*(yb(2)+yb(3))))/cr)
              else
                g(14,ir,istp)=g(14,ir,istp)+clar*yb(4)
     &                        +2*cmur*axis_tt
                g(15,ir,istp)=g(15,ir,istp)+clar*yb(4)
     &                        +2*cmur*axis_rr
                g(16,ir,istp)=g(16,ir,istp)+2*cmur*axis_rt
              endif
            endif
c oz,or,ot rotation
          if(outsel(5).eq.1)then
            g(17,ir,istp)=g(17,ir,istp)+yb(9)/c2
            g(18,ir,istp)=g(18,ir,istp)
     &         -c1/c2*cics(istp)*ck*(yb(10)+yb(11))
     &         +cics(istp)*(yb(6)+yb(7))/(2*cmur)
            g(19,ir,istp)=g(19,ir,istp)
     &         -c1/c2*ck*(yb(10)-yb(11))
     &         +(yb(6)-yb(7))/(2*cmur)
          endif
          enddo
        enddo
      enddo
      end subroutine
      end

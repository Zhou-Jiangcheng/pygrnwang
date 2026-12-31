      subroutine qpfftinv(ierr)
      use qpalloc
      implicit none
      integer*4 ierr
c
      integer*4 lf,mf,ir
      real*8 f,t
      complex*16 s
c
      real*8,allocatable:: y0(:),y(:),dswap(:)
      complex*16,allocatable:: cy(:,:),lpf(:),hpf(:),bpf(:),cswap(:)
      integer*4 ib
      character*3,parameter :: label(6)=(/'mrr','mtt','mpp',
     &                                    'mrt','mrp','mtp'/)
      ierr=0
      if(.not.any(icmp.eq.1).or.nr.le.0)return
c
      allocate(y0(nr),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: y0 not allocated!'
      allocate(y(nr),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: y not allocated!'
      allocate(cy(nf,nr),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: cy not allocated!'
      allocate(bpf(nf),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: bpf not allocated!'
      allocate(lpf(nf),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: lpf not allocated!'
      allocate(hpf(nf),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: hpf not allocated!'
      allocate(dswap(4*nf),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: dswap not allocated!'
      allocate(cswap(2*nf),stat=ierr)
      if(ierr.ne.0)stop 'Error in qpfftinv: cswap not allocated!'
c
      if(icmp(11).eq.1)then
        do ib=1,size(gm,3)
          do ir=1,nr
            do lf=1,nf
              f=dble(lf-1)*df
              s=dcmplx(-PI2*fi,PI2*f)
              gm(lf,ir,ib)=(-gz(lf,ir,ib)
     &            +dcmplx(freeairgrd,0.d0)*uz(lf,ir,ib))/s
     &            +uz(lf,ir,ib)*s
            enddo
          enddo
        enddo
      endif
c
c     low-pass filter
c
      if(nlpf.gt.0.or.nhpf.gt.0)then
        if(nlpf.gt.0.and.f2corner.gt.0.d0)then
          call butterworth(nlpf,f2corner,df,nf,cswap)
          mf=1
          do lf=2*nf,nf+2,-1
            mf=mf+1
            cswap(lf)=dconjg(cswap(mf))
          enddo
          cswap(nf+1)=(0.d0,0.d0)
          call four1w(cswap,dswap,2*nf,+1)
          do lf=1,2*nf
            t=dble(lf-1)*dt
            cswap(lf)=dcmplx(dswap(2*lf-1),0.d0)
     &               *dcmplx(dexp(PI2*fi*t)*df,0.d0)
          enddo
          call four1w(cswap,dswap,2*nf,-1)
          do lf=1,nf
            lpf(lf)=cswap(lf)*dcmplx(dt,0.d0)
          enddo
          if(ilph.eq.2)then
            do lf=1,nf
              lpf(lf)=lpf(lf)*dconjg(lpf(lf))
            enddo
          endif
        else
          do lf=1,nf
            lpf(lf)=(1.d0,0.d0)
          enddo
        endif
        if(nhpf.gt.0.and.f1corner.gt.0.d0)then
          call bandpass(nhpf,f1corner,f2corner,df,nf,cswap)
          mf=1
          do lf=2*nf,nf+2,-1
            mf=mf+1
            cswap(lf)=dconjg(cswap(mf))
          enddo
          cswap(nf+1)=(0.d0,0.d0)
          call four1w(cswap,dswap,2*nf,+1)
          do lf=1,2*nf
            t=dble(lf-1)*dt
            cswap(lf)=dcmplx(dswap(2*lf-1),0.d0)
     &               *dcmplx(dexp(PI2*fi*t)*df,0.d0)
          enddo
          call four1w(cswap,dswap,2*nf,-1)
          do lf=1,nf
            hpf(lf)=cswap(lf)*dcmplx(dt,0.d0)
          enddo
          if(ihph.eq.2)then
            do lf=1,nf
              hpf(lf)=hpf(lf)*dconjg(hpf(lf))
            enddo
          endif
        else
          do lf=1,nf
            hpf(lf)=(1.d0,0.d0)
          enddo
        endif
c
        do lf=1,nf
          bpf(lf)=lpf(lf)*hpf(lf)
        enddo
c
c       Filter each stored slot once before mapping its even and
c       odd components to the original moment labels in emit.
        do ib=1,nbasis
          do ir=1,nr
            if(any(icmp(1:3).eq.1))then
              ue(:,ir,ib)=ue(:,ir,ib)*bpf
              un(:,ir,ib)=un(:,ir,ib)*bpf
              uz(:,ir,ib)=uz(:,ir,ib)*bpf
            endif
            if(icmp(10).eq.1)then
              ge(:,ir,ib)=ge(:,ir,ib)*bpf
              gn(:,ir,ib)=gn(:,ir,ib)*bpf
              gz(:,ir,ib)=gz(:,ir,ib)*bpf
            endif
            if(allocated(roe))then
              roe(:,ir,ib)=roe(:,ir,ib)*bpf
              ron(:,ir,ib)=ron(:,ir,ib)*bpf
              roz(:,ir,ib)=roz(:,ir,ib)*bpf
            endif
            if(allocated(uee))then
              uee(:,ir,ib)=uee(:,ir,ib)*bpf
              uen(:,ir,ib)=uen(:,ir,ib)*bpf
              uez(:,ir,ib)=uez(:,ir,ib)*bpf
              unn(:,ir,ib)=unn(:,ir,ib)*bpf
              unz(:,ir,ib)=unz(:,ir,ib)*bpf
              uzz(:,ir,ib)=uzz(:,ir,ib)*bpf
            endif
            if(allocated(see))then
              see(:,ir,ib)=see(:,ir,ib)*bpf
              sen(:,ir,ib)=sen(:,ir,ib)*bpf
              sez(:,ir,ib)=sez(:,ir,ib)*bpf
              snn(:,ir,ib)=snn(:,ir,ib)*bpf
              snz(:,ir,ib)=snz(:,ir,ib)*bpf
              szz(:,ir,ib)=szz(:,ir,ib)*bpf
            endif
            if(allocated(gm))then
              gm(:,ir,ib)=gm(:,ir,ib)*bpf
            endif
          enddo
        enddo
      endif
c
      do ib=1,merge(6,1,basis6)
        if(basis6)call qpfilenames(trim(outprefix)//label(ib))
        if(icmp(1).eq.1)then
c
c       output seismograms: displacement vector
c
          call emit(ue,0,dispout(1),odd=.true.)
          call emit(un,0,dispout(2))
          call emit(uz,0,dispout(3))
        endif
        if(icmp(2).eq.1)then
c
c       output seismograms: velocity vector
c
          call emit(ue,1,veloout(1),odd=.true.)
          call emit(un,1,veloout(2))
          call emit(uz,1,veloout(3))
        endif
        if(icmp(3).eq.1)then
c
c       output seismograms: acceleration vector
c
          call emit(ue,2,acceout(1),odd=.true.)
          call emit(un,2,acceout(2))
          call emit(uz,2,acceout(3))
        endif
c
        if(icmp(4).eq.1)then
c
c       output seismograms: strain tensor
c
          call emit(uee,0,strainout(1))
          call emit(uen,0,strainout(2),odd=.true.)
          call emit(uez,0,strainout(3),odd=.true.)
          call emit(unn,0,strainout(4))
          call emit(unz,0,strainout(5))
          call emit(uzz,0,strainout(6))
        endif
c
        if(icmp(5).eq.1)then
c
c       output seismograms: strain rate tensor
c
          call emit(uee,1,strainrateout(1))
          call emit(uen,1,strainrateout(2),odd=.true.)
          call emit(uez,1,strainrateout(3),odd=.true.)
          call emit(unn,1,strainrateout(4))
          call emit(unz,1,strainrateout(5))
          call emit(uzz,1,strainrateout(6))
        endif
        if(icmp(6).eq.1)then
c
c       output seismograms: stress tensor
c
          call emit(see,0,stressout(1))
          call emit(sen,0,stressout(2),odd=.true.)
          call emit(sez,0,stressout(3),odd=.true.)
          call emit(snn,0,stressout(4))
          call emit(snz,0,stressout(5))
          call emit(szz,0,stressout(6))
        endif
c
        if(icmp(7).eq.1)then
c
c       output seismograms: stress rate tensor
c
          call emit(see,1,stressrateout(1))
          call emit(sen,1,stressrateout(2),odd=.true.)
          call emit(sez,1,stressrateout(3),odd=.true.)
          call emit(snn,1,stressrateout(4))
          call emit(snz,1,stressrateout(5))
          call emit(szz,1,stressrateout(6))
        endif
c
        if(icmp(8).eq.1)then
c
c       output seismograms: rotation vector
c
          call emit(roe,0,rotaout(1))
          call emit(ron,0,rotaout(2),odd=.true.)
          call emit(roz,0,rotaout(3),odd=.true.)
        endif
c
        if(icmp(9).eq.1)then
c
c       output seismograms: rotation rate vector
c
          call emit(roe,1,rotarateout(1))
          call emit(ron,1,rotarateout(2),odd=.true.)
          call emit(roz,1,rotarateout(3),odd=.true.)
        endif
        if(icmp(10).eq.1)then
c
c       output seismograms: local gravitational acceleration vector
c
          call emit(ge,0,gravout(1),odd=.true.)
          call emit(gn,0,gravout(2))
          call emit(gz,0,gravout(3))
        endif
c
        if(icmp(11).eq.1)then
c
c       output seismograms: gravimeter response
c
          call emit(gm,1,grmout)

        endif
      enddo
      if(basis6)call qpfilenames(trim(outprefix))
c
      if(allocated(ue))deallocate(ue,un,uz)
      if(allocated(ge))deallocate(ge,gn,gz)
      if(allocated(gm))deallocate(gm)
      if(allocated(roe))deallocate(roe,ron,roz)
      if(allocated(uee))deallocate(uee,uen,uez,unn,unz,uzz)
      if(allocated(see))deallocate(see,sen,sez,snn,snz,szz)
      deallocate(y0,y,cy,dswap,lpf,hpf,bpf,cswap)
c
      contains
      subroutine emit(a,iof,outfile,odd)
      complex*16 a(:,:,:)
      integer*4 iof,slot
      character*(*) outfile
      logical,intent(in),optional :: odd
      logical is_odd
      slot=ib
      if(compact_basis)then
c       Odd under meridian reflection: polar E, axial N/Z and EN/EZ.
c       Preserve the six source labels even though only four slots
c       are needed for the meridional wavefield.
        is_odd=.false.
        if(present(odd))is_odd=odd
        if(is_odd.neqv.(ib.gt.4))return
        if(ib.eq.5)slot=3
        if(ib.eq.6)slot=2
      endif
      call transfs2t(nf,nr,df,togsmin,dt,dtout,fi,tred,
     &               a(:,:,slot),cy,cswap,dswap,iof,ntcutout,
     &               rname,y0,y,outfile)
      end subroutine emit
      end

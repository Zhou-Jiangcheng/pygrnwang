      subroutine qpwvint(ierr)
      use qpalloc
      implicit none
      integer*4 ierr
c
      integer*4 i,j,k,id,is,ir,ig,nd,nt0,nf0,ntcut0,nfcut0,ishift
      integer*4 lf,lf1,istp,ldeg,ldegf,ldeg0,lfused
      integer*4 istat,ldegup,ldeglw,ldegneed
      integer*4 bounds(4,0:ndmax)
      integer,parameter :: orders(6)=(/0,0,0,1,1,2/)
      integer*8 chosen(0:ndmax),nfit
      real*8 slwcut,zref,eta(0:ndmax,3),gain(0:ndmax,3)
      real*8,allocatable :: window(:,:),refbase(:),qr(:,:)
      real*8,allocatable :: delta_w(:,:),measure(:,:)
      complex*16,allocatable :: probe(:,:)
      complex*16 coeff(0:3,8,6)
      logical hasref,plane,axis_only
      integer pass,npass
      real*8,allocatable :: basis(:,:)
      real*8 nodes(nquad),weights(3,nquad)
      complex*16 extra(0:3,8,6)
      real*8 f,x,dt0,df0,rn,re,azi,bazi,rrs
      complex*16 cll1,cp0,cp1,cp2,wavelet,muer,lamr,ksir,rrr,srt,srp
      complex*16 cfac,ca,cb,dur,dut,dup,eii,dgr,dgt,dgp
      complex*16 urdr,urdt,urdp,utdr,utdt,utdp,updr,updt,updp
      complex*16 rot(3,3),rtz(3,3),enz(3,3),swp(3,3)
      logical*2 fullwave
      integer*4 nb,ib,ncache,nleg,slot
      integer*8 pair
      logical needu,needg,needuv,grad,spin,tensor
      logical needstrain,needstress
      complex*16 w(9,6)
c     Primitive angular kernels and their degree sums. The moment
c     projection and ENU rotation do not depend on the degree.
      complex*16 yr(6),yt(6),ur_sum(6),ut_sum(6),up_sum(4:6)
      complex*16 gr_sum(6),gt_sum(6),gp_sum(4:6)
      complex*16 rr_sum(6),rt_sum(6),rp_sum(4:6),tr_sum(6)
      complex*16 tt_sum(6),tp_sum(4:6),pr_sum(4:6),pt_sum(4:6),pp_sum(6)
      complex*16 ut(6),up(6),gt(6),gp(6),drt(6),drp(6),dtr(6),dphi_r(6)
      complex*16 dtt(6),dpp(6),dtp(6),dpt(6)
      real*8,allocatable :: pcache(:,:,:)
c
      complex*16 c1,c2,c3
      data c1,c2,c3/(1.d0,0.d0),(2.d0,0.d0),(3.d0,0.d0)/
c
      ierr=0
      if(.not.any(icmp.eq.1).or.nr.le.0)return
      nb=nbasis
      needu=any(icmp(1:3).eq.1).or.icmp(11).eq.1
      needg=any(icmp(10:11).eq.1)
      needstrain=any(icmp(4:5).eq.1)
      needstress=any(icmp(6:7).eq.1)
      spin=any(icmp(8:9).eq.1)
      tensor=needstrain.or.needstress
      grad=tensor.or.spin
      needuv=needu.or.grad
c
      allocate(window(0:ldegmax,0:ndmax),refbase(0:ldegmax),
     &         qr(0:ldegmax,0:3),delta_w(0:ldegmax,0:ndmax),
     &         measure(0:ldegmax,0:2),probe(0:ldegmax,0:ndmax),
     &         stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: spectral work arrays'
      allocate(wvf(nf,ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: wvf not allocated!'
c
      allocate(expl(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: expl not allocated!'
      allocate(clvd(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: clvd not allocated!'
      allocate(ss12(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ss12 not allocated!'
      allocate(ss11(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ss11 not allocated!'
      allocate(ds31(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ds31 not allocated!'
      allocate(ds23(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ds23 not allocated!'
c
      if(needu)then
        allocate(ue(nf,nr,nb),un(nf,nr,nb),uz(nf,nr,nb))
        ue=0.d0
        un=0.d0
        uz=0.d0
      endif
      if(needg)then
        allocate(ge(nf,nr,nb),gn(nf,nr,nb),gz(nf,nr,nb))
        ge=0.d0
        gn=0.d0
        gz=0.d0
      endif
      if(icmp(11).eq.1)then
        allocate(gm(nf,nr,nb))
        gm=0.d0
      endif
      if(spin)then
        allocate(roe(nf,nr,nb),ron(nf,nr,nb),roz(nf,nr,nb))
        roe=0.d0
        ron=0.d0
        roz=0.d0
      endif
      if(needstrain)then
        allocate(uee(nf,nr,nb),uen(nf,nr,nb),uez(nf,nr,nb),
     &           unn(nf,nr,nb),unz(nf,nr,nb),uzz(nf,nr,nb))
        uee=0.d0
        uen=0.d0
        uez=0.d0
        unn=0.d0
        unz=0.d0
        uzz=0.d0
      endif
      if(needstress)then
        allocate(see(nf,nr,nb),sen(nf,nr,nb),sez(nf,nr,nb),
     &           snn(nf,nr,nb),snz(nf,nr,nb),szz(nf,nr,nb))
        see=0.d0
        sen=0.d0
        sez=0.d0
        snn=0.d0
        snz=0.d0
        szz=0.d0
      endif
c
c     Distances and azimuths are independent of the summation order.
      allocate(dis(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: dis not allocated!'
      allocate(ssa(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ssa not allocated!'
      allocate(csa(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: csa not allocated!'
      allocate(ssb(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ssb not allocated!'
      allocate(ssd(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ssd not allocated!'
      allocate(csd(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: csd not allocated!'
      allocate(csb(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: csb not allocated!'
      allocate(ssf(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ssf not allocated!'
      allocate(ss2a(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ss2a not allocated!'
      allocate(cs2a(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: cs2a not allocated!'
c
      allocate(sf1(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: sf1 not allocated!'
      allocate(sf2(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: sf2 not allocated!'
      allocate(sf3(ns),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: sf3 not allocated!'
c
      ldeg0=10+ndmax
      rrr=crrup(lyr)
      do is=1,ns
        do ir=1,nr
c         Use the same tangent for every order. On extended meridional
c         profiles latitude denotes distance along the great circle.
          call disazi_near(1.d0,lats(is),lons(is),
     &                          latr(ir),lonr(ir),rn,re)
          dis(is,ir)=hypot(rn,re)
          ssd(is,ir)=dcmplx(dsin(dis(is,ir)),0.d0)
          csd(is,ir)=dcmplx(dcos(dis(is,ir)),0.d0)
          ssf(is,ir)=dcmplx(2.d0*dsin(0.5d0*dis(is,ir))**2,0.d0)
c
c         azi = receiver azimuth (from south to east)
c
c         At zero distance take the northward limit at both ends.
c         Keep exact meridional parity, including compact libraries.
          if(compact_basis.or.re.eq.0.d0)then
            ssa(is,ir)=0.d0
            csa(is,ir)=merge(-1.d0,1.d0,rn.ge.0.d0)
            ss2a(is,ir)=0.d0
            cs2a(is,ir)=1.d0
          else
            azi=datan2(re,-rn)
            ssa(is,ir)=dcmplx(dsin(azi),0.d0)
            csa(is,ir)=dcmplx(dcos(azi),0.d0)
            ss2a(is,ir)=dcmplx(dsin(2.d0*azi),0.d0)
            cs2a(is,ir)=dcmplx(dcos(2.d0*azi),0.d0)
          endif
        enddo
      enddo
c
      do ir=1,nr
        do is=1,ns
          call disazi_near(1.d0,latr(ir),lonr(ir),
     &                          lats(is),lons(is),rn,re)
c
c         Forward tangent at the receiver. At a geographic pole
c         different longitudes label rotated local ENU frames.
          if(dis(is,ir).eq.0.d0.and.dabs(lats(is)).eq.90.d0)then
            bazi=dsign(1.d0,lats(is))*DEG2RAD
     &                  *dmod(lonr(ir)-lons(is),360.d0)
            ssb(is,ir)=dcmplx(dsin(bazi),0.d0)
            csb(is,ir)=dcmplx(-dcos(bazi),0.d0)
          else if(compact_basis.or.re.eq.0.d0)then
            ssb(is,ir)=0.d0
            csb(is,ir)=merge(-1.d0,1.d0,rn.le.0.d0)
          else
            bazi=datan2(-re,rn)
            ssb(is,ir)=dcmplx(dsin(bazi),0.d0)
            csb(is,ir)=dcmplx(dcos(bazi),0.d0)
          endif
        enddo
      enddo
c
      do is=1,ns
        expl(is)=dcmplx((mtt(is)+mpp(is)+mrr(is))/3.d0,0.d0)
        clvd(is)=dcmplx(mrr(is),0.d0)-expl(is)
        ss12(is)=dcmplx(mtp(is),0.d0)
        ss11(is)=dcmplx((mtt(is)-mpp(is))/2.d0,0.d0)
        ds31(is)=dcmplx(mrt(is),0.d0)
        ds23(is)=dcmplx(mpr(is),0.d0)
        sf1(is)=dcmplx(sft(is),0.d0)
        sf2(is)=dcmplx(sfp(is),0.d0)
        sf3(is)=dcmplx(sfr(is),0.d0)
      enddo
c
c     initiation
c
      do is=1,ns
        if(istf(is).eq.0)then
          call swavelet(trss(is),df,fi,nf,wvf(1,is))
        else
          call brunewvlet(trss(is),df,fi,nf,istf(is),wvf(1,is))
        endif
        if(.not.eqs(is))then
          do lf=1,nf
            wvf(lf,is)=wvf(lf,is)*dcmplx(-PI2*fi,PI2*dble(lf-1)*df)
          enddo
        endif
      enddo
c
      do ig=1,ngrn
        if(nsg(ig).le.0)goto 500
        write(*,'(a)')' '
        write(*,'(a,i4,a,f9.3,a)')' processing ',1+isg2(ig)-isg1(ig),
     &    ' point source(s) at depth ',(grndep(ig)-depatmos)/KM2M,' km'
        write(*,'(a)')' open Green function data base: '
     &              //specfile(ig)(1:40)
        write(*,'(a)')' ... please wait ...'
c
        if(needuv)then
          open(21,file=uspecfile(ig),form='unformatted',status='old')
          open(22,file=vspecfile(ig),form='unformatted',status='old')
          open(23,file=wspecfile(ig),form='unformatted',status='old')
        endif
        if(grad)then
          open(24,file=especfile(ig),form='unformatted',status='old')
          open(25,file=fspecfile(ig),form='unformatted',status='old')
          open(26,file=gspecfile(ig),form='unformatted',status='old')
        endif
        if(needg)then
          open(27,file=pspecfile(ig),form='unformatted',status='old')
          open(28,file=qspecfile(ig),form='unformatted',status='old')
        endif
c
        if(needuv)then
          read(21)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
          read(22)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
          read(23)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
        endif
        if(grad)then
          read(24)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
          read(25)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
          read(26)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
        endif
        if(needg)then
          read(27)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
          read(28)nt0,ntcut0,dt0,nf0,nfcut0,df0,ldegup
        endif
c
        if(ntcut0.ne.ntcut.or.dabs(dt0-dt).gt.1.0d-06*dt.or.
     &     nfcut0.lt.nfcut.or.dabs(df0-df).gt.1.0d-06*df)then
          print *,' Error in qpwvint: t/f sampling'
     &          //' inconsistent with Green functions!'
          write(*,'(a)')'               '//'  ntcut             dt'
     &                                   //'  nfcut             df'
          write(*,'(a,2(i7,f16.8))')' Current input:',
     &                               ntcut,dt,nfcut,df
          write(*,'(a,2(i7,f16.8))')'     Data base:',
     &                               ntcut0,dt0,nfcut0,df0
          stop
        endif
c
        if(ldegup.lt.0.or.ldegup.gt.ldegmax)then
          stop ' Error in qpwvint: invalid maximum spectral degree'
        endif
c
        chosen=0
        nfit=0
c
c       Cache at most 128 MiB per Green function group. Slot zero
c       is scratch space for pairs outside the cached prefix.
        nleg=max(3,ldegup)
        ncache=int(min(int(nsg(ig),8)*nr,
     &         max(0_8,134217728_8/(24_8*(nleg+1_8))-1_8)))
        if(nfcut.le.1)ncache=0
        allocate(pcache(0:nleg,0:2,0:ncache),stat=istat)
        if(istat.ne.0)then
          ncache=0
          allocate(pcache(0:nleg,0:2,0:0))
        endif
        do slot=1,ncache
          is=isg1(ig)+(slot-1)/nr
          ir=1+mod(slot-1,nr)
          call legendre(dis(is,ir),pcache(0,0,slot),nleg,nleg)
        enddo
c
        do istp=1,6
          do ldeg=0,ldegmax
            if(needuv)then
              ul0(ldeg,istp)=(0.d0,0.d0)
              vl0(ldeg,istp)=(0.d0,0.d0)
              wl0(ldeg,istp)=(0.d0,0.d0)
            endif
            if(grad)then
              el0(ldeg,istp)=(0.d0,0.d0)
              fl0(ldeg,istp)=(0.d0,0.d0)
              gl0(ldeg,istp)=(0.d0,0.d0)
            endif
            if(needg)then
              pl0(ldeg,istp)=(0.d0,0.d0)
              ql0(ldeg,istp)=(0.d0,0.d0)
            endif
          enddo
        enddo
c
        lys=lygrn(ig)
        rrs=rrup(lys)
        if(grnrr0(ig).gt.0.d0)then
          x=dcos(grnrr0(ig)/rrs)
          disk(0)=1.d0
          disk(1)=(3.d0+x)/4.d0
          do ldeg=2,ldegup
            disk(ldeg)=(dble(2*ldeg-1)*x*disk(ldeg-1)
     &                +dble(4-ldeg)*disk(ldeg-2))/dble(ldeg+3)
          enddo
        else
          do ldeg=0,ldegup
            disk(ldeg)=1.d0
          enddo  
        endif
c
        if(vsup(lys).gt.0.d0)then
          slwcut=1.d0/vsup(lys)
        else
          slwcut=1.d0/vpup(lys)
        endif
        fullwave=slwlwcut.le.0.d0.and.slwupcut.ge.dmin1(slwmax,slwcut)
        plane=fullwave.and.lys.eq.lyr.and.grnrr0(ig).le.0.d0
        npass=1
        if(plane)then
          if(any(dis(isg1(ig):isg2(ig),:).eq.0.d0))then
            npass=2
            write(*,'(a)')'WARNING: coincident point source and receiver; '
     &           //'finite-band value only, physically singular'
          endif
        endif
c
        lfused=0
        do lf=1,nfcut
          f=dble(lf-1)*df
c
          if(grad)then
            call qpqmodel(f)
            muer=cmuup(lyr)
            lamr=claup(lyr)
            ksir=lamr+c2*muer
          endif
c
          if(needuv)then
            read(21,end=400)ldegf
            read(22,end=400)ldegf
            read(23,end=400)ldegf
          endif
          if(grad)then
            read(24,end=400)ldegf
            read(25,end=400)ldegf
            read(26,end=400)ldegf
          endif
          if(needg)then
            read(27,end=400)ldegf
            read(28,end=400)ldegf
          endif
c
          if(ldegf.lt.0.or.ldegf.gt.ldegup)
     &      stop 'Error in qpwvint: invalid spectral degree'
          if(needuv)then
            read(21,end=400)((ul0(ldeg,istp),ldeg=0,ldegf),istp=1,6)              !Y1
            read(22,end=400)((vl0(ldeg,istp),ldeg=0,ldegf),istp=1,6)              !Y3
            read(23,end=400)((wl0(ldeg,istp),ldeg=0,ldegf),istp=4,6)              !Y7
          endif
          if(grad)then
            read(24,end=400)((el0(ldeg,istp),ldeg=0,ldegf),istp=1,6)              !Y2
            read(25,end=400)((fl0(ldeg,istp),ldeg=0,ldegf),istp=1,6)              !Y4
            read(26,end=400)((gl0(ldeg,istp),ldeg=0,ldegf),istp=4,6)              !Y8
          endif
          if(needg)then
            read(27,end=400)((pl0(ldeg,istp),ldeg=0,ldegf),istp=1,6)              !Y5
            read(28,end=400)((ql0(ldeg,istp),ldeg=0,ldegf),istp=1,6)              !dY5/dr derived from Y1, Y5 and Y6
          endif
c
          if(grnrr0(ig).gt.0.d0)then
            do istp=1,6
              do ldeg=0,ldegf
                if(needuv)then
                  ul0(ldeg,istp)=ul0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                  vl0(ldeg,istp)=vl0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                  wl0(ldeg,istp)=wl0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                endif
                if(grad)then
                  el0(ldeg,istp)=el0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                  fl0(ldeg,istp)=fl0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                  gl0(ldeg,istp)=gl0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                endif
                if(needg)then
                  pl0(ldeg,istp)=pl0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                  ql0(ldeg,istp)=ql0(ldeg,istp)*dcmplx(disk(ldeg),0.d0)
                endif
              enddo
            enddo
          endif
c
c         The taper belongs to a particular difference order. Build
c         it once per frequency and share it across receiver pairs.
c         Process exact coincidence on the original finite spectrum.
c         The off-axis Abel limit is undefined at the point source.
          do pass=1,npass
          axis_only=pass.lt.npass
          call prepare_reference
          nd=merge(ndmax,0,fullwave.and.ldegf.ge.12.and..not.axis_only)
          ldegneed=0
          ldeglw=ldegmax
          do id=0,nd
            ldeg=max0(0,ldegf-id-1)
            bounds(4,id)=ldeg
            if(.not.fullwave)bounds(4,id)=min0(ldeg,
     &                         ldeg0+idnint(rearth*PI2*f*slwupcut))
            bounds(3,id)=bounds(4,id)*4/5
            bounds(2,id)=0
            if(.not.fullwave)then
              bounds(4,id)=min0(ldeg,10+bounds(4,id))
              bounds(2,id)=min0(bounds(3,id),
     &                       idnint(rearth*PI2*f*slwlwcut*1.25d0))
            endif
            bounds(1,id)=bounds(2,id)*4/5
            ldegneed=max0(ldegneed,bounds(4,id)+id)
            ldeglw=max0(0,min0(ldeglw,bounds(1,id)-id))
            call taper(bounds(1,id),bounds(4,id),window(0,id))
          enddo
c
          call assess_tail
c
c         use differential filter to suppress spatial aliasing
c
c         vertical single force, explosion and clvd sources
c         ur,ut,up(=0)
c         err,ert,erp(=0),etr,ett,etp(=0),epr(=0),ept(=0),epp
c         gr,gt,gp(=0)
c
          do istp=1,3
            do ldeg=0,ldegf-1
              cll1=dcmplx(dble(ldeg)*dble(ldeg+1),0.d0)
              if(needuv)then
                urlm(ldeg,istp,0)=ul0(ldeg,istp)                          !m=0,  1
                utlm(ldeg,istp,0)=-vl0(ldeg,istp)                         !m=1,  1
              endif
c
              if(needg)then
                grlm(ldeg,istp,0)=ql0(ldeg,istp)                          !m=0,  1
                gtlm(ldeg,istp,0)=-pl0(ldeg,istp)/rrr                     !m=1,  1
              endif
c
              if(grad)then
                errlm(ldeg,istp,0)=(el0(ldeg,istp)                        !m=0,  1
     &                     +(lamr/rrr)*(-c2*ul0(ldeg,istp)
     &                     +cll1*vl0(ldeg,istp)))/ksir
                ertlm(ldeg,istp,0)=(-ul0(ldeg,istp)                       !m=1,  1
     &                            +vl0(ldeg,istp))/rrr
c
                if(cdabs(muer).gt.0.d0)then
                  srt=-fl0(ldeg,istp)
                  etrlm(ldeg,istp,0)=srt/muer-ertlm(ldeg,istp,0)          !m=1,  1
                else
                  etrlm(ldeg,istp,0)=ertlm(ldeg,istp,0)                   !m=1,  1
                endif
                ett0lm(ldeg,istp,0)=(ul0(ldeg,istp)
     &                        -cll1*vl0(ldeg,istp))/rrr                 !m=0,  1
                ettalm(ldeg,istp,0)=vl0(ldeg,istp)/rrr                    !m=1,  cos(t)/sin(t)
c
                epp0lm(ldeg,istp,0)= ul0(ldeg,istp)/rrr                   !m=0,  1
                eppalm(ldeg,istp,0)=-vl0(ldeg,istp)/rrr                   !m=1,  cos(t)/sin(t)
              endif
            enddo
          enddo
c
          do istp=4,6
            do ldeg=0,istp/6
              if(needuv)then
                urlm(ldeg,istp,0)=(0.d0,0.d0)
                utlm(ldeg,istp,0)=(0.d0,0.d0)
                uplm(ldeg,istp,0)=(0.d0,0.d0)
              endif
              if(needg)then
                grlm(ldeg,istp,0)=(0.d0,0.d0)
                gtlm(ldeg,istp,0)=(0.d0,0.d0)
                gplm(ldeg,istp,0)=(0.d0,0.d0)
              endif
              if(grad)then
                errlm(ldeg,istp,0)=(0.d0,0.d0)
                ertlm(ldeg,istp,0)=(0.d0,0.d0)
                erplm(ldeg,istp,0)=(0.d0,0.d0)
                etrlm(ldeg,istp,0)=(0.d0,0.d0)
                ett0lm(ldeg,istp,0)=(0.d0,0.d0)
                ettalm(ldeg,istp,0)=(0.d0,0.d0)
                ettblm(ldeg,istp,0)=(0.d0,0.d0)
                etp0lm(ldeg,istp,0)=(0.d0,0.d0)
                etpalm(ldeg,istp,0)=(0.d0,0.d0)
                etpblm(ldeg,istp,0)=(0.d0,0.d0)
                eprlm(ldeg,istp,0)=(0.d0,0.d0)
                ept0lm(ldeg,istp,0)=(0.d0,0.d0)
                eptalm(ldeg,istp,0)=(0.d0,0.d0)
                eptblm(ldeg,istp,0)=(0.d0,0.d0)
                epp0lm(ldeg,istp,0)=(0.d0,0.d0)
                eppalm(ldeg,istp,0)=(0.d0,0.d0)
                eppblm(ldeg,istp,0)=(0.d0,0.d0)
              endif
            enddo
          enddo
c
c         horizontal single force and dip-slip
c
          do istp=4,5
            do ldeg=1,ldegf-1
              cll1=dcmplx(dble(ldeg)*dble(ldeg+1),0.d0)
              ca=dcmplx(dble(ldeg-1)**2/dble(2*ldeg-1),0.d0)
              cb=dcmplx(dble(ldeg+2)**2/dble(2*ldeg+3),0.d0)
              if(needuv)then
                urlm(ldeg,istp,0)=ul0(ldeg,istp)                          !m=1,  1
              utlm(ldeg,istp,0)=ca*vl0(ldeg-1,istp)-cb*vl0(ldeg+1,istp) !m=1,  1/sin(t)
     &                       +wl0(ldeg,istp)
              uplm(ldeg,istp,0)=cb*wl0(ldeg+1,istp)-ca*wl0(ldeg-1,istp) !m=1,  1/sin(t)
     &                       -vl0(ldeg,istp)
              endif
c
              if(needg)then
                grlm(ldeg,istp,0)=ql0(ldeg,istp)                          !m=1,  1
                gtlm(ldeg,istp,0)=(ca*pl0(ldeg-1,istp)                    !m=1,  1/sin(t)
     &                          -cb*pl0(ldeg+1,istp))/rrr
                gplm(ldeg,istp,0)=-pl0(ldeg,istp)/rrr                     !m=1,  1/sin(t)
              endif
c
              if(grad)then
                errlm(ldeg,istp,0)=(el0(ldeg,istp)                        !m=1,  1
     &                       +(lamr/rrr)*(-c2*ul0(ldeg,istp)
     &                       +dble(ldeg)*dble(ldeg+1)*vl0(ldeg,istp)))/ksir
c             ertlm(ldeg,istp,0) s. below
                erplm(ldeg,istp,0)=(-ul0(ldeg,istp)                       !m=1,  1/sin(t)
     &                          -uplm(ldeg,istp,0))/rrr
c
                if(cdabs(muer).gt.0.d0)then
                  srt=(ca*fl0(ldeg-1,istp)
     &              -cb*fl0(ldeg+1,istp)+gl0(ldeg,istp))/muer
                  etrlm(ldeg,istp,0)=srt+utlm(ldeg,istp,0)/rrr            !m=1,  1/sin(t)
     &             -(ca*ul0(ldeg-1,istp)-cb*ul0(ldeg+1,istp))/rrr
                  ertlm(ldeg,istp,0)=srt-etrlm(ldeg,istp,0)               !m=1,  1/sin(t)
                else
                  etrlm(ldeg,istp,0)=(ca*(ul0(ldeg-1,istp)                 !m=1,  1/sin(t)
     &                                 -vl0(ldeg-1,istp))
     &                             -cb*(ul0(ldeg+1,istp)
     &                                 -vl0(ldeg+1,istp)))/rrr
                  ertlm(ldeg,istp,0)=etrlm(ldeg,istp,0)                   !m=1,  1/sin(t)
                endif
c
                ett0lm(ldeg,istp,0)=(ul0(ldeg,istp)                       !m=1,  1
     &                  +(c1-cll1)*vl0(ldeg,istp))/rrr
                ettalm(ldeg,istp,0)= vl0(ldeg,istp)/rrr                   !m=2,  cos(t)/sin(t)
                ettblm(ldeg,istp,0)=-wl0(ldeg,istp)/rrr                   !m=2,  1/sin(t)
c
                etp0lm(ldeg,istp,0)=-wl0(ldeg,istp)/rrr                   !m=1,  1
                etpalm(ldeg,istp,0)= vl0(ldeg,istp)/rrr                   !m=2,  1/sin(t)
                etpblm(ldeg,istp,0)=-wl0(ldeg,istp)/rrr                   !m=2,  cos(t)/sin(t)
c
                if(cdabs(muer).gt.0.d0)then
                  srp=(cb*gl0(ldeg+1,istp)-ca*gl0(ldeg-1,istp)
     &             -fl0(ldeg,istp))/muer
                  eprlm(ldeg,istp,0)=srp-erplm(ldeg,istp,0)               !m=1,  1/sin(t)
                else
                  eprlm(ldeg,istp,0)=erplm(ldeg,istp,0)                   !m=1,  1/sin(t)
                endif
c
                ept0lm(ldeg,istp,0)=-(c1-cll1)*wl0(ldeg,istp)/rrr         !m=1,  1
                eptalm(ldeg,istp,0)=-wl0(ldeg,istp)/rrr                   !m=2,  cos(t)/sin(t)
                eptblm(ldeg,istp,0)= vl0(ldeg,istp)/rrr                   !m=2,  1/sin(t)
c
                epp0lm(ldeg,istp,0)=(ul0(ldeg,istp)-vl0(ldeg,istp))/rrr   !m=1,  1
                eppalm(ldeg,istp,0)=-vl0(ldeg,istp)/rrr                   !m=2,  cos(t)/sin(t)
                eppblm(ldeg,istp,0)= wl0(ldeg,istp)/rrr                   !m=2,  1/sin(t)
              endif
            enddo
          enddo
c
c         strike-slip
c
          do ldeg=2,ldegf-1
            cll1=dcmplx(dble(ldeg)*dble(ldeg+1),0.d0)
            ca=dcmplx(dble(ldeg-1)*dble(ldeg-2)/dble(2*ldeg-1),0.d0)
            cb=dcmplx(dble(ldeg+2)*dble(ldeg+3)/dble(2*ldeg+3),0.d0)
            if(needuv)then
              urlm(ldeg,6,0)=ul0(ldeg,6)                                  !m=2,  1
              utlm(ldeg,6,0)= ca*vl0(ldeg-1,6)-cb*vl0(ldeg+1,6)           !m=2,  1/sin(t)
     &                     -c2*wl0(ldeg,6)
              uplm(ldeg,6,0)=-ca*wl0(ldeg-1,6)+cb*wl0(ldeg+1,6)           !m=2,  1/sin(t)
     &                     +c2*vl0(ldeg,6)
            endif
c
            if(needg)then
              grlm(ldeg,6,0)=ql0(ldeg,6)                                  !m=2,  1
              gtlm(ldeg,6,0)=(ca*pl0(ldeg-1,6)-cb*pl0(ldeg+1,6))/rrr      !m=2,  1/sin(t)
              gplm(ldeg,6,0)=c2*pl0(ldeg,6)/rrr                           !m=2,  1/sin(t)
            endif
c
            if(grad)then
              errlm(ldeg,6,0)=(el0(ldeg,6)                                !m=2,  1
     &                     +(lamr/rrr)*(-c2*ul0(ldeg,6)
     &                     +cll1*vl0(ldeg,6)))/ksir
c           ertlm(ldeg,6,0) s. below
              erplm(ldeg,6,0)=(c2*ul0(ldeg,6)-uplm(ldeg,6,0))/rrr         !m=2,  1/sin(t)
c
              if(cdabs(muer).gt.0.d0)then
                etrlm(ldeg,6,0)=ca*(fl0(ldeg-1,6)/muer                    !m=2,  1/sin(t)
     &                          +(vl0(ldeg-1,6)-ul0(ldeg-1,6))/rrr)
     &                       -cb*(fl0(ldeg+1,6)/muer
     &                          +(vl0(ldeg+1,6)-ul0(ldeg+1,6))/rrr)
     &                     -c2*(wl0(ldeg,6)/rrr+gl0(ldeg,6)/muer)
                srt=ca*fl0(ldeg-1,6)-cb*fl0(ldeg+1,6)-c2*gl0(ldeg,6)
                ertlm(ldeg,6,0)=srt/muer-etrlm(ldeg,6,0)                  !m=2,  1/sin(t)
              else
                etrlm(ldeg,6,0)=ca*(ul0(ldeg-1,6)-vl0(ldeg-1,6))/rrr      !m=2,  1/sin(t)
     &                       -cb*(ul0(ldeg+1,6)-vl0(ldeg+1,6))/rrr
                ertlm(ldeg,6,0)=etrlm(ldeg,6,0)                           !m=2  1/sin(t)
              endif
c
              ett0lm(ldeg,6,0)=(ul0(ldeg,6)                               !m=2,  1
     &                 -cll1*vl0(ldeg,6))/rrr
              ettalm(ldeg,6,0)=-utlm(ldeg,6,0)/rrr                        !m=2,  cos(t)/sin^2(t)
              ettblm(ldeg,6,0)=c2*uplm(ldeg,6,0)/rrr                      !m=2,  1/sin^2(t)
c
              etp0lm(ldeg,6,0)=c2*utlm(ldeg,6,0) /rrr                     !m=2,  1/sin^2(t)
              etpalm(ldeg,6,0)=-uplm(ldeg,6,0)/rrr                        !m=2,  cos(t)/sin^2(t)
c
              if(cdabs(muer).gt.0.d0)then
                srp=-ca*gl0(ldeg-1,6)+cb*gl0(ldeg+1,6)+c2*fl0(ldeg,6)
                eprlm(ldeg,6,0)=srp/muer-erplm(ldeg,6,0)                  !m=2,  1/sin(t)
              else
                eprlm(ldeg,6,0)=erplm(ldeg,6,0)                           !m=2,  1/sin(t)
              endif
c
              ept0lm(ldeg,6,0)=-dcmplx(dble(ldeg+2),0.d0)                 !m=2,  cos(t)/sin^2(t)
     &                      *uplm(ldeg,6,0)/rrr
              eptalm(ldeg,6,0)=dcmplx(dble(ldeg-2),0.d0)                  !m=2,  1/sin^2(t)
     &                      *uplm(ldeg-1,6,0)/rrr
c
              epp0lm(ldeg,6,0)=ul0(ldeg,6)/rrr                            !m=2,  1
              eppalm(ldeg,6,0)=utlm(ldeg,6,0)/rrr                         !m=2,  cos(t)/sin^2(t)
              eppblm(ldeg,6,0)=-c2*uplm(ldeg,6,0)/rrr                     !m=2,  1/sin^2(t)
            endif
          enddo
c
c         Each difference in degree multiplies the angular sum by
c         1-cos(distance). The adaptive inverse in choose_orders
c         includes the direct equation even when that factor is zero.
c
          do id=1,nd
c
c           m = 0
c
            do istp=1,3
              if(needu)then
                urlm(0,istp,id)=urlm(0,istp,id-1)
     &                       -urlm(1,istp,id-1)/c3
              endif
              if(needg)then
                grlm(0,istp,id)=grlm(0,istp,id-1)
     &                       -grlm(1,istp,id-1)/c3
              endif
              if(grad)then
                errlm(0,istp,id)=errlm(0,istp,id-1)
     &                        -errlm(1,istp,id-1)/c3
                ett0lm(0,istp,id)=ett0lm(0,istp,id-1)
     &                         -ett0lm(1,istp,id-1)/c3
                epp0lm(0,istp,id)=epp0lm(0,istp,id-1)
     &                         -epp0lm(1,istp,id-1)/c3
              endif
            enddo
c
            do ldeg=1,ldegf-1-id
              ca=dcmplx(dble(ldeg+1)/dble(2*ldeg+3),0.d0)
              cb=dcmplx(dble(ldeg)/dble(2*ldeg-1),0.d0)
              do istp=1,3
                if(needu)then
                  urlm(ldeg,istp,id)=urlm(ldeg,istp,id-1)
     &                         -ca*urlm(ldeg+1,istp,id-1)
     &                         -cb*urlm(ldeg-1,istp,id-1)
                endif
                if(needg)then
                  grlm(ldeg,istp,id)=grlm(ldeg,istp,id-1)
     &                         -ca*grlm(ldeg+1,istp,id-1)
     &                         -cb*grlm(ldeg-1,istp,id-1)
                endif
                if(grad)then
                  errlm(ldeg,istp,id)=errlm(ldeg,istp,id-1)
     &                         -ca*errlm(ldeg+1,istp,id-1)
     &                         -cb*errlm(ldeg-1,istp,id-1)
                  ett0lm(ldeg,istp,id)=ett0lm(ldeg,istp,id-1)
     &                         -ca*ett0lm(ldeg+1,istp,id-1)
     &                         -cb*ett0lm(ldeg-1,istp,id-1)
                  epp0lm(ldeg,istp,id)=epp0lm(ldeg,istp,id-1)
     &                         -ca*epp0lm(ldeg+1,istp,id-1)
     &                         -cb*epp0lm(ldeg-1,istp,id-1)
                endif
              enddo
            enddo
c
c           m = 1
c
            do istp=1,3
              if(needu)then
                utlm(0,istp,id)=(0.d0,0.d0)
              endif
              if(needg)then
                gtlm(0,istp,id)=(0.d0,0.d0)
              endif
              if(grad)then
                ertlm(0,istp,id)=(0.d0,0.d0)
                etrlm(0,istp,id)=(0.d0,0.d0)
                ettalm(0,istp,id)=(0.d0,0.d0)
                eppalm(0,istp,id)=(0.d0,0.d0)
              endif
            enddo
            do istp=4,5
              if(needu)then
                urlm(0,istp,id)=(0.d0,0.d0)
                utlm(0,istp,id)=(0.d0,0.d0)
                uplm(0,istp,id)=(0.d0,0.d0)
              endif
              if(needg)then
                grlm(0,istp,id)=(0.d0,0.d0)
                gtlm(0,istp,id)=(0.d0,0.d0)
                gplm(0,istp,id)=(0.d0,0.d0)
              endif
              if(grad)then
                errlm(0,istp,id)=(0.d0,0.d0)
                ertlm(0,istp,id)=(0.d0,0.d0)
                erplm(0,istp,id)=(0.d0,0.d0)
                etrlm(0,istp,id)=(0.d0,0.d0)
                ett0lm(0,istp,id)=(0.d0,0.d0)
                etp0lm(0,istp,id)=(0.d0,0.d0)
                eprlm(0,istp,id)=(0.d0,0.d0)
                ept0lm(0,istp,id)=(0.d0,0.d0)
                epp0lm(0,istp,id)=(0.d0,0.d0)
              endif
            enddo
c
            do ldeg=1,ldegf-1-id
              ca=dcmplx(dble(ldeg+2)/dble(2*ldeg+3),0.d0)
              cb=dcmplx(dble(ldeg-1)/dble(2*ldeg-1),0.d0)
              do istp=1,3
                if(needu)then
                  utlm(ldeg,istp,id)=utlm(ldeg,istp,id-1)
     &                         -ca*utlm(ldeg+1,istp,id-1)
     &                         -cb*utlm(ldeg-1,istp,id-1)
                endif
                if(needg)then
                  gtlm(ldeg,istp,id)=gtlm(ldeg,istp,id-1)
     &                         -ca*gtlm(ldeg+1,istp,id-1)
     &                         -cb*gtlm(ldeg-1,istp,id-1)
                endif
                if(grad)then
                  ertlm(ldeg,istp,id)=ertlm(ldeg,istp,id-1)
     &                           -ca*ertlm(ldeg+1,istp,id-1)
     &                           -cb*ertlm(ldeg-1,istp,id-1)
                  etrlm(ldeg,istp,id)=etrlm(ldeg,istp,id-1)
     &                           -ca*etrlm(ldeg+1,istp,id-1)
     &                           -cb*etrlm(ldeg-1,istp,id-1)
                  ettalm(ldeg,istp,id)=ettalm(ldeg,istp,id-1)
     &                           -ca*ettalm(ldeg+1,istp,id-1)
     &                           -cb*ettalm(ldeg-1,istp,id-1)
                  eppalm(ldeg,istp,id)=eppalm(ldeg,istp,id-1)
     &                           -ca*eppalm(ldeg+1,istp,id-1)
     &                           -cb*eppalm(ldeg-1,istp,id-1)
                endif
              enddo
              do istp=4,5
                if(needu)then
                  urlm(ldeg,istp,id)=urlm(ldeg,istp,id-1)
     &                      -ca*urlm(ldeg+1,istp,id-1)
     &                      -cb*urlm(ldeg-1,istp,id-1)
                  utlm(ldeg,istp,id)=utlm(ldeg,istp,id-1)
     &                      -ca*utlm(ldeg+1,istp,id-1)
     &                      -cb*utlm(ldeg-1,istp,id-1)
                  uplm(ldeg,istp,id)=uplm(ldeg,istp,id-1)
     &                      -ca*uplm(ldeg+1,istp,id-1)
     &                      -cb*uplm(ldeg-1,istp,id-1)
                endif
                if(needg)then
                  grlm(ldeg,istp,id)=grlm(ldeg,istp,id-1)
     &                      -ca*grlm(ldeg+1,istp,id-1)
     &                      -cb*grlm(ldeg-1,istp,id-1)
                  gtlm(ldeg,istp,id)=gtlm(ldeg,istp,id-1)
     &                      -ca*gtlm(ldeg+1,istp,id-1)
     &                      -cb*gtlm(ldeg-1,istp,id-1)
                  gplm(ldeg,istp,id)=gplm(ldeg,istp,id-1)
     &                      -ca*gplm(ldeg+1,istp,id-1)
     &                      -cb*gplm(ldeg-1,istp,id-1)
                endif
                if(grad)then
                  errlm(ldeg,istp,id)=errlm(ldeg,istp,id-1)
     &                       -ca*errlm(ldeg+1,istp,id-1)
     &                       -cb*errlm(ldeg-1,istp,id-1)
                  ertlm(ldeg,istp,id)=ertlm(ldeg,istp,id-1)
     &                       -ca*ertlm(ldeg+1,istp,id-1)
     &                       -cb*ertlm(ldeg-1,istp,id-1)
                  erplm(ldeg,istp,id)=erplm(ldeg,istp,id-1)
     &                       -ca*erplm(ldeg+1,istp,id-1)
     &                       -cb*erplm(ldeg-1,istp,id-1)
                  etrlm(ldeg,istp,id)=etrlm(ldeg,istp,id-1)
     &                       -ca*etrlm(ldeg+1,istp,id-1)
     &                       -cb*etrlm(ldeg-1,istp,id-1)
                  ett0lm(ldeg,istp,id)=ett0lm(ldeg,istp,id-1)
     &                        -ca*ett0lm(ldeg+1,istp,id-1)
     &                        -cb*ett0lm(ldeg-1,istp,id-1)
                  etp0lm(ldeg,istp,id)=etp0lm(ldeg,istp,id-1)
     &                        -ca*etp0lm(ldeg+1,istp,id-1)
     &                        -cb*etp0lm(ldeg-1,istp,id-1)
                  eprlm(ldeg,istp,id)=eprlm(ldeg,istp,id-1)
     &                       -ca*eprlm(ldeg+1,istp,id-1)
     &                       -cb*eprlm(ldeg-1,istp,id-1)
                  ept0lm(ldeg,istp,id)=ept0lm(ldeg,istp,id-1)
     &                        -ca*ept0lm(ldeg+1,istp,id-1)
     &                        -cb*ept0lm(ldeg-1,istp,id-1)
                  epp0lm(ldeg,istp,id)=epp0lm(ldeg,istp,id-1)
     &                        -ca*epp0lm(ldeg+1,istp,id-1)
     &                        -cb*epp0lm(ldeg-1,istp,id-1)
                endif
              enddo
            enddo
c
c           m = 2
c
            do ldeg=0,1
              if(grad)then
                do istp=4,5
                  ettalm(ldeg,istp,id)=(0.d0,0.d0)
                  ettblm(ldeg,istp,id)=(0.d0,0.d0)
                  etpalm(ldeg,istp,id)=(0.d0,0.d0)
                  etpblm(ldeg,istp,id)=(0.d0,0.d0)
                  eptalm(ldeg,istp,id)=(0.d0,0.d0)
                  eptblm(ldeg,istp,id)=(0.d0,0.d0)
                  eppalm(ldeg,istp,id)=(0.d0,0.d0)
                  eppblm(ldeg,istp,id)=(0.d0,0.d0)
                enddo
              endif
c
              if(needu)then
                urlm(ldeg,6,id)=(0.d0,0.d0)
                utlm(ldeg,6,id)=(0.d0,0.d0)
                uplm(ldeg,6,id)=(0.d0,0.d0)
              endif
              if(needg)then
                grlm(ldeg,6,id)=(0.d0,0.d0)
                gtlm(ldeg,6,id)=(0.d0,0.d0)
                gplm(ldeg,6,id)=(0.d0,0.d0)
              endif
              if(grad)then
                errlm(ldeg,6,id)=(0.d0,0.d0)
                ertlm(ldeg,6,id)=(0.d0,0.d0)
                erplm(ldeg,6,id)=(0.d0,0.d0)
                etrlm(ldeg,6,id)=(0.d0,0.d0)
                ett0lm(ldeg,6,id)=(0.d0,0.d0)
                ettalm(ldeg,6,id)=(0.d0,0.d0)
                ettblm(ldeg,6,id)=(0.d0,0.d0)
                etp0lm(ldeg,6,id)=(0.d0,0.d0)
                etpalm(ldeg,6,id)=(0.d0,0.d0)
                eprlm(ldeg,6,id)=(0.d0,0.d0)
                ept0lm(ldeg,6,id)=(0.d0,0.d0)
                eptalm(ldeg,6,id)=(0.d0,0.d0)
                epp0lm(ldeg,6,id)=(0.d0,0.d0)
                eppalm(ldeg,6,id)=(0.d0,0.d0)
                eppblm(ldeg,6,id)=(0.d0,0.d0)
              endif
            enddo
c
            do ldeg=2,ldegf-1-id
              ca=dcmplx(dble(ldeg+3)/dble(2*ldeg+3),0.d0)
              cb=dcmplx(dble(ldeg-2)/dble(2*ldeg-1),0.d0)
              if(grad)then
                do istp=4,5
                  ettalm(ldeg,istp,id)=ettalm(ldeg,istp,id-1)
     &                        -ca*ettalm(ldeg+1,istp,id-1)
     &                        -cb*ettalm(ldeg-1,istp,id-1)
                  ettblm(ldeg,istp,id)=ettblm(ldeg,istp,id-1)
     &                        -ca*ettblm(ldeg+1,istp,id-1)
     &                        -cb*ettblm(ldeg-1,istp,id-1)
                  etpalm(ldeg,istp,id)=etpalm(ldeg,istp,id-1)
     &                        -ca*etpalm(ldeg+1,istp,id-1)
     &                        -cb*etpalm(ldeg-1,istp,id-1)
                  etpblm(ldeg,istp,id)=etpblm(ldeg,istp,id-1)
     &                        -ca*etpblm(ldeg+1,istp,id-1)
     &                        -cb*etpblm(ldeg-1,istp,id-1)
                  eptalm(ldeg,istp,id)=eptalm(ldeg,istp,id-1)
     &                        -ca*eptalm(ldeg+1,istp,id-1)
     &                        -cb*eptalm(ldeg-1,istp,id-1)
                  eptblm(ldeg,istp,id)=eptblm(ldeg,istp,id-1)
     &                        -ca*eptblm(ldeg+1,istp,id-1)
     &                        -cb*eptblm(ldeg-1,istp,id-1)
                  eppalm(ldeg,istp,id)=eppalm(ldeg,istp,id-1)
     &                        -ca*eppalm(ldeg+1,istp,id-1)
     &                        -cb*eppalm(ldeg-1,istp,id-1)
                  eppblm(ldeg,istp,id)=eppblm(ldeg,istp,id-1)
     &                        -ca*eppblm(ldeg+1,istp,id-1)
     &                        -cb*eppblm(ldeg-1,istp,id-1)
                enddo
              endif
c
              if(needu)then
                urlm(ldeg,6,id)=urlm(ldeg,6,id-1)
     &                    -ca*urlm(ldeg+1,6,id-1)
     &                    -cb*urlm(ldeg-1,6,id-1)
                utlm(ldeg,6,id)=utlm(ldeg,6,id-1)
     &                    -ca*utlm(ldeg+1,6,id-1)
     &                    -cb*utlm(ldeg-1,6,id-1)
                uplm(ldeg,6,id)=uplm(ldeg,6,id-1)
     &                    -ca*uplm(ldeg+1,6,id-1)
     &                    -cb*uplm(ldeg-1,6,id-1)
              endif
              if(needg)then
                grlm(ldeg,6,id)=grlm(ldeg,6,id-1)
     &                    -ca*grlm(ldeg+1,6,id-1)
     &                    -cb*grlm(ldeg-1,6,id-1)
                gtlm(ldeg,6,id)=gtlm(ldeg,6,id-1)
     &                    -ca*gtlm(ldeg+1,6,id-1)
     &                    -cb*gtlm(ldeg-1,6,id-1)
                gplm(ldeg,6,id)=gplm(ldeg,6,id-1)
     &                    -ca*gplm(ldeg+1,6,id-1)
     &                    -cb*gplm(ldeg-1,6,id-1)
              endif
              if(grad)then
                errlm(ldeg,6,id)=errlm(ldeg,6,id-1)
     &                     -ca*errlm(ldeg+1,6,id-1)
     &                     -cb*errlm(ldeg-1,6,id-1)
                ertlm(ldeg,6,id)=ertlm(ldeg,6,id-1)
     &                     -ca*ertlm(ldeg+1,6,id-1)
     &                     -cb*ertlm(ldeg-1,6,id-1)
                erplm(ldeg,6,id)=erplm(ldeg,6,id-1)
     &                     -ca*erplm(ldeg+1,6,id-1)
     &                     -cb*erplm(ldeg-1,6,id-1)
                etrlm(ldeg,6,id)=etrlm(ldeg,6,id-1)
     &                     -ca*etrlm(ldeg+1,6,id-1)
     &                     -cb*etrlm(ldeg-1,6,id-1)
                ett0lm(ldeg,6,id)=ett0lm(ldeg,6,id-1)
     &                      -ca*ett0lm(ldeg+1,6,id-1)
     &                      -cb*ett0lm(ldeg-1,6,id-1)
                ettalm(ldeg,6,id)=ettalm(ldeg,6,id-1)
     &                      -ca*ettalm(ldeg+1,6,id-1)
     &                      -cb*ettalm(ldeg-1,6,id-1)
                ettblm(ldeg,6,id)=ettblm(ldeg,6,id-1)
     &                      -ca*ettblm(ldeg+1,6,id-1)
     &                      -cb*ettblm(ldeg-1,6,id-1)
                etp0lm(ldeg,6,id)=etp0lm(ldeg,6,id-1)
     &                      -ca*etp0lm(ldeg+1,6,id-1)
     &                      -cb*etp0lm(ldeg-1,6,id-1)
                etpalm(ldeg,6,id)=etpalm(ldeg,6,id-1)
     &                      -ca*etpalm(ldeg+1,6,id-1)
     &                      -cb*etpalm(ldeg-1,6,id-1)
                eprlm(ldeg,6,id)=eprlm(ldeg,6,id-1)
     &                     -ca*eprlm(ldeg+1,6,id-1)
     &                     -cb*eprlm(ldeg-1,6,id-1)
                ept0lm(ldeg,6,id)=ept0lm(ldeg,6,id-1)
     &                      -ca*ept0lm(ldeg+1,6,id-1)
     &                      -cb*ept0lm(ldeg-1,6,id-1)
                eptalm(ldeg,6,id)=eptalm(ldeg,6,id-1)
     &                      -ca*eptalm(ldeg+1,6,id-1)
     &                      -cb*eptalm(ldeg-1,6,id-1)
                epp0lm(ldeg,6,id)=epp0lm(ldeg,6,id-1)
     &                      -ca*epp0lm(ldeg+1,6,id-1)
     &                      -cb*epp0lm(ldeg-1,6,id-1)
                eppalm(ldeg,6,id)=eppalm(ldeg,6,id-1)
     &                      -ca*eppalm(ldeg+1,6,id-1)
     &                      -cb*eppalm(ldeg-1,6,id-1)
                eppblm(ldeg,6,id)=eppblm(ldeg,6,id-1)
     &                      -ca*eppblm(ldeg+1,6,id-1)
     &                      -cb*eppblm(ldeg-1,6,id-1)
              endif
            enddo
          enddo
c
          do is=isg1(ig),isg2(ig)
            wavelet=wvf(lf,is)
     &             *cdexp(-dcmplx(-fi,f)*dcmplx(PI2*togs(is),0.d0))
            do ir=1,nr
              if(npass.eq.2.and.(axis_only.neqv.(dis(is,ir).eq.0.d0)))cycle
c             All active orders share the Legendre table.
              pair=int(is-isg1(ig),8)*nr+ir
              if(pair.le.ncache)then
                slot=int(pair)
              else
                slot=0
                call legendre(dis(is,ir),pcache(0,0,slot),
     &                        bounds(4,0),nleg)
              endif
c
c             The nine weights multiply the six radial/meridional
c             and three transverse terms in the 2024 convention.
              if(basis6)then
c               Mrr, Mtt, Mpp, Mrt, Mrp, Mtp in this order.
                w=0.d0
                w(2,1:3)=1.d0/3.d0
                w(3,1:3)=-w(2,1:3)
                w(3,1)=1.d0-w(2,1)
                w(6,2)=0.5d0*cs2a(is,ir)
                w(6,3)=-w(6,2)
                w(5,4)=csa(is,ir)
                if(compact_basis)then
c                 Reflection across the source meridian separates
c                 odd and even numbers of east indices for polar
c                 tensors. Rotation has the opposite parity.
c                 At zero longitude the transverse responses of Mrp
c                 and Mtp fit the unused odd parts of Mpp and Mtt.
                  w(8,3)=-csa(is,ir)
                  w(9,2)=cs2a(is,ir)
                else
                  w(9,2)=-0.5d0*ss2a(is,ir)
                  w(9,3)=-w(9,2)
                  w(5,5)=ssa(is,ir)
                  w(8,4)=ssa(is,ir)
                  w(8,5)=-csa(is,ir)
                  w(6,6)=ss2a(is,ir)
                  w(9,6)=cs2a(is,ir)
                endif
              else
                w(1,1)=sf3(is)
                w(2,1)=expl(is)
                w(3,1)=clvd(is)
                w(4,1)=(sf1(is)*csa(is,ir)+sf2(is)*ssa(is,ir))
                w(5,1)=(ds31(is)*csa(is,ir)+ds23(is)*ssa(is,ir))
                w(6,1)=(ss12(is)*ss2a(is,ir)+ss11(is)*cs2a(is,ir))
                w(7,1)=(sf1(is)*ssa(is,ir)-sf2(is)*csa(is,ir))
                w(8,1)=(ds31(is)*ssa(is,ir)-ds23(is)*csa(is,ir))
                w(9,1)=(ss12(is)*cs2a(is,ir)-ss11(is)*ss2a(is,ir))
              endif
              if(tensor)then
                rot(1,1)=ssb(is,ir)
                rot(1,2)=csb(is,ir)
                rot(2,1)=-csb(is,ir)
                rot(2,2)=ssb(is,ir)
              endif
c
              if(needu)then
                ur_sum=0.d0
                ut_sum=0.d0
                up_sum=0.d0
              endif
              if(needg)then
                gr_sum=0.d0
                gt_sum=0.d0
                gp_sum=0.d0
              endif
              if(grad)then
                rt_sum=0.d0
                rp_sum=0.d0
                tr_sum=0.d0
                pr_sum=0.d0
                tp_sum=0.d0
                pt_sum=0.d0
              endif
              if(tensor)then
                rr_sum=0.d0
                tt_sum=0.d0
                pp_sum=0.d0
              endif
c
              call choose_orders(dble(ssf(is,ir)))
              if(hasref)then
                call restore_reference(dble(csd(is,ir)),dble(ssd(is,ir)),
     &               dble(ssf(is,ir)),zref,coeff)
                if(plane)then
                  call restore_inverse(dble(csd(is,ir)),dble(ssd(is,ir)),
     &                                 dble(ssf(is,ir)))
                endif
              endif
              do id=0,nd
                if(all(gain(id,:).eq.0.d0))cycle
                do ldeg=bounds(1,id),bounds(4,id)
                  cfac=window(ldeg,id)*wavelet
                  cp0=pcache(ldeg,0,slot)*cfac
                  cp1=pcache(ldeg,1,slot)*cfac
                  cp2=pcache(ldeg,2,slot)*cfac
                  yr(1:3)=cp0
                  yr(4:5)=cp1*ssd(is,ir)
                  yr(6)=cp2*ssd(is,ir)**2
                  if(id.eq.0)then
                    call direct_angular(ldeg,csd(is,ir),ssd(is,ir))
                  else
                    call diff_angular(ldeg,id,csd(is,ir),ssd(is,ir))
                  endif
                  if(gain(id,1).gt.0.d0)then
                    ur_sum=ur_sum+gain(id,1)*urlm(ldeg,:,id)*yr
                    ut_sum=ut_sum+gain(id,1)*ut
                    up_sum=up_sum+gain(id,1)*up(4:6)
                  endif
                  if(gain(id,3).gt.0.d0)then
                    gr_sum=gr_sum+gain(id,3)*grlm(ldeg,:,id)*yr
                    gt_sum=gt_sum+gain(id,3)*gt
                    gp_sum=gp_sum+gain(id,3)*gp(4:6)
                  endif
                  if(gain(id,2).eq.0.d0)cycle
                  rt_sum=rt_sum+gain(id,2)*drt
                  rp_sum=rp_sum+gain(id,2)*drp(4:6)
                  tr_sum=tr_sum+gain(id,2)*dtr
                  pr_sum=pr_sum+gain(id,2)*dphi_r(4:6)
                  tp_sum=tp_sum+gain(id,2)*dtp(4:6)
                  pt_sum=pt_sum+gain(id,2)*dpt(4:6)
                  if(.not.tensor)cycle
                  rr_sum=rr_sum+gain(id,2)*errlm(ldeg,:,id)*yr
                  tt_sum=tt_sum+gain(id,2)*dtt
                  pp_sum=pp_sum+gain(id,2)*dpp
                enddo
              enddo
c
              do ib=1,nb
                if(needu)then
                  dur=sum(w(1:6,ib)*ur_sum)
                  dut=sum(w(1:6,ib)*ut_sum)
                  dup=sum(w(7:9,ib)*up_sum)
                  ue(lf,ir,ib)=ue(lf,ir,ib)+dut*ssb(is,ir)+dup*csb(is,ir)
                  un(lf,ir,ib)=un(lf,ir,ib)-dut*csb(is,ir)+dup*ssb(is,ir)
                  uz(lf,ir,ib)=uz(lf,ir,ib)+dur
                endif
                if(needg)then
                  dgr=sum(w(1:6,ib)*gr_sum)
                  dgt=sum(w(1:6,ib)*gt_sum)
                  dgp=sum(w(7:9,ib)*gp_sum)
                  ge(lf,ir,ib)=ge(lf,ir,ib)+dgt*ssb(is,ir)+dgp*csb(is,ir)
                  gn(lf,ir,ib)=gn(lf,ir,ib)-dgt*csb(is,ir)+dgp*ssb(is,ir)
                  gz(lf,ir,ib)=gz(lf,ir,ib)+dgr
                endif
                if(.not.grad)cycle
                urdt=sum(w(1:6,ib)*rt_sum)
                urdp=sum(w(7:9,ib)*rp_sum)
                utdr=sum(w(1:6,ib)*tr_sum)
                updr=sum(w(7:9,ib)*pr_sum)
                utdp=sum(w(7:9,ib)*tp_sum)
                updt=sum(w(7:9,ib)*pt_sum)
                if(spin)then
                  roe(lf,ir,ib)=roe(lf,ir,ib)+(0.5d0,0.d0)
     &            *( (urdp-updr)*ssb(is,ir)+(utdr-urdt)*csb(is,ir))
                  ron(lf,ir,ib)=ron(lf,ir,ib)+(0.5d0,0.d0)
     &            *(-(urdp-updr)*csb(is,ir)+(utdr-urdt)*ssb(is,ir))
                  roz(lf,ir,ib)=roz(lf,ir,ib)+(0.5d0,0.d0)*(updt-utdp)
                endif
                if(.not.tensor)cycle
                urdr=sum(w(1:6,ib)*rr_sum)
                utdt=sum(w(1:6,ib)*tt_sum)
                updp=sum(w(1:6,ib)*pp_sum)
c               Rotate the horizontal block and the two shears.
                rtz(1,1)=utdt
                rtz(1,2)=(0.5d0,0.d0)*(utdp+updt)
                rtz(1,3)=(0.5d0,0.d0)*(utdr+urdt)
                rtz(2,1)=(0.5d0,0.d0)*(updt+utdp)
                rtz(2,2)=updp
                rtz(2,3)=(0.5d0,0.d0)*(updr+urdp)
                do j=1,3
                  do i=1,2
                    swp(i,j)=rot(i,1)*rtz(1,j)
     &                        +rot(i,2)*rtz(2,j)
                  enddo
                enddo
                do j=1,2
                  do i=1,j
                    enz(i,j)=swp(i,1)*rot(j,1)
     &                        +swp(i,2)*rot(j,2)
                  enddo
                  enz(j,3)=swp(j,3)
                enddo
                enz(3,3)=urdr
                if(needstrain)then
                  uee(lf,ir,ib)=uee(lf,ir,ib)+enz(1,1)
                  uen(lf,ir,ib)=uen(lf,ir,ib)+enz(1,2)
                  uez(lf,ir,ib)=uez(lf,ir,ib)+enz(1,3)
                  unn(lf,ir,ib)=unn(lf,ir,ib)+enz(2,2)
                  unz(lf,ir,ib)=unz(lf,ir,ib)+enz(2,3)
                  uzz(lf,ir,ib)=uzz(lf,ir,ib)+enz(3,3)
                endif
                if(needstress)then
                  eii=enz(1,1)+enz(2,2)+enz(3,3)
c
                  see(lf,ir,ib)=see(lf,ir,ib)
     &                    +lamr*eii+(2.d0,0.d0)*muer*enz(1,1)
                  sen(lf,ir,ib)=sen(lf,ir,ib)
     &                    +(2.d0,0.d0)*muer*enz(1,2)
                  sez(lf,ir,ib)=sez(lf,ir,ib)
     &                    +(2.d0,0.d0)*muer*enz(1,3)
                  snn(lf,ir,ib)=snn(lf,ir,ib)
     &                    +lamr*eii+(2.d0,0.d0)*muer*enz(2,2)
                  snz(lf,ir,ib)=snz(lf,ir,ib)
     &                    +(2.d0,0.d0)*muer*enz(2,3)
                  szz(lf,ir,ib)=szz(lf,ir,ib)
     &                    +lamr*eii+(2.d0,0.d0)*muer*enz(3,3)
                endif
              enddo
            enddo
          enddo
          enddo
          write(*,'(i6,a,f10.4,3(a,i0))')lf,'.',1.0d+03*f,
     &                        ' mHz: spectra read: ',ldegf,
     &                        ', used: ',ldeglw,' - ',ldegneed
          lfused=lf
        enddo
400     continue
        if(needuv)then
          close(21)
          close(22)
          close(23)
        endif
        if(grad)then
          close(24)
          close(25)
          close(26)
        endif
        if(needg)then
          close(27)
          close(28)
        endif
        write(*,'(a,i0,a,3(1x,i0))')' Kummer fits: ',nfit,
     &           '   Primary orders (0/1/2):',chosen
        deallocate(pcache)
        if(lfused.lt.nfcut)then
          write(*,'(a,i6,a)')' Warning: Only ',lfused,
     &    ' spectra read from '//specfile(ig)(1:40)
        else
          write(*,'(i6,a)')lfused,' spectra read from '
     &                      //specfile(ig)(1:40)
        endif
500     continue
      enddo
c
c     Inputs and spectral work arrays belong to qpgetinp. The
c     selected output arrays remain live through qpfftinv.
      deallocate(window,refbase,qr,delta_w,measure,probe,
     &           wvf,expl,clvd,ss12,ss11,ds31,ds23,
     &           sf1,sf2,sf3,dis,ssa,csa,ssb,csb,ssd,csd,ssf,
     &           ss2a,cs2a)
c
      return
c
      contains
c
      subroutine prepare_reference
c     Kummer subtraction operates on primitive spectra, before shifting
c     derivative terms. Never extend an intentional slowness or disk cut.
      integer l,j,m
      real*8 rho
      coeff=0.d0
      hasref=.false.
      if(axis_only.or..not.fullwave.or.grnrr0(ig).gt.0.d0.or.ldegf.lt.48)return
      if(min(rrs,dble(rrr)).le.0.d0)return
      zref=min(rrs,dble(rrr))/max(rrs,dble(rrr))
      rho=-dble(ldegf)*log(zref)
c     A short tail cannot constrain extrapolation over many e-folds.
c     A very long tail needs no analytic continuation.
      if(plane)then
        zref=1.d0
        extra=0.d0
        allocate(basis(0:ldegf,-3:2))
        call qp_plane_basis(ldegf,basis,nodes,weights)
      else if(rho.lt.3.d0.or.rho.gt.24.d0)then
        return
      endif
      do m=0,2
        do l=m,ldegf
          refbase(l)=zref**l
          if(m.ge.1)refbase(l)=refbase(l)/dble(l+1)
          if(m.ge.2)refbase(l)=refbase(l)/dble(l+2)
        enddo
        do j=1,6
          if(orders(j).ne.m)cycle
          if(needuv)then
            call fit_reference(ul0(:,j),j,1)
            call fit_reference(vl0(:,j),j,2)
            if(j.ge.4)call fit_reference(wl0(:,j),j,3)
          endif
          if(grad)then
            call fit_reference(el0(:,j),j,4)
            call fit_reference(fl0(:,j),j,5)
            if(j.ge.4)call fit_reference(gl0(:,j),j,6)
          endif
          if(needg)then
            call fit_reference(pl0(:,j),j,7)
            call fit_reference(ql0(:,j),j,8)
          endif
        enddo
      enddo
      if(allocated(basis))deallocate(basis)
      end subroutine prepare_reference
c
      subroutine fit_reference(a,j,channel)
c     Fit the scaled complex tail with real, reorthogonalized columns.
c     Predict the withheld top 15% before allowing an infinite add-back.
      integer,intent(in) :: j,channel
      complex*16,intent(inout) :: a(0:)
      integer l,lo,mid,n,p,k,h,it,degree
      real*8 r(0:3,0:3),norm,err,power,delta,scale
      complex*16 c(0:3),v
      real*8 best
      complex*16 cp(-3:2)
      real*8 offset
      logical valid
      if(plane)then
        call qp_plane_fit(ldegf,a,j,channel,basis,cp,valid)
        if(.not.valid)return
        call qp_plane_subtract(ldegf,a,orders(j),basis,cp)
c       restore_reference differentiates exp(t*(l/n-1)); translate
c       y=(l+1/2)/n to that coordinate before taking the Abel limit.
c       For m=0, (z*d/dz + 1/2)G vanishes identically at z=1
c       off the axis. Drop this contact term after subtraction,
c       before combining nearly cancelling Taylor coefficients.
        if(orders(j).eq.0)cp(1)=0.d0
        offset=1.d0+0.5d0/ldegf
        coeff(0,channel,j)=cp(0)+offset*(cp(1)+offset*cp(2))
        coeff(1,channel,j)=cp(1)+2.d0*offset*cp(2)
        coeff(2,channel,j)=cp(2)
        extra(1:3,channel,j)=cp(-1:-3:-1)
        nfit=nfit+1
        hasref=.true.
        return
      endif
      degree=-1
      best=huge(1.d0)
      n=ldegf
      lo=3*n/5
      mid=17*n/20
      power=sum(abs(a(mid+1:n))**2)
      if(power.le.tiny(1.d0))return
      if(power.lt.1.d-24*sum(abs(a(orders(j):n))**2))return
      do p=0,3
        do l=lo,mid
          qr(l,p)=refbase(l)*(dble(l)/n-1.d0)**p
        enddo
        r(0:p,p)=0.d0
        do it=1,2
          do k=0,p-1
            delta=dot_product(qr(lo:mid,k),qr(lo:mid,p))
            r(k,p)=r(k,p)+delta
            qr(lo:mid,p)=qr(lo:mid,p)-delta*qr(lo:mid,k)
          enddo
        enddo
        norm=sqrt(sum(qr(lo:mid,p)**2))
        if(norm.le.tiny(1.d0))return
        r(p,p)=norm
        qr(lo:mid,p)=qr(lo:mid,p)/norm
        do k=p,0,-1
          v=sum(qr(lo:mid,k)*a(lo:mid))
          do h=k+1,p
            v=v-r(k,h)*c(h)
          enddo
          c(k)=v/r(k,k)
        enddo
        err=0.d0
        do l=mid+1,n
          scale=dble(l)/n-1.d0
          v=c(p)
          do k=p-1,0,-1
            v=c(k)+scale*v
          enddo
          err=err+abs(a(l)-refbase(l)*v)**2
        enddo
c       Favor the simpler extrapolation unless the withheld RMS
c       improves by a factor of ten. Stop at numerical agreement.
        if(err.le.1.d-5*power.and.err.le.0.01d0*best)then
          degree=p
          best=err
          coeff(0:p,channel,j)=c(0:p)
          if(err.le.1.d-20*power)exit
        endif
      enddo
      if(degree.lt.0)return
      c=coeff(:,channel,j)
      do l=orders(j),n
        scale=dble(l)/n-1.d0
        v=c(degree)
        do k=degree-1,0,-1
          v=c(k)+scale*v
        enddo
        a(l)=a(l)-refbase(l)*v
      enddo
      nfit=nfit+1
      hasref=.true.
      end subroutine fit_reference
c
      pure function mul(a,b) result(c)
c     Taylor coefficients, not derivatives. Keep terms through t^3.
      real*8,intent(in) :: a(0:3),b(0:3)
      real*8 c(0:3)
      integer k
      do k=0,3
        c(k)=dot_product(a(0:k),b(k:0:-1))
      enddo
      end function mul
c
      pure function inverse(a) result(c)
      real*8,intent(in) :: a(0:3)
      real*8 c(0:3)
      integer k
      c(0)=1.d0/a(0)
      do k=1,3
        c(k)=-dot_product(a(1:k),c(k-1:0:-1))/a(0)
      enddo
      end function inverse
c
      subroutine restore_reference(cx,sx,q,radius,amplitude)
c     Evaluate the generating function and its x derivatives at
c     z exp(t/L). Multiplication by exp(-t) centers the powers at L.
      real*8,intent(in) :: cx,sx,q,radius
      complex*16,intent(in) :: amplitude(0:3,8,6)
      real*8,parameter :: one(0:3)=(/1.d0,0.d0,0.d0,0.d0/)
      real*8,parameter :: fact(0:3)=(/1.d0,1.d0,2.d0,6.d0/)
      real*8 z(0:3),h(0:3),root(0:3),t(0:3),b(0:3),u(0:3)
      real*8 g(0:3),gx(0:3),gxx(0:3),a(0:3),v(0:3),ax(0:3)
      integer k,m
      do k=0,3
        z(k)=radius/dble(ldegf)**k/fact(k)
      enddo
      h=mul(one-z,one-z)+2.d0*q*z
      root(0)=sqrt(h(0))
      do k=1,3
        root(k)=(h(k)-dot_product(root(1:k-1),root(k-1:1:-1)))
     &         /(2.d0*root(0))
      enddo
      t=inverse(root)
      b=mul(z,inverse(one-z+q*z+root))
      u=mul(b,one+t)
      v=mul(z,inverse(h))
      g=mul(t,(/1.d0,-1.d0,0.5d0,-1.d0/6.d0/))
      do m=0,2
        if(m.gt.0)g=mul(g,b)
        a=v+m*u
        ax=2.d0*mul(v,v)+m*(mul(u,u)+mul(mul(b,v),t))
        gx=mul(g,a)
        gxx=mul(g,mul(a,a)+ax)
        call project_reference(cx,sx,m,g,gx,gxx,amplitude,fact)
      enddo
      end subroutine restore_reference
c
      subroutine restore_inverse(cx,sx,q)
c     Sum the three real kernels before projecting the six moments.
c     The Laplace nodes need no Taylor derivatives in degree.
      real*8,intent(in) :: cx,sx,q
      real*8,parameter :: unity(0:3)=1.d0
      real*8 z,h,root,t,b,u,v,w,a,ax
      real*8 g(0:3,0:2),gx(0:3,0:2),gxx(0:3,0:2),wg(3)
      integer i,m
      g=0.d0
      gx=0.d0
      gxx=0.d0
      do i=1,nquad
        z=nodes(i)
        h=(1.d0-z)**2+2.d0*q*z
        root=sqrt(h)
        t=1.d0/root
        b=z/(1.d0-z+q*z+root)
        u=b*(1.d0+t)
        v=z/h
        w=t
        do m=0,2
          a=v+m*u
          ax=2.d0*v*v+m*(u*u+b*v*t)
          wg=weights(:,i)*w
          g(1:3,m)=g(1:3,m)+wg
          gx(1:3,m)=gx(1:3,m)+wg*a
          gxx(1:3,m)=gxx(1:3,m)+wg*(a*a+ax)
          w=w*b
        enddo
      enddo
      do m=0,2
        call project_reference(cx,sx,m,g(:,m),gx(:,m),gxx(:,m),extra,unity)
      enddo
      end subroutine restore_inverse
c
      subroutine project_reference(cx,sx,m,g,gx,gxx,amplitude,fact)
      real*8,intent(in) :: cx,sx,g(0:3),gx(0:3),gxx(0:3),fact(0:3)
      integer,intent(in) :: m
      complex*16,intent(in) :: amplitude(0:3,8,6)
      real*8 y(0:3),dy(0:3),qy(0:3),htt(0:3),hpp(0:3),htp(0:3)
      complex*16 c(0:3,8),tv,pv,vr,vp
      integer k,j
      select case(m)
      case(0)
        y=g
        dy=-sx*gx
        qy=0.d0
        hpp=-cx*gx
        htt=hpp+sx*sx*gxx
        htp=0.d0
      case(1)
        y=sx*g
        dy=cx*g-sx*sx*gx
        qy=-g
        htp=sx*gx
        hpp=-y-cx*htp
        htt=-y-3.d0*cx*htp+sx**3*gxx
      case(2)
        y=sx*sx*g
        dy=sx*(2.d0*cx*g-sx*sx*gx)
        qy=2.d0*sx*g
        htp=2.d0*(cx*g-sx*sx*gx)
        hpp=(2.d0*cx*cx-4.d0)*g-cx*sx*sx*gx
        htt=2.d0*(cx*cx-sx*sx)*g-5.d0*cx*sx*sx*gx+sx**4*gxx
      end select
      do j=1,6
        if(orders(j).ne.m)cycle
        do k=0,3
          c(k,:)=amplitude(k,:,j)*wavelet*fact(k)
        enddo
        if(needg)then
          gr_sum(j)=gr_sum(j)+sum(c(:,8)*y)
          gt_sum(j)=gt_sum(j)+sum(c(:,7)*dy)/rrr
          if(j.ge.4)gp_sum(j)=gp_sum(j)+sum(c(:,7)*qy)/rrr
        endif
        if(.not.needuv)cycle
        tv=sum(c(:,2)*dy-c(:,3)*qy)
        pv=sum(c(:,2)*qy-c(:,3)*dy)
        if(needu)then
          ur_sum(j)=ur_sum(j)+sum(c(:,1)*y)
          ut_sum(j)=ut_sum(j)+tv
          if(j.ge.4)up_sum(j)=up_sum(j)+pv
        endif
        if(.not.grad)cycle
        vr=(sum(c(:,1)*dy)-tv)/rrr
        vp=(sum(c(:,1)*qy)-pv)/rrr
        rt_sum(j)=rt_sum(j)+vr
        if(j.ge.4)rp_sum(j)=rp_sum(j)+vp
        if(abs(muer).gt.0.d0)then
          tr_sum(j)=tr_sum(j)+sum(c(:,5)*dy-c(:,6)*qy)/muer-vr
          if(j.ge.4)pr_sum(j)=pr_sum(j)
     &                         +sum(c(:,5)*qy-c(:,6)*dy)/muer-vp
        else
          tr_sum(j)=tr_sum(j)+vr
          if(j.ge.4)pr_sum(j)=pr_sum(j)+vp
        endif
        if(j.ge.4)then
          tp_sum(j)=tp_sum(j)+sum(c(:,2)*htp+c(:,3)*hpp)/rrr
          pt_sum(j)=pt_sum(j)+sum(c(:,2)*htp-c(:,3)*htt)/rrr
        endif
        if(.not.tensor)cycle
        rr_sum(j)=rr_sum(j)+sum(c(:,4)*y-lamr/rrr
     &                 *(2.d0*c(:,1)*y+c(:,2)*(htt+hpp)))/ksir
        tt_sum(j)=tt_sum(j)+sum(c(:,1)*y+c(:,2)*htt-c(:,3)*htp)/rrr
        pp_sum(j)=pp_sum(j)+sum(c(:,1)*y+c(:,2)*hpp+c(:,3)*htp)/rrr
      enddo
      end subroutine project_reference
c
      subroutine assess_tail
c     Compare two actual cutoffs before undoing the difference. The
c     Legendre norm follows from orthogonality. Derivative powers of
c     l(l+1) are proxies for angular gradients, not componentwise bounds.
      integer b(4),j,m,d,n,l
      real*8 ll,v
      eta=0.d0
      if(nd.eq.0)return
      do d=0,nd
        b=bounds(:,d)
        n=b(4)
        b(4)=9*n/10
        b(3)=4*b(4)/5
        call taper(b,n,delta_w(0,d))
        delta_w(0:n,d)=(window(0:n,d)-delta_w(0:n,d))**2
      enddo
      do m=0,2
        do l=m,ldegf
          ll=dble(l)*dble(l+1)
          v=1.d0/dble(2*l+1)
          if(m.ge.1)v=v*ll
          if(m.ge.2)v=v*(ll-2.d0)
          measure(l,0)=v
          measure(l,1)=v*ll
          measure(l,2)=v*ll*ll
        enddo
        do j=1,6
          if(orders(j).ne.m)cycle
          if(needuv)then
            call tail_power(ul0(:,j),m,0,1)
            call tail_power(vl0(:,j),m,1,1)
            if(j.ge.4)call tail_power(wl0(:,j),m,1,1)
          endif
          if(grad)then
            call tail_power(el0(:,j),m,0,2)
            call tail_power(fl0(:,j),m,1,2)
            if(j.ge.4)call tail_power(gl0(:,j),m,1,2)
          endif
          if(needg)then
            call tail_power(pl0(:,j),m,1,3)
            call tail_power(ql0(:,j),m,0,3)
          endif
        enddo
      enddo
      eta=sqrt(eta)
      end subroutine assess_tail
c
      subroutine tail_power(a,m,h,group)
      integer,intent(in) :: m,h,group
      complex*16,intent(in) :: a(0:)
      integer l,d,n,h1,g
      real*8 power,change
      n=bounds(4,0)
      probe(m:n,0)=a(m:n)
      do d=1,nd
        if(m.gt.0)probe(m-1,d-1)=0.d0
        do l=max(1,m),bounds(4,d)
          probe(l,d)=probe(l,d-1)
     &       -dble(l+m+1)/dble(2*l+3)*probe(l+1,d-1)
     &       -dble(l-m)/dble(2*l-1)*probe(l-1,d-1)
        enddo
        if(m.eq.0)probe(0,d)=probe(0,d-1)-probe(1,d-1)/3.d0
      enddo
c     U,V,W also contribute to gradients with one more angular
c     derivative. Each family is independent of the other output flags.
      do g=group,merge(2,group,group.eq.1.and.grad)
        if(g.eq.1.and..not.needu)cycle
        h1=h+g-group
        power=sum(measure(m:n,h1)*abs(a(m:n))**2)
        if(power.le.tiny(1.d0))cycle
        do d=0,nd
          change=0.d0
          do l=max(m,4*(9*bounds(4,d)/10)/5),bounds(4,d)
            change=change+measure(l,h1)*delta_w(l,d)*abs(probe(l,d))**2
          enddo
          eta(d,g)=eta(d,g)+change/power
        enddo
      enddo
      end subroutine tail_power
c
      subroutine choose_orders(q)
c     Nonnegative minimum-risk estimator for a common residual.
c     Minimize sum((e*b)^2)+sum(e*b)^2 with sum(b)=1. The first term
c     models uncorrelated errors and the second bounds coherent bias
c     *under the model*. No prescribed distance or transition width.
      real*8,intent(in) :: q
      real*8,parameter :: floorerr=64.d0*epsilon(1.d0)
      real*8 r(0:ndmax),left(0:ndmax),tau,total
      integer g,d,k
      gain=0.d0
      do g=1,3
        if((g.eq.1.and..not.needu).or.(g.eq.2.and..not.grad)
     &        .or.(g.eq.3.and..not.needg))cycle
        d=0
        if(nd.eq.0.or.q.eq.0.d0.or.eta(0,g).le.floorerr)then
          gain(0,g)=1.d0
        else
          r=(/1.d0,q,q*q/)/max(floorerr,eta(:,g))
          left=r
          d=maxloc(r,dim=1)-1
          total=0.d0
          tau=0.d0
          do k=1,nd+1
            if(maxval(left).le.tau)exit
            total=total+maxval(left)
            tau=total/dble(k+1)
            left(maxloc(left,dim=1)-1)=0.d0
          enddo
          left=max(0.d0,r-tau)
c         Fold b_d/q^d into the numerator without dividing by q.
          gain(:,g)=left/max(floorerr,eta(:,g))/dot_product(r,left)
        endif
        chosen(d)=chosen(d)+1
      enddo
      end subroutine choose_orders
c
      subroutine diff_angular(l,d,cx,sx)
c     The shifted coefficients already contain the angular derivative
c     recurrences. Restore the remaining sine and cosine factors.
      integer*4,intent(in) :: l,d
      complex*16,intent(in) :: cx,sx
      integer*4 j
      yt(1:3)=cp1*sx
      yt(4:5)=cp1
      yt(6)=cp2*sx
      if(needu)then
        ut=utlm(l,:,d)*yt
        up(4:6)=uplm(l,4:6,d)*yt(4:6)
      endif
      if(needg)then
        gt=gtlm(l,:,d)*yt
        gp(4:6)=gplm(l,4:6,d)*yt(4:6)
      endif
      if(.not.grad)return
      drt=ertlm(l,:,d)*yt
      dtr=etrlm(l,:,d)*yt
      drp(4:6)=erplm(l,4:6,d)*yt(4:6)
      dphi_r(4:6)=eprlm(l,4:6,d)*yt(4:6)
      do j=4,5
        dtp(j)=etp0lm(l,j,d)*yr(j)
     &        +(etpalm(l,j,d)+etpblm(l,j,d)*cx)*yt(6)
        dpt(j)=ept0lm(l,j,d)*yr(j)
     &        +(eptalm(l,j,d)*cx+eptblm(l,j,d))*yt(6)
      enddo
      dtp(6)=(etp0lm(l,6,d)+etpalm(l,6,d)*cx)*cp2
      dpt(6)=(ept0lm(l,6,d)*cx+eptalm(l,6,d))*cp2
      if(.not.tensor)return
      do j=1,3
        dtt(j)=ett0lm(l,j,d)*cp0+ettalm(l,j,d)*cp1*cx
        dpp(j)=epp0lm(l,j,d)*cp0+eppalm(l,j,d)*cp1*cx
      enddo
      do j=4,5
        dtt(j)=ett0lm(l,j,d)*yr(j)
     &        +(ettalm(l,j,d)*cx+ettblm(l,j,d))*yt(6)
        dpp(j)=epp0lm(l,j,d)*yr(j)
     &        +(eppalm(l,j,d)*cx+eppblm(l,j,d))*yt(6)
      enddo
      dtt(6)=ett0lm(l,6,d)*yr(6)
     &      +(ettalm(l,6,d)*cx+ettblm(l,6,d))*cp2
      dpp(6)=epp0lm(l,6,d)*yr(6)
     &      +(eppalm(l,6,d)*cx+eppblm(l,6,d))*cp2
      end subroutine diff_angular
c
      subroutine direct_angular(l,cx,sx)
c     For id=0 differentiate each harmonic before summation. Shifting
c     degree and then tapering would give the two horizontal directions
c     different weights, even at the same physical point.
      integer*4,intent(in) :: l
      complex*16,intent(in) :: cx,sx
      integer*4 j
      real*8 ll
      complex*16 y,dy,qy,htt,hpp,htp,dk2
c
c     y is the angular harmonic, (dy,qy) its surface gradient and
c     (htt,hpp,htp) its covariant Hessian, with the source's angular
c     weights factored out. cp0,cp1,cp2 carry the same degree taper.
      ll=dble(l)*dble(l+1)
      do j=1,6
        select case(j)
        case(1:3)
          y=cp0
          dy=-sx*cp1
          qy=0.d0
          hpp=-cx*cp1
          htt=-ll*y-hpp
          htp=0.d0
        case(4:5)
          y=sx*cp1
          dy=cx*cp1-sx**2*cp2
          qy=-cp1
          htp=sx*cp2
          hpp=-y-cx*htp
          htt=-ll*y-hpp
        case(6)
c         d(sin^2(Delta)*P'')/dDelta divided by sin(Delta).
          dk2=(ll-2.d0)*cp1-2.d0*cx*cp2
          if(sx.eq.0.d0)dk2=2.d0*cp2
          y=sx**2*cp2
          dy=sx*dk2
          qy=2.d0*sx*cp2
          htp=2.d0*(dk2-cx*cp2)
          hpp=cx*dk2-4.d0*cp2
          htt=-ll*y-hpp
        end select
        if(needg)then
          gt(j)=pl0(l,j)*dy/rrr
          gp(j)=pl0(l,j)*qy/rrr
        endif
        if(.not.needuv)cycle
        ut(j)=vl0(l,j)*dy-wl0(l,j)*qy
        up(j)=vl0(l,j)*qy-wl0(l,j)*dy
        if(.not.grad)cycle
        drt(j)=(ul0(l,j)*dy-ut(j))/rrr
        drp(j)=(ul0(l,j)*qy-up(j))/rrr
        if(cdabs(muer).gt.0.d0)then
          dtr(j)=(fl0(l,j)*dy-gl0(l,j)*qy)/muer-drt(j)
          dphi_r(j)=(fl0(l,j)*qy-gl0(l,j)*dy)/muer-drp(j)
        else
          dtr(j)=drt(j)
          dphi_r(j)=drp(j)
        endif
        dtp(j)=(vl0(l,j)*htp+wl0(l,j)*hpp)/rrr
        dpt(j)=(vl0(l,j)*htp-wl0(l,j)*htt)/rrr
        if(.not.tensor)cycle
        dtt(j)=(ul0(l,j)*y+vl0(l,j)*htt-wl0(l,j)*htp)/rrr
        dpp(j)=(ul0(l,j)*y+vl0(l,j)*hpp+wl0(l,j)*htp)/rrr
      enddo
      end subroutine direct_angular
      end

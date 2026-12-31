      subroutine qpwvint(ierr)
      use qpalloc
      implicit none
      integer*4 ierr
c
      integer*4 i,j,k,id,is,isg,ir,ig,nd,nt0,nf0,ntcut0,nfcut0,ishift
      integer*4 lf,lf1,istp,ldeg,ldegf,ldeg0,lfused
      integer*4 istat,ldegup,ldeglw,ldegneed
      real*8 sarc,anorm,slwcut,sigma,delta
      real*8 f,x,dt0,df0,rn,re,azi,bazi,bazi0,rr0,rrs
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
c     Direct angular kernels at one degree, shared by all bases.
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
      allocate(tap(0:ldegmax),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: tap not allocated!'
      allocate(ldegtap(4,ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: ldegtap not allocated!'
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
      allocate(idr(ns,nr),stat=ierr)
      if(ierr.ne.0)stop ' Error in qpwvint: idr not allocated!'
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
      do ldeg=0,ldegmax
        tap(ldeg)=1.d0
      enddo
c
      ldeg0=10+ndmax
c
      rrr=crrup(lyr)
      rr0=PI2*rrr/dble(ldegmax)
c
      do is=1,ns
        isg=1
        sigma=dabs(grndep(1)-deps(is))
        do ig=2,ngrn
          if(dabs(grndep(ig)-deps(is)).lt.sigma)then
            isg=ig
            sigma=dabs(grndep(ig)-deps(is))
          endif
        enddo
c
        sarc=(rr0+sigma)/rrr
c
        do ir=1,nr
c         Use a stable tangent for the direct sum. Retain the
c         original geometry and azimuth convention for far-field
c         differencing, including extended meridional profiles.
          call disazi_near(1.d0,lats(is),lons(is),
     &                          latr(ir),lonr(ir),rn,re)
          dis(is,ir)=hypot(rn,re)
          if(dis(is,ir).gt.sarc)then
            call disazi(1.d0,lats(is),lons(is),
     &                       latr(ir),lonr(ir),rn,re)
            dis(is,ir)=dsqrt(rn**2+re**2)
          endif
c
c         determine order of differential transform
c
          if(dis(is,ir).le.sarc)then
            idr(is,ir)=0
          else if(dis(is,ir).ge.PI.or.sarc.le.0.d0)then
            idr(is,ir)=ndmax
          else
            delta=dlog(PI/sarc)/dble(ndmax)
            idr(is,ir)=min0(ndmax,1+idint(dlog(dis(is,ir)/sarc)/delta))
          endif
c
          ssd(is,ir)=dcmplx(dsin(dis(is,ir)),0.d0)
          csd(is,ir)=dcmplx(dcos(dis(is,ir)),0.d0)
          ssf(is,ir)=dcmplx(2.d0*dsin(0.5d0*dis(is,ir))**2,0.d0)
c
c         azi = receiver azimuth (from south to east)
c
c         At zero distance take the northward limit at both ends.
c         Keep exact meridional parity, including compact libraries.
          if(compact_basis.or.
     &       (idr(is,ir).eq.0.and.re.eq.0.d0))then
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
          if(idr(is,ir).eq.0)then
            call disazi_near(1.d0,latr(ir),lonr(ir),
     &                            lats(is),lons(is),rn,re)
          else
            call disazi(1.d0,latr(ir),lonr(ir),
     &                       lats(is),lons(is),rn,re)
          endif
c
c         Forward tangent at the receiver. At a geographic pole
c         different longitudes label rotated local ENU frames.
          if(dis(is,ir).eq.0.d0.and.dabs(lats(is)).eq.90.d0)then
            bazi=dsign(1.d0,lats(is))*DEG2RAD
     &                  *dmod(lonr(ir)-lons(is),360.d0)
            ssb(is,ir)=dcmplx(dsin(bazi),0.d0)
            csb(is,ir)=dcmplx(-dcos(bazi),0.d0)
          else if(compact_basis.or.
     &            (idr(is,ir).eq.0.and.re.eq.0.d0))then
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
        nd=0
        do is=isg1(ig),isg2(ig)
          do ir=1,nr
            nd=max0(nd,idr(is,ir))
          enddo
        enddo
c
        if(ldegup+nd.gt.ldegmax)then
          write(*,'(a,i6,a,i6)')' Error in qpwvint: '
     &     //'max. harmonic degree required = ',ldegup+nd,
     &     ' > ldegmax defined: ',ldegmax
          stop
        endif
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
c         ldegf=1000+idint(dble(ldegup-1000)*f/fcut)
c
          ldegneed=0
          ldeglw=ldegmax
          do is=isg1(ig),isg2(ig)
            do ir=1,nr
              if(fullwave)then
                ldegtap(4,is,ir)=max0(0,ldegf-idr(is,ir)-1)
                ldegtap(3,is,ir)=ldegtap(4,is,ir)*4/5
                ldegtap(2,is,ir)=0
                ldegtap(1,is,ir)=0
              else
                ldegtap(4,is,ir)=min0(ldegf-idr(is,ir)-1,
     &                        ldeg0+idnint(rearth*PI2*f*slwupcut))
                ldegtap(3,is,ir)=ldegtap(4,is,ir)*4/5
                ldegtap(4,is,ir)=min0(ldegf-idr(is,ir)-1,
     &                                10+ldegtap(4,is,ir))
                ldegtap(2,is,ir)=min0(ldegtap(3,is,ir),
     &                           idnint(rearth*PI2*f*slwlwcut*1.25d0))
                ldegtap(1,is,ir)=ldegtap(2,is,ir)*4/5
              endif
              ldegneed=max0(ldegneed,ldegtap(4,is,ir))
              ldeglw=max0(0,min0(ldeglw,ldegtap(1,is,ir)-idr(is,ir)))
            enddo
          enddo
          ldegneed=min0(ldegneed+nd,ldegf)        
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
              cll1=dcmplx(dble(ldeg*(ldeg+1)),0.d0)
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
              cll1=dcmplx(dble(ldeg*(ldeg+1)),0.d0)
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
     &                       +dble(ldeg*(ldeg+1))*vl0(ldeg,istp)))/ksir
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
            cll1=dcmplx(dble(ldeg*(ldeg+1)),0.d0)
            ca=dcmplx(dble((ldeg-1)*(ldeg-2))/dble(2*ldeg-1),0.d0)
            cb=dcmplx(dble((ldeg+2)*(ldeg+3))/dble(2*ldeg+3),0.d0)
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
c         1-cos(distance). Divide by ssf**id at synthesis. Close
c         to the source id=0 avoids division by a small factor.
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
              id=idr(is,ir)
c
              call taper(ldegtap(1,is,ir),ldegtap(4,is,ir),tap(0))
c
              pair=int(is-isg1(ig),8)*nr+ir
              if(pair.le.ncache)then
                slot=int(pair)
              else
                slot=0
                call legendre(dis(is,ir),pcache(0,0,slot),
     &                        ldegtap(4,is,ir),nleg)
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
              do ldeg=ldegtap(1,is,ir),ldegtap(4,is,ir)
c
                cfac=dcmplx(tap(ldeg),0.d0)*wavelet
                if(id.gt.0)cfac=cfac/ssf(is,ir)**id
c
                cp0=dcmplx(pcache(ldeg,0,slot),0.d0)*cfac
                cp1=dcmplx(pcache(ldeg,1,slot),0.d0)*cfac
                cp2=dcmplx(pcache(ldeg,2,slot),0.d0)*cfac
                if(id.eq.0)call direct_angular(ldeg,csd(is,ir),ssd(is,ir))
c
                do ib=1,nb
                  if(needu)then
                    dur=w(1,ib)*urlm(ldeg,1,id)*cp0
     &             +w(2,ib)*urlm(ldeg,2,id)*cp0
     &             +w(3,ib)*urlm(ldeg,3,id)*cp0
     &             +w(4,ib)*urlm(ldeg,4,id)*cp1*ssd(is,ir)
     &             +w(5,ib)*urlm(ldeg,5,id)*cp1*ssd(is,ir)
     &             +w(6,ib)*urlm(ldeg,6,id)*cp2*ssd(is,ir)**2
c
                    if(id.eq.0)then
                      dut=sum(w(1:6,ib)*ut)
                      dup=sum(w(7:9,ib)*up(4:6))
                    else
                      dut=w(1,ib)*utlm(ldeg,1,id)*cp1*ssd(is,ir)
     &             +w(2,ib)*utlm(ldeg,2,id)*cp1*ssd(is,ir)
     &             +w(3,ib)*utlm(ldeg,3,id)*cp1*ssd(is,ir)
     &             +w(4,ib)*utlm(ldeg,4,id)*cp1
     &             +w(5,ib)*utlm(ldeg,5,id)*cp1
     &             +w(6,ib)*utlm(ldeg,6,id)*cp2*ssd(is,ir)
c
                      dup=w(7,ib)*uplm(ldeg,4,id)*cp1
     &             +w(8,ib)*uplm(ldeg,5,id)*cp1
     &             +w(9,ib)*uplm(ldeg,6,id)*cp2*ssd(is,ir)
                    endif
                    ue(lf,ir,ib)=ue(lf,ir,ib)
     &                    +dut*ssb(is,ir)+dup*csb(is,ir)
                    un(lf,ir,ib)=un(lf,ir,ib)
     &                    -dut*csb(is,ir)+dup*ssb(is,ir)
                    uz(lf,ir,ib)=uz(lf,ir,ib)+dur
                  endif
                  if(needg)then
                    dgr=w(1,ib)*grlm(ldeg,1,id)*cp0
     &             +w(2,ib)*grlm(ldeg,2,id)*cp0
     &             +w(3,ib)*grlm(ldeg,3,id)*cp0
     &             +w(4,ib)*grlm(ldeg,4,id)*cp1*ssd(is,ir)
     &             +w(5,ib)*grlm(ldeg,5,id)*cp1*ssd(is,ir)
     &             +w(6,ib)*grlm(ldeg,6,id)*cp2*ssd(is,ir)**2
c
                    if(id.eq.0)then
                      dgt=sum(w(1:6,ib)*gt)
                      dgp=sum(w(7:9,ib)*gp(4:6))
                    else
                      dgt=w(1,ib)*gtlm(ldeg,1,id)*cp1*ssd(is,ir)
     &             +w(2,ib)*gtlm(ldeg,2,id)*cp1*ssd(is,ir)
     &             +w(3,ib)*gtlm(ldeg,3,id)*cp1*ssd(is,ir)
     &             +w(4,ib)*gtlm(ldeg,4,id)*cp1
     &             +w(5,ib)*gtlm(ldeg,5,id)*cp1
     &             +w(6,ib)*gtlm(ldeg,6,id)*cp2*ssd(is,ir)
c
                      dgp=w(7,ib)*gplm(ldeg,4,id)*cp1
     &             +w(8,ib)*gplm(ldeg,5,id)*cp1
     &             +w(9,ib)*gplm(ldeg,6,id)*cp2*ssd(is,ir)
                    endif
                    ge(lf,ir,ib)=ge(lf,ir,ib)
     &                    +dgt*ssb(is,ir)+dgp*csb(is,ir)
                    gn(lf,ir,ib)=gn(lf,ir,ib)
     &                    -dgt*csb(is,ir)+dgp*ssb(is,ir)
                    gz(lf,ir,ib)=gz(lf,ir,ib)+dgr
                  endif
                  if(.not.grad)cycle
                    if(id.eq.0)then
                      urdt=sum(w(1:6,ib)*drt)
                      urdp=sum(w(7:9,ib)*drp(4:6))
                      utdr=sum(w(1:6,ib)*dtr)
                      updr=sum(w(7:9,ib)*dphi_r(4:6))
                      utdp=sum(w(7:9,ib)*dtp(4:6))
                      updt=sum(w(7:9,ib)*dpt(4:6))
                    else
                      urdt=w(1,ib)*ertlm(ldeg,1,id)*cp1*ssd(is,ir)
     &              +w(2,ib)*ertlm(ldeg,2,id)*cp1*ssd(is,ir)
     &              +w(3,ib)*ertlm(ldeg,3,id)*cp1*ssd(is,ir)
     &              +w(4,ib)*ertlm(ldeg,4,id)*cp1
     &              +w(5,ib)*ertlm(ldeg,5,id)*cp1
     &              +w(6,ib)*ertlm(ldeg,6,id)*cp2*ssd(is,ir)
c
                      urdp=w(7,ib)*erplm(ldeg,4,id)*cp1
     &              +w(8,ib)*erplm(ldeg,5,id)*cp1
     &              +w(9,ib)*erplm(ldeg,6,id)*cp2*ssd(is,ir)
c
                      utdr=w(1,ib)*etrlm(ldeg,1,id)*cp1*ssd(is,ir)
     &              +w(2,ib)*etrlm(ldeg,2,id)*cp1*ssd(is,ir)
     &              +w(3,ib)*etrlm(ldeg,3,id)*cp1*ssd(is,ir)
     &              +w(4,ib)*etrlm(ldeg,4,id)*cp1
     &              +w(5,ib)*etrlm(ldeg,5,id)*cp1
     &              +w(6,ib)*etrlm(ldeg,6,id)*cp2*ssd(is,ir)
c
                      utdp=w(7,ib)*(etp0lm(ldeg,4,id)*cp1*ssd(is,ir)
     &                +etpalm(ldeg,4,id)*cp2*ssd(is,ir)
     &                +etpblm(ldeg,4,id)*cp2*ssd(is,ir)*csd(is,ir))
     &              +w(8,ib)*(etp0lm(ldeg,5,id)*cp1*ssd(is,ir)
     &                +etpalm(ldeg,5,id)*cp2*ssd(is,ir)
     &                +etpblm(ldeg,5,id)*cp2*ssd(is,ir)*csd(is,ir))
     &              +w(9,ib)*(etp0lm(ldeg,6,id)*cp2
     &                +etpalm(ldeg,6,id)*cp2*csd(is,ir))
c
                      updr=w(7,ib)*eprlm(ldeg,4,id)*cp1
     &              +w(8,ib)*eprlm(ldeg,5,id)*cp1
     &              +w(9,ib)*eprlm(ldeg,6,id)*cp2*ssd(is,ir)
c
                      updt=w(7,ib)*(ept0lm(ldeg,4,id)*cp1*ssd(is,ir)
     &                +eptalm(ldeg,4,id)*cp2*ssd(is,ir)*csd(is,ir)
     &                +eptblm(ldeg,4,id)*cp2*ssd(is,ir))
     &              +w(8,ib)*(ept0lm(ldeg,5,id)*cp1*ssd(is,ir)
     &                +eptalm(ldeg,5,id)*cp2*ssd(is,ir)*csd(is,ir)
     &                +eptblm(ldeg,5,id)*cp2*ssd(is,ir))
     &              +w(9,ib)*(ept0lm(ldeg,6,id)*cp2*csd(is,ir)
     &                +eptalm(ldeg,6,id)*cp2)
c
                    endif
                  if(spin)then
                    roe(lf,ir,ib)=roe(lf,ir,ib)+(0.5d0,0.d0)
     &              *( (urdp-updr)*ssb(is,ir)+(utdr-urdt)*csb(is,ir))
                    ron(lf,ir,ib)=ron(lf,ir,ib)+(0.5d0,0.d0)
     &              *(-(urdp-updr)*csb(is,ir)+(utdr-urdt)*ssb(is,ir))
                    roz(lf,ir,ib)=roz(lf,ir,ib)+(0.5d0,0.d0)*(updt-utdp)
                  endif
                  if(.not.tensor)cycle
                    urdr=w(1,ib)*errlm(ldeg,1,id)*cp0
     &              +w(2,ib)*errlm(ldeg,2,id)*cp0
     &              +w(3,ib)*errlm(ldeg,3,id)*cp0
     &              +w(4,ib)*errlm(ldeg,4,id)*cp1*ssd(is,ir)
     &              +w(5,ib)*errlm(ldeg,5,id)*cp1*ssd(is,ir)
     &              +w(6,ib)*errlm(ldeg,6,id)*cp2*ssd(is,ir)**2
c
                    if(id.eq.0)then
                      utdt=sum(w(1:6,ib)*dtt)
                      updp=sum(w(1:6,ib)*dpp)
                    else
                      utdt=w(1,ib)*(ett0lm(ldeg,1,id)*cp0
     &                       +ettalm(ldeg,1,id)*cp1*csd(is,ir))
     &              +w(2,ib)*(ett0lm(ldeg,2,id)*cp0
     &                        +ettalm(ldeg,2,id)*cp1*csd(is,ir))
     &              +w(3,ib)*(ett0lm(ldeg,3,id)*cp0
     &                        +ettalm(ldeg,3,id)*cp1*csd(is,ir))
     &              +w(4,ib)*(ett0lm(ldeg,4,id)*cp1*ssd(is,ir)
     &                +ettalm(ldeg,4,id)*cp2*ssd(is,ir)*csd(is,ir)
     &                +ettblm(ldeg,4,id)*cp2*ssd(is,ir))
     &              +w(5,ib)*(ett0lm(ldeg,5,id)*cp1*ssd(is,ir)
     &                +ettalm(ldeg,5,id)*cp2*ssd(is,ir)*csd(is,ir)
     &                +ettblm(ldeg,5,id)*cp2*ssd(is,ir))
     &              +w(6,ib)*(ett0lm(ldeg,6,id)*cp2*ssd(is,ir)**2
     &                +ettalm(ldeg,6,id)*cp2*csd(is,ir)
     &                +ettblm(ldeg,6,id)*cp2)
c
                      updp=w(1,ib)*(epp0lm(ldeg,1,id)*cp0
     &                       +eppalm(ldeg,1,id)*cp1*csd(is,ir))
     &              +w(2,ib)*(epp0lm(ldeg,2,id)*cp0
     &                        +eppalm(ldeg,2,id)*cp1*csd(is,ir))
     &              +w(3,ib)*(epp0lm(ldeg,3,id)*cp0
     &                        +eppalm(ldeg,3,id)*cp1*csd(is,ir))
     &              +w(4,ib)*(epp0lm(ldeg,4,id)*cp1*ssd(is,ir)
     &                +eppalm(ldeg,4,id)*cp2*ssd(is,ir)*csd(is,ir)
     &                +eppblm(ldeg,4,id)*cp2*ssd(is,ir))
     &              +w(5,ib)*(epp0lm(ldeg,5,id)*cp1*ssd(is,ir)
     &                +eppalm(ldeg,5,id)*cp2*ssd(is,ir)*csd(is,ir)
     &                +eppblm(ldeg,5,id)*cp2*ssd(is,ir))
     &              +w(6,ib)*(epp0lm(ldeg,6,id)*cp2*ssd(is,ir)**2
     &                +eppalm(ldeg,6,id)*cp2*csd(is,ir)
     &                +eppblm(ldeg,6,id)*cp2)
c
                    endif
c                 Rotate the horizontal block and the two shears.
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
c
              enddo
            enddo
          enddo
          write(*,'(i6,a,f10.4,3(a,i5))')lf,'.',1.0d+03*f,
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
      deallocate(tap,ldegtap,wvf,expl,clvd,ss12,ss11,ds31,ds23,
     &           sf1,sf2,sf3,idr,dis,ssa,csa,ssb,csb,ssd,csd,ssf,
     &           ss2a,cs2a)
c
      return
c
      contains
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

      subroutine qp_read_faults(unit,fmt)
c     Expand fault panels to the regular SDR source arrays before the
c     origin-time shift and depth grouping. Coordinates are in km here.
      use qpalloc
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      integer,intent(in) :: unit,fmt
      type panel
        real*8 moment,strike,dip,rake,lat,lon,top,onset,duration
        real*8 length,width,vr,hx,hy
        integer key,nx,ny
        real*8,allocatable :: cell(:,:)
      end type
      type(panel),allocatable :: panels(:)
      integer j,i,ix,iy,ip,id,ncell,nblock,ios
      real*8 u,v,az,cs,sn,cd,sd,along,down,z,north,east
      real*8 amount,slipangle,tau,trigger,weight
      character*2048 row
      nblock=neq
      if(nblock.lt.1)error stop 'Finite fault requires one or more panels'
      if(.not.all(ieee_is_finite(grndep)))error stop 'Bad source depth'
      if(any(grndep(2:).le.grndep(:ngrn-1)))
     &  error stop 'Specify each Green depth only once for a finite fault'
      if(.not.ieee_is_finite(rearth).or.rearth.le.0.d0)
     &  error stop 'Expected a positive reference radius'
      allocate(panels(nblock),stat=ios)
      if(ios.ne.0)error stop 'Cannot allocate fault panels'
      neq=0
      do ip=1,nblock
        associate(p=>panels(ip))
        call skipdoc(unit)
        read(unit,'(a)')row
        read(row,*,iostat=ios)p%moment,p%strike,p%dip,p%rake,
     &    p%lat,p%lon,p%top,p%onset,p%duration,p%key,
     &    p%length,p%width,p%nx,p%ny,p%vr,p%hx,p%hy
        if(ios.ne.0)error stop 'Expected 17 fields for a fault panel'
        if(.not.all(ieee_is_finite((/p%moment,p%strike,p%dip,
     &    p%rake,p%lat,p%lon,p%top,p%onset,p%duration,p%length,
     &    p%width,p%vr,p%hx,p%hy/))))error stop 'Nonfinite fault data'
        if(p%moment.le.0.d0.or.p%duration.le.0.d0.or.p%key.lt.0)
     &    error stop 'Bad panel moment, duration or wavelet key'
        if(p%length.le.0.d0.or.p%width.le.0.d0.or.p%nx.lt.1.or.p%ny.lt.1)
     &    error stop 'Positive panel dimensions and subdivisions required'
        if(p%dip.lt.0.d0.or.p%dip.gt.90.d0.or.abs(p%lat).gt.90.d0
     &    .or.p%top.lt.0.d0.or.p%top+p%width*sin(p%dip*DEG2RAD)
     &    .ge.rearth/KM2M)error stop 'Bad panel dip, latitude or depth'
        if(p%vr.lt.0.d0.or.p%hx.lt.0.d0.or.p%hx.gt.p%length
     &    .or.p%hy.lt.0.d0.or.p%hy.gt.p%width)
     &    error stop 'Bad rupture speed or hypocentre outside panel'
        if(p%ny.gt.(huge(neq)-neq)/p%nx)error stop 'Too many fault cells'
        ncell=p%nx*p%ny
        if(fmt.eq.4)then
c         Along-strike index varies fastest. Weights are proportional
c         to cell moments, e.g. rigidity times area times slip.
          allocate(p%cell(4,ncell),stat=ios)
          if(ios.ne.0)error stop 'Cannot allocate fault cell data'
          do j=1,ncell
            call skipdoc(unit)
            read(unit,'(a)')row
            read(row,*,iostat=ios)p%cell(:,j)
            if(ios.ne.0)error stop 'Expected weight, rake, delay, duration'
          enddo
          if(.not.all(ieee_is_finite(p%cell)).or.any(p%cell(1,:).lt.0.d0)
     &      .or.any(p%cell(3,:).lt.0.d0).or.any(p%cell(4,:).le.0.d0))
     &      error stop 'Bad cell weight, rake, delay or duration'
          weight=sum(p%cell(1,:))
          if(weight.le.0.d0.or..not.ieee_is_finite(weight))
     &      error stop 'Expected a positive finite total moment weight'
          p%cell(1,:)=p%cell(1,:)/weight
          neq=neq+count(p%cell(1,:).gt.0.d0)
        else
          neq=neq+ncell
        endif
        end associate
      enddo
      allocate(mrreq(neq),mtteq(neq),mppeq(neq),mrteq(neq),
     &  mpreq(neq),mtpeq(neq),latseq(neq),lonseq(neq),depseq(neq),
     &  togseq(neq),trsseq(neq),istfeq(neq),stat=ios)
      if(ios.ne.0)error stop 'Cannot allocate finite-fault sources'
      i=0
      do ip=1,nblock
        associate(p=>panels(ip))
        az=p%strike*DEG2RAD
        cs=cos(az)
        sn=sin(az)
        cd=cos(p%dip*DEG2RAD)
        sd=sin(p%dip*DEG2RAD)
        along=p%length/dble(p%nx)
        down=p%width/dble(p%ny)
        j=0
        do iy=1,p%ny
          v=(dble(iy)-0.5d0)*down
          z=(p%top+v*sd)*KM2M
          id=minloc(abs(grndep-z),dim=1)
          do ix=1,p%nx
            u=(dble(ix)-0.5d0)*along
            j=j+1
            trigger=p%onset
            if(p%vr.gt.0.d0)trigger=trigger+hypot(u-p%hx,v-p%hy)/p%vr
            if(fmt.eq.4)then
              if(p%cell(1,j).eq.0.d0)cycle
              amount=p%moment*p%cell(1,j)
              slipangle=p%cell(2,j)
              trigger=trigger+p%cell(3,j)
              tau=p%cell(4,j)
            else
              amount=p%moment/dble(p%nx*p%ny)
              slipangle=p%rake
              tau=p%duration
            endif
c           Do not silently map dipping cells onto a single depth.
            if(abs(grndep(id)-z).gt.1.d-3)then
              write(*,'(a,f20.10)')'Missing Green depth in km: ',z/KM2M
              error stop 'Need a matching Green depth for each active row'
            endif
            i=i+1
            north=u*cs-v*cd*sn
            east=u*sn+v*cd*cs
            call location(p%lat,p%lon,north,east,latseq(i),lonseq(i))
            depseq(i)=grndep(id)
            if(.not.ieee_is_finite(trigger))error stop 'Nonfinite rupture time'
            togseq(i)=trigger
            trsseq(i)=tau
            istfeq(i)=p%key
            call moments(amount,p%strike,p%dip,slipangle,
     &                   mtteq(i),mppeq(i),mrreq(i),
     &                   mtpeq(i),mpreq(i),mrteq(i))
          enddo
        enddo
        end associate
      enddo
      write(*,'(a,i0,a,i0)')'Finite-fault panels: ',nblock,', active cells: ',neq
      contains
      subroutine location(lat,lon,dn,de,plat,plon)
c     Rotate the radial unit vector towards the local tangent offset.
c     Cartesian projection avoids divisions by cos(latitude).
      real*8,intent(in) :: lat,lon,dn,de
      real*8,intent(out) :: plat,plon
      real*8 al,d,arc,c,s,x,y,zp
      al=lat*DEG2RAD
      c=cos(al)
      s=sin(al)
      d=hypot(dn,de)
      arc=d*KM2M/rearth
      if(arc.ge.PI)error stop 'Fault offset reaches antipode'
      if(d.eq.0.d0)then
        plat=lat
        plon=lon
        return
      endif
      x=c*cos(arc)-s*sin(arc)*(dn/d)
      y=sin(arc)*(de/d)
      zp=s*cos(arc)+c*sin(arc)*(dn/d)
      plat=atan2(zp,hypot(x,y))/DEG2RAD
      plon=modulo(lon+atan2(y,x)/DEG2RAD+180.d0,360.d0)-180.d0
      end subroutine location
      end subroutine qp_read_faults

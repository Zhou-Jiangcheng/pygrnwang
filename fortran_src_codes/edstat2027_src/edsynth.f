	subroutine edsynth(infile,grndir,names,basis)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        implicit none
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c	this program calculates convolution integral (summation)       c
c	of discrete sources to model the elastic deformations induced  c
c       by an eqrthquake.                                              c
c                                                                      c
c	The input data will be read from an input file                 c
c                                                                      c
c	First implemented in Potsdam, Feb, 1999                        c
c	Last modified: Potsdam, Nov, 2001, by R. Wang                  c
c                                                                      c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	BEGIN DECLARATIONS
c	==================
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	GLOBAL CONSTANTS
c	================
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	include 'edcglobal.h'
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	RECTANGULAR SOURCE PLANES
c	=========================
c
c	(xs,ys,zs) = coordinates of the start point of strike
c	with x = north, y = east, z = downward.
c	all angles in degree.
c	NSMAX = the max. number of source rectangles
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	double precision dislocation(NSMAX)
	double precision xs(NSMAX),ys(NSMAX),zs(NSMAX)
	double precision length(NSMAX),width(NSMAX)
	double precision strike(NSMAX),dip(NSMAX),rake(NSMAX)
c
	common/rectangles/dislocation,xs,ys,zs,length,width,
     &                    strike,dip,rake
c
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	OBSERVATION POSITIONS AND OBSERVABLES
c	=====================================
c
c	(xrec(i),yrec(i),zrec0)=coordinates of the observation positions
c	(Note that zrec0 is fixed)
c	disp = the 3 displcement vector components: ux,uy,uz
c	strain = the 6 strain tensor components: exx,eyy,ezz,exy,eyz,ezx
c	tilt = the two vertical tilt components: dux/dz, duy/dz
c	NRECMAX = the max. number of observation positions
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	double precision xrec(NRECMAX),yrec(NRECMAX)
	double precision zrec0
	double precision disp(NRECMAX,3),strain(NRECMAX,6)
	double precision tilt(NRECMAX,2)
c
	common/obsarray/xrec,yrec,zrec0,disp,strain,tilt
c
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	ELASTIC PARAMETERS AT OBSERVATION DEPTH
c	=======================================
c
c	lambda,mu = the two Lame constants in pascal
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	double precision lambda,mu
c
	common/elasticity/lambda,mu
c
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	WARNING STATISTICS
c	==================
c
c	nwarn = total number of warnings
c
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	integer nwarn
c
	common/warnings/nwarn
c
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	MEMORIES FOR OUTPUTS
c	====================
c
c	1 = two displacement components: ux,uy,uz
c	2 = 6 strain components: exx,eyy,ezz,exy,eyz,ezx
c	3 = 6 stress components: sxx,syy,szz,sxy,syz,szx
c	4 = two vertical tilt components: dux/dz,duy/dz
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	character*160 outdir
	integer iouts(NFIELDS)
	character*160 outputs(NFIELDS)
c
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	LOCAL CONSTANTS
c	==============
c	pi, parameter for transforming degree to radian
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	double precision PI,PI2
	data PI,PI2/3.14159265358979d0,6.28318530717959d0/
	double precision DEGTORAD
	data DEGTORAD/1.745329252E-02/
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	LOCAL WORK SPACES
c	=================
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
	integer i,is,irec,ixyrec,ixrec,iyrec,nxrec,nyrec,imodel
	integer nrec,ns
        logical full
        character*16 kind
        double precision, allocatable :: points(:,:)
	double precision xrec1,xrec2,yrec1,yrec2,dxrec,dyrec
	double complex cxyrec1,cxyrec2
	double complex cxyrec(NRECMAX)
	character*160 infile,grndir,names(6)
        character*16 basis
	character*512 dataline
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c	END DECLARATIONS
c	================
c~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
c00000000000000000000000000000000000000000000000000000000000000000000000
c	BEGIN READ IN INPUT PARAMETERS
c	==============================
c00000000000000000000000000000000000000000000000000000000000000000000000
c
	nwarn=0
        imodel=1
        if(basis.eq.'OKADA')then
          imodel=0
          call getdata(10,dataline)
          read(dataline,*)zrec0,lambda,mu
          if(.not.all(ieee_is_finite((/zrec0,lambda,mu/))))
     &      error stop 'Nonfinite half-space data'
          if(zrec0.lt.0.d0.or.mu.le.0.d0.or.
     &       3.d0*lambda+2.d0*mu.le.0.d0)
     &      error stop 'Invalid elastic half-space'
        endif
c	READ IN PARAMETERS FOR OBSERVATION ARRAY
c	========================================
c00000000000000000000000000000000000000000000000000000000000000000000000
	call getdata(10,dataline)
        read(dataline,*)ixyrec
	if(ixyrec.eq.0)then
c
c	  irregular observation positions
c
	  call getdata(10,dataline)
          read(dataline,*)nrec
	  if(nrec.gt.NRECMAX.or.nrec.lt.1)then
	    error stop ' Error in input file: NRECMAX too small!'
	  endif
	  read(10,*)(cxyrec(irec),irec=1,nrec)
	  do irec=1,nrec
	    xrec(irec)=dreal(cxyrec(irec))
	    yrec(irec)=dimag(cxyrec(irec))
	  enddo
	else if(ixyrec.eq.1)then
c
c	  1D observation profile
c
	  call getdata(10,dataline)
          read(dataline,*)nrec
	  call getdata(10,dataline)
          read(dataline,*)cxyrec1,cxyrec2
	  if(nrec.lt.1.or.nrec.gt.NRECMAX)then
	    error stop ' Error in input file: wrong input for nrec!'
	  else
	    xrec(1)=dreal(cxyrec1)
	    yrec(1)=dimag(cxyrec1)
	    if(nrec.gt.1)then
	      dxrec=dreal(cxyrec2-cxyrec1)/dble(nrec-1)
	      dyrec=dimag(cxyrec2-cxyrec1)/dble(nrec-1)
	    else
	      dxrec=0.d0
	      dyrec=0.d0
	    endif
	    do irec=1,nrec
	      xrec(irec)=dreal(cxyrec1)+dxrec*dble(irec-1)
	      yrec(irec)=dimag(cxyrec1)+dyrec*dble(irec-1)
	    enddo
	  endif
	else if(ixyrec.eq.2)then
c
c	  2D rectanglar observation array
c
	  call getdata(10,dataline)
          read(dataline,*)nxrec,xrec1,xrec2
	  call getdata(10,dataline)
          read(dataline,*)nyrec,yrec1,yrec2
          if(min(nxrec,nyrec).lt.1)
     &      error stop 'Invalid grid size'
          if(nxrec.gt.NRECMAX/nyrec)error stop 'Grid too large'
          nrec=nxrec*nyrec
	  if(nrec.gt.NRECMAX.or.nrec.lt.1)then
	    error stop ' Error in input file: wrong input for nrec!'
	  endif
	  irec=0
	  if(nxrec.gt.1)then
	    dxrec=(xrec2-xrec1)/dble(nxrec-1)
	  else
	    dxrec=0.d0
	  endif
	  if(nyrec.gt.1)then
	    dyrec=(yrec2-yrec1)/dble(nyrec-1)
	  else
	    dyrec=0.d0
	  endif
	  do iyrec=1,nyrec
	    do ixrec=1,nxrec
	      irec=irec+1
	      xrec(irec)=xrec1+dxrec*dble(ixrec-1)
	      yrec(irec)=yrec1+dyrec*dble(iyrec-1)
	    enddo
	  enddo
	else
	  error stop ' Error in input file: wrong input for ixyrec!'
	endif
c00000000000000000000000000000000000000000000000000000000000000000000000
c	READ IN OUTPUT PARAMETERS
c	=========================
c00000000000000000000000000000000000000000000000000000000000000000000000
	call getdata(10,dataline)
        read(dataline,*)outdir
	call getdata(10,dataline)
        read(dataline,*)(iouts(i),i=1,NFIELDS)
	call getdata(10,dataline)
        read(dataline,*)(outputs(i),i=1,NFIELDS)
        if(.not.all(ieee_is_finite(xrec(1:nrec))).or.
     &     .not.all(ieee_is_finite(yrec(1:nrec))))
     &    error stop 'Nonfinite receiver'
        if(any(iouts.lt.0).or.any(iouts.gt.1).or.sum(iouts).eq.0)
     &    error stop 'Use 0/1 and select at least one output'
        i=len_trim(outdir)
        if(i.eq.0)error stop 'Empty output directory'
        if(outdir(i:i).ne.'/'.and.outdir(i:i).ne.achar(92))
     &    error stop 'End the output directory with /'
        do i=1,NFIELDS
          if(iouts(i).eq.0)cycle
          if(len_trim(outputs(i)).eq.0.or.
     &       len_trim(outdir)+len_trim(outputs(i)).gt.160)
     &      error stop 'Invalid output path'
          if(any(outputs(1:i-1).eq.outputs(i).and.
     &           iouts(1:i-1).eq.1))
     &      error stop 'Duplicate output names'
          if(outdir.eq.grndir.and.any(names.eq.outputs(i)))
     &      error stop 'Output conflicts with a Green table'
        enddo
c00000000000000000000000000000000000000000000000000000000000000000000000
c	READ IN PARAMETERS FOR RECTANGULAR SOURCES
c	==========================================
c00000000000000000000000000000000000000000000000000000000000000000000000
	call getdata(10,dataline)
        read(dataline,*)kind
        full=kind.eq.'POINTS'
        if(full.neqv.(basis.eq.'FULL'))
     &    error stop 'Only FULL takes POINTS'
        if(full)then
          read(dataline,*)kind,ns
          if(ns.lt.1)error stop 'Empty POINTS block'
          allocate(points(12,ns))
          points=0.d0
          do is=1,ns
            call getdata(10,dataline)
            read(dataline,*)kind
            select case(kind)
            case('MT')
              read(dataline,*)kind,points(1:9,is)
            case('FORCE')
              read(dataline,*)kind,points(1:3,is),points(10:12,is)
            case('BOTH')
              read(dataline,*)kind,points(:,is)
            case default
              error stop 'Expected MT, FORCE or BOTH'
            end select
          enddo
        else
        read(dataline,*)ns
	if(ns.gt.NSMAX.or.ns.lt.1)then
	  error stop 'Invalid number of source rectangles'
	endif
	do is=1,ns
	  call getdata(10,dataline)
          read(dataline,*)i,dislocation(is),xs(is),ys(is),zs(is),
     &                    length(is),width(is),
     &                    strike(is),dip(is),rake(is)
          if(.not.all(ieee_is_finite((/dislocation(is),xs(is),
     &      ys(is),zs(is),length(is),width(is),strike(is),
     &      dip(is),rake(is)/))))error stop 'Nonfinite rectangle'
          if(dip(is).lt.0.d0.or.dip(is).gt.90.d0)
     &      error stop 'Dip outside [0,90] degrees'
          if(length(is).lt.0.d0.or.width(is).lt.0.d0)then
	    error stop ' Error in input data: source length or width < 0!'
	  endif
	  if(zs(is).lt.0.d0)then
	    error stop ' Error in input data: source depth zs < 0!'
	  endif
	  if(length(is).eq.0.d0.and.width(is).eq.0.d0)then
	    write(*,'(a,i2,a)')' the ',is,'. rectangle is a point.'
	  else if(length(is).gt.0.d0.and.width(is).eq.0.d0)then
	    write(*,'(a,i2,a)')' the ',is,
     &                         '. rectangle is a horizontal line.'
	  else if(length(is).eq.0.d0.and.width(is).gt.0.d0)then
	    write(*,'(a,i2,a)')' the ',is,
     &                         '. rectangle is a vertical line.'
	  endif
	enddo
        endif
c00000000000000000000000000000000000000000000000000000000000000000000000
c	BEGIN PROCESSING
c	================
c00000000000000000000000000000000000000000000000000000000000000000000000
	if(imodel.eq.1)then
	  print *,'... layered half-space model considered ...'
	  print *,'... use the Green function approach ...'
          if(full)then
            call edcfull(ns,nrec,points,grndir)
          else
            call edcgrn(ns,nrec,grndir,names(1),names(2),names(3))
          endif
	else
	  print *,'... homogeneous half-space model considered ...'
	  print *,'... use analytical solutions of Okada ...'
	  call okada(ns,NSMAX,nrec,NRECMAX,lambda,mu,dislocation,
     &               xs,ys,zs,length,width,strike,dip,rake,
     &               xrec,yrec,zrec0,disp,strain,tilt)
	endif
	print *,'... outputs ...'
	call edcoutput(nrec,infile,outdir,iouts,outputs)
c00000000000000000000000000000000000000000000000000000000000000000000000
c	END OF STANDARD PROCESSING
c	==========================
c00000000000000000000000000000000000000000000000000000000000000000000000
        if(nwarn.gt.0)write(*,*)'EDSTAT2027 warnings:',nwarn
        end

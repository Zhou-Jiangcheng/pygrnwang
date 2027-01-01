      program qseis
      implicit none
c
      include 'qsglobal.h'
c
c     work space
c
      integer*4 i,istp,nssel,runtime
      real*8 pi,srate
      logical*4 grnexist
      integer*4 time
      integer*4 id,j,first,idx(ndepmax),ich(19,6),nch,limit,ierr
      integer*4 base_sel(19,7),pos
      logical done(ndepmax)
      character*176 basefile(19,7)
      character*6 suffix
      character*9 binstem
      character*16 output_mode
      complex*16,allocatable :: bank(:,:,:,:),grns(:,:,:)
c
c     The input deck still comes from stdin. Only the waveform
c     representation changes when a library builder passes --binary.
      binstem=' '
      if(command_argument_count().gt.1)
     &  error stop 'Usage: qseis2027 [--binary|--text]'
      if(command_argument_count().eq.1)then
        call get_command_argument(1,output_mode,status=ierr)
        if(ierr.ne.0)error stop 'Invalid output option'
        if(output_mode.eq.'--binary')then
          binstem='grn'
        else if(output_mode.ne.'--text')then
          error stop 'Usage: qseis2027 [--binary|--text]'
        endif
      endif
c
      print *,'######################################################'
      print *,'#                                                    #'
      print *,'#               Welcome to the program               #'
      print *,'#                                                    #'
      print *,'#                                                    #'
      print *,'#        QQQ     SSSS    EEEEE    III     SSSS       #'
      print *,'#       Q   Q   S        E         I     S           #'
      print *,'#       Q Q Q    SSS     EEEE      I      SSS        #'
      print *,'#       Q  QQ       S    E         I         S       #'
      print *,'#        QQQQ   SSSS     EEEEE    III    SSSS        #'
      print *,'#                                                    #'
      print *,'#                  (Version 2027)                    #'
      print *,'#                                                    #'
      print *,'#                                                    #'
      print *,'#                      by                            #'
      print *,'#                 Rongjiang Wang                     #'
      print *,'#              (wang@gfz-potsdam.de)                 #'
      print *,'#                                                    #'
      print *,'#           GeoForschungsZentrum Potsdam             #'
      print *,'#                                                    #'
      print *,'#           Last modified by Zhou Jiangcheng         #'
      print *,'#            zhou-jiangcheng@outlook.com             #'
      print *,'#             Peking University, Beijing             #'
      print *,'#                                                    #'
      print *,'#                       GitHub                       #'
      print *,'#    https://github.com/Zhou-Jiangcheng/qseis2027    #'
      print *,'######################################################'
      print *,'                          '
c     Python checks this marker before reusing completed waveforms.
      if(binstem.ne.' ')then
        write(*,'(a)')'Waveform output: float32 (binary)'
      else
        write(*,'(a)')'Waveform output: float32 (9 digits)'
      endif
      write(*,'(a,$)')' the input data file is '
      read(*,'(a)')inputfile
      runtime=time()
c
      pi=4.d0*datan(1.d0)
c
      open(10,file=inputfile,status='old')
      call qsgetinp(10,srate,nssel,binstem.ne.' ')
      close(10)
      if(ssel(7).eq.4)goto 490
c
      if(binstem.ne.' '.and.ssel(7).ne.0)
     &  error stop 'Use --text for mechanism synthesis or replay'
      grnexist=nssel.eq.ssel(7)
      basefile=outfile
      base_sel=fsel
      iexist=0
c
c     Only retain spectra for requested components and sources.
c     Include the basis for an optional moment tensor or force.
      ich=0
      nch=0
      do istp=1,6
        do i=1,19
          if(fsel(i,istp).eq.1.or.
     &       (istp.le.4.and.ssel(7).ne.3.and.fsel(i,7).eq.1).or.
     &       (istp.ge.5.and.ssel(7).eq.3.and.fsel(i,7).eq.1))then
            nch=nch+1
            ich(i,istp)=nch
          endif
        enddo
      enddo
      if(nch.eq.0)error stop 'No observable selected'
c     Eq. (45): ordinary runs use bank directly. Only mechanism
c     synthesis needs a single-component buffer across the six bases.
      if(ssel(7).gt.0)then
        allocate(grns(nf,nr,7),stat=ierr)
        if(ierr.ne.0)error stop 'Cannot allocate synthesis workspace'
      endif
c     Aim for 1 GiB per packed batch. One depth can exceed the target.
      limit=int(max(1_8,67108864_8/(int(nf,8)*nr*nch)))
      if(ipath.ne.0.or.ipartial.ne.0.or.n0rs.gt.0.or.
     &   isurf.eq.2.or.grnexist)limit=1
      done=.false.
      do first=1,nreq
        if(done(first))cycle
        ndepth=0
        n0=nbase(first)
        do j=first,nreq
          if(done(j).or.nbase(j).ne.n0)cycle
          if(abs(gridlen(j)-gridlen(first)).gt.
     &       1.d-12*gridlen(first))cycle
          ndepth=ndepth+1
          idx(ndepth)=j
          if(n0rs.eq.0)zrec(ndepth)=zlist(j)
          done(j)=.true.
          if(ndepth.ge.limit)exit
        enddo
        zr=zrec(1)
        zrrs=zlist(first)
        call qslayer(ierr)
        call qsfilters
        if(multir)write(*,'(a,i5,a,i5)')' Depth batch: ',ndepth,
     &                    ' receivers, layers: ',n0
        if(.not.grnexist)then
          allocate(bank(nf,nr,nch,ndepth),stat=ierr)
          if(ierr.ne.0)error stop 'Cannot allocate spectra. Reduce distances per run'
          call qswvint(gridlen(first),bank,ich,nch,idx)
        endif
        do id=1,ndepth
          j=idx(id)
c         The time reduction in qsfftinv uses this receiver profile.
          r(1:nr)=ranges(1:nr,j)
          fsel=base_sel
          if(marine(j))fsel(1:3,:)=0
          if(multir)then
c           Preserve _zNNNN without a formatted internal WRITE. Some
c           Windows runtimes fail restoring the locale after this I/O.
            suffix='_z0000'
            pos=j
            do i=6,3,-1
              suffix(i:i)=achar(iachar('0')+mod(pos,10))
              pos=pos/10
            enddo
            write(*,*)suffix,' receiver depth (km): ',depthkm(j)
            if(binstem.ne.' ')binstem='grn'//suffix
            do istp=1,7
              do i=1,19
                pos=index(basefile(i,istp),'.',back=.true.)
                outfile(i,istp)=basefile(i,istp)(:pos-1)//suffix
     &                         //basefile(i,istp)(pos:)
                flen(i,istp)=len_trim(outfile(i,istp))
              enddo
            enddo
          endif
c         Transform contiguous spectra in the packed bank directly.
          if(.not.grnexist)then
            do istp=1,6
              do i=1,19
                if(fsel(i,istp).eq.1)
     &            call qsfftinv(i,istp,bank(:,:,ich(i,istp),id),
     &                          binstem)
              enddo
            enddo
          endif
          if(ssel(7).gt.0)then
            do i=1,19
              if(fsel(i,7).ne.1)cycle
              if(.not.grnexist)then
                do istp=1,6
                  if(ich(i,istp).gt.0)
     &              grns(:,:,istp)=bank(:,:,ich(i,istp),id)
                enddo
              endif
              call qsmultis(grnexist,i,grns)
              if(.not.grnexist)call qsfftinv(i,7,grns(:,:,7),' ')
            enddo
          endif
        enddo
        if(allocated(bank))deallocate(bank)
      enddo
c
 490  runtime=time()-runtime
      write(*,'(a)')' #############################################'
      write(*,'(a)')' #                                           #'
      write(*,'(a)')' #      End of computations with qseis2027    #'
      write(*,'(a)')' #                                           #'
      write(*,'(a,i10,a)')' #       Run time: ',runtime,
     +                                           ' sec            #'
      write(*,'(a)')' #############################################'
 500  stop
      end

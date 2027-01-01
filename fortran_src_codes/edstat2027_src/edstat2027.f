      program edstat2027
c     One input stream and one set of table names for both stages.
      implicit none
      character*160 infile,folder,names(6)
      character*512 line
      character*16 version,task,basis
      integer n
      logical full
      print *, 'EDSTAT2027 | Static deformation and stress'
      print *, 'Based on EDGRN and EDCMP by R. Wang, F. Roth'
      print *, 'and F. Lorenzo (GFZ Potsdam)'
      print *, 'Zhou Jiangcheng, zhou-jiangcheng@outlook.com'
      if(command_argument_count().gt.1)
     &    error stop 'Usage: edstat2027 [config.inp]'
      if(command_argument_count().eq.1)then
        call get_command_argument(1,infile,length=n)
        if(n.gt.len(infile))error stop 'Input path too long'
      else
        write(*,'(a)',advance='no')' Configuration file: '
        read(*,'(a)')infile
      endif
      open(10,file=infile,status='old',action='read')
      call getdata(10,line)
      read(line,*)version,task,basis
      if(version.ne.'EDSTAT2027')error stop 'Expected EDSTAT2027'
      if(task.ne.'RUN'.and.task.ne.'BUILD'.and.task.ne.'SYNTH')
     &    error stop 'Use RUN, BUILD or SYNTH'
      full=basis.eq.'FULL'
      folder=' '
      names=' '
      if(basis.eq.'OKADA')then
        if(task.ne.'RUN')error stop 'OKADA requires RUN'
      else
        if(.not.full.and.basis.ne.'SHEAR')
     &      error stop 'Use FULL, SHEAR or OKADA'
        call getdata(10,line)
        read(line,*)folder
        n=len_trim(folder)
        if(n.lt.1.or.n.gt.151)error stop 'Invalid table path'
        if(folder(n:n).ne.'/'.and.folder(n:n).ne.achar(92))
     &      error stop 'End the table directory with /'
        if(full)then
          names(1:6)=(/'edgrn.mss','edgrn.mds','edgrn.mcl',
     &                 'edgrn.iso','edgrn.fz ','edgrn.fx '/)
        else
          names(1:3)=(/'edgrn.ss','edgrn.ds','edgrn.cl'/)
        endif
        if(task.ne.'SYNTH')then
          call edbuild(infile,folder,names,full)
        endif
      endif
      if(task.ne.'BUILD')call edsynth(infile,folder,names,basis)
      close(10)
      print *, 'EDSTAT2027 completed'
      end

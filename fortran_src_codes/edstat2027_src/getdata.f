      subroutine getdata(unit,line)
c     Skip blank lines and full-line comments, including indented ones.
      implicit none
      integer unit,i,ios
      character*(*) line
      do
        read(unit,'(a)',iostat=ios)line
        if(ios.ne.0)error stop 'Missing EDSTAT2027 data record'
        do i=1,len(line)
          if(line(i:i).eq.'#')exit
          if(iachar(line(i:i)).gt.32)return
        enddo
      enddo
      end

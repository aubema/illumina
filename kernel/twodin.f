c=======================================================================
c  Routine twodin
c  Lit une grille binaire 2D (en simple precision real*4 sur disque)
c  et la convertit en double precision real*8 dans dbindata(512, 512).
c  Les lignes sont lues du Nord (j = nby) vers le Sud (j = 1).
c=======================================================================
      subroutine twodin(nbx,nby,filename,dbindata)
      implicit none

c     Dimension maximale autorisee de la matrice spatiale
      integer width
      parameter (width=512)

c     Arguments d'entree/sortie : dimensions, nom de fichier et matrice
      integer nbx,nby
      character*72 filename
      real*8 dbindata(width,width)

c     Variables locales de lecture binaire
      integer i,j
      real bindata(width,width)

      do i = 1,width
         do j = 1,width
            dbindata(i,j) = 0.D0
            bindata(i,j)  = 0.0
         enddo
      enddo

      open(unit=1,form='unformatted',file=filename,action='read')
      read(1) nbx,nby
      if ((nbx.gt.width).or.(nby.gt.width)) then
         print*,'You try to use a domain larger than the maximum'
         print*,'allowed. Please restrict it to no more that 512 x 512'
         print*,'Your domain size is: ',nbx,'x',nby
         print*,'Computation aborted'
         stop
      endif
      do j = nby,1,-1
         do i = 1,nbx
            read(1) bindata(i,j)
            dbindata(i,j) = dble(bindata(i,j))
         enddo
      enddo
      close(unit=1)

      return
      end




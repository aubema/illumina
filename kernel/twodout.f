c=======================================================================
c  Routine twodout
c  Ecrit une grille 2D double precision bindata(512, 512) dans un
c  fichier binaire non formate (convertie en simple precision real*4)
c  du Nord (j = nby) vers le Sud (j = 1).
c=======================================================================
      subroutine twodout(nbx,nby,filename,bindata)
      implicit none

c     Dimension maximale de la matrice spatiale
      integer width
      parameter (width=512)

c     Arguments d'entree : dimensions, nom de fichier et matrice 2D
      integer nbx,nby
      character*72 filename
      real*8 bindata(width,width)

c     Indices locaux de parcours
      integer i,j

      open(unit=1,form='unformatted',file=filename,action='write')
      write(1) nbx,nby
      do j = nby,1,-1
         do i = 1,nbx
            write(1) sngl(bindata(i,j))
         enddo
      enddo
      close(unit=1)

      return
      end




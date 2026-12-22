! ======================================================================================================================
! Module cloud_exit_mod
! Stockage partage des cartes de sortie diffuse nuageuse par face (fl_cld_up sur cloudtop, fl_cld_dn sur cloudbase)
! et de la polarite hemispherique des sources secondaires (src_cld_dir) afin de conserver les signatures existantes.
! ======================================================================================================================
module cloud_exit_mod
   use illumina_dims_mod, only: width
   implicit none
   save
   real*8, allocatable  :: fl_cld_up(:,:)   ! [NOUVEAU] Flux diffus emergent sur la face superieure (cloudtop, montant)
   real*8, allocatable  :: fl_cld_dn(:,:)   ! [NOUVEAU] Flux diffus emergent sur la face inferieure (cloudbase, descendant)
   integer, allocatable :: src_cld_dir(:)  ! [NOUVEAU] 0 = lampe, +1 = face sup (montant), -1 = face inf (descendant)
   logical              :: cld_exit_active = .false. ! [NOUVEAU] Vrai uniquement si un nuage actif (1..5, cf>0) a ete calcule
contains
   subroutine init_cloud_exit(nbx, nby, ncap)
      integer, intent(in) :: nbx, nby, ncap
      if (allocated(fl_cld_up))   deallocate(fl_cld_up)
      if (allocated(fl_cld_dn))   deallocate(fl_cld_dn)
      if (allocated(src_cld_dir)) deallocate(src_cld_dir)
      allocate(fl_cld_up(width, width), fl_cld_dn(width, width))
      allocate(src_cld_dir(max(1, ncap)))
      fl_cld_up(1:nbx, 1:nby) = 0.D0
      fl_cld_dn(1:nbx, 1:nby) = 0.D0
      src_cld_dir = 0
      cld_exit_active = .false.
   end subroutine init_cloud_exit

   subroutine clear_cloud_exit()
      if (allocated(fl_cld_up))   deallocate(fl_cld_up)
      if (allocated(fl_cld_dn))   deallocate(fl_cld_dn)
      if (allocated(src_cld_dir)) deallocate(src_cld_dir)
      cld_exit_active = .false.
   end subroutine clear_cloud_exit
end module cloud_exit_mod

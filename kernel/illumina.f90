!                         *                          *                       iii                   *     *
!                                                                           iiiii
!  IIIIII    lLLLL    *    lLLLL         UUU    UUU      MMMMM      MMMMM    iii        NNNN     NN          AAAA
!   IIII     LLLL          LLLL   *     UUU      UUU     MMMMMMM  MMMMMMM          *    NNNNN    NN        AAAaaAAA
!   IIII     LLLL          LLLL        UUU *      UUU    MMM MMMMMMMM MMM    iii        NNNNNN   NN       AAA    AAA
!   IIII     LLLL   *      LLLL        UUU        UUU    MMM *        MMM  iii          NNN  NNN NN     AAAAAAAAAAAAAA
!   IIII     LLLl          LLLl        UUUu      uUUU    MMM          MMM  iiii    ii   NNN   NNNNN    AAAa        aAAA
!   IIII    LLLLLLLLLL    LLLLLLLLLL    UUUUUuuUUUUU     MMM          MMM   iiiiiiiii   NNN    NNNN   aAAA    *     AAAa
!  IIIIII   LLLLLLLLLLL   LLLLLLLLLLL     UUUUUUUU      mMMMm        mMMMm   iiiiiii   nNNNn    NNNn  aAAA          AAAa
!
! **********************************************************************************************************************
! ** Illumina VERSION 3 - in Fortran 90                                                                               **
! ** Programmers in decreasing order of contribution  :                                                               **
! **                            Martin Aube                                                                           **
! **              Still having very few traces of their contributions :                                               **
! **                            Loic Franchomme-Fosse,  Mathieu Provencher, Andre Morin                               **
! **                            Alex Neron, Etienne Rousseau                                                          **
! **                            William Desroches, Maxime Girardin, Tom Neron                                         **
! **                                                                                                                  **
! ** To install:                                                                                                      **
! **    cd                                                                                                            **
! **    mkdir git                                                                                                     **
! **    cd git                                                                                                        **
! **    git clone https://github.com/aubema/illumina.git                                                              **
! **    cd illumina                                                                                                   **
! **    git checkout v3                                                                                               **
! **                                                                                                                  **
! **                                                                                                                  **
! ** To compile:                                                                                                      **
! **    cd git/illumina                                                                                               **
! **    bash ./bin/makeILLUMINA                                                                                       **
! **                                                                                                                  **
! **  Current version features/limitations :                                                                          **
! **                                                                                                                  **
! **    - Calculation of artificial sky radiance in a given line of sight                                             **
! **    - Calculation of the atmospheric transmittance and 1st and 2nd 3rd orders of scattering                       **
! **    - Lambertian reflexion on the ground                                                                          **
! **    - Terrain slope considered (apparent surface and shadows)                                                     **
! **    - Angular photometry of a lamp is considered uniform along the azimuth                                        **
! **    - Sub-grid obstacles considered (with the mean free path of light toward ground, mean obstacle height, and    **
! **      obstacles transparency (filling factor)                                                                     **
! **    - Molecules and aerosol optics (phase function, scattering probability, aerosol and molecular absorption)     **
! **    - Exponential concentrations vertical profiles                                                                **
! **    - Accounting for heterogeneity luminaires number, luminaires heights, luminaire spectrum,                     **
! **      angular photometry, obstacle properties                                                                     **
! **    - Wavelength dependant                                                                                        **
! **    - Cloud models (type, cloud base and top height)                                                              **
! **    - light scattered, reflected and transmitted (ballistic and diffuse)                                          **
! **    - Support direct observation of a source                                                                      **
! **    - Direct observation of the ground is implemented                                                             **
! **                                                                                                                  **
! **********************************************************************************************************************
!
!  Copyright (C) 2026 Martin Aube PhD
!
!  This program is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  This program is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
!  You should have received a copy of the GNU General Public License
!  along with this program.  If not, see <http://gnu.org>.
!
!  Contact: aubema@gmail.com
!
module illumina_dims_mod
   implicit none
   integer, parameter :: width = 512, nzon = 256
end module illumina_dims_mod

module illumina_scat_interfaces
   use illumina_dims_mod
   implicit none
   interface
      subroutine precompute_c2_cache(x_c, y_c, rx_c, ry_c, z_c, x_obs, y_obs, z_obs, zondifa, ndif, &
                                     tranam, tabs, tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, &
                                     dx, dy, nbx, nby, altsol, drefle, ofill, obsH, &
                                     cloudt, cloudbase, cloudtop, cloudfrac, omefov, is_cloud, &
                                     c2_valid, c2_ds2, c2_dist, c2_ux, c2_uy, c2_uz, c2_atten, c2_pdif, c2_cld_fac)
         import :: width
         integer, intent(in) :: x_c, y_c, x_obs, y_obs, nbx, nby, ndif, cloudt
         real*8, intent(in)  :: rx_c, ry_c, z_c, z_obs, zondifa(:,:), dx, dy, cloudbase, cloudtop, cloudfrac, omefov
         real*8, intent(in)  :: altsol(width, width), drefle(width, width), ofill(width, width), obsH(width, width)
         real*8, intent(in)  :: fdifan(181), fdifl(181), tranam, tabs, tranaa, tranal, secdif, secdil, haer, hlay
         logical, intent(in) :: is_cloud
         logical, intent(inout) :: c2_valid(*)
         real*8, intent(inout)  :: c2_ds2(*), c2_dist(*), c2_ux(*), c2_uy(*), c2_uz(*)
         real*8, intent(inout)  :: c2_atten(*), c2_pdif(*), c2_cld_fac(*)
      end subroutine precompute_c2_cache

      subroutine secondscat_cached(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, x_obs, y_obs, z_obs, iz, &
                                   lamplu, ofill, srefl, drefle, reflsiz, obsH, altsol, inclix, incliy, pvalno, stype, &
                                   zondifa, siz, ndif, tranam, tabs, tranaa, tranal, secdif, secdil, fdifan, fdifl, &
                                   haer, hlay, dx, dy, nbx, nby, cloudt, cloudbase, cloudtop, cloudfrac, &
                                   omefov, scal, portio, idift, icloud, irefl_in, fl_cloud_exit, &
                                   c2_valid, c2_ds2, c2_dist, c2_ux, c2_uy, c2_uz, c2_atten, c2_pdif, c2_cld_fac, &
                                   d_far, stride_far)
         import :: width, nzon
         integer, intent(in) :: rho, x_s, y_s, x_c, y_c, x_sr, y_sr, stype, ndif, cloudt
         integer, intent(in) :: x_obs, y_obs, nbx, nby, stride_far
         real*8, intent(in)  :: rx_c, ry_c, z_s, z_c, z_sr, lamplu(width, width, nzon), zondifa(:,:), dx, dy
         real*8, intent(in)  :: cloudbase, cloudtop, cloudfrac, haer, hlay
         real*8, intent(in)  :: ofill(width, width), drefle(width, width), obsH(width, width), altsol(width, width)
         real*8, intent(in)  :: fdifan(181), fdifl(181), pvalno(181, nzon)
         real*8, intent(in)  :: inclix(width, width), incliy(width, width), reflsiz, iz, omefov
         real*8, intent(in)  :: z_obs, srefl, scal, portio, siz, tranam, tabs, tranaa, tranal, secdif, secdil
         real*8, intent(in)  :: irefl_in, fl_cloud_exit(width, width), d_far
         real*8, intent(out) :: idift, icloud
         logical, intent(inout) :: c2_valid(*)
         real*8, intent(inout)  :: c2_ds2(*), c2_dist(*), c2_ux(*), c2_uy(*), c2_uz(*)
         real*8, intent(inout)  :: c2_atten(*), c2_pdif(*), c2_cld_fac(*)
      end subroutine secondscat_cached

      subroutine thirdscat(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, x_obs, y_obs, z_obs, iz, &
                           lamplu, ofill, srefl, drefle, reflsiz, obsH, altsol, inclix, incliy, pvalno, stype, &
                           zondif, siz, ndif, tranam, tabs, tranaa, tranal, secdif, secdil, &
                           fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, cloudt, cloudbase, cloudtop, cloudfrac, &
                           omefov, scal, portio, idift, icloud, irefl_in, fl_cloud_exit)
         import :: width, nzon
         integer, intent(in) :: rho, x_s, y_s, x_c, y_c, x_sr, y_sr, ndif, stype, cloudt, x_obs, y_obs, nbx, nby
         real*8, intent(in)  :: rx_c, ry_c, z_s, z_c, z_sr, lamplu(width, width, nzon), zondif(:,:), siz
         real*8, intent(in)  :: tranam, tabs, tranaa, tranal, secdif, secdil, haer, hlay, dx, dy
         real*8, intent(in)  :: cloudbase, cloudtop, cloudfrac, ofill(width, width), drefle(width, width), obsH(width, width)
         real*8, intent(in)  :: altsol(width, width), fdifan(181), fdifl(181), pvalno(181, nzon)
         real*8, intent(in)  :: inclix(width, width), incliy(width, width), reflsiz, iz, omefov
         real*8, intent(in)  :: z_obs, srefl, scal, portio, irefl_in, fl_cloud_exit(width, width)
         real*8, intent(out) :: idift, icloud
      end subroutine thirdscat
   end interface
end module illumina_scat_interfaces
!
!
program illumina
   use illumina_dims_mod
   use illumina_scat_interfaces
   use cloud_exit_mod ! [NOUVEAU] Acces aux cartes fl_cld_up / fl_cld_dn et src_cld_dir
   implicit none

   ! ===================================================================================================================
   ! 1. PARAMETRES GENERAUX, CONSTANTES MATHEMATIQUES ET DIMENSIONS DES GRILLES
   ! ===================================================================================================================
   real*8 pi, pix4, zero, un
   integer verbose
   parameter (pi=3.141592653589793D0)
   parameter (pix4=4.D0*pi)

   ! Noms des fichiers d'entree et de sortie
   character*72 mnaf, diffil, outfile, pclimg, basenm
   character*72 pafile, lufile, alfile, ohfile, odfile, offile, vifile, layfile
   character*3 lampno
   character*256 line_in
   integer lenbase, ios
   ! Parametres radiatifs, spectraux et atmospheriques
   real*8 lambda, bandw, pressi
   real*8 taua, alpha, haer
   real*8 layaod, layalp, hlay
   real*8 tranam, tranaa, tranal, tabs
   real*8 secdif, secdil
   real*8 fdifa(181), fdifan(181), fdifl(181), anglea(181)
   real*8 srefl, reflsiz
   integer ntype, stype, scat_level

   ! Grilles spatiales 2D/3D (topographie, obstacles, sources lumineuses)
   real*8 largx, largy
   integer nbx, nby
   real*8 dx, dy, dxp, dyp
   integer boxx, boxy
   real*8 val2d(width, width), altsol(width, width)
   real*8 drefle(width, width), obsH(width, width), ofill(width, width)
   real*8 lamplu(width, width, nzon), lampal(width, width)
   real*8 pval(181, nzon), pvalto, pvalno(181, nzon), totlu(nzon)
   integer viirs(width, width)

   ! Geometrie du terrain (pentes locales et table trigonometrique)
   real*8 inclix(width, width), incliy(width, width)
   real*8 tan_inclix(width, width), tan_incliy(width, width)
   real*8 sin_table(181), dtheta, rad2deg, deg2rad
   real*8 z_max_terr
   common /terrain_bounds/ z_max_terr

   ! Position de l'observateur, angles de visee et champ de vue (FOV)
   integer x_obs, y_obs, x_g_est, y_g_est
   real*8 rx_obs,ry_obs,z_o, z_obs
   real*8 angvis, azim, dfov, dfov_eff
   real*8 angvi1, angaz1, angze1, ix, iy, iz, rx, ry, rz
   real*8 zhoriz, dh0, dhmax, d_ground_est, min_half_fov
   ! Progression le long de la ligne de visee (LOS) et angles solides
   integer ncible, icible, x_c, y_c
   real*8 rx_c, ry_c, z_c, scal, scalo, stoplim
   real*8 distd, dis_obs, omega, omeg2, omemax, ometif, omefov, portio, diamobj
   real*8 :: dist_to_gnd, dist_to_ct, dist_from_cb

   ! Sources ponctuelles, reflexions au sol et transmission
   integer x_s, y_s, x_sr, y_sr, anglez, naz, na
   real*8 z_s, z_sr, rx_s, ry_s, rx_sr, ry_sr
   real*8 angzen, ouvang, zenith, dang, ddir_obs, nbang, P_indir, P_dir
   real*8 transa, transm, transl
   real*8 r1x, r1y, r1z, r2x, r2y, r2z, r3x, r3y, r3z, r4x, r4y, r4z
   real*8 haut, flrefl, irefl1, irefl_val, ff1, ff2, hh, Fo, thetali, dho

   ! Diffusions (1er, 2e, 3e ordres) et octree adaptatif
   real*8 idif1, idif2, idif3, itodif1, itodif2, itodif3, itoclou
   real*8 flux_1, flux_2, flux_3, flux_all, flux2, flux3
   real*8 flux_total, flux_total_1, flux_total_2, flux_total_3
   real*8 direct, rdirect, irdirect, irrdirect
   real*8 radius_2, radius_3, siz2, siz3, size_0, siz_min2, siz_min3
   real*8, allocatable :: zondi2(:,:), zondi3(:,:)
   integer ndiff2, ndiff3, rho
   logical do_scat2, do_scat3

   ! Modele nuageux, tableaux dynamiques CSR et cache 2e diffusion
   integer cloudt, x_ct, y_ct, x_cb, y_cb, nsrc_lamp, n_cld_pix, nsrc_act, isrc, nrefl_act, irefl_idx
   integer xsrmi, xsrma, ysrmi, ysrma, stride_step, max_ndiff2, i, j, k
   real*8 cloudslope, cloudfrac, cloud_factor, cloudbase, cloudtop, icloud, fctcld, cf_blur, z_exit_cld
   real*8 t_dir_obs, t_diff_obs, p_eff_obs, t_frac_ct, rx_ct, ry_ct, att_obs, sumcontri
   real*8 t_frac_cb, rx_cb, ry_cb, dist_obs_cb, zen_obs_cb, att_obs_cb, fctcld_dn, tot_lu_sub_cb, w_sub_cb, r_horiz2_cb
   real*8 fctcld_irr_diff, diff_irr_lamp, diff_irr_refl, scale_irr_to_flux
   logical up_below_cld, hit_cloudbase
   real*8 fl_cloud_exit(width, width), src_cloud_exit(width, width), contrimap_tot(width, width)
   real*8 d_far_val, cell_sz
   integer :: n_pix, npix_ref
   real(kind=8) :: cell_ref, elevangle
   real(kind=8) :: fact_res, fact_npix, fact_elev
   logical down_above_cld, hit_cloudtop, is_cloud_c
   integer*8 :: n_tot_dir, n_vis_hh_dir, n_vis_tot_dir, n_contrib_dir
   integer*8 :: n_tot_ref, n_vis_hh_ref, n_vis_tot_ref, n_contrib_ref
   integer, allocatable :: src_x(:), src_y(:), src_stype(:), refl_isrc(:), refl_x(:), refl_y(:)
   integer, allocatable :: src_refl_start(:), src_refl_end(:)
   real*8, allocatable :: src_rx(:), src_ry(:), src_z(:), src_lu(:), src_lu_orig(:)
   real*8, allocatable :: refl_rx(:), refl_ry(:), refl_z(:), refl_irefl(:)
   real*8, allocatable :: src_c1(:), src_c2(:), src_c3(:), src_cld(:), src_fctcld(:)
   logical, allocatable :: c2_valid(:)
   real*8, allocatable :: c2_ds2(:), c2_dist(:), c2_ux(:), c2_uy(:), c2_uz(:), c2_atten(:), c2_pdif(:), c2_cld_fac(:)
   
   ! ===================================================================================================================
   ! 2. INITIALISATION DES VALEURS PAR DEFAUT ET LECTURE DU FICHIER D'ENTREE (illumina.in)
   ! ===================================================================================================================
   verbose    = 1
   diamobj    = 1.D0
   rad2deg    = 180.D0 / pi
   deg2rad    = pi / 180.D0
   zero       = 0.D0
   un         = 1.D0
   ff1        = 0.D0
   ff2        = 0.D0
   flux_1     = 0.D0
   flux_2     = 0.D0
   flux_3     = 0.D0
   ncible     = 1024
   cloudt     = 0
   cloudslope = -0.013D0
   cloudfrac  = 100.D0
   stoplim    = 500.D0

   if (verbose .ge. 1) print*, 'Starting ILLUMINA computations...'
   print*, 'Reading illumina.in input file'

   open(unit=1, file='illumina.in', status='old')
   read(1,*)
   read(1,*) basenm
   read(1,*) dx, dy
   read(1,*) diffil
   read(1,*) layfile, layaod, layalp, hlay
   read(1,*) scat_level
   read(1,*)
   read(1,*) lambda, bandw
   read(1,*) srefl
   read(1,*) pressi
   read(1,*) taua, alpha, haer
   read(1,*) ntype
   read(1,*)
   read(1,*) x_obs, y_obs, z_o
   read(1,*) angvis, azim
   read(1,*) dfov
   read(1,*)
   read(1,*)
   read(1,*)
   read(1,*) reflsiz
   read(1,'(A)') line_in
   ! Lecture retrograde compatible des parametres nuageux (avec ou sans cloudtop explicite)
   read(line_in,*,iostat=ios) cloudt, cloudbase, cloudtop, cloudfrac
   if (ios .ne. 0) then
      read(line_in,*) cloudt, cloudbase, cloudfrac
      cloudtop = cloudbase + 1000.D0
   endif
   read(1,*)
   close(1)
   ! ===================================================================================================================
   ! 3. VALIDATION DES ANGLES DE VISEE ET CALCUL DU VECTEUR DIRECTEUR (ix, iy, iz)
   ! ===================================================================================================================
   if (angvis .gt. 90.D0) then
      print*, 'Error: elevation angle larger than 90 deg'
      stop
   endif
   if (angvis .lt. -90.D0) then
      print*, 'Error: elevation angle smaller than -90 deg'
      stop
   endif

   ! Conversion de l'azimut astronomique (0=Nord, horaire) vers l'azimut trigonometrique (0=Est, anti-horaire)
   azim = 90.D0 - azim
   if (azim .lt. 0.D0) azim = azim + 360.D0
   if (azim .ge. 360.D0) azim = azim - 360.D0

   angvi1 = deg2rad * angvis
   angze1 = pi / 2.D0 - angvi1
   angaz1 = deg2rad * azim
   ix     = dsin(pi / 2.D0 - angvi1) * dcos(angaz1)
   iy     = dsin(pi / 2.D0 - angvi1) * dsin(angaz1)
   iz     = dsin(angvi1)

   ! Conversion du champ de vue complet (deg) en demi-angle (rad) et rayon de reflexion en pixels
   dfov   = (dfov * deg2rad) / 2.D0
   boxx   = idnint(reflsiz / dx)
   boxy   = idnint(reflsiz / dy)
   omemax = 0.01D0

   if (verbose .gt. 0) then
      print '(a, f0.1, a, f0.1)', 'Pixel size = ', dx, ' x ', dy
      print '(a, f0.1)', 'Maximum radius for reflection = ', reflsiz
   endif

   if (verbose .ge. 1) then
      print '(a, f0.1, a, f0.1, a, f0.1)', 'First aerosol layer: 500nm AOD = ', taua, ' 500nm angstrom coeff. = ', alpha, &
         ' Scale height = ', haer
      print '(a, f0.1, a, f0.1, a, f0.1)', 'Second aerosol layer: 500nm AOD = ', layaod, ' 500nm angstrom coeff. = ', layalp, &
         ' Scale height = ', hlay
      if (cloudt .eq. 0) then
         print*, 'Clear sky conditions.'
      else
         print*, 'Cloudy sky: cloud type = ', cloudt, ' Base height = ', cloudbase, ' m  Top height = ', cloudtop, &
            ' m  Cloud fraction = ', cloudfrac
      endif
   endif

   ! Loi d'Angstrom pour ramener l'epaisseur optique des aerosols de 500 nm a la longueur d'onde lambda
   taua   = taua * (lambda / 500.D0)**(-1.D0 * alpha)
   layaod = layaod * (lambda / 500.D0)**(-1.D0 * layalp)

   ! Construction des noms de fichiers et ouverture de la sortie principale (.out)
   lenbase = index(basenm, ' ') - 1
   mnaf    = basenm(1:lenbase)//'_topogra.bin'
   outfile = basenm(1:lenbase)//'.out'
   pclimg = basenm(1:lenbase)//'_pcl.bin'

   open(unit=2, file=outfile, status='unknown')
   write(2,*) "ILLUMINA version 3.0.0"
   write(2,*) 'FILE USED:'
   write(2,*) mnaf, diffil
   print '(a, f0.1, a, f0.1)', 'Wavelength (nm) = ', lambda, ' Aerosol optical depth = ', taua
   write(2,'(a, f0.1, a, f0.1)') 'Wavelength (nm) = ', lambda, ' Aerosol optical depth = ', taua
   write(2,'(a, i0, a, i0, a, f0.1)') 'Observer position (x,y,z) ', x_obs, ', ', y_obs, ', ', z_o
   print '(a, i0, a, i0, a, f0.1)', 'Observer position (x,y,z) ', x_obs, ', ', y_obs, ', ', z_o
   write(2,'(a, f0.1, a, f0.1)') 'Elevation angle = ', angvis, ' azim angle (counterclockwise from east) = ', azim
   print '(a, f0.1, a, f0.1)', 'Elevation angle = ', angvis, ' azim angle (counterclockwise from east) = ', azim

   ! ===================================================================================================================
   ! 4. NORMALISATION DES PARAMETRES NUAGEUX ET REMISE A ZERO DES TABLEAUX STATIQUES
   ! ===================================================================================================================
   if (verbose .ge. 1) print*, 'Initializing variables...'

   ! Si le type de nuage est invalide (hors 1..5) ou la fraction nuageuse nulle, basculer en ciel clair
   if ((cloudt .lt. 1) .or. (cloudt .gt. 5) .or. (cloudfrac .le. 0.D0)) then
      cloudt    = 0
      cloudfrac = 0.D0
      cloudbase = 1000000000.D0
      cloudtop  = 1000000000.D0
   else
      if (cloudtop .le. cloudbase) then
         print*, 'ERROR: cloudtop must be strictly greater than cloudbase!', cloudbase, cloudtop
         stop
      endif
   endif

   icloud = 0.D0
   do j = 1, width
      do i = 1, width
         val2d(i, j)      = 0.D0
         altsol(i, j)     = 0.D0
         obsH(i, j)       = 0.D0
         drefle(i, j)     = 0.D0
         viirs(i, j)      = 0
         ofill(i, j)      = 0.D0
         inclix(i, j)     = 0.D0
         incliy(i, j)     = 0.D0
         tan_inclix(i, j) = 0.D0
         tan_incliy(i, j) = 0.D0
         lampal(i, j)     = 0.D0
         do k = 1, nzon
            lamplu(i, j, k) = 0.D0
         enddo
      enddo
   enddo

   do i = 1, 181
      fdifa(i)  = 0.D0
      fdifan(i) = 0.D0
      fdifl(i)  = 0.D0
      anglea(i) = 0.D0
      do j = 1, nzon
         pval(i, j)   = 0.D0
         pvalno(i, j) = 0.D0
      enddo
      sin_table(i) = dabs(dsin(deg2rad * dble(i))) / 2.D0
   enddo

   itodif3  = 0.D0
   itodif2  = 0.D0
   do i = 1, nzon
      totlu(i) = 0.D0
   enddo
   idif1    = 0.D0
   idif2    = 0.D0
   idif3    = 0.D0
   flrefl   = 0.D0
   irefl1   = 0.D0
   portio   = 0.D0
   fctcld   = 0.D0
   ometif   = 0.D0
   omefov   = 1.D-8
   hh       = 1.D0
   flux_all = 0.D0
   itodif1  = 0.D0

   ! ===================================================================================================================
   ! 5. CHARGEMENT DE LA TOPOGRAPHIE, DES OBSTACLES SOUS-MAILLE, DES FONCTIONS DE PHASE ET DES LAMPES
   ! ===================================================================================================================
   call transtoa(lambda, bandw, taua, layaod, pressi, tranam, tranaa, tranal, tabs)
   call twodin(nbx, nby, mnaf, altsol)

   ! Calcul des pentes locales du terrain (differences finies centrees a l'interieur, decentrees aux bords)
   do j = 1, nby
      do i = 1, nbx
         if (i .eq. 1) then
            inclix(i, j) = datan((altsol(i+1, j) - altsol(i, j)) / dble(dx))
         elseif (i .eq. nbx) then
            inclix(i, j) = datan((altsol(i, j) - altsol(i-1, j)) / dble(dx))
         else
            inclix(i, j) = datan((altsol(i+1, j) - altsol(i-1, j)) / (2.D0 * dble(dx)))
         endif
         if (j .eq. 1) then
            incliy(i, j) = datan((altsol(i, j+1) - altsol(i, j)) / dble(dy))
         elseif (j .eq. nby) then
            incliy(i, j) = datan((altsol(i, j) - altsol(i, j-1)) / dble(dy))
         else
            incliy(i, j) = datan((altsol(i, j+1) - altsol(i, j-1)) / (2.D0 * dble(dy)))
         endif
      enddo
   enddo
   tan_inclix(1:nbx, 1:nby) = dtan(inclix(1:nbx, 1:nby))
   tan_incliy(1:nbx, 1:nby) = dtan(incliy(1:nbx, 1:nby))

   ! Lecture des couches d'obstacles (hauteur, libre parcours moyen, facteur de remplissage) et hauteur des lampes
   ohfile = basenm(1:lenbase)//'_obsth.bin'
   odfile = basenm(1:lenbase)//'_obstd.bin'
   alfile = basenm(1:lenbase)//'_altlp.bin'
   offile = basenm(1:lenbase)//'_obstf.bin'
   vifile = 'origin.bin'
   dtheta = 0.017453293D0

   call twodin(nbx, nby, alfile, val2d)
   lampal(1:nbx, 1:nby) = val2d(1:nbx, 1:nby)

   call twodin(nbx, nby, ohfile, val2d)
   obsH(1:nbx, 1:nby) = val2d(1:nbx, 1:nby)
   z_max_terr = maxval(altsol(1:nbx, 1:nby) + obsH(1:nbx, 1:nby)) + 1.D0

   call twodin(nbx, nby, odfile, val2d)
   do j = 1, nby
      do i = 1, nbx
         drefle(i, j) = val2d(i, j) / 2.D0
         if (drefle(i, j) .eq. 0.D0) drefle(i, j) = dx
      enddo
   enddo

   call twodin(nbx, nby, offile, val2d)
   do j = 1, nby
      do i = 1, nbx
         ofill(i, j) = val2d(i, j)
         if ((ofill(i, j) .lt. 0.D0) .or. (ofill(i, j) .gt. 1.D0)) then
            print*, 'Filling factor must be between 0 and 1!', ofill(i, j)
            stop
         endif
      enddo
   enddo

   ! Masque d'origine satellitaire VIIRS (1 = flux inverse depuis radiance satellite, 0 = inventaire au sol)
   call twodin(nbx, nby, vifile, val2d)
   viirs(1:nbx, 1:nby) = idnint(val2d(1:nbx, 1:nby))

   ! Lecture des fonctions de phase de diffusion des deux couches d'aerosols (normalisees sur 4*pi sr)
   open(unit=1, file=diffil, status='old')
   read(1,*) secdif
   read(1,*)
   do i = 1, 181
      read(1,*) anglea(i), fdifa(i)
      fdifan(i) = fdifa(i) / pix4
   enddo
   close(1)

   open(unit=1, file=layfile, status='old')
   read(1,*) secdil
   read(1,*)
   do i = 1, 181
      read(1,*) anglea(i), fdifl(i)
      fdifl(i) = fdifl(i) / pix4
   enddo
   close(1)

   ! Lecture de la photometrie angulaire (_fctem) et des inventaires lumineux (_lumlp) pour chaque type de lampe
   do stype = 1, ntype
      pvalto = 0.D0
      write(lampno, '(I3.3)') stype
      pafile = basenm(1:lenbase)//'_fctem_'//lampno//'.dat'
      lufile = basenm(1:lenbase)//'_lumlp_'//lampno//'.bin'

      open(unit=1, file=pafile, status='old')
      do i = 1, 181
         read(1,*) pval(i, stype)
         pvalto = pvalto + pval(i, stype) * 2.D0 * pi * dsin(dble(i-1) * dtheta) * dtheta
      enddo
      close(1)

      ! Normalisation de l'indicatrice d'emission sur la sphere entiere
      do i = 1, 181
         if (pvalto .ne. 0.D0) pvalno(i, stype) = pval(i, stype) / pvalto
      enddo

      call twodin(nbx, nby, lufile, val2d)
      do j = 1, nby
         do i = 1, nbx
            if (val2d(i, j) .lt. 0.D0) then
               print*, '***Negative lamp flux!, stopping execution'
               stop
            endif
            if (val2d(i, j) .gt. 0.D0) then
               lamplu(i, j, stype) = val2d(i, j)
               ! Correction d'extinction atmospherique et d'obstruction par les batiments pour les pixels VIIRS
               if (viirs(i, j) .eq. 1) then
                  lamplu(i, j, stype) = lamplu(i, j, stype) / (tranam * tranaa * tranal)
                  thetali = datan2(drefle(i, j), obsH(i, j))
                  if (thetali .lt. 70.D0 * deg2rad) then
                     Fo = (1.D0 - dcos(70.D0 * deg2rad)) / &
                          (1.D0 - ofill(i, j) * dcos(thetali) + (ofill(i, j) - 1.D0) * dcos(70.D0 * deg2rad))
                  else
                     Fo = 1.D0
                  endif
                  lamplu(i, j, stype) = lamplu(i, j, stype) * Fo
               endif
               totlu(stype) = totlu(stype) + lamplu(i, j, stype)
            endif
         enddo
      enddo
   enddo
   dy = dx

   ! ===================================================================================================================
   ! 6. VALIDATION DE L'OBSERVATEUR ET INVENTAIRE DES SOURCES LUMINEUSES ACTIVES
   ! ===================================================================================================================
   ! Etalement spatial gaussien pour les sources situees DANS le nuage (cloudbase <= z_s <= cloudtop)
   ! Ref: Davis et al., 1997, "Off-beam lidar: An emerging technique in cloud remote sensing..."
   if ((x_obs .lt. 1) .or. (x_obs .gt. nbx) .or. (y_obs .lt. 1) .or. (y_obs .gt. nby)) then
      print*, 'ERROR: Observer coordinates out of bounds:', x_obs, y_obs, nbx, nby
      stop
   endif
   z_obs = z_o + altsol(x_obs, y_obs)
   if (verbose .ge. 1) print '(a, f0.1)', 'Observer altitude = ', z_obs

   fl_cloud_exit(1:nbx, 1:nby)  = 0.D0
   src_cloud_exit(1:nbx, 1:nby) = 0.D0

   ! Comptage du nombre total de lampes actives (flux > 0) sur tous les types spectraux
   nsrc_lamp = 0
   do stype = 1, ntype
      if (totlu(stype) .ne. 0.D0) then
         do j = 1, nby
            do i = 1, nbx
               if (lamplu(i, j, stype) .gt. 0.D0) then
                  nsrc_lamp = nsrc_lamp + 1
               endif
            enddo
         enddo
      endif
   enddo
   nsrc_act = nsrc_lamp

   ! Allocation des tableaux dynamiques (capacite = lampes + eventuels pixels de sortie nuageuse 2*nbx*nby)
   allocate(src_x(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_y(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_stype(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_rx(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_ry(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_z(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_lu(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_lu_orig(max(1, nsrc_lamp + 2 * nbx * nby)))

   contrimap_tot = 0.D0
   allocate(src_c1(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_c2(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_c3(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_cld(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_fctcld(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_refl_start(max(1, nsrc_lamp + 2 * nbx * nby)))
   allocate(src_refl_end(max(1, nsrc_lamp + 2 * nbx * nby)))

   max_ndiff2 = 3000000
   allocate(zondi2(max_ndiff2, 5))
   if (scat_level .gt. 2) then
      allocate(zondi3(3000000, 5))
   endif
   allocate(c2_valid(max_ndiff2), c2_ds2(max_ndiff2), c2_dist(max_ndiff2), &
            c2_ux(max_ndiff2), c2_uy(max_ndiff2), c2_uz(max_ndiff2), &
            c2_atten(max_ndiff2), c2_pdif(max_ndiff2), c2_cld_fac(max_ndiff2))

   src_fctcld     = 0.D0
   src_refl_start = 1
   src_refl_end   = 0

   ! Remplissage de la liste compacte des sources lumineuses actives
   isrc = 0
   do stype = 1, ntype
      if (totlu(stype) .ne. 0.D0) then
         do j = 1, nby
            do i = 1, nbx
               if (lamplu(i, j, stype) .gt. 0.D0) then
                  z_s               = altsol(i, j) + lampal(i, j)
                  isrc              = isrc + 1
                  src_x(isrc)       = i
                  src_y(isrc)       = j
                  src_stype(isrc)   = stype
                  src_rx(isrc)      = dble(i) * dx
                  src_ry(isrc)      = dble(j) * dy
                  src_z(isrc)       = z_s
                  src_lu(isrc)      = lamplu(i, j, stype)
                  src_lu_orig(isrc) = lamplu(i, j, stype)
               endif
            enddo
         enddo
      endif
   enddo

   ! ===================================================================================================================
   ! 7. PRECALCUL DES REFLEXIONS LAMBERTIENNES AU SOL (COMPRESSION CSR PAR SOURCE)
   ! ===================================================================================================================
   ! Passe 1 : comptage du nombre total de facettes de sol candidates situes sous l'horizon local de chaque lampe
   nrefl_act = 0
   do isrc = 1, nsrc_act
      if (src_stype(isrc) .eq. 0) cycle
      x_s   = src_x(isrc)
      y_s   = src_y(isrc)
      rx_s  = src_rx(isrc)
      ry_s  = src_ry(isrc)
      z_s   = src_z(isrc)
      xsrmi = max(1, x_s - boxx)
      xsrma = min(nbx, x_s + boxx)
      ysrmi = max(1, y_s - boxy)
      ysrma = min(nby, y_s + boxy)
      do y_sr = ysrmi, ysrma
         ry_sr = dble(y_sr) * dy
         do x_sr = xsrmi, xsrma
            rx_sr = dble(x_sr) * dx
            z_sr  = altsol(x_sr, y_sr)
            if (.not. ((x_sr .eq. x_s) .and. (y_sr .eq. y_s) .and. (z_sr .eq. z_s))) then
               ! Verifier que la lampe est au-dessus du plan tangent de la facette inclinee (face avant eclairee)
               haut = -(rx_s - rx_sr) * tan_inclix(x_sr, y_sr) - (ry_s - ry_sr) * tan_incliy(x_sr, y_sr) + z_s - z_sr
               if (haut .gt. 0.D0) then
                  nrefl_act = nrefl_act + 1
               endif
            endif
         enddo
      enddo
   enddo

   if (verbose .ge. 1) print*, 'Candidate ground reflections:', nrefl_act
   allocate(refl_isrc(max(1, nrefl_act)))
   allocate(refl_x(max(1, nrefl_act)))
   allocate(refl_y(max(1, nrefl_act)))
   allocate(refl_rx(max(1, nrefl_act)))
   allocate(refl_ry(max(1, nrefl_act)))
   allocate(refl_z(max(1, nrefl_act)))
   allocate(refl_irefl(max(1, nrefl_act)))

   ! Passe 2 : calcul de l'intensite reflechie (W/sr/nm) et indexation CSR par source (src_refl_start..src_refl_end)
   src_refl_start = 1
   src_refl_end   = 0
   irefl_idx      = 0

   do isrc = 1, nsrc_act
      src_refl_start(isrc) = irefl_idx + 1
      stype = src_stype(isrc)
      if (stype .eq. 0) then
         src_refl_end(isrc) = irefl_idx
         cycle
      endif
      x_s   = src_x(isrc)
      y_s   = src_y(isrc)
      rx_s  = src_rx(isrc)
      ry_s  = src_ry(isrc)
      z_s   = src_z(isrc)
      xsrmi = max(1, x_s - boxx)
      xsrma = min(nbx, x_s + boxx)
      ysrmi = max(1, y_s - boxy)
      ysrma = min(nby, y_s + boxy)

      do y_sr = ysrmi, ysrma
         ry_sr = dble(y_sr) * dy
         do x_sr = xsrmi, xsrma
            rx_sr = dble(x_sr) * dx
            z_sr  = altsol(x_sr, y_sr)
            if (.not. ((x_sr .eq. x_s) .and. (y_sr .eq. y_s) .and. (z_sr .eq. z_s))) then
               haut = -(rx_s - rx_sr) * tan_inclix(x_sr, y_sr) - (ry_s - ry_sr) * tan_incliy(x_sr, y_sr) + z_s - z_sr
               if (haut .gt. 0.D0) then
                  call anglezenithal(rx_s, ry_s, z_s, rx_sr, ry_sr, z_sr, angzen)
                  distd = dsqrt((rx_s - rx_sr)**2 + (ry_s - ry_sr)**2 + (z_s - z_sr)**2)
                  call transmitm(angzen, z_s, z_sr, distd, transm, tranam, tabs)
                  call transmita(angzen, z_s, z_sr, distd, haer, transa, tranaa)
                  call transmita(angzen, z_s, z_sr, distd, hlay, transl, tranal)

                  if ((dx .gt. reflsiz) .and. (x_sr .eq. x_s) .and. (y_sr .eq. y_s)) then
                     dxp = reflsiz
                  else
                     dxp = dx
                  endif
                  if ((dy .gt. reflsiz) .and. (x_sr .eq. x_s) .and. (y_sr .eq. y_s)) then
                     dyp = reflsiz
                  else
                     dyp = dy
                  endif

                  ! Vecteurs des 4 coins de la facette inclinee pour l'angle solide omeg2 vu depuis la lampe
                  r1x = rx_sr - 0.5D0 * dxp - rx_s
                  r1y = ry_sr + 0.5D0 * dyp - ry_s
                  r1z = z_sr - tan_inclix(x_sr, y_sr) * 0.5D0 * dxp + tan_incliy(x_sr, y_sr) * 0.5D0 * dyp - z_s
                  r2x = rx_sr + 0.5D0 * dxp - rx_s
                  r2y = ry_sr + 0.5D0 * dyp - ry_s
                  r2z = z_sr + tan_inclix(x_sr, y_sr) * 0.5D0 * dxp + tan_incliy(x_sr, y_sr) * 0.5D0 * dyp - z_s
                  r3x = rx_sr - 0.5D0 * dxp - rx_s
                  r3y = ry_sr - 0.5D0 * dyp - ry_s
                  r3z = z_sr - tan_inclix(x_sr, y_sr) * 0.5D0 * dxp - tan_incliy(x_sr, y_sr) * 0.5D0 * dyp - z_s
                  r4x = rx_sr + 0.5D0 * dxp - rx_s
                  r4y = ry_sr - 0.5D0 * dyp - ry_s
                  r4z = z_sr + tan_inclix(x_sr, y_sr) * 0.5D0 * dxp - tan_incliy(x_sr, y_sr) * 0.5D0 * dyp - z_s

                  call anglesolide(omeg2, r1x, r1y, r1z, r2x, r2y, r2z, r3x, r3y, r3z, r4x, r4y, r4z)
                  if (omeg2 .lt. 0.D0) then
                     print*, 'ERROR: Solid angle of the reflecting surface < 0.'
                     stop
                  endif

                  ! Moyenne de l'indicatrice d'emission de la lampe sur l'ouverture angulaire de la facette
                  ouvang  = dsqrt(omeg2 / pi) * rad2deg
                  anglez  = idnint(rad2deg * angzen)
                  if (anglez .lt. 0) anglez = -anglez
                  if (anglez .gt. 180) anglez = 360 - anglez
                  anglez  = anglez + 1
                  nbang   = 0.D0
                  P_indir = 0.D0
                  do na = -idnint(ouvang), idnint(ouvang)
                     naz = anglez + na
                     if (naz .lt. 0) naz = -naz
                     if (naz .gt. 181) naz = 362 - naz
                     if (naz .eq. 0) naz = 1
                     P_indir = P_indir + pvalno(naz, stype) * sin_table(naz)
                     nbang   = nbang + sin_table(naz)
                  enddo
                  P_indir = P_indir / nbang

                  ! Flux incident sur la facette (direct + diffus nuageux) puis reflexion lambertienne (srefl / pi)
                  call cloudtrans(z_s, z_sr, angzen, cloudt, cloudbase, cloudtop, cloudfrac, t_dir_obs, t_diff_obs)
                  flrefl    = lamplu(x_s, y_s, stype) * P_indir * (t_dir_obs + t_diff_obs) * omeg2 * transm * transa * transl
                  irefl_val = flrefl * srefl / pi
                  if (irefl_val .gt. 0.D0) then
                     irefl_idx             = irefl_idx + 1
                     refl_isrc(irefl_idx)  = isrc
                     refl_x(irefl_idx)     = x_sr
                     refl_y(irefl_idx)     = y_sr
                     refl_rx(irefl_idx)    = rx_sr
                     refl_ry(irefl_idx)    = ry_sr
                     refl_z(irefl_idx)     = z_sr
                     refl_irefl(irefl_idx) = irefl_val
                  endif
               endif
            endif
         enddo
      enddo
      src_refl_end(isrc) = irefl_idx
   enddo
   nrefl_act = irefl_idx
   if (verbose .ge. 1) print*, 'Valid non-zero ground reflections:', nrefl_act

   ! ===================================================================================================================
   ! 8. TRANSFERT DIFFUSIF NUAGEUX (cloud_layer_transfer) ET AJUSTEMENT DU CHAMP DE VUE (FOV)
   ! ===================================================================================================================
   if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0)) then
      call init_cloud_exit(nbx, nby, nsrc_lamp + 2 * nbx * nby) ! [NOUVEAU]
      call cloud_layer_transfer(z_obs, cloudt, cloudbase, cloudtop, cloudfrac, &
           nbx, nby, dx, dy, ntype, totlu, lamplu, lampal, pvalno, altsol, &
           drefle, ofill, obsH, tranam, tabs, tranaa, haer, tranal, hlay, &
           nrefl_act, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl, &
           fl_cloud_exit, src_cloud_exit)

      ! [NOUVEAU] Ajout des pixels actifs sur chaque face (cloudtop montant, cloudbase descendant)
      isrc      = nsrc_lamp
      n_cld_pix = 0
      do j = 1, nby
         do i = 1, nbx
            if (fl_cld_up(i, j) .gt. 0.D0) then
               isrc                 = isrc + 1
               n_cld_pix            = n_cld_pix + 1
               src_x(isrc)          = i
               src_y(isrc)          = j
               src_stype(isrc)      = 0
               src_rx(isrc)         = dble(i) * dx
               src_ry(isrc)         = dble(j) * dy
               src_z(isrc)          = cloudtop
               src_lu(isrc)         = fl_cld_up(i, j)
               src_lu_orig(isrc)    = 0.D0
               src_cld_dir(isrc)    = 1
               src_refl_start(isrc) = 1
               src_refl_end(isrc)   = 0
            endif
            if (fl_cld_dn(i, j) .gt. 0.D0) then
               isrc                 = isrc + 1
               n_cld_pix            = n_cld_pix + 1
               src_x(isrc)          = i
               src_y(isrc)          = j
               src_stype(isrc)      = 0
               src_rx(isrc)         = dble(i) * dx
               src_ry(isrc)         = dble(j) * dy
               src_z(isrc)          = cloudbase
               src_lu(isrc)         = fl_cld_dn(i, j)
               src_lu_orig(isrc)    = 0.D0
               src_cld_dir(isrc)    = -1
               src_refl_start(isrc) = 1
               src_refl_end(isrc)   = 0
            endif
         enddo
      enddo
      nsrc_act = nsrc_lamp + n_cld_pix
   endif

   if (verbose .ge. 1) print*, 'Total active sources (lamps + cloud exit cells):', nsrc_act


   z_obs  = z_o + altsol(x_obs, y_obs)
   rx_obs = dble(x_obs) * dx
   ry_obs = dble(y_obs) * dy
   rx     = rx_obs + 20000.D0 * ix
   ry     = ry_obs + 20000.D0 * iy
   rz     = z_obs + 20000.D0 * iz
   if (z_obs .eq. 0.D0) z_obs = 0.001D0

   largx = dx * dble(nbx)
   largy = dy * dble(nby)
   write(2,*) 'Width of the domain [NS](m):', largx, '#cases:', nbx
   write(2,*) 'Width of the domain [EO](m):', largy, '#cases:', nby
   write(2,*) 'Size of a cell (m):', dx, ' X ', dy

   direct    = 0.D0
   rdirect   = 0.D0
   irdirect  = 0.D0
   irrdirect = 0.D0

   ! Calcul de l'horizon topographique (zhoriz, dhmax) dans la direction de visee angaz1
   call horizon(x_obs, y_obs, z_obs, dx, dy, altsol, angaz1, zhoriz, dhmax)

   ! Utilisation directe du demi-angle DFOV specifie par l'utilisateur dans illumina.in
   dfov_eff = dfov
   
   cell_sz  = dx
   cell_ref = 2250.0D0
   n_pix    = nbx * nby
   npix_ref = 1296

   d_far_val = 25000.0D0 + 25000.0D0 * min(1.0D0, max(0.0D0, (90.0D0 - angvis) / 55.0D0))
   stride_step = 2
   print*, 'Stride distance = ', nint(d_far_val)
   print*, 'Stride step = ', stride_step

   ! ===================================================================================================================
   ! 9. LUMIERE INTRUSIVE DIRECTE (ECLAIREMENT ET RADIANCE DIRECTE DES SOURCES ET DU SOL)
   ! ===================================================================================================================
   n_tot_dir         = 0
   n_vis_hh_dir      = 0
   n_vis_tot_dir     = 0
   n_contrib_dir     = 0
   n_tot_ref         = 0
   n_vis_hh_ref      = 0
   n_vis_tot_ref     = 0
   n_contrib_ref     = 0
   fctcld_irr_diff   = 0.D0
   scale_irr_to_flux = omefov * pi * (diamobj / 2.D0)**2
   down_above_cld    = (cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
                       (z_obs .gt. cloudtop) .and. (iz .lt. 0.D0)

   if (verbose .ge. 1) print*, ' Calculating obtrusive light...'

   ! 9A. Composante balistique directe des sources (lampes uniquement); cellules nuageuses renvoyees vers le diffus
   do isrc = 1, nsrc_act
      x_s   = src_x(isrc)
      y_s   = src_y(isrc)
      stype = src_stype(isrc)
      rx_s  = src_rx(isrc)
      ry_s  = src_ry(isrc)
      z_s   = src_z(isrc)
      dho   = (rx_obs - rx_s) * (rx_obs - rx_s) + (ry_obs - ry_s) * (ry_obs - ry_s)

      if ((dho .gt. 0.D0) .and. (z_s .ne. z_obs)) then
         call anglezenithal(rx_s, ry_s, z_s, rx_obs, ry_obs, z_obs, zenith)
         call blocking(x_obs, y_obs, z_obs, x_s, y_s, z_s, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
         n_tot_dir = n_tot_dir + 1
         if (hh .gt. 0.5D0) n_vis_hh_dir = n_vis_hh_dir + 1
         if ((hh * (1.D0 - ff1) * (1.D0 - ff2)) .gt. 0.D0) n_vis_tot_dir = n_vis_tot_dir + 1

         ! Angle dang entre la direction de la source et l'axe optique de l'observateur
         call angle3points(rx_s, ry_s, z_s, rx_obs, ry_obs, z_obs, rx, ry, rz, dang)
         dang = pi - dang

         if (stype .eq. 0) then
            ! [NOUVEAU] Garde stricte cloudt=0 et filtrage hemispherique des sources secondaires nuageuses
            if ((cloudt .lt. 1) .or. (cloudt .gt. 5) .or. (cloudfrac .le. 0.D0)) cycle
            if (allocated(src_cld_dir)) then
               if ((src_cld_dir(isrc) .eq.  1) .and. (z_obs .le. z_s)) cycle
               if ((src_cld_dir(isrc) .eq. -1) .and. (z_obs .ge. z_s)) cycle
            endif
            ! Exclu de irdirect et de fctcld_irr_diff : fl_cld_dn est preleve en radiance dans le FOV via fctcld_dn
            cycle
         endif

         anglez = idnint(rad2deg * zenith) + 1
         anglez = max(1, min(181, anglez))
         P_dir  = pvalno(anglez, stype)
         call cloudtrans(z_s, z_obs, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir_obs, t_diff_obs)
         if (((z_obs .lt. cloudbase) .and. (z_s .ge. cloudbase)) .or. &
             ((z_obs .gt. cloudtop) .and. (z_s .le. cloudtop))) then
            t_diff_obs = 0.D0
         endif

         p_eff_obs = t_dir_obs * P_dir
         if ((dcos(dang) .gt. 0.D0) .and. (dang .lt. pi / 2.D0)) then
            if ((hh * (1.D0 - ff1) * (1.D0 - ff2)) .gt. 0.D0) n_contrib_dir = n_contrib_dir + 1
            ddir_obs = dsqrt((rx_obs - rx_s)**2 + (ry_obs - ry_s)**2 + (z_obs - z_s)**2)
            omega    = dabs(dcos(dang)) / (ddir_obs * ddir_obs)
            call transmitm(zenith, z_obs, z_s, ddir_obs, transm, tranam, tabs)
            call transmita(zenith, z_obs, z_s, ddir_obs, haer, transa, tranaa)
            call transmita(zenith, z_obs, z_s, ddir_obs, hlay, transl, tranal)

            ! Si la lampe est dans le champ de vue dfov_eff, ajouter sa radiance directe et son poids dans contrimap_tot
            if ((dang .lt. dfov_eff) .and. (stype .ne. 0)) then
               flrefl = src_lu(isrc) * transa * transm * transl * (t_dir_obs * P_dir) * omega * &
                        (1.D0 - ff1) * (1.D0 - ff2) * hh / max(1.D-15, 4.D0 * pi * dsin(0.5D0 * dfov_eff)**2)
               direct = direct + flrefl
               contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + flrefl * scale_irr_to_flux
            endif

            irdirect = irdirect + src_lu(isrc) * transa * transm * transl * p_eff_obs * omega * &
                       (1.D0 - ff1) * (1.D0 - ff2) * hh

            ! Composante diffuse nuageuse renvoyee vers la radiance des nuages (fctcld)
            if (t_diff_obs .gt. 0.D0) then
               diff_irr_lamp   = src_lu(isrc) * transa * transm * transl * &
                                 (t_diff_obs * (dabs(dcos(zenith)) / pi)) * omega * &
                                 (1.D0 - ff1) * (1.D0 - ff2) * hh
               fctcld_irr_diff = fctcld_irr_diff + diff_irr_lamp
               if ((cloudt .ne. 0) .and. (cloudfrac .gt. 0.D0) .and. &
                   ((z_obs .lt. cloudbase) .or. down_above_cld)) then
                  contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + diff_irr_lamp * scale_irr_to_flux
               endif
            endif
         endif
      endif
   enddo

   ! 9B. Composante balistique directe des facettes de reflexion au sol vers l'observateur
   do irefl_idx = 1, nrefl_act
      isrc  = refl_isrc(irefl_idx)
      x_s   = src_x(isrc)
      y_s   = src_y(isrc)
      z_s   = src_z(isrc)
      x_sr  = refl_x(irefl_idx)
      y_sr  = refl_y(irefl_idx)
      rx_sr = refl_rx(irefl_idx)
      ry_sr = refl_ry(irefl_idx)
      z_sr  = refl_z(irefl_idx)
      dho   = (rx_obs - rx_sr)**2 + (ry_obs - ry_sr)**2

      if ((dho .gt. 0.D0) .and. (z_s .ne. z_obs)) then
         n_tot_ref = n_tot_ref + 1
         ! Verifier que l'observateur voit la face avant de la facette inclinee
         haut = -(rx_obs - rx_sr) * tan_inclix(x_sr, y_sr) - (ry_obs - ry_sr) * tan_incliy(x_sr, y_sr) + z_obs - z_sr
         if (haut .le. 0.D0) cycle

         irefl1 = refl_irefl(irefl_idx)
         call anglezenithal(rx_obs, ry_obs, z_obs, rx_sr, ry_sr, z_sr, zenith)
         call blocking(x_obs, y_obs, z_obs, x_sr, y_sr, z_sr, dx, dy, nbx, nby, altsol, drefle, ofill, obsH, hh, ff1, ff2)
         call angle3points(rx_sr, ry_sr, z_sr, rx_obs, ry_obs, z_obs, rx, ry, rz, dang)
         if (hh .gt. 0.5D0) n_vis_hh_ref = n_vis_hh_ref + 1
         if ((hh * (1.D0 - ff1) * (1.D0 - ff2)) .gt. 0.D0) n_vis_tot_ref = n_vis_tot_ref + 1
         dang = pi - dang

         call cloudtrans(z_sr, z_obs, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir_obs, t_diff_obs)
         if (((z_obs .lt. cloudbase) .and. (z_sr .ge. cloudbase)) .or. &
             ((z_obs .gt. cloudtop) .and. (z_sr .le. cloudtop))) then
            t_diff_obs = 0.D0
         endif

         if ((dcos(dang) .gt. 0.D0) .and. (dang .lt. pi / 2.D0)) then
            if ((hh * (1.D0 - ff1) * (1.D0 - ff2)) .gt. 0.D0) n_contrib_ref = n_contrib_ref + 1
            ddir_obs = dsqrt((rx_obs - rx_sr)**2 + (ry_obs - ry_sr)**2 + (z_obs - z_sr)**2)
            omega    = dabs(dcos(dang)) / (ddir_obs * ddir_obs)
            call transmitm(zenith, z_obs, z_sr, ddir_obs, transm, tranam, tabs)
            call transmita(zenith, z_obs, z_sr, ddir_obs, haer, transa, tranaa)
            call transmita(zenith, z_obs, z_sr, ddir_obs, hlay, transl, tranal)

            ! Calcul de la fraction de surface du pixel de sol interceptee par le cone de visee dfov_eff
            ! (intersection disque FOV de rayon r_fov et disque equivalent du pixel projete de rayon r_pix)
            block
               real*8 d_perp, r_fov, r_pix, cos_inc_surf, norm_surf, ome_fov_dir
               real*8 a_inter, frac_pix, arg1, arg2, rad_term
               d_perp       = ddir_obs * dsin(dang)
               r_fov        = ddir_obs * dtan(dfov_eff)
               norm_surf    = dsqrt(1.D0 + tan_inclix(x_sr, y_sr)**2 + tan_incliy(x_sr, y_sr)**2)
               cos_inc_surf = max(0.05D0, haut / (ddir_obs * norm_surf))
               r_pix        = dsqrt((dx * dy * cos_inc_surf) / pi)

               if (d_perp .lt. (r_fov + r_pix)) then
                  if (d_perp + r_pix .le. r_fov) then
                     ! Pixel entierement inclus dans le FOV
                     frac_pix = 1.D0
                  elseif (d_perp + r_fov .le. r_pix) then
                     ! FOV entierement inclus a l'interieur de ce grand pixel
                     frac_pix = (r_fov / r_pix)**2
                  else
                     ! Chevauchement partiel entre le cercle du FOV et le cercle equivalent du pixel
                     arg1     = max(-1.D0, min(1.D0, (d_perp**2 + r_fov**2 - r_pix**2) / (2.D0 * d_perp * r_fov)))
                     arg2     = max(-1.D0, min(1.D0, (d_perp**2 + r_pix**2 - r_fov**2) / (2.D0 * d_perp * r_pix)))
                     rad_term = max(0.D0, (-d_perp + r_fov + r_pix) * (d_perp + r_fov - r_pix) * &
                                          (d_perp - r_fov + r_pix) * (d_perp + r_fov + r_pix))
                     a_inter  = r_fov**2 * dacos(arg1) + r_pix**2 * dacos(arg2) - 0.5D0 * dsqrt(rad_term)
                     frac_pix = min(1.D0, max(0.D0, a_inter / (pi * r_pix**2)))
                  endif

                  ome_fov_dir = max(1.D-15, 4.D0 * pi * dsin(0.5D0 * dfov_eff)**2)
                  flrefl      = (irefl1 * frac_pix) * t_dir_obs * omega * transa * transm * transl * hh * &
                                (1.D0 - ff1) * (1.D0 - ff2) / ome_fov_dir
                  rdirect     = rdirect + flrefl
                  contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + flrefl * scale_irr_to_flux
               endif
            end block

            irrdirect = irrdirect + irefl1 * t_dir_obs * omega * transa * transm * transl * &
                        hh * (1.D0 - ff1) * (1.D0 - ff2)

            ! Composante diffuse nuageuse renvoyee vers la radiance des nuages (fctcld)
            if (t_diff_obs .gt. 0.D0) then
               diff_irr_refl   = irefl1 * t_diff_obs * omega * transa * transm * transl * &
                                 hh * (1.D0 - ff1) * (1.D0 - ff2)
               fctcld_irr_diff = fctcld_irr_diff + diff_irr_refl
               if ((cloudt .ne. 0) .and. (cloudfrac .gt. 0.D0) .and. &
                   ((z_obs .lt. cloudbase) .or. down_above_cld)) then
                  contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + diff_irr_refl * scale_irr_to_flux
               endif
            endif
         endif

      endif
   enddo

   write(*,*) 'Direct sources - Total / hh>0 / Vis_geom / Contrib:', n_tot_dir, n_vis_hh_dir, n_vis_tot_dir, n_contrib_dir
   write(*,*) 'Direct reflex  - Total / hh>0 / Vis_geom / Contrib:', n_tot_ref, n_vis_hh_ref, n_vis_tot_ref, n_contrib_ref
   if (verbose .ge. 1) print*, ' Obtrusive light calculations completed.'
   
   ! ===================================================================================================================
   ! 10. INTEGRATION DE LA DIFFUSION ATMOSPHERIQUE LE LONG DE LA LIGNE DE VISEE (1er, 2e ET 3e ORDRES)
   ! ===================================================================================================================
   radius_2 = 10000.D0
   radius_3 = radius_2
   size_0   = 3000.D0
   siz_min2 = max(300.D0, 0.08D0 * dx)
   siz_min3 = max(1600.D0, 0.40D0 * dx)

   if (scat_level .gt. 1) then
      print '(a, f0.1)', 'Action radius of 2nd scattering = ', radius_2
      write(2,'(a, f0.1)') ' Action radius of 2nd scattering = ', radius_2
      print '(a, f0.1)', 'Minimum resolution for 2nd scattering = ', siz_min2
      write(2,'(a, f0.1)') 'Minimum resolution for 2nd scattering = ', siz_min2
   endif
   if (scat_level .gt. 2) then
      print '(a, f0.1)', 'Action radius of 3rd scattering = ', radius_3
      write(2,'(a, f0.1)') ' Action radius of 3rd scattering = ', radius_3
      print '(a, f0.1)', 'Minimum resolution for 3rd scattering = ', siz_min3
      write(2,'(a, f0.1)') 'Minimum resolution for 3rd scattering = ', siz_min3
   endif

   if (scat_level .gt. 0) then
      flux_total_1   = 0.D0
      flux_total_2   = 0.D0
      flux_total_3   = 0.D0
      flux_total     = 0.D0
      itoclou        = 0.D0
      fctcld         = 0.D0
      fctcld_dn      = 0.D0

      up_below_cld   = (cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
                       (z_obs .lt. cloudbase) .and. (iz .gt. 0.D0)
      hit_cloudbase  = .false.

      ! Initialisation du pas d'integration scal (resserre pres du sol en visee descendante, fin pres de l'obs en montante)
      if (iz .lt. 0.D0) then
         d_ground_est = max(50.D0, (z_obs - altsol(x_obs, y_obs)) / dabs(iz))
         scal         = max(50.D0, min(3000.D0, d_ground_est * (1.D0 - 1.D0 / 1.12D0) + 50.D0))
      else
         scal = 19.D0
      endif

      scalo = scal

      if ((cloudt .ge. 1) .and. (cloudt .le. 5) .and. (cloudfrac .gt. 0.D0) .and. &
          (z_obs .ge. cloudbase) .and. (z_obs .le. cloudtop)) then
         print*, 'The observer is inside the cloud! Abort computing.', z_obs, cloudbase, cloudtop
         stop
      endif
      hit_cloudtop = .false.
      if ((z_obs .gt. cloudtop) .and. (angvis .eq. 0.D0)) then
         print*, 'ERROR: perfectly horizontal sight at angvis = 0 deg is forbidden.'
         stop
      endif

      ! Point de depart decale d'un demi-pas afin que icible=2 tombe exactement a un demi-pas devant l'observateur
      rx_c        = dble(x_obs) * dx - ix * scal / 2.D0
      ry_c        = dble(y_obs) * dx - iy * scal / 2.D0
      z_c         = z_obs - iz * scal / 2.D0
      cell_sz     = max(dx, dy)

      ! Boucle d'integration pas a pas le long de la ligne de visee
      do icible = 1, ncible
         icloud  = 0.D0
         itodif1 = 0.D0
         src_c1  = 0.D0
         src_c2  = 0.D0
         src_c3  = 0.D0
         src_cld = 0.D0
         itodif2 = 0.D0
         itodif3 = 0.D0

         rx_c = rx_c + ix * (scalo / 2.D0 + scal / 2.D0)
         ry_c = ry_c + iy * (scalo / 2.D0 + scal / 2.D0)
         z_c  = z_c + iz * (scalo / 2.D0 + scal / 2.D0)
         dh0  = dsqrt((rx_c - rx_obs) * (rx_c - rx_obs) + (ry_c - ry_obs) * (ry_c - ry_obs))

         ! Si la visee montante est sous l'horizon et depasse dhmax, arreter proprement
         if ((iz .ge. 0.D0) .and. (dh0 .gt. dhmax) .and. (angze1 - zhoriz .ge. 0.00001D0)) then
            if (verbose .ge. 1) print*, 'End of Line of sight: Horizon distance dhmax exceeded =', dh0, dhmax
            exit
         endif

         x_c = idnint(rx_c / dx)
         if (x_c .lt. 1) x_c = 1
         if (x_c .gt. nbx) x_c = nbx
         y_c = idnint(ry_c / dy)
         if (y_c .lt. 1) y_c = 1
         if (y_c .gt. nby) y_c = nby

         if (icible .gt. 1) then
            ! Si la visee descendante atteint le sommet du nuage depuis au-dessus, calculer la radiance emergeant du nuage
            if (down_above_cld .and. (.not. hit_cloudtop) .and. (z_c .le. cloudtop)) then
               hit_cloudtop = .true.
               t_frac_ct    = (z_obs - cloudtop) / dabs(iz)
               rx_ct        = rx_obs + ix * t_frac_ct
               ry_ct        = ry_obs + iy * t_frac_ct
               x_ct         = max(1, min(nbx, idnint(rx_ct / dx)))
               y_ct         = max(1, min(nby, idnint(ry_ct / dy)))
               if (cloudtop .gt. altsol(x_ct, y_ct)) then
                  call compute_cloudtop_rad(x_ct, y_ct, rx_ct, ry_ct, cloudtop, cloudbase, cloudt, cloudfrac, &
                       rx_obs, ry_obs, z_obs, nbx, nby, dx, dy, nsrc_act, src_x, src_y, src_stype, src_rx, src_ry, src_z, &
                       src_lu_orig, nrefl_act, refl_isrc, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl, &
                       lamplu, pvalno, altsol, drefle, ofill, obsH, tranam, tabs, tranaa, haer, tranal, hlay, &
                       fl_cloud_exit, omefov, diamobj, fctcld, src_fctcld)
               endif
            endif

            ! Si la visee montante intercepte la base du nuage depuis en dessous, prelever la sortie diffuse descendante fl_cld_dn
            if (up_below_cld .and. (.not. hit_cloudbase) .and. (z_c .ge. cloudbase)) then
               hit_cloudbase = .true.
               t_frac_cb     = (cloudbase - z_obs) / iz
               rx_cb         = rx_obs + ix * t_frac_cb
               ry_cb         = ry_obs + iy * t_frac_cb
               x_cb          = max(1, min(nbx, idnint(rx_cb / dx)))
               y_cb          = max(1, min(nby, idnint(ry_cb / dy)))
               if (allocated(fl_cld_dn)) then
                  if (fl_cld_dn(x_cb, y_cb) .gt. 0.D0) then
                     dist_obs_cb = dsqrt((rx_obs - rx_cb)**2 + (ry_obs - ry_cb)**2 + (z_obs - cloudbase)**2)
                     if (dist_obs_cb .gt. 0.D0) then
                        call anglezenithal(rx_cb, ry_cb, cloudbase, rx_obs, ry_obs, z_obs, zen_obs_cb)
                        call transmitm(zen_obs_cb, cloudbase, z_obs, dist_obs_cb, transm, tranam, tabs)
                        call transmita(zen_obs_cb, cloudbase, z_obs, dist_obs_cb, haer, transa, tranaa)
                        call transmita(zen_obs_cb, cloudbase, z_obs, dist_obs_cb, hlay, transl, tranal)
                        att_obs_cb = transm * transa * transl
                        fctcld_dn  = (fl_cld_dn(x_cb, y_cb) / (dx * dy * pi)) * att_obs_cb * scale_irr_to_flux
                        fctcld     = fctcld + fctcld_dn

                        ! Ventilation de fctcld_dn entre les lampes sous-nuageuses selon leur poids en 1 / d^2
                        tot_lu_sub_cb = 0.D0
                        do isrc = 1, nsrc_lamp
                           if ((src_z(isrc) .le. cloudbase) .and. (src_stype(isrc) .gt. 0)) then
                              r_horiz2_cb   = (rx_cb - src_rx(isrc))**2 + (ry_cb - src_ry(isrc))**2
                              tot_lu_sub_cb = tot_lu_sub_cb + src_lu_orig(isrc) / &
                                              max(dx * dy, r_horiz2_cb + (cloudbase - src_z(isrc))**2)
                           endif
                        enddo
                        if (tot_lu_sub_cb .gt. 0.D0) then
                           do isrc = 1, nsrc_lamp
                              if ((src_z(isrc) .le. cloudbase) .and. (src_stype(isrc) .gt. 0)) then
                                 r_horiz2_cb      = (rx_cb - src_rx(isrc))**2 + (ry_cb - src_ry(isrc))**2
                                 w_sub_cb         = (src_lu_orig(isrc) / &
                                                     max(dx * dy, r_horiz2_cb + (cloudbase - src_z(isrc))**2)) / tot_lu_sub_cb
                                 src_fctcld(isrc) = src_fctcld(isrc) + fctcld_dn * w_sub_cb
                              endif
                           enddo
                        else
                           if (nsrc_act .ge. 1) src_fctcld(1) = src_fctcld(1) + fctcld_dn
                        endif
                     endif
                  endif
               endif
            endif
            ! Verifier que le point courant reste dans le domaine horizontal (nbx, nby)
            if ((rx_c .gt. dble(nbx) * dx) .or. (rx_c .lt. dx) .or. &
                (ry_c .gt. dble(nby) * dy) .or. (ry_c .lt. dy)) then
               if (iz .lt. 0.D0) exit
            else
               ! Verifier que la ligne de visee reste au-dessus du relief local altsol(x_c, y_c)
               if (z_c .gt. altsol(x_c, y_c)) then
                  if ((flux_all .ge. flux_total / (2.D0 * stoplim)) .and. &
                      ((cloudt .lt. 1) .or. (cloudt .gt. 5) .or. (cloudfrac .le. 0.D0) .or. &
                       (z_c .lt. cloudbase) .or. (z_obs .gt. cloudtop)) .and. &
                      (.not. (down_above_cld .and. (z_c .ge. cloudbase) .and. (z_c .le. cloudtop))) .and. &
                      (z_c .lt. 35000.D0)) then

                     itoclou = 0.D0
                     if ((x_c .lt. 1) .or. (x_c .gt. nbx) .or. (y_c .lt. 1) .or. (y_c .gt. nby)) then
                        print*, 'out of bounds', x_c, y_c
                        stop
                     endif

                     distd = dsqrt((rx_c - rx_obs)**2 + (ry_c - ry_obs)**2 + (z_c - z_obs)**2)
                     omega = 1.D0 / (distd * distd)
                     if (omega .gt. omemax) then
                        omega  = 0.D0
                        portio = 0.D0
                     else
                        portio = omefov / omega
                     endif
                     dis_obs = distd
                     if (dis_obs .eq. 0.D0) then
                        print*, 'ERROR problem with dis_obs', dis_obs
                        stop
                     endif
                     ometif = pi * (diamobj / 2.D0)**2 / (dis_obs * dis_obs)
                     flux2  = 0.D0
                     flux3  = 0.D0

                     if (verbose .ge. 1) then
                        print*, '================================================'
                        print*, ' Progression along the line of sight :', icible - 1
                        print*, ' Horizontal dist. line of sight =', idnint(dsqrt((rx_c - rx_obs)**2 + (ry_c - ry_obs)**2)), ' m'
                        print*, ' Vertical dist. line of sight =', idnint(dabs(z_c - z_obs)), ' m'
                        print*, ' Altitude line of sight =', idnint(z_c), ' m'
                        write(2,*) '============================================='
                        write(2,*) ' Progression along the line of sight :', icible - 1
                        write(2,*) ' Horizontal dist. line of sight =', idnint(dsqrt((rx_c - rx_obs)**2 + (ry_c - ry_obs)**2)), ' m'
                        write(2,*) ' Vertical dist. line of sight =', idnint(dabs(z_c - z_obs)), ' m'
                        write(2,*) ' Altitude line of sight =', idnint(z_c), ' m'
                     endif

                     ! Boucle sur toutes les sources actives (lampes + cellules nuageuses)
                     do isrc = 1, nsrc_act
                        x_s   = src_x(isrc)
                        y_s   = src_y(isrc)
                        stype = src_stype(isrc)
                        if ((stype .eq. 0) .and. down_above_cld .and. (z_c .lt. cloudbase)) cycle
                        rx_s = src_rx(isrc)
                        ry_s = src_ry(isrc)
                        z_s  = src_z(isrc)

                        if ((x_s .eq. x_c) .and. (y_s .eq. y_c) .and. (z_s .eq. z_c)) then
                           if (verbose .ge. 1) print*, 'Source = line of sight'
                        else
                           ! --- 1. Diffusion de la lumiere directe de la source (rho = 0) ---
                           rho       = 0
                           irefl_val = 0.D0
                           idif1     = 0.D0
                           icloud    = 0.D0
                           call firstscat(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, &
                              x_obs, y_obs, z_obs, iz, lamplu, ofill, srefl, drefle, reflsiz, obsH, &
                              altsol, inclix, incliy, pvalno, stype, tranam, tabs, tranaa, tranal, &
                              secdif, secdil, fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, cloudt, &
                              cloudbase, cloudtop, cloudfrac, omefov, scal, portio, idif1, icloud, &
                              irefl_val, fl_cloud_exit)
                           itoclou       = itoclou + icloud
                           src_cld(isrc) = src_cld(isrc) + icloud
                           itodif1       = itodif1 + idif1
                           src_c1(isrc)  = src_c1(isrc) + idif1

                           do_scat2 = (scat_level .gt. 1) .and. ((flux_2 .gt. flux_total / (10.D0 * stoplim)) .or. &
                                      (flux_total_2 .eq. 0.D0) .or. ((z_c - z_obs .lt. 3000.D0) .and. (z_c .lt. 6000.D0)))
                           do_scat3 = (scat_level .gt. 2) .and. ((flux_3 .gt. flux_total / (20.D0 * stoplim)) .or. &
                                      (flux_total_3 .eq. 0.D0) .or. ((z_c - z_obs .lt. 3000.D0) .and. (z_c .lt. 6000.D0)))

                           if (do_scat2 .and. do_scat3) then
                              call zone_scat_dual(rx_s, ry_s, z_s, rx_c, ry_c, z_c, radius_2, &
                                   zondi2, ndiff2, siz2, siz_min2, zondi3, ndiff3, siz3, siz_min3, size_0)
                           elseif (do_scat2) then
                              call zone_scat(rx_s, ry_s, z_s, rx_c, ry_c, z_c, radius_2, zondi2, ndiff2, siz2, size_0, siz_min2)
                           elseif (do_scat3) then
                              call zone_scat(rx_s, ry_s, z_s, rx_c, ry_c, z_c, radius_3, zondi3, ndiff3, siz3, size_0, siz_min3)
                           endif

                           if (do_scat2 .and. (ndiff2 .gt. 0)) then
                              is_cloud_c = (cloudt .ne. 0) .and. (z_obs .lt. cloudbase) .and. &
                                           (cloudbase - z_c .le. 1.2D0 * iz * scal)
                              call precompute_c2_cache(x_c, y_c, rx_c, ry_c, z_c, x_obs, y_obs, z_obs, zondi2, ndiff2, &
                                 tranam, tabs, tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, &
                                 dx, dy, nbx, nby, altsol, drefle, ofill, obsH, &
                                 cloudt, cloudbase, cloudtop, cloudfrac, omefov, is_cloud_c, &
                                 c2_valid, c2_ds2, c2_dist, c2_ux, c2_uy, c2_uz, c2_atten, c2_pdif, c2_cld_fac)
                           endif

                           if (do_scat2) then
                              idif2  = 0.D0
                              icloud = 0.D0
                              call secondscat_cached(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, &
                                 x_obs, y_obs, z_obs, iz, lamplu, ofill, srefl, drefle, reflsiz, obsH, &
                                 altsol, inclix, incliy, pvalno, stype, zondi2, siz2, ndiff2, tranam, tabs, &
                                 tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, &
                                 cloudt, cloudbase, cloudtop, cloudfrac, omefov, scal, portio, idif2, icloud, &
                                 irefl_val, fl_cloud_exit, c2_valid, c2_ds2, c2_dist, c2_ux, c2_uy, c2_uz, &
                                 c2_atten, c2_pdif, c2_cld_fac, d_far_val, stride_step)
                              itoclou       = itoclou + icloud
                              src_cld(isrc) = src_cld(isrc) + icloud
                              itodif2       = itodif2 + idif2
                              src_c2(isrc)  = src_c2(isrc) + idif2
                           endif

                           if (do_scat3) then
                              idif3  = 0.D0
                              icloud = 0.D0
                              call thirdscat(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, &
                                 x_obs, y_obs, z_obs, iz, lamplu, ofill, srefl, drefle, reflsiz, obsH, &
                                 altsol, inclix, incliy, pvalno, stype, zondi3, siz3, ndiff3, tranam, tabs, &
                                 tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, &
                                 cloudt, cloudbase, cloudtop, cloudfrac, omefov, scal, portio, idif3, icloud, &
                                 irefl_val, fl_cloud_exit)
                              itoclou       = itoclou + icloud
                              src_cld(isrc) = src_cld(isrc) + icloud
                              itodif3       = itodif3 + idif3
                              src_c3(isrc)  = src_c3(isrc) + idif3
                           endif

                           ! --- 2. Diffusion des reflexions au sol associees a cette source (rho = 1) ---
                           rho = 1
                           do irefl_idx = src_refl_start(isrc), src_refl_end(isrc)
                              x_sr      = refl_x(irefl_idx)
                              y_sr      = refl_y(irefl_idx)
                              rx_sr     = refl_rx(irefl_idx)
                              ry_sr     = refl_ry(irefl_idx)
                              z_sr      = refl_z(irefl_idx)
                              irefl_val = refl_irefl(irefl_idx)

                              if (.not. ((x_c .eq. x_sr) .and. (y_c .eq. y_sr) .and. (z_c .eq. z_sr))) then
                                 idif1  = 0.D0
                                 icloud = 0.D0
                                 ! Pour rho = 0 et rho = 1 :
                                 call firstscat(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, &
                                    x_obs, y_obs, z_obs, iz, lamplu, ofill, srefl, drefle, reflsiz, obsH, &
                                    altsol, inclix, incliy, pvalno, stype, tranam, tabs, tranaa, tranal, &
                                    secdif, secdil, fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, cloudt, &
                                    cloudbase, cloudtop, cloudfrac, omefov, scal, portio, idif1, icloud, &
                                    irefl_val, fl_cloud_exit)
                                 itoclou       = itoclou + icloud
                                 src_cld(isrc) = src_cld(isrc) + icloud
                                 itodif1       = itodif1 + idif1
                                 src_c1(isrc)  = src_c1(isrc) + idif1

                                 do_scat2 = (scat_level .gt. 1) .and. ((flux_2 .gt. flux_total / (10.D0 * stoplim)) .or. &
                                            (flux_total_2 .eq. 0.D0) .or. ((z_c - z_obs .lt. 3000.D0) .and. (z_c .lt. 6000.D0)))
                                 do_scat3 = (scat_level .gt. 2) .and. ((flux_3 .gt. flux_total / (20.D0 * stoplim)) .or. &
                                            (flux_total_3 .eq. 0.D0) .or. ((z_c - z_obs .lt. 3000.D0) .and. (z_c .lt. 6000.D0)))

                                 if (reflsiz .gt. siz_min2) then
                                    if (do_scat2 .and. do_scat3) then
                                       call zone_scat_dual(rx_sr, ry_sr, z_sr, rx_c, ry_c, z_c, radius_2, &
                                            zondi2, ndiff2, siz2, siz_min2, zondi3, ndiff3, siz3, siz_min3, size_0)
                                    elseif (do_scat2) then
                                       call zone_scat(rx_sr, ry_sr, z_sr, rx_c, ry_c, z_c, radius_2, zondi2, ndiff2, siz2, &
                                            size_0, siz_min2)
                                    elseif (do_scat3) then
                                       call zone_scat(rx_sr, ry_sr, z_sr, rx_c, ry_c, z_c, radius_3, zondi3, ndiff3, siz3, &
                                            size_0, siz_min3)
                                    endif
                                 endif

                                 if (do_scat2) then
                                    idif2  = 0.D0
                                    icloud = 0.D0
                                    call secondscat_cached(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, &
                                       x_obs, y_obs, z_obs, iz, lamplu, ofill, srefl, drefle, reflsiz, obsH, &
                                       altsol, inclix, incliy, pvalno, stype, zondi2, siz2, ndiff2, tranam, tabs, &
                                       tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, &
                                       cloudt, cloudbase, cloudtop, cloudfrac, omefov, scal, portio, idif2, icloud, &
                                       irefl_val, fl_cloud_exit, c2_valid, c2_ds2, c2_dist, c2_ux, c2_uy, c2_uz, &
                                       c2_atten, c2_pdif, c2_cld_fac, d_far_val, stride_step)
                                    itoclou       = itoclou + icloud
                                    src_cld(isrc) = src_cld(isrc) + icloud
                                    itodif2       = itodif2 + idif2
                                    src_c2(isrc)  = src_c2(isrc) + idif2
                                 endif

                                 if (do_scat3) then
                                    idif3  = 0.D0
                                    icloud = 0.D0
                                    call thirdscat(rho, x_s, y_s, z_s, x_c, y_c, rx_c, ry_c, z_c, x_sr, y_sr, z_sr, &
                                       x_obs, y_obs, z_obs, iz, lamplu, ofill, srefl, drefle, reflsiz, obsH, &
                                       altsol, inclix, incliy, pvalno, stype, zondi3, siz3, ndiff3, tranam, tabs, &
                                       tranaa, tranal, secdif, secdil, fdifan, fdifl, haer, hlay, dx, dy, nbx, nby, &
                                       cloudt, cloudbase, cloudtop, cloudfrac, omefov, scal, portio, idif3, icloud, &
                                       irefl_val, fl_cloud_exit)
                                    itoclou       = itoclou + icloud
                                    src_cld(isrc) = src_cld(isrc) + icloud
                                    itodif3       = itodif3 + idif3
                                    src_c3(isrc)  = src_c3(isrc) + idif3
                                 endif
                              endif
                           enddo
                        endif
                     enddo

                     ! Calcul de l'attenuation atmospherique entre le voxel cible C et l'observateur
                     call anglezenithal(rx_c, ry_c, z_c, rx_obs, ry_obs, z_obs, angzen)
                     if (dcos(pi - angzen) .eq. 0.D0) then
                        print*, 'ERROR perfectly horizontal sight is forbidden'
                        stop
                     endif
                     distd = dsqrt((rx_c - rx_obs)**2 + (ry_c - ry_obs)**2 + (z_c - z_obs)**2)
                     call transmitm(angzen, z_c, z_obs, distd, transm, tranam, tabs)
                     call transmita(angzen, z_c, z_obs, distd, haer, transa, tranaa)
                     call transmita(angzen, z_c, z_obs, distd, hlay, transl, tranal)

                     att_obs = ometif * transa * transm * transl
                     ! Attenuation par la couche nuageuse (troues + transmission directe) si C est sous cloudbase
                     if (down_above_cld .and. (z_c .lt. cloudbase)) then
                        call cloudtrans(z_c, z_obs, angze1, cloudt, cloudbase, cloudtop, cloudfrac, t_dir_obs, t_diff_obs)
                        att_obs = att_obs * t_dir_obs
                     endif
 

                     flux_1 = itodif1 * att_obs
                     if (scat_level .gt. 1) then
                        flux_2 = itodif2 * att_obs
                     else
                        flux_2 = 0.D0
                     endif
                     if (scat_level .gt. 2) then
                        flux_3 = itodif3 * att_obs
                     else
                        flux_3 = 0.D0
                     endif

                     ! Mise a jour adaptative du pas d'integration scal (sol, horizon, interfaces nuageuses)
                     scalo = scal
                     if (iz .lt. 0.D0) then
                        if (scal .gt. 50.D0) scal = max(50.D0, scal / 1.12D0)

                        ! Reserrement a l'approche du sol local (evite de survoler la surface avec un gros pas)
                        if (z_c .gt. altsol(x_c, y_c)) then
                           dist_to_gnd = (z_c - altsol(x_c, y_c)) / dabs(iz)
                           if (dist_to_gnd .lt. 4.D0 * scal) then
                              scal = min(scal, max(50.D0, 0.25D0 * dist_to_gnd))
                           endif
                        endif

                        ! Reserrement a l'approche de cloudtop en visee descendante au-dessus du nuage
                        if (down_above_cld .and. (z_c .gt. cloudtop)) then
                           dist_to_ct = (z_c - cloudtop) / dabs(iz)
                           if (dist_to_ct .lt. 4.D0 * scal) then
                              scal = min(scal, max(50.D0, 0.25D0 * dist_to_ct))
                           endif
                        endif

                        ! Maintien d'un pas fin juste sous cloudbase apres traversee du nuage
                        if (down_above_cld .and. (z_c .lt. cloudbase)) then
                           dist_from_cb = (cloudbase - z_c) / dabs(iz)
                           if (dist_from_cb .lt. 300.D0) then
                              scal = min(scal, 50.D0)
                           endif
                        endif
                     elseif ((dhmax .gt. 0.D0) .and. (angze1 - zhoriz .ge. 0.00001D0) .and. ((dhmax - dh0) .lt. 4.D0 * scal)) then
                        if (scal .gt. 50.D0) scal = max(50.D0, scal / 1.12D0)
                     else
                        if (scal .le. 3000.D0) scal = scal * 1.12D0
                     endif

                     ! Cumul des flux totaux et des cartes de contribution spatiale par source
                     flux_all     = flux_1 + flux_2 + flux_3
                     flux_total_1 = flux_total_1 + flux_1
                     flux_total_2 = flux_total_2 + flux_2
                     flux_total_3 = flux_total_3 + flux_3
                     flux_total   = flux_total + flux_all

                     do isrc = 1, nsrc_act
                        x_s = src_x(isrc)
                        y_s = src_y(isrc)
                        contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + att_obs * &
                                                  (src_c1(isrc) + src_c2(isrc) + src_c3(isrc))
                     enddo

                     if ((cloudt .ne. 0) .and. (itoclou .gt. 0.D0)) then
                        fctcld = fctcld + itoclou * att_obs
                        do isrc = 1, nsrc_act
                           src_fctcld(isrc) = src_fctcld(isrc) + src_cld(isrc) * att_obs
                        enddo
                     endif

                     if (verbose .ge. 1) write(*,2003) flux_all / omefov / (pi * (diamobj / 2.D0)**2)
                     if (verbose .ge. 1) write(*,2004) flux_total / omefov / (pi * (diamobj / 2.D0)**2)
                     if (verbose .ge. 1) write(2,2003) flux_all / omefov / (pi * (diamobj / 2.D0)**2)
                     if (verbose .ge. 1) write(2,2004) flux_total / omefov / (pi * (diamobj / 2.D0)**2)
                     if ((verbose .ge. 1) .and. (flux_total_1 .gt. 0.D0)) then
                        write(*,2002) flux_total_2 / flux_total_1, flux_total_3 / flux_total_1
                     endif
                  elseif (down_above_cld .and. (z_c .ge. cloudbase) .and. (z_c .le. cloudtop)) then
                     ! Traversee silencieuse de l'epaisseur du nuage (diffusion nuageuse geree par compute_cloudtop_rad)
                     scalo = scal
                     if (iz .lt. 0.D0) then
                        if (scal .gt. 50.D0) scal = max(50.D0, scal / 1.12D0)
                     else
                        if (scal .le. 3000.D0) scal = scal * 1.12D0
                     endif
                  endif
               else
                  ! La ligne de visee intercepte le relief : arret immediat de l'integration
                  print*, 'End of Line of sight: Line of sight altitude = ', z_c, ' Ground altitude = ', altsol(x_c, y_c)
                  exit
               endif
            endif
         endif
      enddo
   endif

   ! ===================================================================================================================
   ! 11. MISE A L'ECHELLE NUAGEUSE FINALE, SAUVEGARDE DES CARTES DE CONTRIBUTION ET BILAN RADIOMETRIQUE
   ! ===================================================================================================================
   ! Relation empirique de couverture nuageuse en mag/arcsec^2 par % de nuages (facteur de Pogson = 0.4)
   ! Ref: Sciezor (2020), JQSRT ; implementee dans Aube & Simoneau (2018), JQSRT 211, 25-34
   if ((cloudt .ne. 0) .and. (cloudfrac .gt. 0.D0) .and. (z_obs .lt. cloudbase)) then
      cloud_factor = 10.D0**(0.4D0 * (100.D0 - cloudfrac) * cloudslope)
      fctcld       = fctcld * cloud_factor + fctcld_irr_diff * scale_irr_to_flux
      do isrc = 1, nsrc_act
         x_s = src_x(isrc)
         y_s = src_y(isrc)
         contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + src_fctcld(isrc) * cloud_factor
      enddo
   elseif (down_above_cld .and. (cloudfrac .gt. 0.D0)) then
      cloud_factor = 10.D0**(0.4D0 * (100.D0 - cloudfrac) * cloudslope)
      fctcld       = fctcld * cloud_factor + fctcld_irr_diff * scale_irr_to_flux
      do isrc = 1, nsrc_act
         x_s = src_x(isrc)
         y_s = src_y(isrc)
         contrimap_tot(x_s, y_s) = contrimap_tot(x_s, y_s) + src_fctcld(isrc) * cloud_factor
      enddo
   endif

   ! Conversion de la carte de contribution en radiance (W/str/m^2/nm) et exportation (_contrib_tot.bin)
   contrimap_tot(1:nbx, 1:nby) = contrimap_tot(1:nbx, 1:nby) / (omefov * pi * (diamobj / 2.D0)**2)
   sumcontri = sum(contrimap_tot(1:nbx, 1:nby))
   print*, 'Sum contribution map / Total radiance (W/str/m**2/nm):', sumcontri, ' / ', &
          direct + rdirect + (flux_total + fctcld) / (omefov * pi * (diamobj / 2.D0)**2)
   print*, 'Saving contribution maps (W/str/m**2/nm)...'
   pclimg = basenm(1:lenbase)//'_pcl.bin'
   ! Conversion de la carte de contribution en fraction de radiance totale
   if (sumcontri .gt. 0.D0) then
      contrimap_tot(1:nbx, 1:nby) = contrimap_tot(1:nbx, 1:nby) / sumcontri
   else
      contrimap_tot(1:nbx, 1:nby) = 0.D0
   endif
   
   call twodout(nbx, nby, pclimg, contrimap_tot)

   print*, 'flux1', flux_total_1
   print*, 'flux2', flux_total_2
   print*, 'flux3', flux_total_3
   print*, 'fluxt', flux_total
   if (flux_total_1 .gt. 0.D0) then
      write(*,2002) flux_total_2 / flux_total_1, flux_total_3 / flux_total_1
   endif



   ! Affichage et ecriture des eclairements (W/m^2/nm) et radiances (W/sr/m^2/nm) finaux
   if (verbose .ge. 1) print*, '====================================================='
   print*, '         Direct irradiance from sources (W/m**2/nm)'
   write(*,2001) irdirect
   print*, '       Direct irradiance from reflexion (W/m**2/nm)'
   write(*,2001) irrdirect
   print*, '         Direct radiance from sources (W/str/m**2/nm)'
   write(*,2001) direct
   print*, '         Direct radiance from reflexion (W/str/m**2/nm)'
   write(*,2001) rdirect
   print*, '             Cloud radiance (W/str/m**2/nm)'
   write(*,2001) fctcld / omefov / (pi * (diamobj / 2.D0)**2)
   print*, '            Diffuse radiance (W/str/m**2/nm) including clouds'
   write(*,2001) (flux_total + fctcld) / omefov / (pi * (diamobj / 2.D0)**2)
   print*, '             Total radiance (W/str/m**2/nm)'
   write(*,2001) direct + rdirect + (flux_total + fctcld) / omefov / (pi * (diamobj / 2.D0)**2)

   if (verbose .ge. 1) write(2,*) '==================================================='
   write(2,*) '     Direct irradiance from sources (W/m**2/nm)'
   write(2,2001) irdirect
   write(2,*) '     Direct irradiance from reflexion (W/m**2/nm)'
   write(2,2001) irrdirect
   write(2,*) '     Direct radiance from sources (W/str/m**2/nm)'
   write(2,2001) direct
   write(2,*) '     Direct radiance from reflexion (W/str/m**2/nm)'
   write(2,2001) rdirect
   write(2,*) '           Cloud radiance (W/str/m**2/nm)         '
   write(2,2001) fctcld / omefov / (pi * (diamobj / 2.D0)**2)
   write(2,*) '         Diffuse radiance (W/str/m**2/nm) including clouds       '
   write(2,2001) (flux_total + fctcld) / omefov / (pi * (diamobj / 2.D0)**2)
   write(2,*) '           Total radiance (W/str/m**2/nm)         '
   write(2,2001) direct + rdirect + (flux_total + fctcld) / omefov / (pi * (diamobj / 2.D0)**2)
   close(2)

2001 format('                   ',E14.7E2)
2002 format(' Ratio 2nd/1st scat=',F9.6,'     Ratio 3rd/1st scat=',F9.6)
2003 format('Added diffuse radiance =',E9.2E2)
2004 format('Accumulated diffuse radiance =',E9.2E2)

   ! Liberation de tous les tableaux dynamiques alloues
   if (allocated(src_x)) deallocate(src_x, src_y, src_stype, src_rx, src_ry, src_z, src_lu, src_lu_orig)
   if (allocated(src_c1)) deallocate(src_c1, src_c2, src_c3, src_cld, src_fctcld)
   if (allocated(src_refl_start)) deallocate(src_refl_start, src_refl_end)
   if (allocated(refl_isrc)) deallocate(refl_isrc, refl_x, refl_y, refl_rx, refl_ry, refl_z, refl_irefl)
   if (allocated(c2_valid)) then
      deallocate(c2_valid, c2_ds2, c2_dist, c2_ux, c2_uy, c2_uz, c2_atten, c2_pdif, c2_cld_fac)
   endif
   if (allocated(zondi2)) deallocate(zondi2)
   if (allocated(zondi3)) deallocate(zondi3)
   call clear_cloud_exit() ! [NOUVEAU]
   stop
end

! ======================================================================================================================
! Routine cloudtrans
! Calcule la transmittance directe (t_dir) et diffuse (t_diff) a travers une couche nuageuse [cloudbase, cloudtop]
! pour tout trajet optique z1 -> z2 (montant ou descendant).
! Calibree sur les albedos nuageux de Shapiro (1982, AFGL-TR-82-0039, Table 10) et l'inversion a deux flux
! Delta-Eddington de Joseph et al. (1976, JAS 33, 2452-2459).
! ======================================================================================================================
subroutine cloudtrans(z1, z2, zenith, cloudt, cloudbase, cloudtop, cloudfrac, t_dir, t_diff)
   implicit none

   ! Arguments d'entree : altitudes de depart et d'arrivee (m), angle zenithal (rad) et parametres du nuage
   real*8 z1, z2, zenith, cloudbase, cloudtop, cloudfrac
   integer cloudt

   ! Arguments de sortie : transmittance balistique directe (t_dir) et transmittance diffuse avant (t_diff)
   real*8 t_dir, t_diff

   ! Variables locales d'epaisseur optique, de fraction de trajet et d'albedo directionnel
   real*8 tau_c, dz_cloud, z_min, z_max, z_low, z_high, frac_path, tau_eff
   real*8 cos_z, cf, rcloud, t_tot_full, t_tot_part, t_beam, t_scat

   ! Valeurs par defaut en ciel clair (transmission directe totale, aucune composante diffuse nuageuse)
   t_dir  = 1.D0
   t_diff = 0.D0

   ! Verification de presence d'un nuage actif (type 1..5 et fraction nuageuse > 0)
   if ((cloudt .lt. 1) .or. (cloudt .gt. 5)) return
   if (cloudfrac .le. 0.D0) return

   ! Court-circuit si le segment [z1, z2] se situe entierement sous cloudbase ou entierement au-dessus de cloudtop
   z_min = min(z1, z2)
   z_max = max(z1, z2)
   if (z_max .le. cloudbase) return
   if (z_min .ge. cloudtop) return

   ! Epaisseurs optiques verticales nominales (tau_c) deduites des albedos zenithaux R_cloud(0) de Shapiro (1982)
   ! en diffusion conservative (omega_0 = 1) avec un facteur d'asymetrie standard g = 0.85 :
   !   tau_c = R_cloud(0) / [ 0.75 * (1 - g) * (1 - R_cloud(0)) ]
   select case (cloudt)
      case (1) ! Cirrus / Cirrostratus fin
         tau_c = 1.1D0
      case (2) ! Cirrus / Cirrostratus epais
         tau_c = 3.1D0
      case (3) ! Altostratus / Altocumulus
         tau_c = 11.5D0
      case (4) ! Stratocumulus / Stratus
         tau_c = 13.8D0
      case (5) ! Cumulus / Cumulonimbus
         tau_c = 9.6D0
   end select

   ! Fraction verticale de la couche nuageuse effectivement traversee par le segment [z1, z2]
   dz_cloud = max(1.D0, cloudtop - cloudbase)
   z_low    = max(z_min, cloudbase)
   z_high   = min(z_max, cloudtop)
   if (z_high .le. z_low) return

   frac_path = (z_high - z_low) / dz_cloud
   tau_eff   = tau_c * frac_path

   ! Albedo directionnel rcloud(zenith) et transmittance totale (directe + diffuse) sur la fraction traversee
   call cloudreflectance(dacos(min(1.D0, dabs(dcos(zenith)))), cloudt, rcloud)
   rcloud     = max(0.D0, min(0.99D0, rcloud))
   t_tot_full = 1.D0 - rcloud
   t_tot_part = t_tot_full ** frac_path

   ! Separation entre la transmittance balistique directe (loi de Beer-Lambert) et la transmittance diffuse avant
   cos_z  = max(0.05D0, dabs(dcos(zenith)))
   t_beam = min(t_tot_part, dexp(-tau_eff / cos_z))
   t_scat = max(0.D0, t_tot_part - t_beam)

   ! Ponderation par la fraction de couverture nuageuse cf (ciel degage = 1 - cf, nuage = cf)
   cf     = max(0.D0, min(1.D0, cloudfrac / 100.D0))
   t_dir  = (1.D0 - cf) + cf * t_beam
   t_diff = cf * t_scat

   return
end subroutine cloudtrans


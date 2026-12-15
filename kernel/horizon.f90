!=======================================================================
!  Routine horizon (Martin Aube 2017 - Ray-marching topographique)
!  Parcourt la grille MNT (altsol) le long de l'azimut anga par pas de
!  0.5*min(dx,dy) en tenant compte de la courbure terrestre (-d^2/2R),
!  et retourne l'angle zenithal d'horizon zhoriz (rad) et sa distance d.
!=======================================================================
subroutine horizon(x,y,z,dx,dy,altsol,anga,zhoriz,d)
   implicit none

   ! Dimensions de grille, cache et constantes physiques
   integer width,cache_size,cache_mask
   parameter (width=512)
   parameter (cache_size=65536,cache_mask=cache_size-1)
   real*8 pi,inv_2rearth
   parameter (pi=3.141592653589793D0)
   parameter (inv_2rearth=1.D0/(2.D0*6371000.D0))

   ! Arguments d'entree : cellule de depart (x,y,z), pas et azimut
   integer x,y
   real*8 dx,dy,altsol(width,width),anga,z,inv_dx,inv_dy

   ! Arguments de sortie : angle zenithal d'horizon et distance horizontale
   real*8 zhoriz,d

   ! Variables locales de lancer de rayon sur la grille MNT
   integer nx,ny,prev_nx,prev_ny
   real*8 angaz1,ix,iy,hcur,distc,distc_sq,posx,posy,scalef
   real*8 step_x,step_y,max_x,max_y,max_slope,max_slope_sq
   real*8 slope,dz_eff

   ! Table de cache direct-mapped (cle exacte sur x, y et bits de z, anga)
   integer*8 key_x,key_y,key_z,key_anga,hval,slot
   integer x_cache(0:cache_size-1),y_cache(0:cache_size-1)
   integer*8 z_bits_cache(0:cache_size-1),anga_bits_cache(0:cache_size-1)
   real*8 zhoriz_cache(0:cache_size-1),d_cache(0:cache_size-1)
   save x_cache,y_cache,z_bits_cache,anga_bits_cache, &
        zhoriz_cache,d_cache
   data x_cache /cache_size*-999999/

   key_x    = int(x, 8)
   key_y    = int(y, 8)
   key_z    = transfer(z, 0_8)
   key_anga = transfer(anga, 0_8)

   ! Hachage et indexation dans le cache
   hval = key_x * 2862933555777941757_8
   hval = ieor(hval, key_y * 3202034522624059733_8)
   hval = ieor(hval, key_z * 1181783497276652981_8)
   hval = ieor(hval, key_anga * 7664345821815920749_8)
   hval = ieor(hval, ishft(hval, -33))
   slot = iand(hval, int(cache_mask, 8))

   ! Retour direct si correspondance exacte trouvee
   if ((x_cache(slot).eq.x).and.(y_cache(slot).eq.y).and. &
       (z_bits_cache(slot).eq.key_z).and. &
       (anga_bits_cache(slot).eq.key_anga)) then
      zhoriz = zhoriz_cache(slot)
      d      = d_cache(slot)
      return
   endif

   angaz1       = anga
   ix           = dcos(angaz1)
   iy           = dsin(angaz1)
   scalef       = 0.5D0*min(dx,dy)
   step_x       = ix*scalef
   step_y       = iy*scalef
   posx         = dble(x)*dx
   posy         = dble(y)*dy
   max_x        = dble(width)*dx
   max_y        = dble(width)*dy
   zhoriz       = pi
   d            = dble(width)*dx*100.D0
   max_slope    = -1.D30
   max_slope_sq = 0.D0
   prev_nx      = x
   prev_ny      = y
   inv_dx = 1.D0 / dx
   inv_dy = 1.D0 / dy
   angaz1 = anga
   ix     = dcos(angaz1)
   iy     = dsin(angaz1)
   ! Pas adaptatif garantissant au plus 1 maille parcourue par axe et par pas
   scalef = 1.D0 / max(dabs(ix)/dx, dabs(iy)/dy)
   step_x = ix * scalef
   step_y = iy * scalef   
   ! Avance pas a pas jusqu'aux limites du domaine en memorisant la pente max
   do while ((posx.le.max_x).and.(posx.ge.dx).and. &
             (posy.le.max_y).and.(posy.ge.dy))
      posx = posx+step_x
      posy = posy+step_y
      nx   = idnint(posx*inv_dx)
      ny   = idnint(posy*inv_dy)
      if ((nx.eq.prev_nx).and.(ny.eq.prev_ny)) cycle
      prev_nx = nx
      prev_ny = ny
      if ((nx.lt.1).or.(nx.gt.width)) cycle
      if ((ny.lt.1).or.(ny.gt.width)) cycle

      distc_sq = (dx*dble(nx-x))*(dx*dble(nx-x))+(dy*dble(ny-y))*(dy*dble(ny-y))
      if (distc_sq.le.0.D0) then
         d = 0.D0
         cycle
      endif

      ! Abaissement apparent du terrain du a la courbure de la Terre
      hcur   = -distc_sq*inv_2rearth
      dz_eff = altsol(nx,ny)-hcur-z

      if (max_slope.gt.0.D0) then
         if (dz_eff.le.0.D0) cycle
         if (dz_eff*dz_eff.le.max_slope_sq*distc_sq) cycle
         distc        = dsqrt(distc_sq)
         slope        = dz_eff/distc
         max_slope    = slope
         max_slope_sq = slope*slope
         d            = distc
      else
         distc = dsqrt(distc_sq)
         if (dz_eff.eq.0.D0) then
            slope = 1.74532925199433D-6
         else
            slope = dz_eff/distc
         endif
         if (slope.gt.max_slope) then
            max_slope = slope
            if (max_slope.gt.0.D0) max_slope_sq = max_slope*max_slope
            d = distc
         endif
      endif
   enddo

   if (max_slope.gt.-1.D29) then
      zhoriz = pi*0.5D0-datan(max_slope)
   endif

   ! Mise a jour du cache
   x_cache(slot)         = x
   y_cache(slot)         = y
   z_bits_cache(slot)    = key_z
   anga_bits_cache(slot) = key_anga
   zhoriz_cache(slot)    = zhoriz
   d_cache(slot)         = d

   return
end subroutine horizon

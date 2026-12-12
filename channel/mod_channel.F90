! ------------------------------------------------------------------------------
! Copyright (C) 2021-2025 Aleksi Nummelin, Mats Bentsen, Mehmet Ilicak
!
! This file is part of BLOM.
!
! BLOM is free software: you can redistribute it and/or modify it under the
! terms of the GNU Lesser General Public License as published by the Free
! Software Foundation, either version 3 of the License, or (at your option)
! any later version.
!
! BLOM is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
! FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for
! more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with BLOM. If not, see <https://www.gnu.org/licenses/>.
! ------------------------------------------------------------------------------

module mod_channel
! ------------------------------------------------------------------------------
! Periodic (in x) channel with continental shelves and slopes on the southern
! and northern walls. Originally created for the KeyCLIM project to study
! eddy-topography interactions.
!
! 2025 revision (SI units, hybrid coordinate support):
!  - All quantities in SI units (grid spacing scxy in m, wind stress in N m-2,
!    potential density in kg m-3 minus 1000).
!  - Bathymetry is a smooth sum of two tanh profiles (no step at
!    y = swidth + cwidth) and is averaged over nsub x nsub sub-cell points,
!    so coarse grids get cell-mean depths.
!  - Optional beta-plane: f = corio0 + beta0*(y - Ly/2).
!  - Initial state: stratification plus an optional meridional density front,
!    valid for both isopyc_bulkml and cntiso_hybrid coordinates.
!  - Zonal wind stress taux = ztx0*sin(pi*y/Ly)**2, or a Gaussian
!    ztx0*exp(-((y - ywind*Ly)/lwind)**2) if lwind > 0.
!  - nslope = 2 (default): shelves and slopes at both walls; nslope = 1: one
!    shelf/slope at the southern wall, deep flat bottom up to the northern
!    wall. With ztx0 > 0 (eastward) the southern slope is downwelling
!    favourable (Ekman transport to the right, towards the coast).
!  - SST climatology linear in y, or a tanh front sst0 - .5*dsst*tanh((y -
!    ysst*Ly)/lsst) if lsst > 0 (e.g. a shelf-break front).
!  - Positions yfront, ywind, ysst are fractions of Ly; widths lfront, lwind,
!    lsst and swidth, cwidth are in m.
! ------------------------------------------------------------------------------

   use mod_types, only: r8
   use mod_constants, only: grav, pi, onem
   use mod_xc
   use mod_vcoord, only: sigmar
   use mod_grid, only: qclon, qclat, pclon, pclat, uclon, uclat, vclon, vclat, &
                       scqx, scqy, scpx, scpy, scux, scuy, scvx, scvy, &
                       scq2, scp2, scu2, scv2, &
                       qlon, qlat, plon, plat, ulon, ulat, vlon, vlat, &
                       depths, corioq, coriop, betafp, betatp, hangle, &
                       angle, cosang, sinang, &
                       nwp
   use mod_eos, only: tofsig, sig
   use mod_time, only: baclin
   use mod_ben02, only: ntda
   use mod_forcing, only: taux, tauy, ustarw, slp, swa, atmco2, nsf, &
                          hmltfz, eva, lip, sop, rnf, rfi, &
                          fmltfz, sfl, abswnd, flxco2, flxdms, sstclm, sssclm
   use mod_seaice, only: ficem
   use mod_state, only: u, v, temp, saln, sigma, phi, dp
   use mod_pvtopo, only: pvt_glnh_u, pvt_glnh_v, pvt_heff_set

   implicit none

   private

   ! Grid spacing [m] and meridional extent of the wet domain [m], shared by
   ! the geometry, initial condition and forcing routines.
   real(r8) :: dxy = 0._r8, ly = 0._r8

   ! Sponge layers at the two walls (namelist idlfor): temperature in every
   ! layer is relaxed towards the initial-condition density profile (without
   ! the random perturbation). spgw: sponge width [m] (0 = off); spgday:
   ! relaxation time scale at the wall [days], falling linearly to infinity
   ! at distance spgw from the wall. The initial-profile parameters (namelist
   ! idlini) are kept here for the target.
   real(r8) :: spgw = 0._r8, spgday = 0._r8
   real(r8) :: ic_s0 = 35._r8, ic_sig_s = 25._r8, ic_dsig_z = 2._r8, &
               ic_dscale = 800._r8, ic_dsig_y = 0._r8, ic_yfront = .5_r8, &
               ic_lfront = 100.e3_r8

   public :: geoenv_channel, inifrc_channel, inicon_channel, sponge_channel

contains

   ! ---------------------------------------------------------------------------
   ! Private helpers.
   ! ---------------------------------------------------------------------------

   pure real(r8) function ypos(jg, off)
   ! Meridional position [m] of global row jg with offset off (0 for p-points,
   ! -0.5 for q/v-points). Row 1 and row jtdm are land; the wet domain spans
   ! 0 <= y <= ly.
      integer, intent(in) :: jg
      real(r8), intent(in) :: off
      ypos = (real(jg, r8) - 1.5_r8 + off)*dxy
   end function ypos

   pure real(r8) function xpos(ig, off)
      integer, intent(in) :: ig
      real(r8), intent(in) :: off
      xpos = (real(ig, r8) - 0.5_r8 + off)*dxy
   end function xpos

   ! ---------------------------------------------------------------------------
   ! Public procedures.
   ! ---------------------------------------------------------------------------

   subroutine geoenv_channel
   ! ---------------------------------------------------------------------------
   ! Define bathymetry, grid specification and Coriolis parameter.
   ! ---------------------------------------------------------------------------

      integer, parameter :: ncorru = 10
      real(r8), dimension(ncorru) :: acorru, wlcorru
      real(r8), dimension(1 - nbdy:idm + nbdy, 1 - nbdy:jdm + nbdy) :: r0
      real(r8), dimension(itdm,jtdm) :: rtmp
      real(r8) :: sldepth, sfdepth, rdepth, cwidth, swidth, scxy, &
                  corio0, beta0, x, y, hsum, dlt, gsum, xc, yc, &
                  hx, hy, sxx, syy, sxy, hxm, hym, lx, &
                  hridge, xridge, wridge, gapfrac, ygap, wgap, &
                  hsmt, xsmt, ysmt, wsmt
      integer :: nsub, nslope, nfu, i, j, l, is, js, ios, ig, jg
      integer, dimension(:), allocatable :: seed
      logical :: fexist

      namelist /idlgeo/ sldepth, sfdepth, rdepth, acorru, wlcorru, &
                        cwidth, swidth, scxy, corio0, beta0, nsub, nslope, &
                        hridge, xridge, wridge, gapfrac, ygap, wgap, &
                        hsmt, xsmt, ysmt, wsmt

      acorru(:) = 0._r8
      wlcorru(:) = 0._r8
      rdepth = 0._r8
      beta0 = 0._r8
      nsub = 1
      nslope = 2
      hridge = 0._r8
      xridge = 0.25_r8
      wridge = 30.e3_r8
      gapfrac = 0._r8
      ygap = 0.5_r8
      wgap = 55.e3_r8
      hsmt = 0._r8
      xsmt = 0.7_r8
      ysmt = 0.5_r8
      wsmt = 35.e3_r8
      inquire(file='limits', exist=fexist)
      if (fexist) then
         open (newunit=nfu, file='limits', status='old', action='read')
      else
         write (lp,*) 'geoenv_channel: could not find namelist file!'
         call xchalt('(geoenv_channel)')
         stop '(geoenv_channel)'
      endif
      read (unit=nfu, nml=idlgeo, iostat=ios)
      close (unit=nfu)

      call xcbcst(sldepth)
      call xcbcst(sfdepth)
      call xcbcst(rdepth)
      call xcbcst(acorru)
      call xcbcst(wlcorru)
      call xcbcst(cwidth)
      call xcbcst(swidth)
      call xcbcst(scxy)
      call xcbcst(corio0)
      call xcbcst(beta0)
      call xcbcst(nsub)
      call xcbcst(nslope)
      call xcbcst(hridge)
      call xcbcst(xridge)
      call xcbcst(wridge)
      call xcbcst(gapfrac)
      call xcbcst(ygap)
      call xcbcst(wgap)
      call xcbcst(hsmt)
      call xcbcst(xsmt)
      call xcbcst(ysmt)
      call xcbcst(wsmt)
      if (nslope /= 0 .and. nslope /= 1 .and. nslope /= 2) then
         if (mnproc == 1) write (lp,*) 'geoenv_channel: nslope must be 0, 1 or 2'
         call xchalt('(geoenv_channel)')
         stop '(geoenv_channel)'
      endif

      dxy = scxy
      lx = real(itdm, r8)*dxy
      ly = real(jtdm - 2, r8)*dxy
      nsub = max(1, nsub)

      if (mnproc == 1) then
         write (lp,'(a,f10.1,a,f10.1,a,f8.1,a,i3)') &
              ' geoenv_channel: Lx [km] =', itdm*dxy*1.e-3_r8, &
              '  Ly [km] =', ly*1.e-3_r8, '  dx [km] =', dxy*1.e-3_r8, &
              '  nsub =', nsub
         write (lp,'(a,i2)') ' geoenv_channel: nslope =', nslope
      endif

      ! Number of wet points (southern and northern most rows are land).
      nwp = jtdm*itdm - 2*itdm

      ! Random depth perturbation (only used if rdepth /= 0).
      if (mnproc == 1) then
         call random_seed(size = i)
         allocate(seed(i))
         seed = 1144153914
         call random_seed(put = seed)
         call random_number(rtmp)
      endif
      call xcaput(rtmp, r0, 1)

      !$omp parallel do private(i, ig, jg)
      do j = 1, jj
         do i = 1, ii
            ig = i0 + i
            jg = j0 + j
            ! Cartesian grid: lon/lat information is not used.
            qlon(i,j) = 0._r8
            qlat(i,j) = 0._r8
            plon(i,j) = 0._r8
            plat(i,j) = 0._r8
            ulon(i,j) = 0._r8
            ulat(i,j) = 0._r8
            vlon(i,j) = 0._r8
            vlat(i,j) = 0._r8
            qclon(i,j,:) = 0._r8
            qclat(i,j,:) = 0._r8
            pclon(i,j,:) = 0._r8
            pclat(i,j,:) = 0._r8
            uclon(i,j,:) = 0._r8
            uclat(i,j,:) = 0._r8
            vclon(i,j,:) = 0._r8
            vclat(i,j,:) = 0._r8
            ! Grid dimensions [m].
            scqx(i,j) = dxy
            scqy(i,j) = dxy
            scpx(i,j) = dxy
            scpy(i,j) = dxy
            scux(i,j) = dxy
            scuy(i,j) = dxy
            scvx(i,j) = dxy
            scvy(i,j) = dxy
            scq2(i,j) = dxy*dxy
            scp2(i,j) = dxy*dxy
            scu2(i,j) = dxy*dxy
            scv2(i,j) = dxy*dxy
            ! Coriolis parameter (f-plane if beta0 = 0).
            corioq(i,j) = corio0 + beta0*(ypos(jg, -0.5_r8) - .5_r8*ly)
            coriop(i,j) = corio0 + beta0*(ypos(jg,  0.0_r8) - .5_r8*ly)
            betafp(i,j) = beta0
            angle(i,j) = 0._r8
            cosang(i,j) = 1._r8
            sinang(i,j) = 0._r8
            depths(i,j) = 0._r8
         enddo
      enddo
      !$omp end parallel do

      ! Bathymetry: sum of two tanh shelf/slope profiles with along-slope
      ! corrugations, averaged over nsub x nsub points within each cell.
      !$omp parallel do private(i, ig, jg, is, js, x, y, hsum)
      do j = 1, jj
         jg = j0 + j
         if (jg > 1 .and. jg < jtdm) then
            do i = 1, ii
               ig = i0 + i
               hsum = 0._r8
               do js = 1, nsub
                  y = ypos(jg, (real(js, r8) - .5_r8)/real(nsub, r8) - .5_r8)
                  do is = 1, nsub
                     x = xpos(ig, (real(is, r8) - .5_r8)/real(nsub, r8) - .5_r8)
                     hsum = hsum + hfun(x, y)
                  enddo
               enddo
               depths(i,j) = hsum/real(nsub*nsub, r8) + rdepth*(r0(i,j) - .5_r8)
            enddo
         endif
      enddo
      !$omp end parallel do

      ! Sub-grid topographic PV gradient for the phase-1 PV-flux force
      ! (variant A): <d lnH/dy> over the box centred on each u-point and
      ! <d lnH/dx> over the box centred on each v-point, from the same
      ! nsub x nsub sub-points.
      dlt = 1.e-3_r8*dxy
      !$omp parallel do private(i, ig, jg, is, js, x, y, gsum, xc, yc)
      do j = 1, jj
         jg = j0 + j
         do i = 1, ii
            ig = i0 + i
            pvt_glnh_u(i,j) = 0._r8
            pvt_glnh_v(i,j) = 0._r8
            if (jg > 1 .and. jg < jtdm) then
               xc = xpos(ig, -.5_r8)
               yc = ypos(jg,  0._r8)
               gsum = 0._r8
               do js = 1, nsub
                  y = yc + ((real(js, r8) - .5_r8)/real(nsub, r8) - .5_r8)*dxy
                  do is = 1, nsub
                     x = xc + ((real(is, r8) - .5_r8)/real(nsub, r8) - .5_r8)*dxy
                     gsum = gsum + (log(hfun(x, y + dlt)) &
                                  - log(hfun(x, y - dlt)))/(2._r8*dlt)
                  enddo
               enddo
               pvt_glnh_u(i,j) = gsum/real(nsub*nsub, r8)
            endif
            if (jg > 2 .and. jg < jtdm) then
               xc = xpos(ig,  0._r8)
               yc = ypos(jg, -.5_r8)
               gsum = 0._r8
               do js = 1, nsub
                  y = yc + ((real(js, r8) - .5_r8)/real(nsub, r8) - .5_r8)*dxy
                  do is = 1, nsub
                     x = xc + ((real(is, r8) - .5_r8)/real(nsub, r8) - .5_r8)*dxy
                     gsum = gsum + (log(hfun(x + dlt, y)) &
                                  - log(hfun(x - dlt, y)))/(2._r8*dlt)
                  enddo
               enddo
               pvt_glnh_v(i,j) = gsum/real(nsub*nsub, r8)
            endif
         enddo
      enddo
      !$omp end parallel do
      pvt_heff_set = .true.

      ! Sub-grid slope statistics over each p-cell for the Eden-Greatbatch
      ! topographic Rhines scale: betatp = f*s_rms/H with
      ! s_rms**2 = <|grad H|**2>, and hangle = direction of the cell-mean
      ! (coherent) slope vector <grad H>, i.e. the cross-slope direction.
      ! Not the principal axis of S_ij = <d_i H d_j H>: along-slope
      ! corrugations with 2*pi*A/lambda > 1 make S_xx > S_yy, which would
      ! turn hangle along the slope and switch off the topographic Rhines
      ! limit in difest (falign -> 1e10 for along-slope flow).
      !$omp parallel do private(i, ig, jg, is, js, x, y, hx, hy, sxx, syy, &
      !$omp sxy, xc, yc, hxm, hym)
      do j = 1, jj
         jg = j0 + j
         do i = 1, ii
            ig = i0 + i
            betatp(i,j) = 0._r8
            hangle(i,j) = 0._r8
            if (jg > 1 .and. jg < jtdm) then
               xc = xpos(ig, 0._r8)
               yc = ypos(jg, 0._r8)
               sxx = 0._r8
               syy = 0._r8
               sxy = 0._r8
               hxm = 0._r8
               hym = 0._r8
               do js = 1, nsub
                  y = yc + ((real(js, r8) - .5_r8)/real(nsub, r8) - .5_r8)*dxy
                  do is = 1, nsub
                     x = xc + ((real(is, r8) - .5_r8)/real(nsub, r8) - .5_r8)*dxy
                     hx = (hfun(x + dlt, y) - hfun(x - dlt, y))/(2._r8*dlt)
                     hy = (hfun(x, y + dlt) - hfun(x, y - dlt))/(2._r8*dlt)
                     sxx = sxx + hx*hx
                     syy = syy + hy*hy
                     sxy = sxy + hx*hy
                     hxm = hxm + hx
                     hym = hym + hy
                  enddo
               enddo
               sxx = sxx/real(nsub*nsub, r8)
               syy = syy/real(nsub*nsub, r8)
               sxy = sxy/real(nsub*nsub, r8)
               betatp(i,j) = abs(coriop(i,j))*sqrt(sxx + syy) &
                             /max(depths(i,j), 1._r8)
               if (hxm /= 0._r8 .or. hym /= 0._r8) &
                    hangle(i,j) = atan2(hym, hxm)
            endif
         enddo
      enddo
      !$omp end parallel do

   contains

      pure real(r8) function hfun(x, y)
      ! Analytic channel depth [m] at (x, y): flat basin (nslope = 0), one
      ! (nslope = 1, southern wall) or two (nslope = 2) tanh shelf/slope
      ! profiles with along-slope corrugations, plus optional interrupted
      ! meridional ridge (sill) and isolated Gaussian seamount.
         real(r8), intent(in) :: x, y
         real(r8) :: d, hs, hn, dxp, dy, rgap
         integer :: l
         if (nslope == 0) then
            hfun = sfdepth + sldepth
         else
            d = 0._r8
            do l = 1, ncorru
               if (acorru(l) > 0._r8 .and. wlcorru(l) > 0._r8) &
                    d = d + acorru(l)*sin(2._r8*pi*x/wlcorru(l))
            enddo
            hs = .5_r8*(1._r8 + tanh(pi*(y - swidth - d)/cwidth))
            if (nslope == 1) then
               hfun = sfdepth + sldepth*hs
            else
               hn = .5_r8*(1._r8 + tanh(pi*((ly - y) - swidth - d)/cwidth))
               hfun = sfdepth + sldepth*(hs + hn - 1._r8)
            endif
         endif
         if (hridge > 0._r8 .and. wridge > 0._r8) then
            dxp = modulo(x - xridge*lx + .5_r8*lx, lx) - .5_r8*lx
            rgap = 1._r8
            if (gapfrac > 0._r8 .and. wgap > 0._r8) then
               dy = y - ygap*ly
               rgap = 1._r8 - gapfrac*exp(-.5_r8*(dy/wgap)**2)
            endif
            hfun = hfun - hridge*exp(-.5_r8*(dxp/wridge)**2)*rgap
         endif
         if (hsmt > 0._r8 .and. wsmt > 0._r8) then
            dxp = modulo(x - xsmt*lx + .5_r8*lx, lx) - .5_r8*lx
            dy = y - ysmt*ly
            hfun = hfun - hsmt*exp(-.5_r8*(dxp*dxp + dy*dy)/(wsmt*wsmt))
         endif
         hfun = max(50._r8, hfun)
      end function hfun

   end subroutine geoenv_channel

   subroutine inicon_channel
   ! ---------------------------------------------------------------------------
   ! Define layer temperature, salinity and reference potential density, and
   ! geopotential at layer interfaces.
   !
   ! Potential density [kg m-3 - 1000]:
   !   sig(y,z) = sig_s + dsig_z*(1 - exp(-z/dscale))
   !            + .5*dsig_y*tanh((y - yfront*Ly)/lfront)*exp(-z/dscale)
   ! Initial interfaces are evenly spaced between the surface and the bottom;
   ! for cntiso_hybrid the generic initialization regrids them afterwards.
   ! Reference densities sigmar(k) are evenly spaced between the lightest and
   ! densest water in the domain.
   ! ---------------------------------------------------------------------------

      integer, parameter :: nzs = 20
      real(r8), dimension(1 - nbdy:idm + nbdy, 1 - nbdy:jdm + nbdy, kdm + 1) :: z
      real(r8), dimension(1 - nbdy:idm + nbdy, 1 - nbdy:jdm + nbdy, kdm) :: rnz
      real(r8), dimension(1 - nbdy:idm + nbdy, 1 - nbdy:jdm + nbdy) :: rl
      real(r8), dimension(itdm,jtdm) :: rtmp
      real(r8), dimension(kdm) :: sigref
      real(r8) :: s0, sig_s, dsig_z, dscale, dsig_y, yfront, lfront, rnoise, &
                  y, zz, ssum, sigtop, sigbot, hmax
      integer :: nfu, i, j, k, l, m, ios, nseed
      integer, dimension(:), allocatable :: seed
      logical :: fexist

      namelist /idlini/ s0, sig_s, dsig_z, dscale, dsig_y, yfront, lfront, &
                        rnoise

      s0 = 35._r8
      sig_s = 25._r8
      dsig_z = 2._r8
      dscale = 800._r8
      dsig_y = 0._r8
      yfront = .5_r8
      lfront = 100.e3_r8
      rnoise = 0._r8

      if (mnproc == 1) then
         write (lp,'(1a)') ' inicon_channel: idealized initial conditions'
         call flush(lp)
      endif
      inquire(file='limits', exist=fexist)
      if (fexist) then
         open (newunit=nfu, file='limits', status='old', action='read')
      else
         write (lp,*) 'inicon_channel: could not find namelist file!'
         call xchalt('(inicon_channel)')
         stop '(inicon_channel)'
      endif
      read (unit=nfu, nml=idlini, iostat=ios)
      close (unit=nfu)
      call xcbcst(s0)
      call xcbcst(sig_s)
      call xcbcst(dsig_z)
      call xcbcst(dscale)
      call xcbcst(dsig_y)
      call xcbcst(yfront)
      call xcbcst(lfront)
      call xcbcst(rnoise)

      ! Random initial density perturbation [kg m-3]: independent uniform
      ! values in [-rnoise, rnoise] per cell and layer (fixed seed, so the
      ! same at every run), multiplied below by exp(-z/dscale) so it has the
      ! vertical structure of the front. Seeds baroclinic instability of the
      ! otherwise exactly zonal initial state. rnoise = 0 (default): off.
      rnz(:,:,:) = 0._r8
      if (rnoise /= 0._r8) then
         if (mnproc == 1) then
            call random_seed(size = nseed)
            allocate(seed(nseed))
            seed = 271828183
            call random_seed(put = seed)
            write (lp,'(a,es10.3,a)') ' inicon_channel: random density '// &
                 'perturbation, amplitude', rnoise, ' kg m-3'
         endif
         do k = 1, kk
            if (mnproc == 1) call random_number(rtmp)
            call xcaput(rtmp, rl, 1)
            rnz(:,:,k) = rnoise*(2._r8*rl(:,:) - 1._r8)
         enddo
      endif

      ! Reference densities spanning the full density range.
      hmax = 0._r8
      do j = 1, jj
         do i = 1, ii
            hmax = max(hmax, depths(i,j))
         enddo
      enddo
      call xcmax(hmax)
      sigtop = sig_s - .5_r8*abs(dsig_y)
      sigbot = sig_s + dsig_z*(1._r8 - exp(-hmax/dscale))
      do k = 1, kk
         sigref(k) = sigtop + (sigbot - sigtop)*real(k - 1, r8)/real(kk - 1, r8)
      enddo
      if (mnproc == 1) then
         write (lp,'(a,2f8.3)') ' inicon_channel: sigref range ', sigtop, sigbot
      endif

      !$omp parallel do private(k, l, i, m, y, zz, ssum)
      do j = 1, jj
         y = ypos(j0 + j, 0._r8)
         do l = 1, isp(j)
            do i = max(1, ifp(j,l)), min(ii, ilp(j,l))
               do k = 1, kk + 1
                  z(i,j,k) = depths(i,j)*real(k - 1, r8)/real(kk, r8)
               enddo
               do k = 1, kk
                  ! Layer mean density from nzs sub-layer samples.
                  ssum = 0._r8
                  do m = 1, nzs
                     zz = z(i,j,k) + (z(i,j,k+1) - z(i,j,k)) &
                          *(real(m, r8) - .5_r8)/real(nzs, r8)
                     ssum = ssum + sig_s + dsig_z*(1._r8 - exp(-zz/dscale)) &
                          + .5_r8*dsig_y*tanh((y - yfront*ly)/lfront) &
                           *exp(-zz/dscale)
                  enddo
                  sigma(i,j,k) = ssum/real(nzs, r8) &
                       + rnz(i,j,k)*exp(-.5_r8*(z(i,j,k) + z(i,j,k+1))/dscale)
                  sigmar(i,j,k) = sigref(k)
                  saln(i,j,k) = s0
                  temp(i,j,k) = tofsig(sigma(i,j,k), saln(i,j,k))
               enddo
               do k = 1, kk + 1
                  phi(i,j,k) = - grav*z(i,j,k)
               enddo
            enddo
         enddo
         ! Initial state at rest.
         do l = 1, isu(j)
            do i = max(1, ifu(j,l)), min(ii, ilu(j,l))
               u(i,j,1:2*kk) = 0._r8
            enddo
         enddo
         do l = 1, isv(j)
            do i = max(1, ifv(j,l)), min(ii, ilv(j,l))
               v(i,j,1:2*kk) = 0._r8
            enddo
         enddo
      enddo
      !$omp end parallel do

   end subroutine inicon_channel

   subroutine inifrc_channel
   ! ---------------------------------------------------------------------------
   ! Time-independent forcing. Zonal wind stress [N m-2]
   !   taux = ztx0*sin(pi*y/Ly)**2                 (lwind <= 0, default)
   !   taux = ztx0*exp(-((y - ywind*Ly)/lwind)**2) (lwind > 0)
   !   tauy = mty0.
   ! SST climatology:
   !   sst0 - dsst*(y/Ly - .5)                     (lsst <= 0, default)
   !   sst0 - .5*dsst*tanh((y - ysst*Ly)/lsst)     (lsst > 0, front at ysst*Ly)
   ! (colder towards the north wall for dsst > 0); SSS climatology: sss0.
   ! Their use is controlled by the restoring time scales in the LIMITS
   ! namelist (0 = off). ywind and ysst are fractions of Ly (as yfront in
   ! idlini); lwind and lsst are in m (as lfront).
   ! ---------------------------------------------------------------------------

      real(r8) :: ztx0, mty0, sst0, dsst, sss0, ywind, lwind, ysst, lsst, y
      real(r8) :: s0, sig_s, dsig_z, dscale, dsig_y, yfront, lfront, rnoise
      integer :: nfu, i, j, l, k, ios
      logical :: fexist

      namelist /idlfor/ ztx0, mty0, sst0, dsst, sss0, ywind, lwind, ysst, &
                        lsst, spgw, spgday
      namelist /idlini/ s0, sig_s, dsig_z, dscale, dsig_y, yfront, lfront, &
                        rnoise

      ztx0 = 0._r8
      mty0 = 0._r8
      sst0 = 10._r8
      dsst = 0._r8
      sss0 = 35._r8
      ywind = 0._r8
      lwind = 0._r8
      ysst = 0._r8
      lsst = 0._r8
      inquire(file='limits', exist=fexist)
      if (fexist) then
         open (newunit=nfu, file='limits', status='old', action='read')
      else
         write (lp,*) 'inifrc_channel: could not find namelist file!'
         call xchalt('(inifrc_channel)')
         stop '(inifrc_channel)'
      endif
      read (unit=nfu, nml=idlfor, iostat=ios)
      if (ios > 0) then
         write (lp,*) 'inifrc_channel: error reading namelist idlfor'
         call xchalt('(inifrc_channel)')
         stop '(inifrc_channel)'
      endif
      ! Initial-profile parameters for the sponge target (same defaults as
      ! inicon_channel; read here so that they are also set on restart).
      s0 = ic_s0; sig_s = ic_sig_s; dsig_z = ic_dsig_z; dscale = ic_dscale
      dsig_y = ic_dsig_y; yfront = ic_yfront; lfront = ic_lfront; rnoise = 0._r8
      rewind (nfu)
      read (unit=nfu, nml=idlini, iostat=ios)
      close (unit=nfu)
      ic_s0 = s0; ic_sig_s = sig_s; ic_dsig_z = dsig_z; ic_dscale = dscale
      ic_dsig_y = dsig_y; ic_yfront = yfront; ic_lfront = lfront
      call xcbcst(spgw)
      call xcbcst(spgday)
      call xcbcst(ic_s0)
      call xcbcst(ic_sig_s)
      call xcbcst(ic_dsig_z)
      call xcbcst(ic_dscale)
      call xcbcst(ic_dsig_y)
      call xcbcst(ic_yfront)
      call xcbcst(ic_lfront)
      if (spgw > 0._r8 .and. spgday <= 0._r8) then
         if (mnproc == 1) write (lp,*) 'inifrc_channel: spgw > 0 needs spgday > 0'
         call xchalt('(inifrc_channel)')
         stop '(inifrc_channel)'
      endif
      if (mnproc == 1 .and. spgw > 0._r8) then
         write (lp,'(a,f8.1,a,f6.2,a)') ' inifrc_channel: wall sponges, width', &
              spgw*1.e-3_r8, ' km, time scale at the wall', spgday, ' d'
      endif
      call xcbcst(ztx0)
      call xcbcst(mty0)
      call xcbcst(sst0)
      call xcbcst(dsst)
      call xcbcst(sss0)
      call xcbcst(ywind)
      call xcbcst(lwind)
      call xcbcst(ysst)
      call xcbcst(lsst)

      !$omp parallel do private(l, i, k, y)
      do j = 1, jj
         y = ypos(j0 + j, 0._r8)
         do l = 1, isp(j)
            do i = max(1, ifp(j,l)), min(ii, ilp(j,l))
               ustarw(i,j) = 0.005_r8   ! friction velocity for open water
               slp(i,j)    = 1000._r8   ! sea level pressure
               atmco2(i,j) = 400._r8    ! atmospheric co2 concentration
               swa(i,j)    = 0._r8      ! shortwave
               nsf(i,j)    = 0._r8      ! non-solar
               hmltfz(i,j) = 0._r8      ! heat flux due to melting/freezing
               eva(i,j)    = 0._r8      ! evaporation
               lip(i,j)    = 0._r8      ! liquid precip
               sop(i,j)    = 0._r8      ! solid precip
               rnf(i,j)    = 0._r8      ! runoff
               rfi(i,j)    = 0._r8      ! runoff ice
               fmltfz(i,j) = 0._r8      ! fresh water flux due to melting/freezing
               sfl(i,j)    = 0._r8      ! salt flux
               abswnd(i,j) = 0._r8      ! wind speed at measurement height
               flxco2(i,j) = 0._r8      ! air-sea co2 flux
               flxdms(i,j) = 0._r8      ! sea-air dms flux
               ficem(i,j)  = 0._r8      ! no sea ice
               do k = 1, 12
                  if (lsst > 0._r8) then
                     sstclm(i,j,k) = sst0 - .5_r8*dsst*tanh((y - ysst*ly)/lsst)
                  else
                     sstclm(i,j,k) = sst0 - dsst*(y/ly - .5_r8)
                  endif
                  sssclm(i,j,k) = sss0
               enddo
            enddo
         enddo
         y = ypos(j0 + j, 0._r8)
         do l = 1, isu(j)
            do i = max(1, ifu(j,l)), min(ii, ilu(j,l))
               if (lwind > 0._r8) then
                  taux(i,j) = ztx0*exp(-((y - ywind*ly)/lwind)**2)
               else
                  taux(i,j) = ztx0*sin(pi*y/ly)**2
               endif
            enddo
         enddo
         do l = 1, isv(j)
            do i = max(1, ifv(j,l)), min(ii, ilv(j,l))
               tauy(i,j) = mty0
            enddo
         enddo
      enddo
      !$omp end parallel do

   end subroutine inifrc_channel

   subroutine sponge_channel(nn)
   ! ---------------------------------------------------------------------------
   ! Relax layer temperature (salinity is uniform) towards the initial density
   ! profile in sponges at the two walls:
   !   dT/dt = w(y)/(spgday*86400)*(T_ini(y,z) - T),
   !   w = max(0, 1 - y/spgw) + max(0, 1 - (ly - y)/spgw),
   ! with T_ini from the analytic initial density at the layer mid-depth.
   ! Applied implicitly over one baroclinic time step to level nn.
   ! ---------------------------------------------------------------------------
      integer, intent(in) :: nn
      integer :: i, j, k, l, kn
      real(r8) :: y, w, fac, zt, zm, sgt, tt

      if (spgw <= 0._r8) return
      !$omp parallel do private(l, i, k, kn, y, w, fac, zt, zm, sgt, tt)
      do j = 1, jj
         y = ypos(j0 + j, 0._r8)
         w = max(0._r8, 1._r8 - y/spgw) + max(0._r8, 1._r8 - (ly - y)/spgw)
         if (w <= 0._r8) cycle
         fac = 1._r8 - 1._r8/(1._r8 + baclin*w/(spgday*86400._r8))
         do l = 1, isp(j)
            do i = max(1, ifp(j,l)), min(ii, ilp(j,l))
               zt = 0._r8
               do k = 1, kk
                  kn = k + nn
                  zm = zt + .5_r8*dp(i,j,kn)/onem
                  zt = zt + dp(i,j,kn)/onem
                  if (dp(i,j,kn) < onem*1.e-3_r8) cycle
                  sgt = ic_sig_s + ic_dsig_z*(1._r8 - exp(-zm/ic_dscale)) &
                       + .5_r8*ic_dsig_y*tanh((y - ic_yfront*ly)/ic_lfront) &
                        *exp(-zm/ic_dscale)
                  tt = tofsig(sgt, saln(i,j,kn))
                  temp(i,j,kn) = temp(i,j,kn) + fac*(tt - temp(i,j,kn))
                  sigma(i,j,kn) = sig(temp(i,j,kn), saln(i,j,kn))
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do

   end subroutine sponge_channel

end module mod_channel

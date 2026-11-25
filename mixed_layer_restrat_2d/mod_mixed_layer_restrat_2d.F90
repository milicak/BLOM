! ------------------------------------------------------------------------------
! Copyright (C) 2026 Mehmet Ilicak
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

module mod_mixed_layer_restrat_2d
  ! ------------------------------------------------------------------------------
  ! This module contains variables and routines related to an idealised mixed
  ! layer restratification experiment, based on the fuk95 experiment. The domain
  ! is a flat-bottomed channel on an f-plane, periodic in the i (x) direction
  ! and walled at the j (y) ends. The initial state is at rest, with uniform
  ! salinity and a front in the surface mixed layer along the channel, above
  ! a linear temperature gradient. The surface forcing is steady: a uniform
  ! heat loss and a wind stress that goes to zero at the walls, and taux > 0
  ! is down-front.
  ! ------------------------------------------------------------------------------

  use mod_types,     only: r8
  use mod_constants, only: grav, rearth, rho0, radian, pi
  use mod_xc
  use mod_vcoord,    only: vcoord_tag, vcoord_isopyc_bulkml, sigmar
  use mod_grid,      only: qclon, qclat, pclon, pclat, uclon, uclat, vclon, vclat, &
                           scqx, scqy, scpx, scpy, scux, scuy, scvx, scvy, &
                           scq2, scp2, scu2, scv2, &
                           qlon, qlat, plon, plat, ulon, ulat, vlon, vlat, &
                           depths, corioq, coriop, betafp, angle, cosang, sinang, &
                           nwp
  use mod_eos,       only: sig
  use mod_forcing,   only: surflx, surrlx, sswflx, salflx, brnflx, salrlx, &
                           taux, tauy, ustar
  use mod_config,    only: inst_suffix
  use mod_seaice,    only: ficem
  use mod_state,     only: u, v, temp, saln, sigma, phi

  implicit none

  private

  real(r8), parameter :: &
       gs     = 4.e3_r8, &   ! Horizontal grid spacing [m].
       h0     = 2.e2_r8, &   ! Depth of water column [m].
       hml0   = 4.e1_r8, &   ! Initial mixed layer depth, warm side [m].
       temp0  = 20._r8, &    ! Initial mixed layer temperature, warm side [deg C].
       temp1  = 15._r8, &    ! Initial temperature at the bottom [deg C].
       saln0  = 35._r8, &    ! Constant salinity value [g kg-1].
       f      = 1.e-4_r8, &  ! Coriolis parameter [1 s-1].
       lat0   = 45._r8       ! Center latitude of grid domain [deg].

  ! Front parameters, modifiable by the optional namelist group
  ! MIXED_LAYER_RESTRAT_2D_FRONT.
  real(r8) :: &
       dtfront = .5_r8, &    ! Difference in surface temperature across the
                             ! front, warm minus cold side [deg C].
       lfront  = 2.e4_r8     ! Half-width of the front [m].

  public :: geoenv_mixed_layer_restrat_2d, inifrc_mixed_layer_restrat_2d, &
            inicon_mixed_layer_restrat_2d

contains

  ! ---------------------------------------------------------------------------
  ! Private procedures.
  ! ---------------------------------------------------------------------------

  pure real(r8) function temp_lin(z)
    ! ---------------------------------------------------------------------------
    ! Background temperature gradient as a function of depth z [m]: temp0 at
    ! hml0 and temp1 at the bottom h0, continued linearly above hml0.
    ! ---------------------------------------------------------------------------

    real(r8), intent(in) :: z

    temp_lin = temp0 - (temp0 - temp1)*(z - hml0)/(h0 - hml0)

  end function temp_lin

  pure real(r8) function temp_ml(y)
    ! ---------------------------------------------------------------------------
    ! Initial mixed layer temperature as a function of the position y [m]
    ! across the channel: temp0 on the low-y side and temp0 - dtfront on the
    ! high-y side, with a tanh transition of half-width lfront at mid-channel.
    ! ---------------------------------------------------------------------------

    real(r8), intent(in) :: y

    temp_ml = temp0 - .5_r8*dtfront &
              *(1._r8 + tanh((y - .5_r8*jtdm*gs)/lfront))

  end function temp_ml

  pure real(r8) function temp_ini(y, z)
    ! ---------------------------------------------------------------------------
    ! Initial temperature at the position y [m] and depth z [m]: the mixed
    ! layer temperature down to where it meets the background gradient, and
    ! the background gradient below. The mixed layer is hml0 deep on the warm
    ! side and deeper on the cold side, and the water column is stable.
    ! ---------------------------------------------------------------------------

    real(r8), intent(in) :: y, z

    temp_ini = min(temp_ml(y), temp_lin(z))

  end function temp_ini

  pure real(r8) function lon_of(x)
    ! ---------------------------------------------------------------------------
    ! Longitude [deg] of the position x [m] along the channel.
    ! ---------------------------------------------------------------------------

    real(r8), intent(in) :: x

    lon_of = x*radian/(rearth*cos(lat0/radian))

  end function lon_of

  pure real(r8) function lat_of(y)
    ! ---------------------------------------------------------------------------
    ! Latitude [deg] of the position y [m] across the channel, with the domain
    ! centered at lat0.
    ! ---------------------------------------------------------------------------

    real(r8), intent(in) :: y

    lat_of = lat0 + (y - .5_r8*jtdm*gs)*radian/rearth

  end function lat_of

  pure real(r8) function wall_taper(y, width)
    ! ---------------------------------------------------------------------------
    ! Factor that rises as sin**2 from 0 at the channel walls to 1 at the
    ! distance width [m] from them, at the position y [m] across the channel.
    ! The walls are the faces between global j indices 1, 2 and jtdm - 1, jtdm.
    ! A width of zero or less gives 1 everywhere.
    ! ---------------------------------------------------------------------------

    real(r8), intent(in) :: y, width

    real(r8) :: dist

    dist = max(0._r8, min(y - gs, (jtdm - 1)*gs - y))
    if (dist >= width) then
      wall_taper = 1._r8
    else
      wall_taper = sin(.5_r8*pi*dist/width)**2
    endif

  end function wall_taper

  ! ---------------------------------------------------------------------------
  ! Public procedures.
  ! ---------------------------------------------------------------------------

  subroutine geoenv_mixed_layer_restrat_2d
    ! ---------------------------------------------------------------------------
    ! Define bathymetry, grid specification and Coriolis parameter. The first
    ! and last rows in j are land, and the domain is periodic in i.
    ! ---------------------------------------------------------------------------

    real(r8), dimension(itdm,jtdm) :: tmpg
    real(r8) :: xp, xu, yp, yv
    integer i, j

    ! Set water depth.
    if (mnproc == 1) then
      do j = 1, jtdm
        do i = 1, itdm
          if (j == 1 .or. j == jtdm) then
            tmpg(i, j) = 0._r8
          else
            tmpg(i, j) = h0
          endif
        enddo
      enddo
    endif
    call xcaput(tmpg, depths, 1)

    ! Number of wet points.
    nwp = itdm*(jtdm - 2)

    ! Set grid coordinates, Coriolis parameter and local grid angle. Positions
    ! are cell centers (p), west faces (u), south faces (v) and south-west
    ! corners (q). Cell corners are ordered south-west, south-east, north-east
    ! and north-west.

    !$omp parallel do private(i, xp, xu, yp, yv)
    do j = 1, jj
      do i = 1, ii

        xp = (i + i0 - .5_r8)*gs
        xu = (i + i0 - 1._r8)*gs
        yp = (j + j0 - .5_r8)*gs
        yv = (j + j0 - 1._r8)*gs

        qlon(i, j) = lon_of(xu)
        qlat(i, j) = lat_of(yv)
        plon(i, j) = lon_of(xp)
        plat(i, j) = lat_of(yp)
        ulon(i, j) = lon_of(xu)
        ulat(i, j) = lat_of(yp)
        vlon(i, j) = lon_of(xp)
        vlat(i, j) = lat_of(yv)

        qclon(i, j, 1) = lon_of(xu - .5_r8*gs)
        qclon(i, j, 2) = lon_of(xu + .5_r8*gs)
        qclon(i, j, 3) = lon_of(xu + .5_r8*gs)
        qclon(i, j, 4) = lon_of(xu - .5_r8*gs)
        qclat(i, j, 1) = lat_of(yv - .5_r8*gs)
        qclat(i, j, 2) = lat_of(yv - .5_r8*gs)
        qclat(i, j, 3) = lat_of(yv + .5_r8*gs)
        qclat(i, j, 4) = lat_of(yv + .5_r8*gs)

        pclon(i, j, 1) = lon_of(xu)
        pclon(i, j, 2) = lon_of(xu + gs)
        pclon(i, j, 3) = lon_of(xu + gs)
        pclon(i, j, 4) = lon_of(xu)
        pclat(i, j, 1) = lat_of(yv)
        pclat(i, j, 2) = lat_of(yv)
        pclat(i, j, 3) = lat_of(yv + gs)
        pclat(i, j, 4) = lat_of(yv + gs)

        uclon(i, j, 1) = lon_of(xu - .5_r8*gs)
        uclon(i, j, 2) = lon_of(xu + .5_r8*gs)
        uclon(i, j, 3) = lon_of(xu + .5_r8*gs)
        uclon(i, j, 4) = lon_of(xu - .5_r8*gs)
        uclat(i, j, 1) = lat_of(yv)
        uclat(i, j, 2) = lat_of(yv)
        uclat(i, j, 3) = lat_of(yv + gs)
        uclat(i, j, 4) = lat_of(yv + gs)

        vclon(i, j, 1) = lon_of(xu)
        vclon(i, j, 2) = lon_of(xu + gs)
        vclon(i, j, 3) = lon_of(xu + gs)
        vclon(i, j, 4) = lon_of(xu)
        vclat(i, j, 1) = lat_of(yv - .5_r8*gs)
        vclat(i, j, 2) = lat_of(yv - .5_r8*gs)
        vclat(i, j, 3) = lat_of(yv + .5_r8*gs)
        vclat(i, j, 4) = lat_of(yv + .5_r8*gs)

        scqx(i, j) = gs
        scqy(i, j) = gs
        scpx(i, j) = gs
        scpy(i, j) = gs
        scux(i, j) = gs
        scuy(i, j) = gs
        scvx(i, j) = gs
        scvy(i, j) = gs
        scq2(i, j) = gs*gs
        scp2(i, j) = gs*gs
        scu2(i, j) = gs*gs
        scv2(i, j) = gs*gs

        corioq(i, j) = f
        coriop(i, j) = f
        betafp(i, j) = 0._r8

        angle(i, j) = 0._r8
        cosang(i, j) = 1._r8
        sinang(i, j) = 0._r8

      enddo
    enddo
    !$omp end parallel do

  end subroutine geoenv_mixed_layer_restrat_2d

  subroutine inifrc_mixed_layer_restrat_2d
    ! ---------------------------------------------------------------------------
    ! Set the steady surface forcing. The defaults can be changed with the
    ! optional namelist group MIXED_LAYER_RESTRAT_2D_FORCING. The channel is
    ! periodic in i, so taux is along the channel. The heat loss is uniform,
    ! and the stress goes smoothly to zero at the walls over the distance
    ! wtaper.
    ! ---------------------------------------------------------------------------

    real(r8) :: surflx0, taux0, tauy0, wtaper, tfac
    character(len = 80) :: nml_fname
    integer :: i, j, l, nfu, ios
    logical :: fexist

    namelist /mixed_layer_restrat_2d_forcing/ surflx0, taux0, tauy0, wtaper

    surflx0 = 0._r8  ! Surface heat loss, positive when cooling [W m-2].
    taux0   = .1_r8  ! Surface stress in the i direction [N m-2].
    tauy0   = 0._r8  ! Surface stress in the j direction [N m-2].
    wtaper  = 4.e4_r8 ! Width of the taper of the stress at the walls, 0 for
                      ! none [m].

    if (mnproc == 1) then
      nml_fname = 'ocn_in'//trim(inst_suffix)
      inquire(file = nml_fname, exist = fexist)
      if (.not. fexist) then
        nml_fname = 'limits'//trim(inst_suffix)
        inquire(file = nml_fname, exist = fexist)
      endif
      ios = -1
      if (fexist) then
        open (newunit = nfu, file = nml_fname, status = 'old', action = 'read')
        read (unit = nfu, nml = mixed_layer_restrat_2d_forcing, iostat = ios)
        close (unit = nfu)
      endif
    endif
    call xcbcst(ios)
    if (ios > 0) then
      if (mnproc == 1) &
        write (lp,*) 'inifrc_mixed_layer_restrat_2d: error reading namelist ', &
                     'group MIXED_LAYER_RESTRAT_2D_FORCING!'
      call xcstop('(inifrc_mixed_layer_restrat_2d)')
      stop '(inifrc_mixed_layer_restrat_2d)'
    endif
    call xcbcst(surflx0)
    call xcbcst(taux0)
    call xcbcst(tauy0)
    call xcbcst(wtaper)
    if (mnproc == 1) &
      write (lp,*) 'inifrc_mixed_layer_restrat_2d: surflx, taux, tauy, ', &
                   'wtaper = ', surflx0, taux0, tauy0, wtaper

    ! Cell centers and u-points are at y = (j + j0 - 1/2)*gs, v-points at
    ! y = (j + j0 - 1)*gs.
    !$omp parallel do private(l, i, tfac)
    do j = 1, jj
      tfac = wall_taper((j + j0 - .5_r8)*gs, wtaper)
      do l = 1, isp(j)
        do i = max(1, ifp(j, l)), min(ii, ilp(j, l))
          surflx(i, j) = surflx0
          ustar(i, j) = sqrt(tfac*sqrt(taux0*taux0 + tauy0*tauy0)/rho0)
          sswflx(i, j) = 0._r8
          salflx(i, j) = 0._r8
          brnflx(i, j) = 0._r8
          surrlx(i, j) = 0._r8
          salrlx(i, j) = 0._r8
          ficem(i, j) = 0._r8
        enddo
      enddo
      do l = 1, isu(j)
        do i = max(1, ifu(j, l)), min(ii, ilu(j, l))
          taux(i, j) = taux0*tfac
        enddo
      enddo
      do l = 1, isv(j)
        do i = max(1, ifv(j, l)), min(ii, ilv(j, l))
          tauy(i, j) = tauy0*wall_taper((j + j0 - 1._r8)*gs, wtaper)
        enddo
      enddo
    enddo
    !$omp end parallel do

  end subroutine inifrc_mixed_layer_restrat_2d

  subroutine inicon_mixed_layer_restrat_2d
    ! ---------------------------------------------------------------------------
    ! Set the initial state: at rest, with kk layers of equal thickness and
    ! uniform salinity. A front in the mixed layer runs along the channel (x)
    ! at mid-channel, with warm water on the low-y side. Below the mixed layer
    ! the temperature decreases linearly to temp1 at the bottom. Layer
    ! temperatures are the profile at layer centers.
    ! ---------------------------------------------------------------------------

    real(r8), dimension(kdm + 1) :: z
    real(r8), dimension(kdm) :: sigref
    real(r8) :: dz, dtdk, yp
    character(len = 80) :: nml_fname
    integer :: i, j, k, l, nfu, ios
    logical :: fexist

    namelist /mixed_layer_restrat_2d_front/ dtfront, lfront

    ! Read the optional front parameters.
    if (mnproc == 1) then
      nml_fname = 'ocn_in'//trim(inst_suffix)
      inquire(file = nml_fname, exist = fexist)
      if (.not. fexist) then
        nml_fname = 'limits'//trim(inst_suffix)
        inquire(file = nml_fname, exist = fexist)
      endif
      ios = -1
      if (fexist) then
        open (newunit = nfu, file = nml_fname, status = 'old', action = 'read')
        read (unit = nfu, nml = mixed_layer_restrat_2d_front, iostat = ios)
        close (unit = nfu)
      endif
    endif
    call xcbcst(ios)
    if (ios > 0) then
      if (mnproc == 1) &
        write (lp,*) 'inicon_mixed_layer_restrat_2d: error reading namelist ', &
                     'group MIXED_LAYER_RESTRAT_2D_FRONT!'
      call xcstop('(inicon_mixed_layer_restrat_2d)')
      stop '(inicon_mixed_layer_restrat_2d)'
    endif
    call xcbcst(dtfront)
    call xcbcst(lfront)
    if (lfront <= 0._r8 .or. dtfront < 0._r8 .or. &
        dtfront > temp0 - temp1) then
      if (mnproc == 1) &
        write (lp,*) 'inicon_mixed_layer_restrat_2d: need LFRONT > 0 and ', &
                     '0 <= DTFRONT <= ', temp0 - temp1
      call xcstop('(inicon_mixed_layer_restrat_2d)')
      stop '(inicon_mixed_layer_restrat_2d)'
    endif
    if (mnproc == 1) &
      write (lp,*) 'inicon_mixed_layer_restrat_2d: dtfront, lfront = ', &
                   dtfront, lfront

    if (vcoord_tag == vcoord_isopyc_bulkml) then
      if (mnproc == 1) &
        write (lp,*) 'inicon_mixed_layer_restrat_2d: only the cntiso_hybrid ', &
                     'vertical coordinate is supported!'
      call xcstop('(inicon_mixed_layer_restrat_2d)')
      stop '(inicon_mixed_layer_restrat_2d)'
    endif

    ! Layer interface depths and layer temperatures.
    dz = h0/real(kk, r8)
    do k = 1, kk + 1
      z(k) = real(k - 1, r8)*dz
    enddo

    ! Reference potential densities follow the linear part of the profile,
    ! continued upward through the mixed layer so that they increase strictly
    ! with depth.
    dtdk = (temp0 - temp1)*dz/(h0 - hml0)
    do k = 1, kk
      sigref(k) = sig(temp0 - dtdk*(real(k, r8) - .5_r8 - hml0/dz), saln0)
    enddo

    !$omp parallel do private(k, l, i, yp)
    do j = 1, jj
      yp = (j + j0 - .5_r8)*gs
      do k = 1, kk
        do l = 1, isp(j)
          do i = max(1, ifp(j, l)), min(ii, ilp(j, l))
            sigmar(i, j, k) = sigref(k)
            saln(i, j, k) = saln0
            temp(i, j, k) = temp_ini(yp, .5_r8*(z(k) + z(k + 1)))
            sigma(i, j, k) = sig(temp(i, j, k), saln(i, j, k))
          enddo
        enddo
        do l = 1, isu(j)
          do i = max(1, ifu(j, l)), min(ii, ilu(j, l))
            u(i, j, k) = 0._r8
          enddo
        enddo
        do l = 1, isv(j)
          do i = max(1, ifv(j, l)), min(ii, ilv(j, l))
            v(i, j, k) = 0._r8
          enddo
        enddo
      enddo
      do k = 1, kk + 1
        do l = 1, isp(j)
          do i = max(1, ifp(j, l)), min(ii, ilp(j, l))
            phi(i, j, k) = - grav*z(k)
          enddo
        enddo
      enddo
    enddo
    !$omp end parallel do

    if (mnproc == 1) then
      write (lp,*) 'inicon_mixed_layer_restrat_2d: layer temperatures, ', &
                   'warm and cold sides:'
      write (lp,'(5f10.5)') (temp_ini(0._r8, .5_r8*(z(k) + z(k + 1))), k = 1, kk)
      write (lp,'(5f10.5)') (temp_ini(jtdm*gs, .5_r8*(z(k) + z(k + 1))), &
                             k = 1, kk)
    endif

  end subroutine inicon_mixed_layer_restrat_2d

end module mod_mixed_layer_restrat_2d

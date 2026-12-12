! ------------------------------------------------------------------------------
! 3-D momentum-conserving, energy-constrained topographic PV-flux
! parameterization (Option A: diagnostic Eady eddy velocity + Hallberg scale-
! awareness + WKB-Eady vertical structure + exact face-level energy cap +
! front-aligned cos(theta) target orientation).
!
! In every active ocean layer k (thickness h_k, total velocity u_k = u + ub
! at the old time level n), both terms are written in exact flux-divergence
! form:
!
!   G_k = (1/h_k) div( h_k nu grad( c1*u_k - c2*u*_k ) )
!       = c1 * (1/h_k) div(h_k nu grad u_k)     [term 1: viscous/PV flux]
!       - c2 * (1/h_k) div(h_k nu grad u*_k)    [term 2: topographic target flux]
!
! with zero normal flux across coastal boundaries and across vanishing layer
! outcrops (harmonic-mean face thicknesses, zeroed for h_k <= hlmin). This
! guarantees exact area-weighted momentum conservation in every layer k and
! in the depth integral: sum_{i,j} area * h_k * G_k = 0 to machine precision.
!
! Topographic 3-D target velocity (aligned along high-resolution f/H):
!
!   u*_k = -s_align * f * c_L * l_mix^2 * phi_k * (k_hat x <grad ln H_hr>)
!     => u*_{x,k} = +s_align * f * c_L * l_mix^2 * phi_k * <d ln H_hr / dy>
!        u*_{y,k} = -s_align * f * c_L * l_mix^2 * phi_k * <d ln H_hr / dx>
!
! where:
!   - <grad ln H_hr> is the cell-averaged high-resolution logarithmic depth
!     gradient (Variant A, set by geoenv_channel or resolved fallback).
!   - s_align is the front-alignment factor (pvt_align = 1 default, Approach 1a:
!     cos(theta) = (<grad ln H_hr> . <N*S>_col) / (|<grad ln H_hr>|*|<N*S>_col|),
!     in [-1, +1]; pvt_align = 0 keeps pure prograde s_align = 1).
!   - phi_k(z) is the parameter-free WKB-Eady vertical profile obtained by
!     integrating N(z) = sqrt(max(0, bfsql)) upward from the seafloor:
!       phi_k = int_{-H}^{z_k} N dz' / ((1/H) int_{-H}^0 (int_{-H}^{z''} N dz') dz'')
!     (smooth and maximal in the mixed layer, vanishing at the seafloor,
!     falling back to 1 in an unstratified column).
!   - l_mix combines the first baroclinic Rossby radius L_d = c1/|f| with the
!     sub-grid topographic Rhines scale L_{Rh,T}^{sgs} = sqrt(2 u_e / beta_T^{sgs}):
!       l_mix^{-2} = L_d^{-2} + beta_T^{sgs} / (2 u_e),
!       beta_T^{sgs} = max(betatp, |f| * |<grad ln H_hr>|),
!     guaranteeing the strict global upper bound |u*_bar| <= 2 c_L u_e even
!     over vertical cliffs, clean decay in flat basins, and exact shutoff when
!     u_e = 0 (flat isopycnals).
!   - u_e is diagnosed directly from BLOM's neutral-slope arrays (nnslpx,
!     nnslpy) with NaN-safe one-sided averaging (independent of EGC):
!       u_e = pvt_ceke * sig_bar * L_d,
!     and the lateral eddy viscosity includes Hallberg's (2013) scale weight:
!       w_scale = 1 / (1 + 0.25 * (L_d / dx)^4),
!       nu = w_scale * min(pvt_numax, nu_cfl, pvt_cnu * u_e * l_mix).
!     NOTE (Equator): At f = 0, u*_k = 0 smoothly while w_scale damps nu by
!     ~10x on 1-deg grids; an optional f^2/(f^2+fmin^2) taper on nu can be
!     tested in global 1-deg runs if equatorial Term-1 damping is undesirable.
!   - An exact, momentum-conserving face-level baroclinic energy cap (pvt_epsbs)
!     scales Term-2 face fluxes by gamma_f in [0, 1] so net face KE work
!     satisfies P1_f + gamma_f*P2_f <= A_f * pvt_epsbs * w_scale * u_e * L_d
!                                      * sum(h_k*sig_k^2).
! ------------------------------------------------------------------------------

module mod_pvtopo

  use mod_types,     only: r8
  use mod_constants, only: spval, onem, pi
  use mod_config,    only: inst_suffix
  use mod_time,      only: nstep, nstep_in_day, baclin
  use mod_xc
  use mod_grid,      only: scuy, scvx, scux, scvy, scq2, scu2, scv2, &
                           scpx, scpy, scqx, scqy, &
                           corioq, coriop, betatp, depths
  use mod_state,     only: u, v, ub, vb, dp, dpu, dpv
  use mod_diffusion, only: difint, difiso
  use mod_cmnfld,    only: bfsql, nnslpx, nnslpy
  use netcdf

  implicit none
  private

  ! Namelist options (/pvtopo/)
  logical  :: pvt_on    = .false.   ! Master switch for the new parameterization.
  logical  :: pvt_gmoff = .false.   ! If true, set difint = difiso = 0 (GM/Redi off).
  logical  :: pvt_gmsupp = .true.   ! If true (with pvt_on), apply 3-D topographic wave
                                    ! suppression 1/(1 + r_k^2) to difint and difiso.
  character(len = 16)  :: pvt_topo = 'heff' ! 'heff' (file or channel sub-grid)
                                            ! or 'resolved'.
  character(len = 256) :: pvt_file = ''     ! Optional offline NetCDF file with
                                            ! glnh_u, glnh_v [, betat_sgs] on (x,y).
  real(r8) :: pvt_cl    = 3.0_r8    ! Target velocity scaling c_L (strict cap
                                    ! |u*_bar| <= 2*c_L*u_e).
  real(r8) :: pvt_cnu   = 0.25_r8   ! Eddy viscosity efficiency c_nu.
  real(r8) :: pvt_numax = 1000._r8  ! Upper cap on eddy viscosity nu [m2 s-1].
  real(r8) :: pvt_ceke  = 1.0_r8    ! Diagnostic eddy velocity scaling c_e in
                                    ! u_e = c_e * sig_bar * L_d.
  real(r8) :: pvt_epsbs = 1.0_r8    ! Face-level baroclinic backscatter fraction
                                    ! eps_bs in S_bc = eps_bs*w_scale*u_e*L_d*sum(h*sig^2).
                                    ! Set <= 0 to disable energy cap.
  real(r8) :: pvt_c1    = 1.0_r8    ! Switch/weight for term 1 (viscous flux).
  real(r8) :: pvt_c2    = 1.0_r8    ! Switch/weight for term 2 (target flux).
  integer  :: pvt_align = 1         ! Target sign mode: 0 = prograde,
                                    ! 1 = Approach 1a (cos(theta) front-aligned, default).
  real(r8) :: pvt_wfrq  = 5.0_r8    ! Output averaging interval [days]; 0 = off.

  ! Static sub-grid <d lnH/dy> at u-points and <d lnH/dx> at v-points [m-1],
  ! p-point components for front alignment, consistent beta_T^{sgs}, and coherent
  ! beta_T^{coh} = |f| * |<grad ln H_hr>| [m-1 s-1].
  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy) :: &
       pvt_glnh_u = 0._r8, pvt_glnh_v = 0._r8, pvt_betat = 0._r8, &
       pvt_betat_coh = 0._r8, pvt_gx_p = 0._r8, pvt_gy_p = 0._r8
  logical :: pvt_heff_set = .false.

  ! Layer tendencies [m s-2] at u- and v-points (consumed by mod_momtum)
  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy,kdm) :: &
       pvt_fu = 0._r8, pvt_fv = 0._r8

  ! Step-level fields computed in pvtopo_difint (p-points)
  ! pvt_sbc = eps_bs * w_scale * u_e * L_d * sum_k(h_k * sig_k^2) [m3 s-3]
  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy) :: &
       pvt_eke = 0._r8, pvt_lmix2 = 0._r8, pvt_nu = 0._r8, &
       pvt_sbc = 0._r8, pvt_salign = 1._r8, pvt_rwave = 0._r8
  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy,kdm) :: &
       pvt_phi = 1._r8

  ! Diagnostic accumulators for pvtopo.nc
  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy) :: &
       acc_fu = 0._r8, acc_fv = 0._r8, acc_fut1 = 0._r8, acc_fut2 = 0._r8, &
       acc_ust = 0._r8, acc_vst = 0._r8, acc_eke = 0._r8, &
       acc_lmix = 0._r8, acc_nu = 0._r8, acc_pwork = 0._r8
  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy,kdm) :: &
       acc_fu3 = 0._r8, acc_fut23 = 0._r8, acc_ust3 = 0._r8, acc_phi3 = 0._r8
  integer :: nacc = 0, nrec = 0

  ! Constants & floors
  real(r8), parameter :: hmin     = 50._r8                 ! Depth floor for ln H [m]
  real(r8), parameter :: hlmin    = 1._r8                  ! Min active layer thickness [m]
  real(r8), parameter :: fmin     = 1.5e-5_r8              ! Equatorial |f| floor [s-1]
  real(r8), parameter :: ldmin    = 5.e3_r8                ! Min Rossby radius L_d [m]
  real(r8), parameter :: ldmax    = 2.e5_r8                ! Max Rossby radius L_d [m]
  real(r8), parameter :: rho0     = 1025._r8               ! Reference density [kg m-3]
  real(r8), parameter :: egr_max  = 1._r8/(2._r8*86400._r8) ! Eady cap 1/(2 d) [s-1]

  public :: pvt_on, pvt_glnh_u, pvt_glnh_v, pvt_heff_set, pvt_fu, pvt_fv, &
            init_pvtopo, pvtopo_difint, pvtopo_tend

contains

  subroutine init_pvtopo
    ! Read namelist group /pvtopo/, set up <grad ln H> (from pvt_file, from
    ! channel geometry setup, or resolved fallback), and precompute consistent
    ! beta_T^{sgs} = max(betat_sgs_file, betatp, |f| * |<grad ln H>|) at p-points.

    character(len = 80) :: nml_fname
    integer :: nfu, ios, i, j, ncid, dimid, varid, st, nx_f, ny_f, has_bt
    logical :: fexist, vu1, vu2, vv1, vv2
    real(r8) :: lnh(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy), gp, gm, dy, dx
    real(r8) :: bt_file(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy)
    real(r8) :: tmpg(itdm,jtdm)
    real(r8) :: gx_p, gy_p, glnh_mag, bt_p

    namelist /pvtopo/ pvt_on, pvt_gmoff, pvt_gmsupp, pvt_topo, pvt_file, &
                      pvt_cl, pvt_cnu, pvt_numax, pvt_ceke, pvt_epsbs, &
                      pvt_c1, pvt_c2, pvt_align, pvt_wfrq

    ios = -1
    if (mnproc == 1) then
      nml_fname = 'ocn_in'//trim(inst_suffix)
      inquire(file = nml_fname, exist = fexist)
      if (.not. fexist) nml_fname = 'limits'//trim(inst_suffix)
      inquire(file = nml_fname, exist = fexist)
      if (fexist) then
        open (newunit = nfu, file = nml_fname, status = 'old', action = 'read')
        read (unit = nfu, nml = pvtopo, iostat = ios)
        close (unit = nfu)
      end if
    end if
    call xcbcst(ios)
    if (ios > 0) then
      if (mnproc == 1) write (lp,*) &
           'init_pvtopo: error reading namelist group pvtopo (iostat =', ios, ')'
      call xcstop('(init_pvtopo)')
      stop '(init_pvtopo)'
    end if
    call xcbcst(pvt_on)
    call xcbcst(pvt_gmoff)
    call xcbcst(pvt_gmsupp)
    call xcbcst(pvt_topo)
    call xcbcst(pvt_file)
    call xcbcst(pvt_cl)
    call xcbcst(pvt_cnu)
    call xcbcst(pvt_numax)
    call xcbcst(pvt_ceke)
    call xcbcst(pvt_epsbs)
    call xcbcst(pvt_c1)
    call xcbcst(pvt_c2)
    call xcbcst(pvt_align)
    call xcbcst(pvt_wfrq)

    if (mnproc == 1) then
      if (ios /= 0) write (lp,*) &
           'init_pvtopo: no pvtopo namelist group found; parameterization is off.'
      write (lp,*) 'init_pvtopo: 3-D flux-form PV parameterization (Option A: diagnostic + energy cap)'
      write (lp,*) 'init_pvtopo: pvt_on     = ', pvt_on
      write (lp,*) 'init_pvtopo: pvt_gmoff  = ', pvt_gmoff
      write (lp,*) 'init_pvtopo: pvt_gmsupp = ', pvt_gmsupp
      write (lp,*) 'init_pvtopo: pvt_topo   = ', trim(pvt_topo)
      write (lp,*) 'init_pvtopo: pvt_file  = ', trim(pvt_file)
      write (lp,*) 'init_pvtopo: pvt_cl    = ', pvt_cl
      write (lp,*) 'init_pvtopo: pvt_cnu   = ', pvt_cnu
      write (lp,*) 'init_pvtopo: pvt_numax = ', pvt_numax
      write (lp,*) 'init_pvtopo: pvt_ceke  = ', pvt_ceke
      write (lp,*) 'init_pvtopo: pvt_epsbs = ', pvt_epsbs
      write (lp,*) 'init_pvtopo: pvt_c1    = ', pvt_c1
      write (lp,*) 'init_pvtopo: pvt_c2    = ', pvt_c2
      write (lp,*) 'init_pvtopo: pvt_align = ', pvt_align
      write (lp,*) 'init_pvtopo: pvt_wfrq  = ', pvt_wfrq
    end if
    if (.not. pvt_on) return

    bt_file(:,:) = 0._r8

    if (trim(pvt_topo) == 'heff' .and. len_trim(pvt_file) > 0 &
        .and. trim(pvt_file) /= 'unset') then
      ! Read precomputed sub-grid topography from NetCDF file (mnproc == 1 + xcaput)
      has_bt = 0
      tmpg(:,:) = 0._r8
      if (mnproc == 1) then
        write (lp,'(2a)') ' init_pvtopo: reading sub-grid topography from ', trim(pvt_file)
        st = nf90_open(trim(pvt_file), nf90_nowrite, ncid)
        if (st /= nf90_noerr) then
          write (lp,'(4a)') ' init_pvtopo: nf90_open ', trim(pvt_file), ': ', nf90_strerror(st)
          call xchalt('(init_pvtopo)')
          stop '(init_pvtopo)'
        end if
        st = nf90_inq_dimid(ncid, 'x', dimid)
        st = nf90_inquire_dimension(ncid, dimid, len = nx_f)
        st = nf90_inq_dimid(ncid, 'y', dimid)
        st = nf90_inquire_dimension(ncid, dimid, len = ny_f)
        if (nx_f /= itdm .or. ny_f /= jtdm) then
          write (lp,'(a,2i6,a,2i6)') ' init_pvtopo: pvt_file dims ', nx_f, ny_f, &
               ' do not match model ', itdm, jtdm
          call xchalt('(init_pvtopo)')
          stop '(init_pvtopo)'
        end if
        st = nf90_inq_varid(ncid, 'glnh_u', varid)
        if (st /= nf90_noerr) then
          write (lp,'(2a)') ' init_pvtopo: missing glnh_u: ', nf90_strerror(st)
          call xchalt('(init_pvtopo)')
          stop '(init_pvtopo)'
        end if
        st = nf90_get_var(ncid, varid, tmpg)
      end if
      call xcaput(tmpg, pvt_glnh_u, 1)

      if (mnproc == 1) then
        st = nf90_inq_varid(ncid, 'glnh_v', varid)
        if (st /= nf90_noerr) then
          write (lp,'(2a)') ' init_pvtopo: missing glnh_v: ', nf90_strerror(st)
          call xchalt('(init_pvtopo)')
          stop '(init_pvtopo)'
        end if
        st = nf90_get_var(ncid, varid, tmpg)
      end if
      call xcaput(tmpg, pvt_glnh_v, 1)

      if (mnproc == 1) then
        st = nf90_inq_varid(ncid, 'betat_sgs', varid)
        if (st == nf90_noerr) then
          st = nf90_get_var(ncid, varid, tmpg)
          if (st == nf90_noerr) has_bt = 1
        end if
        st = nf90_close(ncid)
      end if
      call xcbcst(has_bt)
      if (has_bt == 1) then
        call xcaput(tmpg, bt_file, 1)
        if (mnproc == 1) write (lp,*) ' init_pvtopo: loaded optional betat_sgs from pvt_file.'
      end if
      pvt_heff_set = .true.
    else if (trim(pvt_topo) == 'heff' .and. pvt_heff_set) then
      if (mnproc == 1) write (lp,*) &
           'init_pvtopo: using sub-grid Variant-A <grad ln H> from geometry setup.'
    else
      if (trim(pvt_topo) == 'heff' .and. mnproc == 1) write (lp,*) &
           'init_pvtopo: no sub-grid topography available; using resolved depths.'
      lnh(:,:) = 0._r8
      do j = 1, jj
        do i = 1, ii
          if (ip(i,j) == 1) lnh(i,j) = log(max(depths(i,j), hmin))
        end do
      end do
      call xctilr(lnh, 1,1, 2,2, halo_ps)
      pvt_glnh_u(:,:) = 0._r8
      pvt_glnh_v(:,:) = 0._r8
      do j = 1, jj
        do i = 1, ii
          if (iu(i,j) == 1) then
            dy = scuy(i,j)
            gp = dlnh(lnh(i  ,j-1), lnh(i  ,j), lnh(i  ,j+1), &
                      ip(i  ,j-1), ip(i  ,j+1), dy)
            gm = dlnh(lnh(i-1,j-1), lnh(i-1,j), lnh(i-1,j+1), &
                      ip(i-1,j-1), ip(i-1,j+1), dy)
            pvt_glnh_u(i,j) = .5_r8*(gp + gm)
          end if
          if (iv(i,j) == 1) then
            dx = scvx(i,j)
            gp = dlnh(lnh(i-1,j  ), lnh(i,j  ), lnh(i+1,j  ), &
                      ip(i-1,j  ), ip(i+1,j  ), dx)
            gm = dlnh(lnh(i-1,j-1), lnh(i,j-1), lnh(i+1,j-1), &
                      ip(i-1,j-1), ip(i+1,j-1), dx)
            pvt_glnh_v(i,j) = .5_r8*(gp + gm)
          end if
        end do
      end do
    end if
    call xctilr(pvt_glnh_u, 1,1, 2,2, halo_uv)
    call xctilr(pvt_glnh_v, 1,1, 2,2, halo_vv)

    ! Precompute consistent topographic beta_T^{sgs} at p-points:
    !   beta_T^{sgs} = max(bt_file, betatp, |f| * |<grad ln H>|)
    ! Ensures |<grad ln H>| / (beta_T^{sgs}/|f|) <= 1 everywhere on Earth.
    pvt_betat(:,:)     = 0._r8
    pvt_betat_coh(:,:) = 0._r8
    pvt_gx_p(:,:)      = 0._r8
    pvt_gy_p(:,:)      = 0._r8
    do j = 1, jj
      do i = 1, ii
        if (ip(i,j) == 1) then
          vu1 = (iu(i  ,j) == 1)
          vu2 = (iu(i+1,j) == 1)
          if (vu1 .and. vu2) then
            gy_p = .5_r8*(pvt_glnh_u(i,j) + pvt_glnh_u(i+1,j))
          else if (vu1) then
            gy_p = pvt_glnh_u(i,j)
          else if (vu2) then
            gy_p = pvt_glnh_u(i+1,j)
          else
            gy_p = 0._r8
          end if
          vv1 = (iv(i,j  ) == 1)
          vv2 = (iv(i,j+1) == 1)
          if (vv1 .and. vv2) then
            gx_p = .5_r8*(pvt_glnh_v(i,j) + pvt_glnh_v(i,j+1))
          else if (vv1) then
            gx_p = pvt_glnh_v(i,j)
          else if (vv2) then
            gx_p = pvt_glnh_v(i,j+1)
          else
            gx_p = 0._r8
          end if
          pvt_gx_p(i,j) = gx_p
          pvt_gy_p(i,j) = gy_p
          glnh_mag = sqrt(gx_p*gx_p + gy_p*gy_p)
          bt_p = 0._r8
          if (betatp(i,j) /= spval .and. betatp(i,j) > 0._r8) bt_p = betatp(i,j)
          pvt_betat_coh(i,j) = abs(coriop(i,j))*glnh_mag
          pvt_betat(i,j) = max(bt_file(i,j), bt_p, pvt_betat_coh(i,j))
        end if
      end do
    end do
    call xctilr(pvt_betat,     1,1, 2,2, halo_ps)
    call xctilr(pvt_betat_coh, 1,1, 2,2, halo_ps)
    call xctilr(pvt_gx_p,      1,1, 2,2, halo_ps)
    call xctilr(pvt_gy_p,      1,1, 2,2, halo_ps)

  end subroutine init_pvtopo

  pure real(r8) function dlnh(am, a0, ap, ipm, ipp, ds)
    real(r8), intent(in) :: am, a0, ap, ds
    integer,  intent(in) :: ipm, ipp
    if (ipm == 1 .and. ipp == 1) then
      dlnh = (ap - am)/(2._r8*ds)
    else if (ipp == 1) then
      dlnh = (ap - a0)/ds
    else if (ipm == 1) then
      dlnh = (a0 - am)/ds
    else
      dlnh = 0._r8
    end if
  end function dlnh

  pure real(r8) function hmean(a, b)
    real(r8), intent(in) :: a, b
    if (a > 0._r8 .and. b > 0._r8) then
      hmean = 2._r8*a*b/(a + b)
    else
      hmean = 0._r8
    end if
  end function hmean

  subroutine pvtopo_difint(mm)
    ! Called immediately after difest (before eddtra).
    ! When pvt_on is true, computes at p-points:
    !   1) WKB-Eady vertical profile pvt_phi(i,j,k) and Rossby radius L_d.
    !   2) Diagnostic baroclinic Eady growth rate sig_bar from BLOM's neutral
    !      slope * N arrays (nnslpx, nnslpy): u_e = pvt_ceke * sig_bar * L_d.
    !   3) Bounded mixing length squared pvt_lmix2, eddy viscosity pvt_nu,
    !      baroclinic energy cap pvt_sbc, and coherent wave ratio pvt_rwave.
    !   4) When pvt_gmsupp is true, applies 3-D topographic Rossby-wave
    !      suppression to both GM (difint) and Redi (difiso):
    !        kappa_k <- kappa_k / (1 + r_k^2),
    !        r_k = |s_align| * phi_k * beta_T^{coh} * l_{mix,coh}^2 / u_e.
    ! Optionally switches GM/Redi off when pvt_gmoff is true.

    integer, intent(in) :: mm
    integer :: i, j, k, l
    real(r8) :: hlm, dpk, hk, w_tot, c1, ld, inv_lm2, lm2, lm2_coh, nu_cfl, dxy2, q_res, w_scale
    real(r8) :: cum_int, phi_mean, inc, sx, sy, sig_k, sig_sum, sig2_sum, sig_bar, ue
    real(r8) :: sx_sum, sy_sum, s_mag, g_mag, rk, fgm
    logical  :: vx1, vx2, vy1, vy2
    real(r8), dimension(kdm) :: hcol, ncol, phicol

    if (pvt_on) then
      pvt_eke(:,:)    = 0._r8
      pvt_lmix2(:,:)  = 0._r8
      pvt_nu(:,:)     = 0._r8
      pvt_sbc(:,:)    = 0._r8
      pvt_salign(:,:) = 1._r8
      pvt_rwave(:,:)  = 0._r8
      pvt_phi(:,:,:)  = 1._r8

      hlm = hlmin*onem

      !$omp parallel do private(l, i, k, dpk, hk, w_tot, c1, ld, inv_lm2, lm2, lm2_coh, &
      !$omp   nu_cfl, dxy2, q_res, w_scale, cum_int, phi_mean, inc, sx, sy, &
      !$omp   sig_k, sig_sum, sig2_sum, sig_bar, ue, sx_sum, sy_sum, s_mag, g_mag, &
      !$omp   vx1, vx2, vy1, vy2, hcol, ncol, phicol)
      do j = 1, jj
        do l = 1, isp(j)
          do i = max(1,ifp(j,l)), min(ii,ilp(j,l))
            w_tot    = 0._r8
            c1       = 0._r8
            sig_sum  = 0._r8
            sig2_sum = 0._r8
            sx_sum   = 0._r8
            sy_sum   = 0._r8

            do k = 1, kk
              dpk = dp(i,j,k+mm)
              if (dpk > hlm) then
                hk = dpk/onem
                hcol(k) = hk
                if (abs(bfsql(i,j,k)) < 0.5_r8*spval) then
                  ncol(k) = sqrt(max(0._r8, bfsql(i,j,k)))
                else
                  ncol(k) = 0._r8
                end if
                w_tot = w_tot + hk
                c1    = c1 + hk*ncol(k)

                ! One-sided safe Eady growth rate N*|S| from BLOM nnslpx, nnslpy
                vx1 = (iu(i  ,j) == 1) .and. (abs(nnslpx(i  ,j,k)) < 0.5_r8*spval)
                vx2 = (iu(i+1,j) == 1) .and. (abs(nnslpx(i+1,j,k)) < 0.5_r8*spval)
                if (vx1 .and. vx2) then
                  sx = .5_r8*(nnslpx(i,j,k) + nnslpx(i+1,j,k))
                else if (vx1) then
                  sx = nnslpx(i,j,k)
                else if (vx2) then
                  sx = nnslpx(i+1,j,k)
                else
                  sx = 0._r8
                end if

                vy1 = (iv(i,j  ) == 1) .and. (abs(nnslpy(i,j  ,k)) < 0.5_r8*spval)
                vy2 = (iv(i,j+1) == 1) .and. (abs(nnslpy(i,j+1,k)) < 0.5_r8*spval)
                if (vy1 .and. vy2) then
                  sy = .5_r8*(nnslpy(i,j,k) + nnslpy(i,j+1,k))
                else if (vy1) then
                  sy = nnslpy(i,j,k)
                else if (vy2) then
                  sy = nnslpy(i,j+1,k)
                else
                  sy = 0._r8
                end if

                sig_k    = min(egr_max, sqrt(sx*sx + sy*sy))
                sig_sum  = sig_sum  + hk*sig_k
                sig2_sum = sig2_sum + hk*sig_k*sig_k
                sx_sum   = sx_sum   + hk*sx
                sy_sum   = sy_sum   + hk*sy
              else
                hcol(k) = 0._r8
                ncol(k) = 0._r8
              end if
            end do

            if (w_tot <= 0._r8) cycle

            ! 1) WKB-Eady vertical profile phi(z) proportional to int_{-H}^z N dz'
            cum_int  = 0._r8
            phi_mean = 0._r8
            do k = kk, 1, -1
              inc = hcol(k)*ncol(k)
              phicol(k) = cum_int + .5_r8*inc
              cum_int   = cum_int + inc
              phi_mean  = phi_mean + hcol(k)*phicol(k)
            end do
            phi_mean = phi_mean/w_tot
            if (phi_mean > 1.e-10_r8) then
              do k = 1, kk
                pvt_phi(i,j,k) = phicol(k)/phi_mean
              end do
            else
              do k = 1, kk
                pvt_phi(i,j,k) = 1._r8
              end do
            end if

            ! 2) First baroclinic Rossby radius L_d = (c1/pi) / max(|f|, fmin)
            ld = (c1/pi)/max(abs(coriop(i,j)), fmin)
            ld = min(ldmax, max(ldmin, ld))

            ! 3) Diagnostic equilibrium eddy velocity u_e and Hallberg (2013)
            !    scale-awareness weight w_scale = 1 / (1 + 0.25*(L_d/dx)^4)
            sig_bar = sig_sum/w_tot
            ue = pvt_ceke*sig_bar*ld

            if (ue > 1.e-12_r8) then
              q_res   = ld/sqrt(.5_r8*(scpx(i,j)*scpx(i,j) + scpy(i,j)*scpy(i,j)))
              w_scale = 1._r8/(1._r8 + 0.25_r8*(q_res**4))
              pvt_eke(i,j) = .5_r8*ue*ue
              inv_lm2 = 1._r8/(ld*ld) + pvt_betat(i,j)/(2._r8*ue)
              lm2 = 1._r8/inv_lm2
              pvt_lmix2(i,j) = lm2
              dxy2   = min(scpx(i,j)*scpx(i,j), scpy(i,j)*scpy(i,j))
              nu_cfl = 0.1_r8*dxy2/max(baclin, 1._r8)
              pvt_nu(i,j)  = w_scale*min(pvt_numax, nu_cfl, pvt_cnu*ue*sqrt(lm2))
              pvt_sbc(i,j) = max(0._r8, pvt_epsbs)*w_scale*ue*ld*sig2_sum
              if (pvt_align == 1) then
                s_mag = sqrt(sx_sum*sx_sum + sy_sum*sy_sum)
                g_mag = sqrt(pvt_gx_p(i,j)*pvt_gx_p(i,j) + pvt_gy_p(i,j)*pvt_gy_p(i,j))
                if (s_mag > 1.e-12_r8 .and. g_mag > 1.e-12_r8) then
                  pvt_salign(i,j) = (sx_sum*pvt_gx_p(i,j) + sy_sum*pvt_gy_p(i,j))/(s_mag*g_mag)
                else
                  pvt_salign(i,j) = 0._r8
                end if
              else
                pvt_salign(i,j) = 1._r8
              end if
              if (pvt_betat_coh(i,j) > 0._r8) then
                lm2_coh = 1._r8/(1._r8/(ld*ld) + pvt_betat_coh(i,j)/(2._r8*ue))
                pvt_rwave(i,j) = abs(pvt_salign(i,j))*pvt_betat_coh(i,j)*lm2_coh/ue
              else
                pvt_rwave(i,j) = 0._r8
              end if
            else
              pvt_eke(i,j)    = 0._r8
              pvt_lmix2(i,j)  = 0._r8
              pvt_nu(i,j)     = 0._r8
              pvt_sbc(i,j)    = 0._r8
              pvt_salign(i,j) = 0._r8
              pvt_rwave(i,j)  = 0._r8
            end if
          end do
        end do
      end do
      !$omp end parallel do

      call xctilr(pvt_eke,    1,1,  2,2, halo_ps)
      call xctilr(pvt_lmix2,  1,1,  2,2, halo_ps)
      call xctilr(pvt_nu,     1,1,  2,2, halo_ps)
      call xctilr(pvt_sbc,    1,1,  2,2, halo_ps)
      call xctilr(pvt_salign, 1,1,  2,2, halo_ps)
      call xctilr(pvt_phi,    1,kk, 2,2, halo_ps)

      if (pvt_gmsupp .and. .not. pvt_gmoff) then
        !$omp parallel do private(l, i, k, rk, fgm)
        do j = 1, jj
          do l = 1, isp(j)
            do i = max(1,ifp(j,l)), min(ii,ilp(j,l))
              if (pvt_rwave(i,j) > 0._r8) then
                do k = 1, kk
                  rk  = pvt_phi(i,j,k)*pvt_rwave(i,j)
                  fgm = 1._r8/(1._r8 + rk*rk)
                  difint(i,j,k) = difint(i,j,k)*fgm
                  difiso(i,j,k) = difiso(i,j,k)*fgm
                end do
              end if
            end do
          end do
        end do
        !$omp end parallel do
        call xctilr(difint, 1, kk, 2, 2, halo_ps)
        call xctilr(difiso, 1, kk, 2, 2, halo_ps)
      end if
    end if

    if (pvt_gmoff) then
      difint(:,:,:) = 0._r8
      difiso(:,:,:) = 0._r8
    end if

  end subroutine pvtopo_difint

  subroutine pvtopo_tend(m, n, mm, nn, k1m, k1n)
    ! Compute the 3-D layer flux-divergence tendencies at time level n:
    !   G_k = (1/h_k) div( h_k nu grad( c1*u_k - c2*u*_k ) )
    ! Called immediately before momtum.

    integer, intent(in) :: m, n, mm, nn, k1m, k1n

    real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy,kdm) :: &
         ul, vl, ust, vst, hu, hv, fu_t1, fu_t2
    real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy) :: &
         nuq, sbcq, gam_px, gam_py, gam_qx, gam_qy, &
         fxp1, fyq1, gyp1, gxq1, fxp2, fyq2, gyp2, gxq2, &
         pwork_p, mom_chk
    real(r8) :: hlm, lm2_u, lm2_v, phi_u, phi_v, f_u, f_v, sa_u, sa_v
    real(r8) :: hf, df1, df2, wsum, ssum, t1sum, t2sum, usum, pw
    real(r8) :: p1, p2, sbc_f, du, dus, dv, dvs
    real(r8) :: fmax, numax_d, ustmax_d, ekemax_d
    real(8)  :: mom_int
    integer  :: i, j, k, l, kn

    if (.not. pvt_on) return

    hlm = hlmin*onem

    ! 1) Total layer velocities, active thicknesses, and 3-D target velocities
    !    at the old time level n. Setting hu/hv = 0 wherever h <= hlmin or on
    !    land ensures harmonic-mean face thicknesses are identically zero at
    !    coastal boundaries and bathymetric layer outcrops.
    ul(:,:,:)  = 0._r8
    vl(:,:,:)  = 0._r8
    ust(:,:,:) = 0._r8
    vst(:,:,:) = 0._r8
    hu(:,:,:)  = 0._r8
    hv(:,:,:)  = 0._r8

    !$omp parallel do private(kn, j, l, i, lm2_u, phi_u, f_u, sa_u, lm2_v, phi_v, f_v, sa_v)
    do k = 1, kk
      kn = k + nn
      do j = 1, jj
        do l = 1, isu(j)
          do i = max(1,ifu(j,l)), min(ii,ilu(j,l))
            if (dpu(i,j,kn) > hlm) then
              hu(i,j,k) = dpu(i,j,kn)
              ul(i,j,k) = u(i,j,kn) + ub(i,j,n)
              lm2_u = hmean(pvt_lmix2(i-1,j), pvt_lmix2(i,j))
              phi_u = .5_r8*(pvt_phi(i-1,j,k) + pvt_phi(i,j,k))
              f_u   = .5_r8*(corioq(i,j) + corioq(i,j+1))
              sa_u  = .5_r8*(pvt_salign(i-1,j) + pvt_salign(i,j))
              ust(i,j,k) = sa_u*pvt_cl*f_u*lm2_u*phi_u*pvt_glnh_u(i,j)
            end if
          end do
        end do
        do l = 1, isv(j)
          do i = max(1,ifv(j,l)), min(ii,ilv(j,l))
            if (dpv(i,j,kn) > hlm) then
              hv(i,j,k) = dpv(i,j,kn)
              vl(i,j,k) = v(i,j,kn) + vb(i,j,n)
              lm2_v = hmean(pvt_lmix2(i,j-1), pvt_lmix2(i,j))
              phi_v = .5_r8*(pvt_phi(i,j-1,k) + pvt_phi(i,j,k))
              f_v   = .5_r8*(corioq(i,j) + corioq(i+1,j))
              sa_v  = .5_r8*(pvt_salign(i,j-1) + pvt_salign(i,j))
              vst(i,j,k) = -sa_v*pvt_cl*f_v*lm2_v*phi_v*pvt_glnh_v(i,j)
            end if
          end do
        end do
      end do
    end do
    !$omp end parallel do

    call xctilr(ul,  1,kk, 2,2, halo_uv)
    call xctilr(vl,  1,kk, 2,2, halo_vv)
    call xctilr(ust, 1,kk, 2,2, halo_uv)
    call xctilr(vst, 1,kk, 2,2, halo_vv)
    call xctilr(hu,  1,kk, 2,2, halo_us)
    call xctilr(hv,  1,kk, 2,2, halo_vs)

    ! Precompute viscosity and baroclinic energy ceiling at interior q-points
    nuq(:,:)  = 0._r8
    sbcq(:,:) = 0._r8
    do j = 0, jj + 1
      do i = 0, ii + 1
        if (iq(i,j) == 1) then
          nuq(i,j)  = .25_r8*(pvt_nu(i-1,j-1)  + pvt_nu(i,j-1) &
                            + pvt_nu(i-1,j  )  + pvt_nu(i,j  ))
          sbcq(i,j) = .25_r8*(pvt_sbc(i-1,j-1) + pvt_sbc(i,j-1) &
                            + pvt_sbc(i-1,j  ) + pvt_sbc(i,j  ))
        end if
      end do
    end do

    ! Exact face-level baroclinic energy cap gamma_f in [0, 1] for Term 2:
    ! Ensures net face KE work P1_f + gamma_f*P2_f <= S_bc_f on every face
    ! while preserving exact layer-by-layer momentum conservation.
    gam_px(:,:) = 1._r8
    gam_py(:,:) = 1._r8
    gam_qx(:,:) = 1._r8
    gam_qy(:,:) = 1._r8
    if (pvt_epsbs > 0._r8 .and. abs(pvt_c2) > 0._r8) then
      do j = 0, jj + 1
        do i = 0, ii + 1
          if (ip(i,j) == 1) then
            ! u x-face at p(i,j)
            p1 = 0._r8; p2 = 0._r8
            do k = 1, kk
              hf = hmean(hu(i,j,k), hu(i+1,j,k))/onem
              if (hf > 0._r8) then
                du  = ul(i+1,j,k)  - ul(i,j,k)
                dus = ust(i+1,j,k) - ust(i,j,k)
                p1 = p1 - pvt_c1*hf*pvt_nu(i,j)*du*du/scpx(i,j)*scpy(i,j)
                p2 = p2 + pvt_c2*hf*pvt_nu(i,j)*du*dus/scpx(i,j)*scpy(i,j)
              end if
            end do
            sbc_f = pvt_sbc(i,j)*scpx(i,j)*scpy(i,j)
            if (p1 + p2 > sbc_f .and. p2 > 1.e-20_r8) then
              gam_px(i,j) = max(0._r8, min(1._r8, (sbc_f - p1)/p2))
            end if

            ! v y-face at p(i,j)
            p1 = 0._r8; p2 = 0._r8
            do k = 1, kk
              hf = hmean(hv(i,j,k), hv(i,j+1,k))/onem
              if (hf > 0._r8) then
                dv  = vl(i,j+1,k)  - vl(i,j,k)
                dvs = vst(i,j+1,k) - vst(i,j,k)
                p1 = p1 - pvt_c1*hf*pvt_nu(i,j)*dv*dv/scpy(i,j)*scpx(i,j)
                p2 = p2 + pvt_c2*hf*pvt_nu(i,j)*dv*dvs/scpy(i,j)*scpx(i,j)
              end if
            end do
            if (p1 + p2 > sbc_f .and. p2 > 1.e-20_r8) then
              gam_py(i,j) = max(0._r8, min(1._r8, (sbc_f - p1)/p2))
            end if
          end if

          if (iq(i,j) == 1) then
            ! u y-face at q(i,j)
            p1 = 0._r8; p2 = 0._r8
            do k = 1, kk
              hf = hmean(hu(i,j-1,k), hu(i,j,k))/onem
              if (hf > 0._r8) then
                du  = ul(i,j,k)  - ul(i,j-1,k)
                dus = ust(i,j,k) - ust(i,j-1,k)
                p1 = p1 - pvt_c1*hf*nuq(i,j)*du*du/scqy(i,j)*scqx(i,j)
                p2 = p2 + pvt_c2*hf*nuq(i,j)*du*dus/scqy(i,j)*scqx(i,j)
              end if
            end do
            sbc_f = sbcq(i,j)*scqx(i,j)*scqy(i,j)
            if (p1 + p2 > sbc_f .and. p2 > 1.e-20_r8) then
              gam_qy(i,j) = max(0._r8, min(1._r8, (sbc_f - p1)/p2))
            end if

            ! v x-face at q(i,j)
            p1 = 0._r8; p2 = 0._r8
            do k = 1, kk
              hf = hmean(hv(i-1,j,k), hv(i,j,k))/onem
              if (hf > 0._r8) then
                dv  = vl(i,j,k)  - vl(i-1,j,k)
                dvs = vst(i,j,k) - vst(i-1,j,k)
                p1 = p1 - pvt_c1*hf*nuq(i,j)*dv*dv/scqx(i,j)*scqy(i,j)
                p2 = p2 + pvt_c2*hf*nuq(i,j)*dv*dvs/scqx(i,j)*scqy(i,j)
              end if
            end do
            if (p1 + p2 > sbc_f .and. p2 > 1.e-20_r8) then
              gam_qx(i,j) = max(0._r8, min(1._r8, (sbc_f - p1)/p2))
            end if
          end if
        end do
      end do
    end if

    pvt_fu(:,:,:) = 0._r8
    pvt_fv(:,:,:) = 0._r8
    fu_t1(:,:,:)  = 0._r8
    fu_t2(:,:,:)  = 0._r8

    ! 2) Exact area-weighted flux divergence in every layer k:
    !    u-fluxes: x-face at p-points (length scpy), y-face at q-points (length scqx)
    !    v-fluxes: y-face at p-points (length scpx), x-face at q-points (length scqy)
    do k = 1, kk
      fxp1(:,:) = 0._r8
      fyq1(:,:) = 0._r8
      gyp1(:,:) = 0._r8
      gxq1(:,:) = 0._r8
      fxp2(:,:) = 0._r8
      fyq2(:,:) = 0._r8
      gyp2(:,:) = 0._r8
      gxq2(:,:) = 0._r8

      do j = 0, jj + 1
        do i = 0, ii + 1
          if (ip(i,j) == 1) then
            hf = hmean(hu(i,j,k), hu(i+1,j,k))
            if (hf > 0._r8) then
              fxp1(i,j) = hf*pvt_nu(i,j)*(ul(i+1,j,k)  - ul(i,j,k) )/scpx(i,j)*scpy(i,j)
              fxp2(i,j) = -gam_px(i,j)*hf*pvt_nu(i,j)*(ust(i+1,j,k) - ust(i,j,k))/scpx(i,j)*scpy(i,j)
            end if
            hf = hmean(hv(i,j,k), hv(i,j+1,k))
            if (hf > 0._r8) then
              gyp1(i,j) = hf*pvt_nu(i,j)*(vl(i,j+1,k)  - vl(i,j,k) )/scpy(i,j)*scpx(i,j)
              gyp2(i,j) = -gam_py(i,j)*hf*pvt_nu(i,j)*(vst(i,j+1,k) - vst(i,j,k))/scpy(i,j)*scpx(i,j)
            end if
          end if
          if (iq(i,j) == 1) then
            hf = hmean(hu(i,j-1,k), hu(i,j,k))
            if (hf > 0._r8) then
              fyq1(i,j) = hf*nuq(i,j)*(ul(i,j,k)  - ul(i,j-1,k) )/scqy(i,j)*scqx(i,j)
              fyq2(i,j) = -gam_qy(i,j)*hf*nuq(i,j)*(ust(i,j,k) - ust(i,j-1,k))/scqy(i,j)*scqx(i,j)
            end if
            hf = hmean(hv(i-1,j,k), hv(i,j,k))
            if (hf > 0._r8) then
              gxq1(i,j) = hf*nuq(i,j)*(vl(i,j,k)  - vl(i-1,j,k) )/scqx(i,j)*scqy(i,j)
              gxq2(i,j) = -gam_qx(i,j)*hf*nuq(i,j)*(vst(i,j,k) - vst(i-1,j,k))/scqx(i,j)*scqy(i,j)
            end if
          end if
        end do
      end do

      do j = 1, jj
        do l = 1, isu(j)
          do i = max(1,ifu(j,l)), min(ii,ilu(j,l))
            if (hu(i,j,k) > 0._r8) then
              df1 = ((fxp1(i,j) - fxp1(i-1,j)) + (fyq1(i,j+1) - fyq1(i,j))) &
                    /(scu2(i,j)*hu(i,j,k))
              df2 = ((fxp2(i,j) - fxp2(i-1,j)) + (fyq2(i,j+1) - fyq2(i,j))) &
                    /(scu2(i,j)*hu(i,j,k))
              fu_t1(i,j,k)  = pvt_c1*df1
              fu_t2(i,j,k)  = pvt_c2*df2
              pvt_fu(i,j,k) = fu_t1(i,j,k) + fu_t2(i,j,k)
            end if
          end do
        end do
        do l = 1, isv(j)
          do i = max(1,ifv(j,l)), min(ii,ilv(j,l))
            if (hv(i,j,k) > 0._r8) then
              df1 = ((gyp1(i,j) - gyp1(i,j-1)) + (gxq1(i+1,j) - gxq1(i,j))) &
                    /(scv2(i,j)*hv(i,j,k))
              df2 = ((gyp2(i,j) - gyp2(i,j-1)) + (gxq2(i+1,j) - gxq2(i,j))) &
                    /(scv2(i,j)*hv(i,j,k))
              pvt_fv(i,j,k) = pvt_c1*df1 + pvt_c2*df2
            end if
          end do
        end do
      end do
    end do

    call xctilr(pvt_fu, 1,kk, 1,1, halo_uv)
    call xctilr(pvt_fv, 1,kk, 1,1, halo_vv)

    ! 3) Daily diagnostic log (including live momentum conservation check)
    if (mod(nstep, nstep_in_day) == 0) then
      fmax     = 0._r8
      numax_d  = 0._r8
      ustmax_d = 0._r8
      ekemax_d = 0._r8
      mom_chk(:,:) = 0._r8
      do j = 1, jj
        do i = 1, ii
          if (ip(i,j) == 1) then
            numax_d  = max(numax_d,  pvt_nu(i,j))
            ekemax_d = max(ekemax_d, pvt_eke(i,j))
          end if
          do k = 1, kk
            fmax     = max(fmax,     abs(pvt_fu(i,j,k)), abs(pvt_fv(i,j,k)))
            ustmax_d = max(ustmax_d, abs(ust(i,j,k)),    abs(vst(i,j,k)))
            if (iu(i,j) == 1 .and. hu(i,j,k) > 0._r8) then
              mom_chk(i,j) = mom_chk(i,j) &
                           + scu2(i,j)*(hu(i,j,k)/onem)*pvt_fu(i,j,k)
            end if
          end do
        end do
      end do
      call xcmax(fmax)
      call xcmax(numax_d)
      call xcmax(ustmax_d)
      call xcmax(ekemax_d)
      call xcsum(mom_int, mom_chk, iu)
      if (mnproc == 1) write (lp,'(a,i8,a,es9.2,a,f6.1,a,f5.3,a,f6.1,a,es9.2)') &
           ' pvtopo: step', nstep, ' max|G|=', fmax, ' max_nu=', numax_d, &
           ' max|u*|=', ustmax_d, ' max_EKE[cm2/s2]=', ekemax_d*1.e4_r8, &
           ' int(h*Gx)dA=', mom_int
    end if

    ! 4) Accumulate diagnostics for pvtopo.nc
    if (pvt_wfrq > 0._r8) then
      pwork_p(:,:) = 0._r8
      do j = 1, jj
        do i = 1, ii
          wsum  = 0._r8
          ssum  = 0._r8
          t1sum = 0._r8
          t2sum = 0._r8
          usum  = 0._r8
          do k = 1, kk
            wsum  = wsum  + hu(i,j,k)
            ssum  = ssum  + hu(i,j,k)*pvt_fu(i,j,k)
            t1sum = t1sum + hu(i,j,k)*fu_t1(i,j,k)
            t2sum = t2sum + hu(i,j,k)*fu_t2(i,j,k)
            usum  = usum  + hu(i,j,k)*ust(i,j,k)
          end do
          if (wsum > 0._r8) then
            acc_fu(i,j)   = acc_fu(i,j)   + ssum/wsum
            acc_fut1(i,j) = acc_fut1(i,j) + t1sum/wsum
            acc_fut2(i,j) = acc_fut2(i,j) + t2sum/wsum
            acc_ust(i,j)  = acc_ust(i,j)  + usum/wsum
          end if

          wsum = 0._r8
          ssum = 0._r8
          usum = 0._r8
          do k = 1, kk
            wsum = wsum + hv(i,j,k)
            ssum = ssum + hv(i,j,k)*pvt_fv(i,j,k)
            usum = usum + hv(i,j,k)*vst(i,j,k)
          end do
          if (wsum > 0._r8) then
            acc_fv(i,j)  = acc_fv(i,j)  + ssum/wsum
            acc_vst(i,j) = acc_vst(i,j) + usum/wsum
          end if

          if (ip(i,j) == 1) then
            acc_eke(i,j)  = acc_eke(i,j)  + pvt_eke(i,j)
            acc_lmix(i,j) = acc_lmix(i,j) + sqrt(max(0._r8, pvt_lmix2(i,j)))
            acc_nu(i,j)   = acc_nu(i,j)   + pvt_nu(i,j)
            pw = 0._r8
            do k = 1, kk
              pw = pw + .5_r8*( (hu(i,j,k)/onem)*ul(i,j,k)*pvt_fu(i,j,k) &
                              + (hu(i+1,j,k)/onem)*ul(i+1,j,k)*pvt_fu(i+1,j,k) &
                              + (hv(i,j,k)/onem)*vl(i,j,k)*pvt_fv(i,j,k) &
                              + (hv(i,j+1,k)/onem)*vl(i,j+1,k)*pvt_fv(i,j+1,k) )
            end do
            acc_pwork(i,j) = acc_pwork(i,j) + rho0*pw
          end if
        end do
      end do

      acc_fu3   = acc_fu3   + pvt_fu
      acc_fut23 = acc_fut23 + fu_t2
      acc_ust3  = acc_ust3  + ust
      acc_phi3  = acc_phi3  + pvt_phi
      nacc = nacc + 1
      if (mod(nstep, max(1, nint(pvt_wfrq*nstep_in_day))) == 0) then
        call write_means
      end if
    end if

  end subroutine pvtopo_tend

  subroutine write_means
    ! Append time means to pvtopo.nc (static topographic fields on first write).

    real(r8), dimension(itdm,jtdm) :: g
    integer :: ncid, did(4), vid, st, k
    character(len = *), parameter :: fn = 'pvtopo.nc'
    logical :: fexist

    if (nacc == 0) return
    acc_fu    = acc_fu   /nacc
    acc_fv    = acc_fv   /nacc
    acc_fut1  = acc_fut1 /nacc
    acc_fut2  = acc_fut2 /nacc
    acc_ust   = acc_ust  /nacc
    acc_vst   = acc_vst  /nacc
    acc_eke   = acc_eke  /nacc
    acc_lmix  = acc_lmix /nacc
    acc_nu    = acc_nu   /nacc
    acc_pwork = acc_pwork/nacc
    acc_fu3   = acc_fu3  /nacc
    acc_fut23 = acc_fut23/nacc
    acc_ust3  = acc_ust3 /nacc
    acc_phi3  = acc_phi3 /nacc

    if (mnproc == 1) then
      inquire(file = fn, exist = fexist)
      if (.not. fexist .or. nrec == 0) then
        if (fexist) then
          st = nf90_open(fn, nf90_write, ncid)
          st = nf90_inq_dimid(ncid, 'time', did(4))
          st = nf90_inquire_dimension(ncid, did(4), len = nrec)
          st = nf90_close(ncid)
        else
          st = nf90_create(fn, nf90_clobber, ncid)
          st = nf90_def_dim(ncid, 'x', itdm, did(1))
          st = nf90_def_dim(ncid, 'y', jtdm, did(2))
          st = nf90_def_dim(ncid, 'layer', kk, did(3))
          st = nf90_def_dim(ncid, 'time', nf90_unlimited, did(4))

          st = nf90_def_var(ncid, 'time', nf90_double, did(4), vid)
          st = nf90_put_att(ncid, vid, 'units', 'days since model start')

          st = nf90_def_var(ncid, 'glnh_u', nf90_double, did(1:2), vid)
          st = nf90_put_att(ncid, vid, 'long_name', '<d lnH/dy> at u-points [m-1]')
          st = nf90_def_var(ncid, 'glnh_v', nf90_double, did(1:2), vid)
          st = nf90_put_att(ncid, vid, 'long_name', '<d lnH/dx> at v-points [m-1]')
          st = nf90_def_var(ncid, 'betat_eff', nf90_double, did(1:2), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'effective sub-grid topographic beta [m-1 s-1]')

          st = nf90_def_var(ncid, 'fu', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'depth-mean total x tendency [m s-2] (u-points)')
          st = nf90_def_var(ncid, 'fv', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'depth-mean total y tendency [m s-2] (v-points)')
          st = nf90_def_var(ncid, 'fu_t1', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'depth-mean term 1 x tendency [m s-2] (u-points)')
          st = nf90_def_var(ncid, 'fu_t2', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'depth-mean term 2 x tendency [m s-2] (u-points)')
          st = nf90_def_var(ncid, 'ustar_bar', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'depth-mean topographic target u* [m s-1] (u-points)')
          st = nf90_def_var(ncid, 'vstar_bar', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'depth-mean topographic target v* [m s-1] (v-points)')
          st = nf90_def_var(ncid, 'eke', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'diagnosed column EKE 0.5*u_e^2 [m2 s-2] (p-points)')
          st = nf90_def_var(ncid, 'lmix', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'bounded topographic mixing length [m] (p-points)')
          st = nf90_def_var(ncid, 'nu', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'lateral eddy viscosity nu [m2 s-1] (p-points)')
          st = nf90_def_var(ncid, 'pwork', nf90_double, (/did(1), did(2), did(4)/), vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'column KE work rate rho0*sum(h*u.G) [W m-2] (p-points)')

          st = nf90_def_var(ncid, 'fu3', nf90_double, did, vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'layer total x tendency [m s-2] (u-points)')
          st = nf90_def_var(ncid, 'fu_t2_3', nf90_double, did, vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'layer term 2 x tendency [m s-2] (u-points)')
          st = nf90_def_var(ncid, 'ustar3', nf90_double, did, vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'layer topographic target u*_k [m s-1] (u-points)')
          st = nf90_def_var(ncid, 'phi3', nf90_double, did, vid)
          st = nf90_put_att(ncid, vid, 'long_name', 'WKB-Eady vertical structure phi_k [1] (p-points)')

          st = nf90_enddef(ncid)
          st = nf90_close(ncid)
          nrec = 0
        end if
      end if
    end if
    call xcbcst(nrec)

    if (nrec == 0) then
      call xcaget(g, pvt_glnh_u, 1)
      if (mnproc == 1) call putvar('glnh_u', g, 0, 0)
      call xcaget(g, pvt_glnh_v, 1)
      if (mnproc == 1) call putvar('glnh_v', g, 0, 0)
      call xcaget(g, pvt_betat, 1)
      if (mnproc == 1) call putvar('betat_eff', g, 0, 0)
    end if

    nrec = nrec + 1
    if (mnproc == 1) then
      st = nf90_open(fn, nf90_write, ncid)
      st = nf90_inq_varid(ncid, 'time', vid)
      st = nf90_put_var(ncid, vid, (/ nstep*baclin/86400._r8 /), &
                        start = (/ nrec /), count = (/ 1 /))
      st = nf90_close(ncid)
    end if

    call xcaget(g, acc_fu, 1)
    if (mnproc == 1) call putvar('fu', g, 0, nrec)
    call xcaget(g, acc_fv, 1)
    if (mnproc == 1) call putvar('fv', g, 0, nrec)
    call xcaget(g, acc_fut1, 1)
    if (mnproc == 1) call putvar('fu_t1', g, 0, nrec)
    call xcaget(g, acc_fut2, 1)
    if (mnproc == 1) call putvar('fu_t2', g, 0, nrec)
    call xcaget(g, acc_ust, 1)
    if (mnproc == 1) call putvar('ustar_bar', g, 0, nrec)
    call xcaget(g, acc_vst, 1)
    if (mnproc == 1) call putvar('vstar_bar', g, 0, nrec)
    call xcaget(g, acc_eke, 1)
    if (mnproc == 1) call putvar('eke', g, 0, nrec)
    call xcaget(g, acc_lmix, 1)
    if (mnproc == 1) call putvar('lmix', g, 0, nrec)
    call xcaget(g, acc_nu, 1)
    if (mnproc == 1) call putvar('nu', g, 0, nrec)
    call xcaget(g, acc_pwork, 1)
    if (mnproc == 1) call putvar('pwork', g, 0, nrec)

    do k = 1, kk
      call xcaget(g, acc_fu3(:,:,k), 1)
      if (mnproc == 1) call putvar('fu3', g, k, nrec)
      call xcaget(g, acc_fut23(:,:,k), 1)
      if (mnproc == 1) call putvar('fu_t2_3', g, k, nrec)
      call xcaget(g, acc_ust3(:,:,k), 1)
      if (mnproc == 1) call putvar('ustar3', g, k, nrec)
      call xcaget(g, acc_phi3(:,:,k), 1)
      if (mnproc == 1) call putvar('phi3', g, k, nrec)
    end do

    acc_fu    = 0._r8
    acc_fv    = 0._r8
    acc_fut1  = 0._r8
    acc_fut2  = 0._r8
    acc_ust   = 0._r8
    acc_vst   = 0._r8
    acc_eke   = 0._r8
    acc_lmix  = 0._r8
    acc_nu    = 0._r8
    acc_pwork = 0._r8
    acc_fu3   = 0._r8
    acc_fut23 = 0._r8
    acc_ust3  = 0._r8
    acc_phi3  = 0._r8
    nacc = 0

  contains

    subroutine putvar(name, a, lev, rec)
      character(len = *), intent(in) :: name
      real(r8), intent(in) :: a(itdm,jtdm)
      integer, intent(in) :: lev, rec
      integer :: nc, vv, s
      s = nf90_open(fn, nf90_write, nc)
      s = nf90_inq_varid(nc, name, vv)
      if (rec == 0) then
        s = nf90_put_var(nc, vv, a)
      else if (lev == 0) then
        s = nf90_put_var(nc, vv, a, start = (/ 1, 1, rec /), &
                         count = (/ itdm, jtdm, 1 /))
      else
        s = nf90_put_var(nc, vv, a, start = (/ 1, 1, lev, rec /), &
                         count = (/ itdm, jtdm, 1, 1 /))
      end if
      if (s /= nf90_noerr) write (lp,*) 'pvtopo: write error ', &
           trim(nf90_strerror(s)), ' ', name
      s = nf90_close(nc)
    end subroutine putvar

  end subroutine write_means

end module mod_pvtopo

module wrf_core_adapter
  use module_domain, only : domain, get_ijk_from_grid
  use module_configure, only : grid_config_rec_type
  use module_state_description, only : PARAM_FIRST_SCALAR, P_QV, DFI_BCK
  use wrf_core_context, only : wrf_core_context_type, &
                               wrf_core_context_reset
  use wrf_core_views, only : wrf_core_views_type, wrf_core_views_clear
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_INVALID_ARGUMENT, &
                              wrf_core_status_set
  implicit none
  private

  public :: wrf_core_adapter_bind
  public :: wrf_core_adapter_unbind

contains

  subroutine wrf_core_adapter_bind(grid, config_flags, rk_step, &
                                   dt_rk, dts_rk, ctx, views, status)
    type(domain), intent(inout) :: grid
    type(grid_config_rec_type), intent(in) :: config_flags
    integer, intent(in) :: rk_step
    real, intent(in) :: dt_rk
    real, intent(in) :: dts_rk
    type(wrf_core_context_type), intent(out) :: ctx
    type(wrf_core_views_type), intent(out) :: views
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_context_reset(ctx)
    call wrf_core_views_clear(views)

    if (.not. associated(grid%u_2) .or. &
        .not. associated(grid%v_2) .or. &
        .not. associated(grid%w_2) .or. &
        .not. associated(grid%t_2) .or. &
        .not. associated(grid%ph_2) .or. &
        .not. associated(grid%mu_2)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Required WRF domain arrays are not associated')
      return
    end if

    call get_ijk_from_grid(grid, &
                           ctx%ids, ctx%ide, ctx%jds, ctx%jde, &
                           ctx%kds, ctx%kde, &
                           ctx%ims, ctx%ime, ctx%jms, ctx%jme, &
                           ctx%kms, ctx%kme, &
                           ctx%ips, ctx%ipe, ctx%jps, ctx%jpe, &
                           ctx%kps, ctx%kpe)

    ctx%config = config_flags
    ctx%config_loaded = .true.
    ctx%rk_step = rk_step
    ctx%rk_order = config_flags%rk_ord
    ctx%dt_rk = dt_rk
    ctx%dts_rk = dts_rk
    ctx%non_hydrostatic = config_flags%non_hydrostatic
    ctx%periodic_x = config_flags%periodic_x
    ctx%periodic_y = config_flags%periodic_y
    ctx%momentum_adv_opt = config_flags%momentum_adv_opt
    ctx%moist_adv_opt = config_flags%moist_adv_opt
    ctx%scalar_adv_opt = config_flags%scalar_adv_opt
    if (associated(grid%moist)) ctx%n_moist = size(grid%moist, 4)
    if (grid%dfi_stage == DFI_BCK) ctx%n_moist = P_QV
    ctx%diff_6th_opt = grid%diff_6th_opt
    ctx%diff_6th_factor = grid%diff_6th_factor
    ctx%damp_opt = config_flags%damp_opt
    ctx%rad_nudge = config_flags%rad_nudge
    ctx%top_lid = config_flags%top_lid
    ctx%dt = grid%dt
    ctx%khdif = grid%khdif
    ctx%kvdif = grid%kvdif
    ctx%cf1 = grid%cf1
    ctx%cf2 = grid%cf2
    ctx%cf3 = grid%cf3
    ctx%cfn = grid%cfn
    ctx%cfn1 = grid%cfn1
    ctx%dampcoef = grid%dampcoef
    ctx%zdamp = grid%zdamp
    ctx%epssm = grid%epssm
    ctx%smdiv = grid%smdiv
    ctx%emdiv = grid%emdiv
    ctx%spec_zone = grid%spec_zone
    ctx%u_frame = grid%u_frame
    ctx%v_frame = grid%v_frame

    ctx%num_tiles = grid%num_tiles
    if (associated(grid%i_start)) ctx%tile_i_start => grid%i_start
    if (associated(grid%i_end))   ctx%tile_i_end   => grid%i_end
    if (associated(grid%j_start)) ctx%tile_j_start => grid%j_start
    if (associated(grid%j_end))   ctx%tile_j_end   => grid%j_end

    ctx%kts = ctx%kps
    ctx%kte = ctx%kpe
    if (ctx%num_tiles > 0 .and. &
        associated(ctx%tile_i_start) .and. &
        associated(ctx%tile_i_end) .and. &
        associated(ctx%tile_j_start) .and. &
        associated(ctx%tile_j_end)) then
      ctx%its = ctx%tile_i_start(1)
      ctx%ite = ctx%tile_i_end(1)
      ctx%jts = ctx%tile_j_start(1)
      ctx%jte = ctx%tile_j_end(1)
      ctx%active_tile = 1
    else
      ctx%its = ctx%ips
      ctx%ite = ctx%ipe
      ctx%jts = ctx%jps
      ctx%jte = ctx%jpe
    end if

    views%state%u_1 => grid%u_1
    views%state%u_2 => grid%u_2
    views%state%v_1 => grid%v_1
    views%state%v_2 => grid%v_2
    views%state%w_1 => grid%w_1
    views%state%w_2 => grid%w_2
    views%state%t_1 => grid%t_1
    views%state%t_2 => grid%t_2
    views%state%ph_1 => grid%ph_1
    views%state%ph_2 => grid%ph_2
    views%state%mu_1 => grid%mu_1
    views%state%mu_2 => grid%mu_2

    views%flux%ru => grid%ru
    views%flux%rv => grid%rv
    views%flux%rw => grid%rw
    views%flux%ww => grid%ww
    views%flux%ru_m => grid%ru_m
    views%flux%rv_m => grid%rv_m
    views%flux%ww_m => grid%ww_m
    views%flux%muu => grid%muu
    views%flux%muv => grid%muv
    views%flux%mut => grid%mut
    views%flux%muts => grid%muts
    views%flux%mudf => grid%mudf

    views%diagnostic%p => grid%p
    views%diagnostic%pb => grid%pb
    views%diagnostic%al => grid%al
    views%diagnostic%alb => grid%alb
    views%diagnostic%alt => grid%alt
    views%diagnostic%phb => grid%phb
    views%diagnostic%php => grid%php

    views%tendency%ru_tend => grid%ru_tend
    views%tendency%rv_tend => grid%rv_tend
    views%tendency%u_save => grid%u_save
    views%tendency%v_save => grid%v_save
    views%tendency%t_save => grid%t_save

    views%metric%c1h => grid%c1h
    views%metric%c2h => grid%c2h
    views%metric%c1f => grid%c1f
    views%metric%c2f => grid%c2f
    views%metric%c3h => grid%c3h
    views%metric%c4h => grid%c4h
    views%metric%c3f => grid%c3f
    views%metric%c4f => grid%c4f
    views%metric%fnm => grid%fnm
    views%metric%fnp => grid%fnp
    views%metric%dnw => grid%dnw
    views%metric%rdnw => grid%rdnw
    views%metric%rdn => grid%rdn
    views%metric%znu => grid%znu
    views%metric%msfux => grid%msfux
    views%metric%msfuy => grid%msfuy
    views%metric%msfvx => grid%msfvx
    views%metric%msfvx_inv => grid%msfvx_inv
    views%metric%msfvy => grid%msfvy
    views%metric%msftx => grid%msftx
    views%metric%msfty => grid%msfty
    views%metric%rdx = grid%rdx
    views%metric%rdy = grid%rdy

    views%rhs%rthften => grid%rthften
    views%rhs%h_diabatic => grid%h_diabatic
    views%rhs%t_init => grid%t_init
    views%rhs%xkmh => grid%xkmh
    views%rhs%xkhh => grid%xkhh
    views%rhs%mub => grid%mub
    views%rhs%ht => grid%ht
    views%rhs%clat => grid%clat
    views%rhs%f => grid%f
    views%rhs%e => grid%e
    views%rhs%sina => grid%sina
    views%rhs%cosa => grid%cosa
    views%rhs%u_base => grid%u_base
    views%rhs%v_base => grid%v_base
    views%rhs%t_base => grid%t_base
    views%rhs%qv_base => grid%qv_base
    views%rhs%z_base => grid%z_base

    if (associated(grid%moist)) then
      views%moist%scalar => grid%moist
      views%moist%first_index = PARAM_FIRST_SCALAR
      views%moist%last_index = ubound(grid%moist, 4)
    end if
    if (associated(grid%scalar)) then
      views%scalar%scalar => grid%scalar
      views%scalar%first_index = PARAM_FIRST_SCALAR
      views%scalar%last_index = ubound(grid%scalar, 4)
    end if

    views%bound = .true.
    ctx%initialized = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_adapter_bind

  subroutine wrf_core_adapter_unbind(ctx, views, status)
    type(wrf_core_context_type), intent(out) :: ctx
    type(wrf_core_views_type), intent(out) :: views
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_context_reset(ctx)
    call wrf_core_views_clear(views)
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_adapter_unbind

end module wrf_core_adapter

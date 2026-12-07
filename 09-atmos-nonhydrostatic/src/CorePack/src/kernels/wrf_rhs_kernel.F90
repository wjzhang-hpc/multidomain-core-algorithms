module wrf_rhs_kernel
  use module_em, only : rk_tendency
  use wrf_core_context, only : wrf_core_context_type, &
                               wrf_core_context_validate
  use wrf_core_views, only : wrf_core_views_type, &
                             wrf_core_views_validate
  use wrf_core_workspace, only : wrf_core_workspace_type, &
                                 wrf_core_workspace_validate
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_INVALID_ARGUMENT, &
                              wrf_core_status_ok, &
                              wrf_core_status_set
  implicit none
  private

  public :: wrf_core_rhs_kernel

contains

  subroutine wrf_core_rhs_kernel(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    integer :: its, ite, jts, jte, kts, kte

    call wrf_core_context_validate(ctx, status)
    if (.not. wrf_core_status_ok(status)) return

    call wrf_core_views_validate(views, status)
    if (.not. wrf_core_status_ok(status)) return

    call wrf_core_workspace_validate(workspace, status)
    if (.not. wrf_core_status_ok(status)) return

    call validate_rhs_mapping(ctx, views, workspace, status)
    if (.not. wrf_core_status_ok(status)) return

    ! Communication, boundaries, and the OpenMP tile loop deliberately
    ! remain in solve_em.  This invocation advances one selected tile.
    its = ctx%its
    ite = ctx%ite
    jts = ctx%jts
    jte = ctx%jte
    kts = ctx%kts
    kte = ctx%kte

      ! gfortran 9 otherwise treats pointer components passed directly to
      ! explicit-shape WRF dummies as possibly non-contiguous and creates
      ! copy-in/copy-out temporaries.  These aliases preserve zero-copy calls.
      associate(a_ru_tend => workspace%ru_tend, &
                a_rv_tend => workspace%rv_tend, &
                a_rw_tend => workspace%rw_tend, &
                a_ph_tend => workspace%ph_tend, &
                a_t_tend => workspace%t_tend, &
                a_ru_tendf => workspace%ru_tendf, &
                a_rv_tendf => workspace%rv_tendf, &
                a_rw_tendf => workspace%rw_tendf, &
                a_ph_tendf => workspace%ph_tendf, &
                a_t_tendf => workspace%t_tendf, &
                a_mu_tend => workspace%mu_tend, &
                a_u_save => views%tendency%u_save, &
                a_v_save => views%tendency%v_save, &
                a_w_save => workspace%w_save, &
                a_ph_save => workspace%ph_save, &
                a_t_save => views%tendency%t_save, &
                a_mu_save => workspace%mu_save, &
                a_rthften => views%rhs%rthften, &
                a_ru => views%flux%ru, a_rv => views%flux%rv, &
                a_rw => views%flux%rw, a_ww => views%flux%ww, &
                a_wwe => workspace%wwe, a_wwi => workspace%wwi, &
                a_u => views%state%u_2, a_v => views%state%v_2, &
                a_w => views%state%w_2, a_t => views%state%t_2, &
                a_ph => views%state%ph_2, &
                a_u_old => views%state%u_1, &
                a_v_old => views%state%v_1, &
                a_w_old => views%state%w_1, &
                a_t_old => views%state%t_1, &
                a_ph_old => views%state%ph_1, &
                a_h_diabatic => views%rhs%h_diabatic, &
                a_phb => views%diagnostic%phb, &
                a_t_init => views%rhs%t_init, &
                a_mu_old => views%state%mu_1, a_mu => views%state%mu_2, &
                a_mut => views%flux%mut, a_muu => views%flux%muu, &
                a_muv => views%flux%muv, a_mub => views%rhs%mub, &
                a_c1h => views%metric%c1h, a_c2h => views%metric%c2h, &
                a_c1f => views%metric%c1f, a_c2f => views%metric%c2f, &
                a_al => views%diagnostic%al, a_ht => views%rhs%ht, &
                a_alt => views%diagnostic%alt, a_p => views%diagnostic%p, &
                a_pb => views%diagnostic%pb, &
                a_php => views%diagnostic%php, &
                a_cqu => workspace%cqu, a_cqv => workspace%cqv, &
                a_cqw => workspace%cqw, &
                a_u_base => views%rhs%u_base, &
                a_v_base => views%rhs%v_base, &
                a_t_base => views%rhs%t_base, &
                a_qv_base => views%rhs%qv_base, &
                a_z_base => views%rhs%z_base, &
                a_msfux => views%metric%msfux, &
                a_msfuy => views%metric%msfuy, &
                a_msfvx => views%metric%msfvx, &
                a_msfvx_inv => views%metric%msfvx_inv, &
                a_msfvy => views%metric%msfvy, &
                a_msftx => views%metric%msftx, &
                a_msfty => views%metric%msfty, &
                a_clat => views%rhs%clat, a_f => views%rhs%f, &
                a_e => views%rhs%e, a_sina => views%rhs%sina, &
                a_cosa => views%rhs%cosa, &
                a_fnm => views%metric%fnm, a_fnp => views%metric%fnp, &
                a_rdn => views%metric%rdn, a_rdnw => views%metric%rdnw, &
                a_xkmh => views%rhs%xkmh, a_xkhh => views%rhs%xkhh)

        call rk_tendency(ctx%config, ctx%rk_step, &
                         a_ru_tend, a_rv_tend, a_rw_tend, &
                         a_ph_tend, a_t_tend, &
                         a_ru_tendf, a_rv_tendf, a_rw_tendf, &
                         a_ph_tendf, a_t_tendf, &
                         a_mu_tend, a_u_save, a_v_save, a_w_save, &
                         a_ph_save, a_t_save, a_mu_save, a_rthften, &
                         a_ru, a_rv, a_rw, a_ww, a_wwe, a_wwi, &
                         a_u, a_v, a_w, a_t, a_ph, &
                         a_u_old, a_v_old, a_w_old, a_t_old, a_ph_old, &
                         a_h_diabatic, a_phb, a_t_init, &
                         a_mu_old, a_mu, a_mut, a_muu, a_muv, a_mub, &
                         a_c1h, a_c2h, a_c1f, a_c2f, &
                         a_al, a_ht, a_alt, a_p, a_pb, a_php, &
                         a_cqu, a_cqv, a_cqw, &
                         a_u_base, a_v_base, a_t_base, a_qv_base, &
                         a_z_base, a_msfux, a_msfuy, a_msfvx, &
                         a_msfvx_inv, a_msfvy, a_msftx, a_msfty, &
                         a_clat, a_f, a_e, a_sina, a_cosa, &
                         a_fnm, a_fnp, a_rdn, a_rdnw, &
                         ctx%dt, views%metric%rdx, views%metric%rdy, &
                         ctx%khdif, ctx%kvdif, a_xkmh, a_xkhh, &
                         ctx%diff_6th_opt, ctx%diff_6th_factor, &
                         ctx%momentum_adv_opt, &
                         ctx%dampcoef, ctx%zdamp, &
                         ctx%damp_opt, ctx%rad_nudge, &
                         ctx%cf1, ctx%cf2, ctx%cf3, ctx%cfn, ctx%cfn1, &
                         ctx%n_moist, ctx%non_hydrostatic, ctx%top_lid, &
                         ctx%u_frame, ctx%v_frame, &
                         ctx%ids, ctx%ide, ctx%jds, ctx%jde, &
                         ctx%kds, ctx%kde, &
                         ctx%ims, ctx%ime, ctx%jms, ctx%jme, &
                         ctx%kms, ctx%kme, &
                         its, ite, jts, jte, kts, kte, &
                         workspace%max_vert_cfl_tmp(ctx%active_tile), &
                         workspace%max_horiz_cfl_tmp(ctx%active_tile))
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_rhs_kernel

  subroutine validate_rhs_mapping(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(in) :: views
    type(wrf_core_workspace_type), intent(in) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%config_loaded .or. ctx%num_tiles < 1 .or. &
        ctx%active_tile < 1 .or. ctx%active_tile > ctx%num_tiles .or. &
        .not. associated(ctx%tile_i_start) .or. &
        .not. associated(ctx%tile_i_end) .or. &
        .not. associated(ctx%tile_j_start) .or. &
        .not. associated(ctx%tile_j_end)) then
      call mapping_error(status, 'RHS context/tile mapping is incomplete')
    else if (.not. state_mapping_valid(views)) then
      call mapping_error(status, 'RHS state/flux mapping is incomplete')
    else if (.not. domain_mapping_valid(views)) then
      call mapping_error(status, 'RHS domain/metric mapping is incomplete')
    else if (.not. workspace_mapping_valid(workspace)) then
      call mapping_error(status, 'RHS workspace mapping is incomplete')
    else if (size(workspace%max_vert_cfl_tmp) < ctx%num_tiles .or. &
             size(workspace%max_horiz_cfl_tmp) < ctx%num_tiles) then
      call mapping_error(status, 'RHS tile CFL workspace is too small')
    else
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine validate_rhs_mapping

  logical function state_mapping_valid(views)
    type(wrf_core_views_type), intent(in) :: views

    state_mapping_valid = &
      associated(views%state%u_1) .and. associated(views%state%u_2) .and. &
      associated(views%state%v_1) .and. associated(views%state%v_2) .and. &
      associated(views%state%w_1) .and. associated(views%state%w_2) .and. &
      associated(views%state%t_1) .and. associated(views%state%t_2) .and. &
      associated(views%state%ph_1) .and. associated(views%state%ph_2) .and. &
      associated(views%state%mu_1) .and. associated(views%state%mu_2) .and. &
      associated(views%flux%ru) .and. associated(views%flux%rv) .and. &
      associated(views%flux%rw) .and. associated(views%flux%ww) .and. &
      associated(views%flux%mut) .and. associated(views%flux%muu) .and. &
      associated(views%flux%muv) .and. &
      associated(views%tendency%u_save) .and. &
      associated(views%tendency%v_save) .and. &
      associated(views%tendency%t_save)
  end function state_mapping_valid

  logical function domain_mapping_valid(views)
    type(wrf_core_views_type), intent(in) :: views

    domain_mapping_valid = &
      associated(views%diagnostic%p) .and. &
      associated(views%diagnostic%pb) .and. &
      associated(views%diagnostic%al) .and. &
      associated(views%diagnostic%alt) .and. &
      associated(views%diagnostic%phb) .and. &
      associated(views%diagnostic%php) .and. &
      associated(views%metric%c1h) .and. associated(views%metric%c2h) .and. &
      associated(views%metric%c1f) .and. associated(views%metric%c2f) .and. &
      associated(views%metric%fnm) .and. associated(views%metric%fnp) .and. &
      associated(views%metric%rdn) .and. associated(views%metric%rdnw) .and. &
      associated(views%metric%msfux) .and. &
      associated(views%metric%msfuy) .and. &
      associated(views%metric%msfvx) .and. &
      associated(views%metric%msfvx_inv) .and. &
      associated(views%metric%msfvy) .and. &
      associated(views%metric%msftx) .and. &
      associated(views%metric%msfty) .and. &
      associated(views%rhs%rthften) .and. &
      associated(views%rhs%h_diabatic) .and. &
      associated(views%rhs%t_init) .and. &
      associated(views%rhs%xkmh) .and. associated(views%rhs%xkhh) .and. &
      associated(views%rhs%mub) .and. associated(views%rhs%ht) .and. &
      associated(views%rhs%clat) .and. associated(views%rhs%f) .and. &
      associated(views%rhs%e) .and. associated(views%rhs%sina) .and. &
      associated(views%rhs%cosa) .and. &
      associated(views%rhs%u_base) .and. &
      associated(views%rhs%v_base) .and. &
      associated(views%rhs%t_base) .and. &
      associated(views%rhs%qv_base) .and. &
      associated(views%rhs%z_base)
  end function domain_mapping_valid

  logical function workspace_mapping_valid(workspace)
    type(wrf_core_workspace_type), intent(in) :: workspace

    workspace_mapping_valid = &
      associated(workspace%ru_tend) .and. &
      associated(workspace%rv_tend) .and. &
      associated(workspace%rw_tend) .and. &
      associated(workspace%ph_tend) .and. &
      associated(workspace%t_tend) .and. &
      associated(workspace%mu_tend) .and. &
      associated(workspace%ru_tendf) .and. &
      associated(workspace%rv_tendf) .and. &
      associated(workspace%rw_tendf) .and. &
      associated(workspace%ph_tendf) .and. &
      associated(workspace%t_tendf) .and. &
      associated(workspace%wwe) .and. associated(workspace%wwi) .and. &
      associated(workspace%w_save) .and. &
      associated(workspace%ph_save) .and. &
      associated(workspace%mu_save) .and. &
      associated(workspace%cqu) .and. associated(workspace%cqv) .and. &
      associated(workspace%cqw) .and. &
      associated(workspace%max_vert_cfl_tmp) .and. &
      associated(workspace%max_horiz_cfl_tmp)
  end function workspace_mapping_valid

  subroutine mapping_error(status, message)
    type(wrf_core_status_type), intent(out) :: status
    character(len=*), intent(in) :: message

    call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, message)
  end subroutine mapping_error

end module wrf_rhs_kernel

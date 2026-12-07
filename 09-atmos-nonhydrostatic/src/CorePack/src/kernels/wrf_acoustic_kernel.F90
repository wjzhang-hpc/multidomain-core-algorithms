module wrf_acoustic_kernel
  use module_small_step_em, only : calc_p_rho, advance_uv, advance_mu_t, advance_w
  use module_model_constants, only : t0
  use wrf_core_context, only : wrf_core_context_type
  use wrf_core_views, only : wrf_core_views_type
  use wrf_core_acoustic_workspace, only : &
       wrf_core_acoustic_workspace_type
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_NOT_INITIALIZED, &
                              WRF_CORE_ERR_NOT_IMPLEMENTED, &
                              wrf_core_status_set
  implicit none
  private

  public :: wrf_core_acoustic_calc_p_rho
  public :: wrf_core_acoustic_advance_uv
  public :: wrf_core_acoustic_advance_mu_t
  public :: wrf_core_acoustic_advance_w

contains

  subroutine wrf_core_acoustic_calc_p_rho(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_acoustic_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%initialized) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Acoustic context is not initialized')
      return
    else if (.not. views%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Acoustic views are not bound')
      return
    else if (.not. workspace%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Acoustic workspace is not bound')
      return
    else if (.not. associated(workspace%c2a) .or. &
             .not. associated(workspace%pm1)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'calc_p_rho workspace arrays are absent')
      return
    else if (.not. associated(views%diagnostic%al) .or. &
             .not. associated(views%diagnostic%p) .or. &
             .not. associated(views%state%ph_2) .or. &
             .not. associated(views%diagnostic%alt) .or. &
             .not. associated(views%state%t_2) .or. &
             .not. associated(views%tendency%t_save) .or. &
             .not. associated(views%state%mu_2) .or. &
             .not. associated(views%flux%muts) .or. &
             .not. associated(views%metric%znu)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'calc_p_rho domain views are absent')
      return
    end if

    ! Pointer-component actual arguments are aliased first so gfortran can
    ! pass the original WRF storage to explicit-shape dummies without copies.
    associate(a_al => views%diagnostic%al, &
              a_p => views%diagnostic%p, &
              a_ph => views%state%ph_2, &
              a_alt => views%diagnostic%alt, &
              a_t_2 => views%state%t_2, &
              a_t_save => views%tendency%t_save, &
              a_c2a => workspace%c2a, &
              a_pm1 => workspace%pm1, &
              a_mu => views%state%mu_2, &
              a_muts => views%flux%muts, &
              a_c1h => views%metric%c1h, &
              a_c2h => views%metric%c2h, &
              a_c1f => views%metric%c1f, &
              a_c2f => views%metric%c2f, &
              a_c3h => views%metric%c3h, &
              a_c4h => views%metric%c4h, &
              a_c3f => views%metric%c3f, &
              a_c4f => views%metric%c4f, &
              a_znu => views%metric%znu, &
              a_rdnw => views%metric%rdnw, &
              a_dnw => views%metric%dnw)
      call calc_p_rho(a_al, a_p, a_ph, a_alt, a_t_2, a_t_save, &
                      a_c2a, a_pm1, a_mu, a_muts, &
                      a_c1h, a_c2h, a_c1f, a_c2f, &
                      a_c3h, a_c4h, a_c3f, a_c4f, &
                      a_znu, t0, a_rdnw, a_dnw, ctx%smdiv, &
                      ctx%non_hydrostatic, ctx%acoustic_iteration, &
                      ctx%ids, ctx%ide, ctx%jds, ctx%jde, &
                      ctx%kds, ctx%kde, ctx%ims, ctx%ime, &
                      ctx%jms, ctx%jme, ctx%kms, ctx%kme, &
                      ctx%its, ctx%ite, ctx%jts, ctx%jte, &
                      ctx%kts, ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_acoustic_calc_p_rho

  subroutine wrf_core_acoustic_advance_uv(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_acoustic_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%initialized .or. .not. views%bound .or. &
        .not. workspace%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_uv CorePack mapping is not initialized')
      return
    else if (.not. associated(workspace%cqu) .or. &
             .not. associated(workspace%cqv) .or. &
             .not. associated(views%state%u_2) .or. &
             .not. associated(views%state%v_2) .or. &
             .not. associated(views%tendency%ru_tend) .or. &
             .not. associated(views%tendency%rv_tend) .or. &
             .not. associated(views%diagnostic%p) .or. &
             .not. associated(views%diagnostic%pb) .or. &
             .not. associated(views%state%ph_2) .or. &
             .not. associated(views%diagnostic%php) .or. &
             .not. associated(views%diagnostic%alt) .or. &
             .not. associated(views%diagnostic%al)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_uv arrays are absent')
      return
    end if

    associate(a_u => views%state%u_2, &
              a_ru_tend => views%tendency%ru_tend, &
              a_v => views%state%v_2, &
              a_rv_tend => views%tendency%rv_tend, &
              a_p => views%diagnostic%p, &
              a_pb => views%diagnostic%pb, &
              a_ph => views%state%ph_2, &
              a_php => views%diagnostic%php, &
              a_alt => views%diagnostic%alt, &
              a_al => views%diagnostic%al, &
              a_mu => views%state%mu_2, &
              a_muu => views%flux%muu, &
              a_cqu => workspace%cqu, &
              a_muv => views%flux%muv, &
              a_cqv => workspace%cqv, &
              a_mudf => views%flux%mudf, &
              a_c1h => views%metric%c1h, &
              a_c2h => views%metric%c2h, &
              a_c1f => views%metric%c1f, &
              a_c2f => views%metric%c2f, &
              a_c3h => views%metric%c3h, &
              a_c4h => views%metric%c4h, &
              a_c3f => views%metric%c3f, &
              a_c4f => views%metric%c4f, &
              a_msfux => views%metric%msfux, &
              a_msfuy => views%metric%msfuy, &
              a_msfvx => views%metric%msfvx, &
              a_msfvx_inv => views%metric%msfvx_inv, &
              a_msfvy => views%metric%msfvy, &
              a_fnm => views%metric%fnm, &
              a_fnp => views%metric%fnp, &
              a_rdnw => views%metric%rdnw)
      call advance_uv(a_u, a_ru_tend, a_v, a_rv_tend, &
                      a_p, a_pb, a_ph, a_php, a_alt, a_al, a_mu, &
                      a_muu, a_cqu, a_muv, a_cqv, a_mudf, &
                      a_c1h, a_c2h, a_c1f, a_c2f, &
                      a_c3h, a_c4h, a_c3f, a_c4f, &
                      a_msfux, a_msfuy, a_msfvx, &
                      a_msfvx_inv, a_msfvy, &
                      views%metric%rdx, views%metric%rdy, ctx%dts_rk, &
                      ctx%cf1, ctx%cf2, ctx%cf3, a_fnm, a_fnp, &
                      ctx%emdiv, a_rdnw, ctx%config, ctx%spec_zone, &
                      ctx%non_hydrostatic, ctx%top_lid, &
                      ctx%ids, ctx%ide, ctx%jds, ctx%jde, &
                      ctx%kds, ctx%kde, ctx%ims, ctx%ime, &
                      ctx%jms, ctx%jme, ctx%kms, ctx%kme, &
                      ctx%its, ctx%ite, ctx%jts, ctx%jte, &
                      ctx%kts, ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_acoustic_advance_uv

  subroutine wrf_core_acoustic_advance_mu_t(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_acoustic_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%initialized .or. .not. views%bound .or. &
        .not. workspace%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_mu_t CorePack mapping is not initialized')
      return
    else if (.not. associated(workspace%ww1) .or. &
             .not. associated(workspace%t_2save) .or. &
             .not. associated(workspace%muave) .or. &
             .not. associated(workspace%t_tend) .or. &
             .not. associated(workspace%mu_tend) .or. &
             .not. associated(views%flux%ww) .or. &
             .not. associated(views%state%u_2) .or. &
             .not. associated(views%tendency%u_save) .or. &
             .not. associated(views%state%v_2) .or. &
             .not. associated(views%tendency%v_save) .or. &
             .not. associated(views%state%mu_2) .or. &
             .not. associated(views%flux%mut) .or. &
             .not. associated(views%flux%muts) .or. &
             .not. associated(views%flux%muu) .or. &
             .not. associated(views%flux%muv) .or. &
             .not. associated(views%flux%mudf) .or. &
             .not. associated(views%flux%ru_m) .or. &
             .not. associated(views%flux%rv_m) .or. &
             .not. associated(views%flux%ww_m) .or. &
             .not. associated(views%state%t_2) .or. &
             .not. associated(views%tendency%t_save)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_mu_t state/workspace arrays are absent')
      return
    else if (.not. associated(views%metric%c1h) .or. &
             .not. associated(views%metric%c2h) .or. &
             .not. associated(views%metric%c1f) .or. &
             .not. associated(views%metric%c2f) .or. &
             .not. associated(views%metric%c3h) .or. &
             .not. associated(views%metric%c4h) .or. &
             .not. associated(views%metric%c3f) .or. &
             .not. associated(views%metric%c4f) .or. &
             .not. associated(views%metric%dnw) .or. &
             .not. associated(views%metric%fnm) .or. &
             .not. associated(views%metric%fnp) .or. &
             .not. associated(views%metric%rdnw) .or. &
             .not. associated(views%metric%msfux) .or. &
             .not. associated(views%metric%msfuy) .or. &
             .not. associated(views%metric%msfvx) .or. &
             .not. associated(views%metric%msfvx_inv) .or. &
             .not. associated(views%metric%msfvy) .or. &
             .not. associated(views%metric%msftx) .or. &
             .not. associated(views%metric%msfty)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_mu_t metric arrays are absent')
      return
    end if

    associate(a_ww => views%flux%ww, &
              a_ww1 => workspace%ww1, &
              a_u => views%state%u_2, &
              a_u_save => views%tendency%u_save, &
              a_v => views%state%v_2, &
              a_v_save => views%tendency%v_save, &
              a_mu => views%state%mu_2, &
              a_mut => views%flux%mut, &
              a_muave => workspace%muave, &
              a_muts => views%flux%muts, &
              a_muu => views%flux%muu, &
              a_muv => views%flux%muv, &
              a_mudf => views%flux%mudf, &
              a_c1h => views%metric%c1h, &
              a_c2h => views%metric%c2h, &
              a_c1f => views%metric%c1f, &
              a_c2f => views%metric%c2f, &
              a_c3h => views%metric%c3h, &
              a_c4h => views%metric%c4h, &
              a_c3f => views%metric%c3f, &
              a_c4f => views%metric%c4f, &
              a_ru_m => views%flux%ru_m, &
              a_rv_m => views%flux%rv_m, &
              a_ww_m => views%flux%ww_m, &
              a_t => views%state%t_2, &
              a_t_save => views%tendency%t_save, &
              a_t_2save => workspace%t_2save, &
              a_t_tend => workspace%t_tend, &
              a_mu_tend => workspace%mu_tend, &
              a_dnw => views%metric%dnw, &
              a_fnm => views%metric%fnm, &
              a_fnp => views%metric%fnp, &
              a_rdnw => views%metric%rdnw, &
              a_msfux => views%metric%msfux, &
              a_msfuy => views%metric%msfuy, &
              a_msfvx => views%metric%msfvx, &
              a_msfvx_inv => views%metric%msfvx_inv, &
              a_msfvy => views%metric%msfvy, &
              a_msftx => views%metric%msftx, &
              a_msfty => views%metric%msfty)
      call advance_mu_t(a_ww, a_ww1, a_u, a_u_save, a_v, a_v_save, &
                        a_mu, a_mut, a_muave, a_muts, a_muu, a_muv, &
                        a_mudf, a_c1h, a_c2h, a_c1f, a_c2f, &
                        a_c3h, a_c4h, a_c3f, a_c4f, &
                        a_ru_m, a_rv_m, a_ww_m, a_t, a_t_save, &
                        a_t_2save, a_t_tend, a_mu_tend, &
                        views%metric%rdx, views%metric%rdy, &
                        ctx%dts_rk, ctx%epssm, a_dnw, a_fnm, a_fnp, a_rdnw, &
                        a_msfux, a_msfuy, a_msfvx, a_msfvx_inv, &
                        a_msfvy, a_msftx, a_msfty, &
                        ctx%acoustic_iteration, ctx%config, &
                        ctx%ids, ctx%ide, ctx%jds, ctx%jde, &
                        ctx%kds, ctx%kde, ctx%ims, ctx%ime, &
                        ctx%jms, ctx%jme, ctx%kms, ctx%kme, &
                        ctx%its, ctx%ite, ctx%jts, ctx%jte, &
                        ctx%kts, ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_acoustic_advance_mu_t

  subroutine wrf_core_acoustic_advance_w(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_acoustic_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%initialized .or. .not. views%bound .or. &
        .not. workspace%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_w CorePack mapping is not initialized')
      return
    else if (.not. associated(workspace%rw_tend) .or. &
             .not. associated(workspace%w_save) .or. &
             .not. associated(workspace%ph_save) .or. &
             .not. associated(workspace%ph_tend) .or. &
             .not. associated(workspace%cqw) .or. &
             .not. associated(workspace%muave) .or. &
             .not. associated(workspace%t_2save) .or. &
             .not. associated(workspace%c2a) .or. &
             .not. associated(workspace%a) .or. &
             .not. associated(workspace%alpha) .or. &
             .not. associated(workspace%gamma)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_w workspace arrays are absent')
      return
    else if (.not. associated(views%state%w_2) .or. &
             .not. associated(views%flux%ww) .or. &
             .not. associated(views%state%u_2) .or. &
             .not. associated(views%state%v_2) .or. &
             .not. associated(views%state%mu_2) .or. &
             .not. associated(views%flux%mut) .or. &
             .not. associated(views%flux%muts) .or. &
             .not. associated(views%state%t_2) .or. &
             .not. associated(views%tendency%t_save) .or. &
             .not. associated(views%state%ph_2) .or. &
             .not. associated(views%diagnostic%phb) .or. &
             .not. associated(views%rhs%ht) .or. &
             .not. associated(views%diagnostic%alt) .or. &
             .not. associated(views%diagnostic%alb)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_w domain arrays are absent')
      return
    else if (.not. associated(views%metric%c1h) .or. &
             .not. associated(views%metric%c2h) .or. &
             .not. associated(views%metric%c1f) .or. &
             .not. associated(views%metric%c2f) .or. &
             .not. associated(views%metric%c3h) .or. &
             .not. associated(views%metric%c4h) .or. &
             .not. associated(views%metric%c3f) .or. &
             .not. associated(views%metric%c4f) .or. &
             .not. associated(views%metric%dnw) .or. &
             .not. associated(views%metric%fnm) .or. &
             .not. associated(views%metric%fnp) .or. &
             .not. associated(views%metric%rdnw) .or. &
             .not. associated(views%metric%rdn) .or. &
             .not. associated(views%metric%msftx) .or. &
             .not. associated(views%metric%msfty)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'advance_w metric arrays are absent')
      return
    end if

    associate(a_w => views%state%w_2, &
              a_rw_tend => workspace%rw_tend, &
              a_ww => views%flux%ww, &
              a_w_save => workspace%w_save, &
              a_u => views%state%u_2, &
              a_v => views%state%v_2, &
              a_mu => views%state%mu_2, &
              a_mut => views%flux%mut, &
              a_muave => workspace%muave, &
              a_muts => views%flux%muts, &
              a_c1h => views%metric%c1h, &
              a_c2h => views%metric%c2h, &
              a_c1f => views%metric%c1f, &
              a_c2f => views%metric%c2f, &
              a_c3h => views%metric%c3h, &
              a_c4h => views%metric%c4h, &
              a_c3f => views%metric%c3f, &
              a_c4f => views%metric%c4f, &
              a_t_2save => workspace%t_2save, &
              a_t => views%state%t_2, &
              a_t_save => views%tendency%t_save, &
              a_ph => views%state%ph_2, &
              a_ph_save => workspace%ph_save, &
              a_phb => views%diagnostic%phb, &
              a_ph_tend => workspace%ph_tend, &
              a_ht => views%rhs%ht, &
              a_c2a => workspace%c2a, &
              a_cqw => workspace%cqw, &
              a_alt => views%diagnostic%alt, &
              a_alb => views%diagnostic%alb, &
              a_a => workspace%a, &
              a_alpha => workspace%alpha, &
              a_gamma => workspace%gamma, &
              a_dnw => views%metric%dnw, &
              a_fnm => views%metric%fnm, &
              a_fnp => views%metric%fnp, &
              a_rdnw => views%metric%rdnw, &
              a_rdn => views%metric%rdn, &
              a_msftx => views%metric%msftx, &
              a_msfty => views%metric%msfty)
      call advance_w(a_w, a_rw_tend, a_ww, a_w_save, a_u, a_v, &
                     a_mu, a_mut, a_muave, a_muts, &
                     a_c1h, a_c2h, a_c1f, a_c2f, &
                     a_c3h, a_c4h, a_c3f, a_c4f, &
                     a_t_2save, a_t, a_t_save, &
                     a_ph, a_ph_save, a_phb, a_ph_tend, &
                     a_ht, a_c2a, a_cqw, a_alt, a_alb, &
                     a_a, a_alpha, a_gamma, &
                     views%metric%rdx, views%metric%rdy, &
                     ctx%dts_rk, t0, ctx%epssm, &
                     a_dnw, a_fnm, a_fnp, a_rdnw, a_rdn, &
                     ctx%cf1, ctx%cf2, ctx%cf3, a_msftx, a_msfty, &
                     ctx%config, ctx%top_lid, &
                     ctx%ids, ctx%ide, ctx%jds, ctx%jde, &
                     ctx%kds, ctx%kde, ctx%ims, ctx%ime, &
                     ctx%jms, ctx%jme, ctx%kms, ctx%kme, &
                     ctx%its, ctx%ite, ctx%jts, ctx%jte, &
                     ctx%kts, ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_acoustic_advance_w

end module wrf_acoustic_kernel

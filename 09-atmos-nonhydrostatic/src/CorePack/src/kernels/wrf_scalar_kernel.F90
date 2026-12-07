module wrf_scalar_kernel
  use module_em, only : rk_scalar_tend, rk_update_scalar, &
                        rk_update_scalar_pd
  use wrf_core_context, only : wrf_core_context_type
  use wrf_core_views, only : wrf_core_views_type, &
                             wrf_core_scalar_view_type
  use wrf_core_scalar_views, only : wrf_core_current_scalar_view_type, &
                                    wrf_core_current_scalar_view_validate
  use wrf_core_scalar_workspace, only : wrf_core_scalar_workspace_type, &
                                        wrf_core_scalar_workspace_validate
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_NOT_INITIALIZED, &
                              WRF_CORE_ERR_NOT_IMPLEMENTED, &
                              wrf_core_status_set
  implicit none
  private

  public :: wrf_core_scalar_kernel
  public :: wrf_core_scalar_pd_preupdate
  public :: wrf_core_scalar_tendency
  public :: wrf_core_scalar_update

contains

  subroutine wrf_core_scalar_pd_preupdate( &
       ctx, views, current, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_current_scalar_view_type), intent(inout) :: current
    type(wrf_core_scalar_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    call validate_scalar_mapping(ctx, views, current, workspace, status)
    if (status%code /= WRF_CORE_SUCCESS) return

    if (.not. associated(views%metric%c1h) .or. &
        .not. associated(views%metric%c2h) .or. &
        .not. associated(views%state%mu_1) .or. &
        .not. associated(views%rhs%mub)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Scalar PD preupdate domain arrays are absent')
      return
    end if

    ! The borrowed current view is the complete contiguous moist_old species
    ! slab.  Associate names plus the first element preserve the original
    ! explicit rank-4 sequence association without an array temporary.
    associate(a_scalar => current%field, &
              a_scalar_tend => workspace%scalar_tend, &
              a_c1h => views%metric%c1h, &
              a_c2h => views%metric%c2h, &
              a_mu_old => views%state%mu_1, &
              a_mu_base => views%rhs%mub)
      call rk_update_scalar_pd( &
           scs=current%species_index, sce=current%species_index, &
           scalar=a_scalar(ctx%ims,ctx%kms,ctx%jms), &
           sc_tend=a_scalar_tend(ctx%ims,ctx%kms,ctx%jms), &
           c1=a_c1h(ctx%kms), c2=a_c2h(ctx%kms), &
           mu_old=a_mu_old(ctx%ims,ctx%jms), &
           mu_new=a_mu_old(ctx%ims,ctx%jms), &
           mu_base=a_mu_base(ctx%ims,ctx%jms), &
           rk_step=ctx%rk_step, dt=ctx%dt_rk, spec_zone=ctx%spec_zone, &
           config_flags=ctx%config, &
           ids=ctx%ids, ide=ctx%ide, jds=ctx%jds, jde=ctx%jde, &
           kds=ctx%kds, kde=ctx%kde, &
           ims=ctx%ims, ime=ctx%ime, jms=ctx%jms, jme=ctx%jme, &
           kms=ctx%kms, kme=ctx%kme, &
           its=ctx%its, ite=ctx%ite, jts=ctx%jts, jte=ctx%jte, &
           kts=ctx%kts, kte=ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_scalar_pd_preupdate

  subroutine wrf_core_scalar_tendency( &
       ctx, views, current, workspace, adv_opt, tenddec, &
       mix2_off, mix6_off, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_current_scalar_view_type), intent(inout) :: current
    type(wrf_core_scalar_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: adv_opt
    logical, intent(in) :: tenddec, mix2_off, mix6_off
    type(wrf_core_status_type), intent(out) :: status

    call validate_scalar_mapping(ctx, views, current, workspace, status)
    if (status%code /= WRF_CORE_SUCCESS) return

    if (.not. associated(views%flux%ru_m) .or. &
        .not. associated(views%flux%rv_m) .or. &
        .not. associated(views%flux%ww_m) .or. &
        .not. associated(views%state%u_1) .or. &
        .not. associated(views%state%v_1) .or. &
        .not. associated(views%flux%muts) .or. &
        .not. associated(views%rhs%mub) .or. &
        .not. associated(views%state%mu_1) .or. &
        .not. associated(views%metric%c1h) .or. &
        .not. associated(views%metric%c2h) .or. &
        .not. associated(views%metric%c1f) .or. &
        .not. associated(views%metric%c2f) .or. &
        .not. associated(views%diagnostic%alt) .or. &
        .not. associated(views%rhs%qv_base) .or. &
        .not. associated(views%metric%fnm) .or. &
        .not. associated(views%metric%fnp) .or. &
        .not. associated(views%metric%msfux) .or. &
        .not. associated(views%metric%msfuy) .or. &
        .not. associated(views%metric%msfvx) .or. &
        .not. associated(views%metric%msfvx_inv) .or. &
        .not. associated(views%metric%msfvy) .or. &
        .not. associated(views%metric%msftx) .or. &
        .not. associated(views%metric%msfty) .or. &
        .not. associated(views%metric%rdn) .or. &
        .not. associated(views%metric%rdnw) .or. &
        .not. associated(views%rhs%xkhh) .or. &
        .not. associated(views%diagnostic%phb) .or. &
        .not. associated(views%state%ph_2)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Scalar tendency domain arrays are absent')
      return
    end if

    ! The original routine accepts rank-4 scalar species arrays.  A current
    ! species view is one complete, contiguous (i,k,j) slab; passing its first
    ! element with scs=sce preserves solve_em's sequence association exactly.
    associate(a_scalar => current%field, &
              a_scalar_old => workspace%scalar_old, &
              a_scalar_tend => workspace%scalar_tend, &
              a_advect_tend => workspace%advect_tend, &
              a_h_tendency => workspace%h_tendency, &
              a_z_tendency => workspace%z_tendency, &
              a_rqvften => workspace%rqvften, &
              a_wwe => workspace%wwe, a_wwi => workspace%wwi, &
              a_ru => views%flux%ru_m, a_rv => views%flux%rv_m, &
              a_ww => views%flux%ww_m, &
              a_u_old => views%state%u_1, a_v_old => views%state%v_1, &
              a_mut => views%flux%muts, a_mub => views%rhs%mub, &
              a_mu_old => views%state%mu_1, &
              a_c1h => views%metric%c1h, a_c2h => views%metric%c2h, &
              a_c1f => views%metric%c1f, a_c2f => views%metric%c2f, &
              a_alt => views%diagnostic%alt, &
              a_base => views%rhs%qv_base, &
              a_fnm => views%metric%fnm, a_fnp => views%metric%fnp, &
              a_msfux => views%metric%msfux, &
              a_msfuy => views%metric%msfuy, &
              a_msfvx => views%metric%msfvx, &
              a_msfvx_inv => views%metric%msfvx_inv, &
              a_msfvy => views%metric%msfvy, &
              a_msftx => views%metric%msftx, &
              a_msfty => views%metric%msfty, &
              a_rdn => views%metric%rdn, a_rdnw => views%metric%rdnw, &
              a_xkmhd => views%rhs%xkhh, &
              a_phb => views%diagnostic%phb, a_ph => views%state%ph_2)
      call rk_scalar_tend( &
           scs=current%species_index, sce=current%species_index, &
           config_flags=ctx%config, tenddec=tenddec, &
           rk_step=ctx%rk_step, dt_step=ctx%dt_rk, &
           ru=a_ru(ctx%ims,ctx%kms,ctx%jms), &
           rv=a_rv(ctx%ims,ctx%kms,ctx%jms), &
           ww=a_ww(ctx%ims,ctx%kms,ctx%jms), &
           wwE=a_wwe(ctx%ims,ctx%kms,ctx%jms), &
           wwI=a_wwi(ctx%ims,ctx%kms,ctx%jms), &
           u_old=a_u_old(ctx%ims,ctx%kms,ctx%jms), &
           v_old=a_v_old(ctx%ims,ctx%kms,ctx%jms), &
           mut=a_mut(ctx%ims,ctx%jms), mub=a_mub(ctx%ims,ctx%jms), &
           mu_old=a_mu_old(ctx%ims,ctx%jms), &
           c1h=a_c1h(ctx%kms), c2h=a_c2h(ctx%kms), &
           c1f=a_c1f(ctx%kms), c2f=a_c2f(ctx%kms), &
           alt=a_alt(ctx%ims,ctx%kms,ctx%jms), &
           scalar_old=a_scalar_old(ctx%ims,ctx%kms,ctx%jms), &
           scalar=a_scalar(ctx%ims,ctx%kms,ctx%jms), &
           scalar_tends=a_scalar_tend(ctx%ims,ctx%kms,ctx%jms), &
           advect_tend=a_advect_tend(ctx%ims,ctx%kms,ctx%jms), &
           h_tendency=a_h_tendency(ctx%ims,ctx%kms,ctx%jms), &
           z_tendency=a_z_tendency(ctx%ims,ctx%kms,ctx%jms), &
           RQVFTEN=a_rqvften(ctx%ims,ctx%kms,ctx%jms), &
           base=a_base(ctx%kms), &
           moist_step=current%moist_step, &
           fnm=a_fnm(ctx%kms), fnp=a_fnp(ctx%kms), &
           msfux=a_msfux(ctx%ims,ctx%jms), &
           msfuy=a_msfuy(ctx%ims,ctx%jms), &
           msfvx=a_msfvx(ctx%ims,ctx%jms), &
           msfvx_inv=a_msfvx_inv(ctx%ims,ctx%jms), &
           msfvy=a_msfvy(ctx%ims,ctx%jms), &
           msftx=a_msftx(ctx%ims,ctx%jms), &
           msfty=a_msfty(ctx%ims,ctx%jms), &
           rdx=views%metric%rdx, rdy=views%metric%rdy, &
           rdn=a_rdn(ctx%kms), rdnw=a_rdnw(ctx%kms), &
           khdif=ctx%khdif, kvdif=ctx%kvdif, &
           xkmhd=a_xkmhd(ctx%ims,ctx%kms,ctx%jms), &
           diff_6th_opt=ctx%diff_6th_opt, &
           diff_6th_factor=ctx%diff_6th_factor, adv_opt=adv_opt, &
           phb=a_phb(ctx%ims,ctx%kms,ctx%jms), &
           ph=a_ph(ctx%ims,ctx%kms,ctx%jms), &
           mix2_off=mix2_off, mix6_off=mix6_off, &
           ids=ctx%ids, ide=ctx%ide, jds=ctx%jds, jde=ctx%jde, &
           kds=ctx%kds, kde=ctx%kde, &
           ims=ctx%ims, ime=ctx%ime, jms=ctx%jms, jme=ctx%jme, &
           kms=ctx%kms, kme=ctx%kme, &
           its=ctx%its, ite=ctx%ite, jts=ctx%jts, jte=ctx%jte, &
           kts=ctx%kts, kte=ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_scalar_tendency

  subroutine wrf_core_scalar_update( &
       ctx, views, current, workspace, tenddec, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_current_scalar_view_type), intent(inout) :: current
    type(wrf_core_scalar_workspace_type), intent(inout) :: workspace
    logical, intent(in) :: tenddec
    type(wrf_core_status_type), intent(out) :: status

    call validate_scalar_mapping(ctx, views, current, workspace, status)
    if (status%code /= WRF_CORE_SUCCESS) return

    if (.not. associated(views%metric%msftx) .or. &
        .not. associated(views%metric%msfty) .or. &
        .not. associated(views%metric%c1h) .or. &
        .not. associated(views%metric%c2h) .or. &
        .not. associated(views%state%mu_1) .or. &
        .not. associated(views%state%mu_2) .or. &
        .not. associated(views%rhs%mub)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Scalar update domain arrays are absent')
      return
    end if

    ! The original routine declares scalar_1/scalar_2/sc_tend as rank-4
    ! explicit-shape arrays over scs:sce.  The borrowed view is one full,
    ! contiguous (i,k,j) species slab, so pass its first element exactly as
    ! solve_em does and retain standard sequence association without a copy.
    associate(a_scalar => current%field, &
              a_scalar_old => workspace%scalar_old, &
              a_scalar_tend => workspace%scalar_tend, &
              a_advect_tend => workspace%advect_tend, &
              a_h_tendency => workspace%h_tendency, &
              a_z_tendency => workspace%z_tendency, &
              a_msftx => views%metric%msftx, &
              a_msfty => views%metric%msfty, &
              a_c1h => views%metric%c1h, &
              a_c2h => views%metric%c2h, &
              a_mu_old => views%state%mu_1, &
              a_mu_new => views%state%mu_2, &
              a_mu_base => views%rhs%mub)
      call rk_update_scalar( &
           scs=current%species_index, sce=current%species_index, &
           scalar_1=a_scalar_old(ctx%ims,ctx%kms,ctx%jms), &
           scalar_2=a_scalar(ctx%ims,ctx%kms,ctx%jms), &
           sc_tend=a_scalar_tend(ctx%ims,ctx%kms,ctx%jms), &
           advect_tend=a_advect_tend, &
           h_tendency=a_h_tendency, z_tendency=a_z_tendency, &
           msftx=a_msftx, msfty=a_msfty, c1=a_c1h, c2=a_c2h, &
           mu_old=a_mu_old, mu_new=a_mu_new, mu_base=a_mu_base, &
           rk_step=ctx%rk_step, dt=ctx%dt_rk, spec_zone=ctx%spec_zone, &
           config_flags=ctx%config, tenddec=tenddec, &
           ids=ctx%ids, ide=ctx%ide, jds=ctx%jds, jde=ctx%jde, &
           kds=ctx%kds, kde=ctx%kde, &
           ims=ctx%ims, ime=ctx%ime, jms=ctx%jms, jme=ctx%jme, &
           kms=ctx%kms, kme=ctx%kme, &
           its=ctx%its, ite=ctx%ite, jts=ctx%jts, jte=ctx%jte, &
           kts=ctx%kts, kte=ctx%kte)
    end associate

    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_scalar_update

  subroutine validate_scalar_mapping(ctx, views, current, workspace, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(in) :: views
    type(wrf_core_current_scalar_view_type), intent(in) :: current
    type(wrf_core_scalar_workspace_type), intent(in) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%initialized .or. .not. views%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Scalar Context/View mapping is not initialized')
      return
    end if

    call wrf_core_current_scalar_view_validate(current, status)
    if (status%code /= WRF_CORE_SUCCESS) return
    call wrf_core_scalar_workspace_validate(workspace, status)
  end subroutine validate_scalar_mapping

  subroutine wrf_core_scalar_kernel(ctx, views, scalars, moist_step, &
                                    adv_opt, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_scalar_view_type), intent(inout) :: scalars
    logical, intent(in) :: moist_step
    integer, intent(in) :: adv_opt
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_status_set(status, WRF_CORE_ERR_NOT_IMPLEMENTED, &
                             'Scalar update kernel is not implemented')
  end subroutine wrf_core_scalar_kernel

end module wrf_scalar_kernel

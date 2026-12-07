module roms_barotropic_services
  use barotropic_kinds,only:rk,ik
  use barotropic_context,only:barotropic_context_type
  use barotropic_views,only:barotropic_grid_view_type,barotropic_state_view_type,barotropic_coupling_view_type
  use barotropic_status,only:barotropic_status_type
  use barotropic_service_api,only:barotropic_services_type,BARO_RHO_POINT,BARO_U_POINT,BARO_V_POINT
  use wetdry_mod,only:wetdry_tile
  use mod_param,only:iNLM
  use exchange_2d_mod,only:exchange_r2d_tile,exchange_u2d_tile,exchange_v2d_tile
  use mp_exchange_mod,only:mp_exchange2d
  use obc_volcons_mod,only:obc_flux_tile,set_DUV_bc_tile
  use u2dbc_mod,only:u2dbc_tile
  use v2dbc_mod,only:v2dbc_tile
  use zetabc_mod,only:zetabc_tile
  implicit none
  private
  public::barotropic_services_use_roms
contains
  subroutine barotropic_services_use_roms(services)
    type(barotropic_services_type),intent(out)::services
    services%update_wetdry=>roms_update_wetdry
    services%exchange_2d=>roms_exchange_2d
    services%mp_exchange_2d=>roms_mp_exchange_2d
    services%apply_zeta_boundary=>roms_zeta_boundary
    services%apply_u_boundary=>roms_u_boundary
    services%apply_v_boundary=>roms_v_boundary
    services%set_duv_boundary_flux=>roms_set_duv
    services%apply_obc_volume_flux=>roms_obc_flux
  end subroutine
  subroutine roms_exchange_2d(ctx,lbi,ubi,lbj,ubj,field,location,status)
    type(barotropic_context_type),intent(in)::ctx
    integer(ik),intent(in)::lbi,ubi,lbj,ubj
    real(rk),intent(inout),contiguous::field(:,:)
    integer(ik),intent(in)::location
    type(barotropic_status_type),intent(inout)::status
    select case(location)
    case(BARO_RHO_POINT);call exchange_r2d_tile(ctx%grid_id,ctx%tile_id,lbi,ubi,lbj,ubj,field)
    case(BARO_U_POINT);call exchange_u2d_tile(ctx%grid_id,ctx%tile_id,lbi,ubi,lbj,ubj,field)
    case(BARO_V_POINT);call exchange_v2d_tile(ctx%grid_id,ctx%tile_id,lbi,ubi,lbj,ubj,field)
    end select
  end subroutine
  subroutine roms_mp_exchange_2d(ctx,lbi,ubi,lbj,ubj,field1,field2,field3,status)
    type(barotropic_context_type),intent(in)::ctx
    integer(ik),intent(in)::lbi,ubi,lbj,ubj
    real(rk),intent(inout),contiguous::field1(:,:)
    real(rk),intent(inout),contiguous,optional::field2(:,:),field3(:,:)
    type(barotropic_status_type),intent(inout)::status
    integer::nvar
    nvar=1;if(present(field2))nvar=2;if(present(field3))nvar=3
    if(nvar==3)then
      call mp_exchange2d(ctx%grid_id,ctx%tile_id,iNLM,nvar,lbi,ubi,lbj,ubj, &
        ctx%nghost,ctx%ew_periodic,ctx%ns_periodic,field1,field2,field3)
    else if(nvar==2)then
      call mp_exchange2d(ctx%grid_id,ctx%tile_id,iNLM,nvar,lbi,ubi,lbj,ubj, &
        ctx%nghost,ctx%ew_periodic,ctx%ns_periodic,field1,field2)
    else
      call mp_exchange2d(ctx%grid_id,ctx%tile_id,iNLM,nvar,lbi,ubi,lbj,ubj, &
        ctx%nghost,ctx%ew_periodic,ctx%ns_periodic,field1)
    end if
  end subroutine
  subroutine roms_zeta_boundary(ctx,zeta,status)
    type(barotropic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::zeta(:,:,:)
    type(barotropic_status_type),intent(inout)::status
    call zetabc_tile(ctx%grid_id,ctx%tile_id,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s, &
      ctx%krhs,ctx%kstp,ctx%knew,zeta)
  end subroutine
  subroutine roms_u_boundary(ctx,ubar,vbar,zeta,status)
    type(barotropic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:),zeta(:,:,:)
    type(barotropic_status_type),intent(inout)::status
    call u2dbc_tile(ctx%grid_id,ctx%tile_id,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s, &
      ctx%krhs,ctx%kstp,ctx%knew,ubar,vbar,zeta)
  end subroutine
  subroutine roms_v_boundary(ctx,ubar,vbar,zeta,status)
    type(barotropic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:),zeta(:,:,:)
    type(barotropic_status_type),intent(inout)::status
    call v2dbc_tile(ctx%grid_id,ctx%tile_id,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s, &
      ctx%krhs,ctx%kstp,ctx%knew,ubar,vbar,zeta)
  end subroutine
  subroutine roms_set_duv(ctx,grid,state,drhs,duon,dvom,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(in)::state
    real(rk),intent(in),contiguous::drhs(:,:)
    real(rk),intent(inout),contiguous::duon(:,:),dvom(:,:)
    type(barotropic_status_type),intent(inout)::status
    call set_DUV_bc_tile(ctx%grid_id,ctx%tile_id,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s,ctx%krhs, &
      grid%umask,grid%vmask,grid%om_v,grid%on_u,state%ubar,state%vbar,drhs,duon,dvom)
  end subroutine
  subroutine roms_obc_flux(ctx,grid,state,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state
    type(barotropic_status_type),intent(inout)::status
    call obc_flux_tile(ctx%grid_id,ctx%tile_id,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s,ctx%knew, &
      grid%umask,grid%vmask,grid%h,grid%om_v,grid%on_u,state%ubar,state%vbar,state%zeta)
  end subroutine
  subroutine roms_update_wetdry(ctx,grid,state,coupling,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state
    type(barotropic_coupling_view_type),intent(inout)::coupling
    type(barotropic_status_type),intent(inout)::status
    call wetdry_tile(ctx%grid_id,ctx%tile_id,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s, &
      grid%pmask,grid%rmask,grid%umask,grid%vmask,grid%h,state%zeta(:,:,ctx%kstp), &
      coupling%du_avg1,coupling%dv_avg1,grid%rmask_wet_avg, &
      grid%pmask_wet,grid%pmask_full,grid%rmask_wet,grid%rmask_full, &
      grid%umask_wet,grid%umask_full,grid%vmask_wet,grid%vmask_full)
    call status%clear()
  end subroutine
end module roms_barotropic_services

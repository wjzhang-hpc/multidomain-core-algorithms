module roms_baroclinic_services
  use baroclinic_kinds,only:rk,ik
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_service_api,only:baroclinic_services_type
  use baroclinic_status,only:baroclinic_status_type,BCL_UNSUPPORTED_CONFIG
  use mod_param,only:N,NT,NghostPoints,iNLM
  use mod_ocean,only:OCEAN
  use mod_scalars,only:EWperiodic,NSperiodic,LtracerCLM,LnudgeTCLM
  use exchange_2d_mod,only:exchange_r2d_tile,exchange_u2d_tile,exchange_v2d_tile
  use exchange_3d_mod,only:exchange_r3d_tile,exchange_u3d_tile,exchange_v3d_tile
  use mp_exchange_mod,only:mp_exchange2d,mp_exchange3d,mp_exchange4d
  use u3dbc_mod,only:u3dbc_tile
  use v3dbc_mod,only:v3dbc_tile
  use t3dbc_mod,only:t3dbc_tile
  implicit none
  private
  public::baroclinic_services_use_roms
contains
  subroutine baroclinic_services_use_roms(services)
    type(baroclinic_services_type),intent(out)::services
    services%periodic_3d=>roms_periodic_3d
    services%exchange_2d=>roms_exchange_2d;services%exchange_3d=>roms_exchange_3d
    services%exchange_4d=>roms_exchange_4d;services%apply_boundary_3d=>roms_legacy_boundary
    services%apply_momentum_boundaries=>roms_momentum_boundaries
    services%apply_tracer_boundary=>roms_tracer_boundary
    services%exchange_momentum=>roms_exchange_momentum
    services%exchange_tracers=>roms_exchange_tracers
  end subroutine
  subroutine roms_legacy_boundary(ctx,field,location,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::field(:,:,:)
    integer(ik),intent(in)::location;type(baroclinic_status_type),intent(inout)::status
    call status%set(BCL_UNSUPPORTED_CONFIG,'legacy slice boundary is not valid for ROMS backend')
  end subroutine
  subroutine roms_momentum_boundaries(ctx,u,v,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::u(:,:,:,:),v(:,:,:,:)
    type(baroclinic_status_type),intent(inout)::status
    integer::ng,tile
    ng=ctx%grid_id;tile=ctx%tile_id
    call u3dbc_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,N(ng), &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s,ctx%nstp,ctx%nnew,u)
    call v3dbc_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,N(ng), &
      ctx%bounds%imin_s,ctx%bounds%imax_s,ctx%bounds%jmin_s,ctx%bounds%jmax_s,ctx%nstp,ctx%nnew,v)
    call status%clear()
  end subroutine
  subroutine roms_tracer_boundary(ctx,field,tracer_index,time_index,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::field(:,:,:,:,:)
    integer(ik),intent(in)::tracer_index,time_index
    type(baroclinic_status_type),intent(inout)::status
    integer::ng,tile,ic,it
    ng=ctx%grid_id;tile=ctx%tile_id;ic=0
    do it=1,tracer_index
      if(LtracerCLM(it,ng).and.LnudgeTCLM(it,ng))ic=ic+1
    end do
    call t3dbc_tile(ng,tile,tracer_index,ic,ctx%bounds%lbi,ctx%bounds%ubi, &
      ctx%bounds%lbj,ctx%bounds%ubj,N(ng),NT(ng),ctx%bounds%imin_s,ctx%bounds%imax_s, &
      ctx%bounds%jmin_s,ctx%bounds%jmax_s,ctx%nstp,time_index,field)
    call status%clear()
  end subroutine
  subroutine roms_periodic_3d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::field(:,:,:)
    type(baroclinic_status_type),intent(inout)::status
    integer::ng,tile
    ng=ctx%grid_id;tile=ctx%tile_id
    if(EWperiodic(ng).or.NSperiodic(ng))call exchange_r3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi, &
      ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),field)
    call status%clear()
  end subroutine
  subroutine roms_exchange_2d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:)
    type(baroclinic_status_type),intent(inout)::status;integer::ng,tile
    ng=ctx%grid_id;tile=ctx%tile_id
    if(EWperiodic(ng).or.NSperiodic(ng))call exchange_r2d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi, &
      ctx%bounds%lbj,ctx%bounds%ubj,field)
    call mp_exchange2d(ng,tile,iNLM,1,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      NghostPoints,EWperiodic(ng),NSperiodic(ng),field)
    call status%clear()
  end subroutine
  subroutine roms_exchange_3d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:,:)
    type(baroclinic_status_type),intent(inout)::status;integer::ng,tile
    ng=ctx%grid_id;tile=ctx%tile_id
    call mp_exchange3d(ng,tile,iNLM,1,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      1,N(ng),NghostPoints,EWperiodic(ng),NSperiodic(ng),field)
    call status%clear()
  end subroutine
  subroutine roms_exchange_4d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::field(:,:,:,:)
    type(baroclinic_status_type),intent(inout)::status
    integer::ng,tile
    ng=ctx%grid_id;tile=ctx%tile_id
    call mp_exchange4d(ng,tile,iNLM,1,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      1,N(ng),1,NT(ng),NghostPoints,EWperiodic(ng),NSperiodic(ng),field)
    call status%clear()
  end subroutine
  subroutine roms_exchange_momentum(ctx,u,v,huon,hvom,ubar,vbar,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::u(:,:,:),v(:,:,:),huon(:,:,:),hvom(:,:,:)
    real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:)
    type(baroclinic_status_type),intent(inout)::status;integer::ng,tile,k
    ng=ctx%grid_id;tile=ctx%tile_id
    if(EWperiodic(ng).or.NSperiodic(ng))then
      call exchange_u3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),u)
      call exchange_v3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),v)
      call exchange_u3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),OCEAN(ng)%u_stokes)
      call exchange_v3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),OCEAN(ng)%v_stokes)
      call exchange_u3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),huon)
      call exchange_v3d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,1,N(ng),hvom)
      do k=1,2
        call exchange_u2d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,ubar(:,:,k))
        call exchange_v2d_tile(ng,tile,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj,vbar(:,:,k))
      end do
    end if
    call mp_exchange3d(ng,tile,iNLM,4,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      1,N(ng),NghostPoints,EWperiodic(ng),NSperiodic(ng),u,v,huon,hvom)
    call mp_exchange2d(ng,tile,iNLM,4,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      NghostPoints,EWperiodic(ng),NSperiodic(ng),ubar(:,:,1),vbar(:,:,1),ubar(:,:,2),vbar(:,:,2))
    call mp_exchange3d(ng,tile,iNLM,2,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      1,N(ng),NghostPoints,EWperiodic(ng),NSperiodic(ng),OCEAN(ng)%u_stokes,OCEAN(ng)%v_stokes)
    call status%clear()
  end subroutine
  subroutine roms_exchange_tracers(ctx,field,time_index,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::field(:,:,:,:,:)
    integer(ik),intent(in)::time_index;type(baroclinic_status_type),intent(inout)::status
    integer::ng,tile,it
    ng=ctx%grid_id;tile=ctx%tile_id
    call mp_exchange4d(ng,tile,iNLM,1,ctx%bounds%lbi,ctx%bounds%ubi,ctx%bounds%lbj,ctx%bounds%ubj, &
      1,N(ng),1,NT(ng),NghostPoints,EWperiodic(ng),NSperiodic(ng),field(:,:,:,time_index,:))
    call status%clear()
  end subroutine
end module roms_baroclinic_services

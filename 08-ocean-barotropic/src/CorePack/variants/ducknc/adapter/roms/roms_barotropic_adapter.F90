module roms_barotropic_adapter
  use barotropic_kinds,only:rk
  use barotropic_context
  use barotropic_views
  use barotropic_workspace,only:barotropic_workspace_type
  use barotropic_status,only:barotropic_status_type,BARO_INVALID_ARGUMENT
  use barotropic_service_api,only:barotropic_services_type
  use barotropic_core_api,only:barotropic_run_fast_step
  use roms_barotropic_services,only:barotropic_services_use_roms
  use mod_param,only:BOUNDS,DOMAIN,N,NDM2d,NghostPoints
  use mod_scalars,only:dtfast,g,rho0,EWperiodic,NSperiodic,PREDICTOR_2D_STEP,iif,nfast,weight,VolCons, &
    CompositeGrid,iwest,ieast,isouth,inorth, &
    LwSrc,LuvSrc,iic,ntfirst,LnudgeM2CLM,exit_flag,M2pgrd,M2fcor,M2xadv,M2yadv,M2hadv, &
    M2xvis,M2yvis,M2hvis,M2sstr,M2bstr
  use mod_scalars,only:Dcrit,M2hjvf,M2kvrf,M2wbrk,M2wrol,M2zbeh,M2zeta,M2zetw,M2zqsp
  use mod_stepping,only:krhs,kstp,knew,nstp,nnew
  use mod_grid,only:ROMS_GRID=>GRID
  use mod_ocean,only:OCEAN
  use mod_coupling,only:ROMS_COUPLING=>COUPLING
  use mod_mixing,only:ROMS_MIXING=>MIXING
  use mod_diags,only:DIAGS
  use mod_clima,only:CLIMA
  use mod_sources,only:ROMS_SOURCES=>SOURCES,Nsrc
  use mod_iounits,only:stdout
  implicit none
  private
  public::barotropic_bind_roms,barotropic_step_roms
contains
  subroutine barotropic_bind_roms(ng,tile,ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,status)
    integer,intent(in)::ng,tile
    type(barotropic_context_type),intent(out)::ctx
    type(barotropic_grid_view_type),intent(out)::grid
    type(barotropic_state_view_type),intent(out)::state
    type(barotropic_coupling_view_type),intent(out)::coupling
    type(barotropic_mixing_view_type),intent(out)::mixing
    type(barotropic_tendency_view_type),intent(out)::tendency
    type(barotropic_climatology_view_type),intent(out)::climatology
    type(barotropic_diagnostics_view_type),intent(out)::diagnostics
    type(barotropic_source_view_type),intent(out)::sources
    type(barotropic_status_type),intent(inout)::status
    call status%clear()
    if(ng<1.or.tile<lbound(BOUNDS(ng)%LBi,1).or.tile>ubound(BOUNDS(ng)%LBi,1))then
      call status%set(BARO_INVALID_ARGUMENT,'ROMS barotropic adapter: invalid grid/tile');return
    end if
    ctx%nlev=N(ng);ctx%dcrit=Dcrit(ng)
    ctx%diag%m2hjvf=M2hjvf
    ctx%diag%m2kvrf=M2kvrf
    ctx%diag%m2wbrk=M2wbrk
    ctx%diag%m2wrol=M2wrol
    ctx%diag%m2zbeh=M2zbeh
    ctx%diag%m2zeta=M2zeta
    ctx%diag%m2zetw=M2zetw
    ctx%diag%m2zqsp=M2zqsp
    ctx%grid_id=ng;ctx%tile_id=tile;ctx%krhs=krhs(ng);ctx%kstp=kstp(ng);ctx%knew=knew(ng)
    ctx%nstp=nstp(ng);ctx%nnew=nnew(ng);ctx%iif=iif(ng);ctx%nfast=nfast(ng)
    ctx%iic=iic(ng);ctx%ntfirst=ntfirst(ng);ctx%ndm2d=NDM2d;ctx%nghost=NghostPoints
    ctx%dtfast=real(dtfast(ng),rk);ctx%gravity=real(g,rk);ctx%rho0=real(rho0,rk)
    ctx%predictor_2d_step=PREDICTOR_2D_STEP(ng);ctx%ew_periodic=EWperiodic(ng);ctx%ns_periodic=NSperiodic(ng)
    ctx%volume_conservation=any(VolCons(:,ng));ctx%enable_vertical_sources=LwSrc(ng)
    ctx%enable_momentum_sources=LuvSrc(ng);ctx%enable_m2_nudging=LnudgeM2CLM(ng)
    ! Preserve ROMS' non-default lower bound in the fast-step dimension.
    ! An intrinsic assignment to an unallocated allocatable would rebase the
    ! section at one, while step2d legitimately addresses weight(:,iif-1).
    allocate(ctx%weight(lbound(weight,1):ubound(weight,1), &
                        lbound(weight,2):ubound(weight,2)))
    ctx%weight=real(weight(:,:,ng),rk)
    ctx%bounds%lbi=BOUNDS(ng)%LBi(tile);ctx%bounds%ubi=BOUNDS(ng)%UBi(tile)
    ctx%bounds%lbj=BOUNDS(ng)%LBj(tile);ctx%bounds%ubj=BOUNDS(ng)%UBj(tile)
    ctx%bounds%istr=BOUNDS(ng)%Istr(tile);ctx%bounds%iend=BOUNDS(ng)%Iend(tile)
    ctx%bounds%jstr=BOUNDS(ng)%Jstr(tile);ctx%bounds%jend=BOUNDS(ng)%Jend(tile)
    ctx%bounds%istr_b=BOUNDS(ng)%IstrB(tile);ctx%bounds%iend_b=BOUNDS(ng)%IendB(tile)
    ctx%bounds%jstr_b=BOUNDS(ng)%JstrB(tile);ctx%bounds%jend_b=BOUNDS(ng)%JendB(tile)
    ctx%bounds%istr_p=BOUNDS(ng)%IstrP(tile);ctx%bounds%iend_p=BOUNDS(ng)%IendP(tile)
    ctx%bounds%jstr_p=BOUNDS(ng)%JstrP(tile);ctx%bounds%jend_p=BOUNDS(ng)%JendP(tile)
    ctx%bounds%istr_r=BOUNDS(ng)%IstrR(tile);ctx%bounds%iend_r=BOUNDS(ng)%IendR(tile)
    ctx%bounds%jstr_r=BOUNDS(ng)%JstrR(tile);ctx%bounds%jend_r=BOUNDS(ng)%JendR(tile)
    ctx%bounds%istr_t=BOUNDS(ng)%IstrT(tile);ctx%bounds%iend_t=BOUNDS(ng)%IendT(tile)
    ctx%bounds%jstr_t=BOUNDS(ng)%JstrT(tile);ctx%bounds%jend_t=BOUNDS(ng)%JendT(tile)
    ctx%bounds%istr_u=BOUNDS(ng)%IstrU(tile);ctx%bounds%jstr_v=BOUNDS(ng)%JstrV(tile)
    ctx%bounds%istr_m3=BOUNDS(ng)%Istrm3(tile);ctx%bounds%istr_m2=BOUNDS(ng)%Istrm2(tile)
    ctx%bounds%istr_m1=BOUNDS(ng)%Istrm1(tile);ctx%bounds%istr_u_m2=BOUNDS(ng)%IstrUm2(tile)
    ctx%bounds%istr_u_m1=BOUNDS(ng)%IstrUm1(tile);ctx%bounds%iend_p1=BOUNDS(ng)%Iendp1(tile)
    ctx%bounds%iend_p2=BOUNDS(ng)%Iendp2(tile);ctx%bounds%iend_p2i=BOUNDS(ng)%Iendp2i(tile)
    ctx%bounds%iend_p3=BOUNDS(ng)%Iendp3(tile);ctx%bounds%jstr_m3=BOUNDS(ng)%Jstrm3(tile)
    ctx%bounds%jstr_m2=BOUNDS(ng)%Jstrm2(tile);ctx%bounds%jstr_m1=BOUNDS(ng)%Jstrm1(tile)
    ctx%bounds%jstr_v_m2=BOUNDS(ng)%JstrVm2(tile);ctx%bounds%jstr_v_m1=BOUNDS(ng)%JstrVm1(tile)
    ctx%bounds%jend_p1=BOUNDS(ng)%Jendp1(tile);ctx%bounds%jend_p2=BOUNDS(ng)%Jendp2(tile)
    ctx%bounds%jend_p2i=BOUNDS(ng)%Jendp2i(tile);ctx%bounds%jend_p3=BOUNDS(ng)%Jendp3(tile)
    ctx%bounds%imin_s=ctx%bounds%istr-3;ctx%bounds%imax_s=ctx%bounds%iend+3
    ctx%bounds%jmin_s=ctx%bounds%jstr-3;ctx%bounds%jmax_s=ctx%bounds%jend+3
    ctx%topology%western_edge=DOMAIN(ng)%Western_Edge(tile);ctx%topology%eastern_edge=DOMAIN(ng)%Eastern_Edge(tile)
    ctx%topology%southern_edge=DOMAIN(ng)%Southern_Edge(tile);ctx%topology%northern_edge=DOMAIN(ng)%Northern_Edge(tile)
    ctx%topology%composite_west=CompositeGrid(iwest,ng);ctx%topology%composite_east=CompositeGrid(ieast,ng)
    ctx%topology%composite_south=CompositeGrid(isouth,ng);ctx%topology%composite_north=CompositeGrid(inorth,ng)
    ctx%diag%m2pgrd=M2pgrd;ctx%diag%m2fcor=M2fcor;ctx%diag%m2xadv=M2xadv;ctx%diag%m2yadv=M2yadv
    ctx%diag%m2hadv=M2hadv;ctx%diag%m2xvis=M2xvis;ctx%diag%m2yvis=M2yvis;ctx%diag%m2hvis=M2hvis
    ctx%diag%m2sstr=M2sstr;ctx%diag%m2bstr=M2bstr
    grid%pmask=>ROMS_GRID(ng)%pmask
    grid%rmask=>ROMS_GRID(ng)%rmask
    grid%umask=>ROMS_GRID(ng)%umask
    grid%vmask=>ROMS_GRID(ng)%vmask
    mixing%rurol2d=>ROMS_MIXING(ng)%rurol2d
    mixing%rvrol2d=>ROMS_MIXING(ng)%rvrol2d
    mixing%rubrk2d=>ROMS_MIXING(ng)%rubrk2d
    mixing%rvbrk2d=>ROMS_MIXING(ng)%rvbrk2d
    mixing%rukvf2d=>ROMS_MIXING(ng)%rukvf2d
    mixing%rvkvf2d=>ROMS_MIXING(ng)%rvkvf2d
    state%bh=>OCEAN(ng)%bh
    state%qsp=>OCEAN(ng)%qsp
    state%zetaw=>OCEAN(ng)%zetaw
    state%ubar_stokes=>OCEAN(ng)%ubar_stokes
    state%vbar_stokes=>OCEAN(ng)%vbar_stokes
    grid%pmask_full=>ROMS_GRID(ng)%pmask_full
    grid%rmask_full=>ROMS_GRID(ng)%rmask_full
    grid%umask_full=>ROMS_GRID(ng)%umask_full
    grid%vmask_full=>ROMS_GRID(ng)%vmask_full
    grid%pmask_wet=>ROMS_GRID(ng)%pmask_wet
    grid%rmask_wet=>ROMS_GRID(ng)%rmask_wet
    grid%umask_wet=>ROMS_GRID(ng)%umask_wet
    grid%vmask_wet=>ROMS_GRID(ng)%vmask_wet
    grid%rmask_wet_avg=>ROMS_GRID(ng)%rmask_wet_avg
    grid%fomn=>ROMS_GRID(ng)%fomn;grid%h=>ROMS_GRID(ng)%h;grid%om_u=>ROMS_GRID(ng)%om_u;grid%om_v=>ROMS_GRID(ng)%om_v
    grid%on_u=>ROMS_GRID(ng)%on_u;grid%on_v=>ROMS_GRID(ng)%on_v;grid%omn=>ROMS_GRID(ng)%omn;grid%pm=>ROMS_GRID(ng)%pm;grid%pn=>ROMS_GRID(ng)%pn
    grid%pmon_r=>ROMS_GRID(ng)%pmon_r;grid%pnom_r=>ROMS_GRID(ng)%pnom_r;grid%pmon_p=>ROMS_GRID(ng)%pmon_p;grid%pnom_p=>ROMS_GRID(ng)%pnom_p
    grid%om_r=>ROMS_GRID(ng)%om_r;grid%on_r=>ROMS_GRID(ng)%on_r;grid%om_p=>ROMS_GRID(ng)%om_p;grid%on_p=>ROMS_GRID(ng)%on_p
    state%ubar=>OCEAN(ng)%ubar;state%vbar=>OCEAN(ng)%vbar;state%zeta=>OCEAN(ng)%zeta
    state%rubar=>OCEAN(ng)%rubar;state%rvbar=>OCEAN(ng)%rvbar;state%rzeta=>OCEAN(ng)%rzeta
    coupling%rho_a=>ROMS_COUPLING(ng)%rhoA;coupling%rho_s=>ROMS_COUPLING(ng)%rhoS
    coupling%du_avg1=>ROMS_COUPLING(ng)%DU_avg1;coupling%du_avg2=>ROMS_COUPLING(ng)%DU_avg2
    coupling%dv_avg1=>ROMS_COUPLING(ng)%DV_avg1;coupling%dv_avg2=>ROMS_COUPLING(ng)%DV_avg2
    coupling%zt_avg1=>ROMS_COUPLING(ng)%Zt_avg1;coupling%rufrc=>ROMS_COUPLING(ng)%rufrc;coupling%rvfrc=>ROMS_COUPLING(ng)%rvfrc
    mixing%visc2_p=>ROMS_MIXING(ng)%visc2_p;mixing%visc2_r=>ROMS_MIXING(ng)%visc2_r
    tendency%ru=>OCEAN(ng)%ru;tendency%rv=>OCEAN(ng)%rv
    diagnostics%u2wrk=>DIAGS(ng)%DiaU2wrk;diagnostics%v2wrk=>DIAGS(ng)%DiaV2wrk
    diagnostics%rubar=>DIAGS(ng)%DiaRUbar;diagnostics%rvbar=>DIAGS(ng)%DiaRVbar
    diagnostics%u2int=>DIAGS(ng)%DiaU2int;diagnostics%v2int=>DIAGS(ng)%DiaV2int
    diagnostics%rufrc=>DIAGS(ng)%DiaRUfrc;diagnostics%rvfrc=>DIAGS(ng)%DiaRVfrc
    if(ctx%enable_m2_nudging)then
      climatology%m2nudgcof=>CLIMA(ng)%M2nudgcof;climatology%ubarclm=>CLIMA(ng)%ubarclm;climatology%vbarclm=>CLIMA(ng)%vbarclm
    end if
    if((ctx%enable_vertical_sources.or.ctx%enable_momentum_sources).and.Nsrc(ng)>0)then
      sources%isrc=>ROMS_SOURCES(ng)%Isrc;sources%jsrc=>ROMS_SOURCES(ng)%Jsrc
      sources%direction=>ROMS_SOURCES(ng)%Dsrc;sources%qbar=>ROMS_SOURCES(ng)%Qbar
    end if
  end subroutine
  subroutine barotropic_step_roms(ng,tile)
    integer,intent(in)::ng,tile
    type(barotropic_context_type)::ctx;type(barotropic_grid_view_type)::grid
    type(barotropic_state_view_type)::state;type(barotropic_coupling_view_type)::coupling
    type(barotropic_mixing_view_type)::mixing;type(barotropic_tendency_view_type)::tendency
    type(barotropic_climatology_view_type)::climatology;type(barotropic_diagnostics_view_type)::diagnostics
    type(barotropic_source_view_type)::sources;type(barotropic_workspace_type)::workspace
    type(barotropic_services_type)::services;type(barotropic_status_type)::status
    call barotropic_bind_roms(ng,tile,ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,status)
    if(status%ok())call workspace%allocate_for(ctx,status)
    if(status%ok())call barotropic_services_use_roms(services)
    if(status%ok())call barotropic_run_fast_step(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
    call workspace%clear()
    if(.not.status%ok())then
      write(stdout,'(a,1x,i0,2a)')'BAROTROPIC_COREPACK_ERROR',status%code,': ',trim(status%message);exit_flag=2
    end if
  end subroutine
end module roms_barotropic_adapter

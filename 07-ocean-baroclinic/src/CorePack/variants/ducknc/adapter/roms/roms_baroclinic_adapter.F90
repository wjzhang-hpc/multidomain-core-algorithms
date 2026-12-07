module roms_baroclinic_adapter
  use baroclinic_kinds,only:rk
  use baroclinic_context
  use baroclinic_views
  use baroclinic_workspace,only:baroclinic_workspace_type
  use baroclinic_status,only:baroclinic_status_type,BCL_INVALID_ARGUMENT
  use baroclinic_service_api,only:baroclinic_services_type
  use baroclinic_core_api,only:baroclinic_run_prepare,baroclinic_run_step_uv,baroclinic_run_step_t
  use baroclinic_core_api,only:baroclinic_run_pre_step,baroclinic_run_pressure_gradient, &
    baroclinic_run_rhs_momentum,baroclinic_run_uv_mixing
  use wec_vf_mod,only:wec_vf
  use uv_var_change_mod,only:uv_C2A_grid
  use roms_baroclinic_services,only:baroclinic_services_use_roms
  use mod_param,only:N,NT,NAT,Mm,NDT,NDM2d,NDM3d,BOUNDS,DOMAIN,Hadvection,Vadvection
  use mod_scalars,only:dt,g,rho0,lambda,EWperiodic,NSperiodic,CompositeGrid, &
    LuvSrc,LwSrc,LtracerSrc,Lm3CLM,LnudgeM3CLM,LtracerCLM,LnudgeTCLM,iic,ntstart,exit_flag, &
    iwest,ieast,isouth,inorth,iTrate,iTvadv,iThadv,iTxadv,iTyadv,iTvdif, &
    M2fcor,M2hadv,M2xadv,M2yadv,M2pgrd,M2hvis,M2xvis,M2yvis,M2sstr,M2bstr,M2rate, &
    M3fcor,M3vadv,M3hadv,M3xadv,M3yadv,M3pgrd,M3vvis,M3hvis,M3xvis,M3yvis,M3rate
  use mod_param,only:Lm
  use mod_scalars,only:cc1,cc2,cc3
  use mod_scalars,only:M2hjvf,M2kvrf,M2wbrk,M2wrol,M3hjvf,M3kvrf,M3vjvf,M3wbrk,M3wrol
  use mod_stepping,only:nrhs,nstp,nnew
  use mod_grid,only:ROMS_GRID=>GRID
  use mod_ocean,only:OCEAN
  use mod_forces,only:FORCES
  use mod_mixing,only:ROMS_MIXING=>MIXING
  use mod_coupling,only:COUPLING
  use mod_diags,only:DIAGS
  use mod_clima,only:CLIMA
  use mod_sources,only:ROMS_SOURCES=>SOURCES,Nsrc
  use mod_iounits,only:stdout
  implicit none
  private
  public::baroclinic_bind_roms
  public::baroclinic_prepare_roms,baroclinic_momentum_roms,baroclinic_tracer_roms
contains
  subroutine baroclinic_bind_roms(ng,tile,ctx,grid,state,forcing,mixing,tendency, &
      climatology,diagnostics,transport,sources,status)
    integer,intent(in)::ng,tile
    type(baroclinic_context_type),intent(out)::ctx
    type(baroclinic_grid_view_type),intent(out)::grid
    type(baroclinic_state_view_type),intent(out)::state
    type(baroclinic_forcing_view_type),intent(out)::forcing
    type(baroclinic_mixing_view_type),intent(out)::mixing
    type(baroclinic_tendency_view_type),intent(out)::tendency
    type(baroclinic_climatology_view_type),intent(out)::climatology
    type(baroclinic_diagnostics_view_type),intent(out)::diagnostics
    type(baroclinic_transport_view_type),intent(out)::transport
    type(baroclinic_source_view_type),intent(out)::sources
    type(baroclinic_status_type),intent(inout)::status
    integer::itrc
    call status%clear()
    if(ng<1.or.ng>size(N).or.tile<lbound(BOUNDS(ng)%LBi,1).or.tile>ubound(BOUNDS(ng)%LBi,1))then
      call status%set(BCL_INVALID_ARGUMENT,'ROMS adapter: invalid grid or tile');return
    end if
    ctx%grid_id=ng;ctx%tile_id=tile;ctx%step=iic(ng);ctx%first_step=ntstart(ng)
    ctx%nrhs=nrhs(ng);ctx%nstp=nstp(ng);ctx%nnew=nnew(ng)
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
    ctx%config%nlev=N(ng);ctx%config%ntracer=NT(ng);ctx%config%nactive_tracer=NAT
    ctx%config%lm=Lm(ng)
    ctx%config%cc1=cc1;ctx%config%cc2=cc2;ctx%config%cc3=cc3
    ctx%config%ndm3d=NDM3d
    ctx%config%ndm2d=NDM2d;ctx%config%ndt=NDT;ctx%config%mm=Mm(ng)
    ctx%config%dt=real(dt(ng),rk);ctx%config%gravity=real(g,rk);ctx%config%rho0=real(rho0,rk)
    ctx%config%lambda=lambda;ctx%config%ew_periodic=EWperiodic(ng);ctx%config%ns_periodic=NSperiodic(ng)
    ctx%config%composite_grid=any(CompositeGrid(:,ng))
    ctx%config%enable_sources=LuvSrc(ng).or.any(LtracerSrc(1:NT(ng),ng))
    ctx%config%enable_vertical_sources=LwSrc(ng)
    ctx%config%enable_diagnostics=.true.
    ctx%config%enable_m3_nudging=LnudgeM3CLM(ng)
    ctx%config%enable_mpdata=any(Hadvection(:,ng)%MPDATA).or.any(Vadvection(:,ng)%MPDATA)
    ctx%config%enable_hsimt=any(Hadvection(:,ng)%HSIMT).or.any(Vadvection(:,ng)%HSIMT)
    ctx%topology%western_edge=DOMAIN(ng)%Western_Edge(tile);ctx%topology%eastern_edge=DOMAIN(ng)%Eastern_Edge(tile)
    ctx%topology%southern_edge=DOMAIN(ng)%Southern_Edge(tile);ctx%topology%northern_edge=DOMAIN(ng)%Northern_Edge(tile)
    ctx%topology%composite_west=CompositeGrid(iwest,ng);ctx%topology%composite_east=CompositeGrid(ieast,ng)
    ctx%topology%composite_south=CompositeGrid(isouth,ng);ctx%topology%composite_north=CompositeGrid(inorth,ng)
    allocate(ctx%hadvection(NT(ng)),ctx%vadvection(NT(ng)),ctx%tracer_source(NT(ng)), &
      ctx%tracer_climatology(NT(ng)),ctx%tracer_nudging(NT(ng)))
    do itrc=1,NT(ng)
      ctx%hadvection(itrc)%akima4=Hadvection(itrc,ng)%AKIMA4
      ctx%hadvection(itrc)%centered2=Hadvection(itrc,ng)%CENTERED2
      ctx%hadvection(itrc)%centered4=Hadvection(itrc,ng)%CENTERED4
      ctx%hadvection(itrc)%hsimt=Hadvection(itrc,ng)%HSIMT
      ctx%hadvection(itrc)%mpdata=Hadvection(itrc,ng)%MPDATA
      ctx%hadvection(itrc)%splines=Hadvection(itrc,ng)%SPLINES
      ctx%hadvection(itrc)%split_u3=Hadvection(itrc,ng)%SPLIT_U3
      ctx%hadvection(itrc)%upstream3=Hadvection(itrc,ng)%UPSTREAM3
      ctx%vadvection(itrc)%akima4=Vadvection(itrc,ng)%AKIMA4
      ctx%vadvection(itrc)%centered2=Vadvection(itrc,ng)%CENTERED2
      ctx%vadvection(itrc)%centered4=Vadvection(itrc,ng)%CENTERED4
      ctx%vadvection(itrc)%hsimt=Vadvection(itrc,ng)%HSIMT
      ctx%vadvection(itrc)%mpdata=Vadvection(itrc,ng)%MPDATA
      ctx%vadvection(itrc)%splines=Vadvection(itrc,ng)%SPLINES
      ctx%vadvection(itrc)%split_u3=Vadvection(itrc,ng)%SPLIT_U3
      ctx%vadvection(itrc)%upstream3=Vadvection(itrc,ng)%UPSTREAM3
    end do
    ctx%tracer_source=LtracerSrc(1:NT(ng),ng);ctx%tracer_climatology=LtracerCLM(1:NT(ng),ng)
    ctx%tracer_nudging=LnudgeTCLM(1:NT(ng),ng)
    ctx%diag%m2hjvf=M2hjvf
    ctx%diag%m2kvrf=M2kvrf
    ctx%diag%m2wbrk=M2wbrk
    ctx%diag%m2wrol=M2wrol
    ctx%diag%m3hjvf=M3hjvf
    ctx%diag%m3kvrf=M3kvrf
    ctx%diag%m3vjvf=M3vjvf
    ctx%diag%m3wbrk=M3wbrk
    ctx%diag%m3wrol=M3wrol
    ctx%diag%itrate=iTrate;ctx%diag%itvadv=iTvadv;ctx%diag%ithadv=iThadv
    ctx%diag%itxadv=iTxadv;ctx%diag%ityadv=iTyadv;ctx%diag%itvdif=iTvdif
    ctx%diag%m2fcor=M2fcor;ctx%diag%m2hadv=M2hadv;ctx%diag%m2xadv=M2xadv;ctx%diag%m2yadv=M2yadv
    ctx%diag%m2pgrd=M2pgrd;ctx%diag%m2hvis=M2hvis;ctx%diag%m2xvis=M2xvis;ctx%diag%m2yvis=M2yvis
    ctx%diag%m2sstr=M2sstr;ctx%diag%m2bstr=M2bstr;ctx%diag%m2rate=M2rate
    ctx%diag%m3fcor=M3fcor;ctx%diag%m3vadv=M3vadv;ctx%diag%m3hadv=M3hadv
    ctx%diag%m3xadv=M3xadv;ctx%diag%m3yadv=M3yadv;ctx%diag%m3pgrd=M3pgrd
    ctx%diag%m3vvis=M3vvis;ctx%diag%m3hvis=M3hvis;ctx%diag%m3xvis=M3xvis
    ctx%diag%m3yvis=M3yvis;ctx%diag%m3rate=M3rate
    grid%rmask=>ROMS_GRID(ng)%rmask
    grid%umask=>ROMS_GRID(ng)%umask
    grid%vmask=>ROMS_GRID(ng)%vmask
    grid%pm=>ROMS_GRID(ng)%pm
    grid%pn=>ROMS_GRID(ng)%pn
    grid%hz=>ROMS_GRID(ng)%Hz
    state%huon=>ROMS_GRID(ng)%Huon
    state%hvom=>ROMS_GRID(ng)%Hvom
    grid%z_r=>ROMS_GRID(ng)%z_r
    grid%z_w=>ROMS_GRID(ng)%z_w
    forcing%btflx=>FORCES(ng)%btflx
    forcing%bustr=>FORCES(ng)%bustr
    forcing%bvstr=>FORCES(ng)%bvstr
    forcing%stflx=>FORCES(ng)%stflx
    forcing%sustr=>FORCES(ng)%sustr
    forcing%svstr=>FORCES(ng)%svstr
    mixing%akt=>ROMS_MIXING(ng)%Akt
    mixing%akv=>ROMS_MIXING(ng)%Akv
    state%w=>OCEAN(ng)%W
    state%w_stokes=>OCEAN(ng)%W_stokes
    tendency%ru=>OCEAN(ng)%ru
    tendency%rv=>OCEAN(ng)%rv
    diagnostics%tracer_work=>DIAGS(ng)%DiaTwrk
    diagnostics%u3_work=>DIAGS(ng)%DiaU3wrk
    diagnostics%v3_work=>DIAGS(ng)%DiaV3wrk
    diagnostics%ru=>DIAGS(ng)%DiaRU
    diagnostics%rv=>DIAGS(ng)%DiaRV
    state%tracer=>OCEAN(ng)%t
    state%u=>OCEAN(ng)%u
    state%v=>OCEAN(ng)%v
    grid%umask_wet=>ROMS_GRID(ng)%umask_wet
    grid%vmask_wet=>ROMS_GRID(ng)%vmask_wet
    grid%om_v=>ROMS_GRID(ng)%om_v
    grid%on_u=>ROMS_GRID(ng)%on_u
    state%rho=>OCEAN(ng)%rho
    state%zetat=>OCEAN(ng)%zetat
    grid%fomn=>ROMS_GRID(ng)%fomn
    grid%om_u=>ROMS_GRID(ng)%om_u
    grid%on_v=>ROMS_GRID(ng)%on_v
    state%u_stokes=>OCEAN(ng)%u_stokes
    state%v_stokes=>OCEAN(ng)%v_stokes
    forcing%rustr3d=>ROMS_MIXING(ng)%rustr3d
    forcing%rvstr3d=>ROMS_MIXING(ng)%rvstr3d
    diagnostics%ru_force=>DIAGS(ng)%DiaRUfrc
    diagnostics%rv_force=>DIAGS(ng)%DiaRVfrc
    tendency%rufrc=>COUPLING(ng)%rufrc
    tendency%rvfrc=>COUPLING(ng)%rvfrc
    grid%pmask=>ROMS_GRID(ng)%pmask
    grid%pmask_wet=>ROMS_GRID(ng)%pmask_wet
    grid%om_p=>ROMS_GRID(ng)%om_p
    grid%om_r=>ROMS_GRID(ng)%om_r
    grid%on_p=>ROMS_GRID(ng)%on_p
    grid%on_r=>ROMS_GRID(ng)%on_r
    grid%pmon_p=>ROMS_GRID(ng)%pmon_p
    grid%pmon_r=>ROMS_GRID(ng)%pmon_r
    grid%pnom_p=>ROMS_GRID(ng)%pnom_p
    grid%pnom_r=>ROMS_GRID(ng)%pnom_r
    mixing%visc2_p=>ROMS_MIXING(ng)%visc2_p
    mixing%visc2_r=>ROMS_MIXING(ng)%visc2_r
    transport%du_avg1=>COUPLING(ng)%DU_avg1
    transport%dv_avg1=>COUPLING(ng)%DV_avg1
    transport%du_avg2=>COUPLING(ng)%DU_avg2
    transport%dv_avg2=>COUPLING(ng)%DV_avg2
    state%ubar_stokes=>OCEAN(ng)%ubar_stokes
    state%vbar_stokes=>OCEAN(ng)%vbar_stokes
    diagnostics%u2_work=>DIAGS(ng)%DiaU2wrk
    diagnostics%v2_work=>DIAGS(ng)%DiaV2wrk
    diagnostics%u2_integral=>DIAGS(ng)%DiaU2int
    diagnostics%v2_integral=>DIAGS(ng)%DiaV2int
    state%ubar=>OCEAN(ng)%ubar
    state%vbar=>OCEAN(ng)%vbar
    grid%rmask_wet=>ROMS_GRID(ng)%rmask_wet
    grid%omn=>ROMS_GRID(ng)%omn
    grid%pm=>ROMS_GRID(ng)%pm;grid%pn=>ROMS_GRID(ng)%pn
    grid%omn=>ROMS_GRID(ng)%omn;grid%fomn=>ROMS_GRID(ng)%fomn
    grid%om_u=>ROMS_GRID(ng)%om_u;grid%om_v=>ROMS_GRID(ng)%om_v
    grid%on_u=>ROMS_GRID(ng)%on_u;grid%on_v=>ROMS_GRID(ng)%on_v
    grid%om_p=>ROMS_GRID(ng)%om_p;grid%om_r=>ROMS_GRID(ng)%om_r
    grid%on_p=>ROMS_GRID(ng)%on_p;grid%on_r=>ROMS_GRID(ng)%on_r
    grid%pmon_p=>ROMS_GRID(ng)%pmon_p;grid%pmon_r=>ROMS_GRID(ng)%pmon_r
    grid%pnom_p=>ROMS_GRID(ng)%pnom_p;grid%pnom_r=>ROMS_GRID(ng)%pnom_r
    grid%h=>ROMS_GRID(ng)%h
    grid%hz=>ROMS_GRID(ng)%Hz;grid%z_r=>ROMS_GRID(ng)%z_r;grid%z_w=>ROMS_GRID(ng)%z_w
    state%zeta=>OCEAN(ng)%zeta;state%ubar=>OCEAN(ng)%ubar;state%vbar=>OCEAN(ng)%vbar
    state%u=>OCEAN(ng)%u;state%v=>OCEAN(ng)%v;state%tracer=>OCEAN(ng)%t;state%rho=>OCEAN(ng)%rho
    state%w=>OCEAN(ng)%W;state%huon=>ROMS_GRID(ng)%Huon;state%hvom=>ROMS_GRID(ng)%Hvom
    forcing%bustr=>FORCES(ng)%bustr;forcing%bvstr=>FORCES(ng)%bvstr
    forcing%sustr=>FORCES(ng)%sustr;forcing%svstr=>FORCES(ng)%svstr
    forcing%btflx=>FORCES(ng)%btflx;forcing%stflx=>FORCES(ng)%stflx
    mixing%akt=>ROMS_MIXING(ng)%Akt;mixing%akv=>ROMS_MIXING(ng)%Akv
    mixing%visc2_p=>ROMS_MIXING(ng)%visc2_p;mixing%visc2_r=>ROMS_MIXING(ng)%visc2_r
    tendency%ru=>OCEAN(ng)%ru;tendency%rv=>OCEAN(ng)%rv
    tendency%rufrc=>COUPLING(ng)%rufrc;tendency%rvfrc=>COUPLING(ng)%rvfrc
    if(LnudgeM3CLM(ng))climatology%m3nudgcof=>CLIMA(ng)%M3nudgcof
    if(Lm3CLM(ng))then
      climatology%uclm=>CLIMA(ng)%uclm;climatology%vclm=>CLIMA(ng)%vclm
    end if
    if(any(LnudgeTCLM(1:NT(ng),ng)))climatology%tnudgcof=>CLIMA(ng)%Tnudgcof
    if(any(LtracerCLM(1:NT(ng),ng)).or.any(LnudgeTCLM(1:NT(ng),ng))) &
      climatology%tclm=>CLIMA(ng)%tclm
    diagnostics%ru_force=>DIAGS(ng)%DiaRUfrc;diagnostics%rv_force=>DIAGS(ng)%DiaRVfrc
    diagnostics%ru=>DIAGS(ng)%DiaRU;diagnostics%rv=>DIAGS(ng)%DiaRV
    diagnostics%u2_work=>DIAGS(ng)%DiaU2wrk;diagnostics%v2_work=>DIAGS(ng)%DiaV2wrk
    diagnostics%u2_integral=>DIAGS(ng)%DiaU2int;diagnostics%v2_integral=>DIAGS(ng)%DiaV2int
    diagnostics%u3_work=>DIAGS(ng)%DiaU3wrk;diagnostics%v3_work=>DIAGS(ng)%DiaV3wrk
    diagnostics%tracer_work=>DIAGS(ng)%DiaTwrk
    transport%du_avg1=>COUPLING(ng)%DU_avg1;transport%dv_avg1=>COUPLING(ng)%DV_avg1
    transport%du_avg2=>COUPLING(ng)%DU_avg2;transport%dv_avg2=>COUPLING(ng)%DV_avg2
    if(ctx%config%enable_sources.or.ctx%config%enable_vertical_sources)then
      if(Nsrc(ng)>0)then
        sources%isrc=>ROMS_SOURCES(ng)%Isrc;sources%jsrc=>ROMS_SOURCES(ng)%Jsrc
        sources%direction=>ROMS_SOURCES(ng)%Dsrc;sources%transport=>ROMS_SOURCES(ng)%Qsrc
        sources%tracer_value=>ROMS_SOURCES(ng)%Tsrc
      end if
      if(Nsrc(ng)<0)call status%set(BCL_INVALID_ARGUMENT,'ROMS adapter: invalid source count')
    end if
  end subroutine

  subroutine setup_call(ng,tile,ctx,grid,state,forcing,mixing,tendency,climatology, &
      diagnostics,transport,sources,workspace,services,status)
    integer,intent(in)::ng,tile
    type(baroclinic_context_type),intent(out)::ctx
    type(baroclinic_grid_view_type),intent(out)::grid
    type(baroclinic_state_view_type),intent(out)::state
    type(baroclinic_forcing_view_type),intent(out)::forcing
    type(baroclinic_mixing_view_type),intent(out)::mixing
    type(baroclinic_tendency_view_type),intent(out)::tendency
    type(baroclinic_climatology_view_type),intent(out)::climatology
    type(baroclinic_diagnostics_view_type),intent(out)::diagnostics
    type(baroclinic_transport_view_type),intent(out)::transport
    type(baroclinic_source_view_type),intent(out)::sources
    type(baroclinic_workspace_type),intent(out)::workspace
    type(baroclinic_services_type),intent(out)::services
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_bind_roms(ng,tile,ctx,grid,state,forcing,mixing,tendency,climatology, &
      diagnostics,transport,sources,status)
    if(.not.status%ok())return
    call workspace%allocate_for(ctx,status=status)
    if(.not.status%ok())return
    call baroclinic_services_use_roms(services)
  end subroutine

  subroutine baroclinic_prepare_roms(ng,tile)
    integer,intent(in)::ng,tile
    type(baroclinic_context_type)::ctx;type(baroclinic_grid_view_type)::grid
    type(baroclinic_state_view_type)::state;type(baroclinic_forcing_view_type)::forcing
    type(baroclinic_mixing_view_type)::mixing;type(baroclinic_tendency_view_type)::tendency
    type(baroclinic_climatology_view_type)::climatology;type(baroclinic_diagnostics_view_type)::diagnostics
    type(baroclinic_transport_view_type)::transport;type(baroclinic_source_view_type)::sources
    type(baroclinic_workspace_type)::workspace;type(baroclinic_services_type)::services
    type(baroclinic_status_type)::status
    call setup_call(ng,tile,ctx,grid,state,forcing,mixing,tendency,climatology,diagnostics,transport,sources,workspace,services,status)
    if(status%ok())call baroclinic_run_pre_step(ctx,grid,state,forcing,mixing,tendency,diagnostics,sources,workspace,services,status)
    if(status%ok())call baroclinic_run_pressure_gradient(ctx,grid,state,tendency,diagnostics,workspace,status)
    if(status%ok())call wec_vf(ng,tile)
    if(status%ok())call baroclinic_run_rhs_momentum(ctx,grid,state,forcing,tendency,climatology,diagnostics,workspace,status)
    if(status%ok())call baroclinic_run_uv_mixing(ctx,grid,state,mixing,tendency,diagnostics,workspace,status)
    call finish_call('prepare',workspace,status)
  end subroutine

  subroutine baroclinic_momentum_roms(ng,tile)
    integer,intent(in)::ng,tile
    type(baroclinic_context_type)::ctx;type(baroclinic_grid_view_type)::grid
    type(baroclinic_state_view_type)::state;type(baroclinic_forcing_view_type)::forcing
    type(baroclinic_mixing_view_type)::mixing;type(baroclinic_tendency_view_type)::tendency
    type(baroclinic_climatology_view_type)::climatology;type(baroclinic_diagnostics_view_type)::diagnostics
    type(baroclinic_transport_view_type)::transport;type(baroclinic_source_view_type)::sources
    type(baroclinic_workspace_type)::workspace;type(baroclinic_services_type)::services
    type(baroclinic_status_type)::status
    call setup_call(ng,tile,ctx,grid,state,forcing,mixing,tendency,climatology,diagnostics,transport,sources,workspace,services,status)
    if(status%ok())call baroclinic_run_step_uv(ctx,grid,state,mixing,tendency,diagnostics,transport,sources,workspace,services,status)
    if(status%ok())call uv_C2A_grid(ng,tile,1,ctx%nnew)
    call finish_call('momentum',workspace,status)
  end subroutine

  subroutine baroclinic_tracer_roms(ng,tile)
    integer,intent(in)::ng,tile
    type(baroclinic_context_type)::ctx;type(baroclinic_grid_view_type)::grid
    type(baroclinic_state_view_type)::state;type(baroclinic_forcing_view_type)::forcing
    type(baroclinic_mixing_view_type)::mixing;type(baroclinic_tendency_view_type)::tendency
    type(baroclinic_climatology_view_type)::climatology;type(baroclinic_diagnostics_view_type)::diagnostics
    type(baroclinic_transport_view_type)::transport;type(baroclinic_source_view_type)::sources
    type(baroclinic_workspace_type)::workspace;type(baroclinic_services_type)::services
    type(baroclinic_status_type)::status
    call setup_call(ng,tile,ctx,grid,state,forcing,mixing,tendency,climatology,diagnostics,transport,sources,workspace,services,status)
    if(status%ok())call baroclinic_run_step_t(ctx,grid,state,mixing,diagnostics,climatology,sources,workspace,services,status)
    call finish_call('tracer',workspace,status)
  end subroutine

  subroutine finish_call(name,workspace,status)
    character(len=*),intent(in)::name
    type(baroclinic_workspace_type),intent(inout)::workspace
    type(baroclinic_status_type),intent(in)::status
    call workspace%clear()
    if(.not.status%ok())then
      write(stdout,'(a,1x,a,1x,i0,2a)')'BAROCLINIC_COREPACK_ERROR',trim(name),status%code,': ',trim(status%message)
      exit_flag=2
    end if
  end subroutine
end module roms_baroclinic_adapter

module baroclinic_step_uv_kernel
  use baroclinic_kinds, only : rk
  use baroclinic_context, only : baroclinic_context_type
  use baroclinic_views, only : baroclinic_grid_view_type, &
       baroclinic_state_view_type, baroclinic_mixing_view_type, &
       baroclinic_tendency_view_type, baroclinic_diagnostics_view_type, &
       baroclinic_transport_view_type, baroclinic_source_view_type
  use baroclinic_workspace, only : baroclinic_workspace_type
  use baroclinic_service_api, only : baroclinic_services_type
  use baroclinic_status
  implicit none
  private
  public :: baroclinic_step_uv
contains
  subroutine baroclinic_step_uv(ctx,grid,state,mixing,tendency,diagnostics, &
                                transport,sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_transport_view_type),intent(in)::transport
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
      integer :: i, idiag, is, j, k
      real(rk) :: cff, cff1, cff2
      integer :: Istr, IstrB, IstrP, IstrR, IstrT, IstrM, IstrU
      integer :: Iend, IendB, IendP, IendR, IendT
      integer :: Jstr, JstrB, JstrP, JstrR, JstrT, JstrM, JstrV
      integer :: Jend, JendB, JendP, JendR, JendT
      integer :: Istrm3, Istrm2, Istrm1, IstrUm2, IstrUm1
      integer :: Iendp1, Iendp2, Iendp2i, Iendp3
      integer :: Jstrm3, Jstrm2, Jstrm1, JstrVm2, JstrVm1
      integer :: Jendp1, Jendp2, Jendp2i, Jendp3
    real(rk),pointer,contiguous::umask(:,:)
    real(rk),pointer,contiguous::vmask(:,:)
    real(rk),pointer,contiguous::umask_wet(:,:)
    real(rk),pointer,contiguous::vmask_wet(:,:)
    real(rk),pointer,contiguous::om_v(:,:)
    real(rk),pointer,contiguous::on_u(:,:)
    real(rk),pointer,contiguous::pm(:,:)
    real(rk),pointer,contiguous::pn(:,:)
    real(rk),pointer,contiguous::Hz(:,:,:)
    real(rk),pointer,contiguous::z_r(:,:,:)
    real(rk),pointer,contiguous::z_w(:,:,:)
    real(rk),pointer,contiguous::Akv(:,:,:)
    real(rk),pointer,contiguous::DU_avg1(:,:)
    real(rk),pointer,contiguous::DV_avg1(:,:)
    real(rk),pointer,contiguous::DU_avg2(:,:)
    real(rk),pointer,contiguous::DV_avg2(:,:)
    real(rk),pointer,contiguous::ubar_stokes(:,:)
    real(rk),pointer,contiguous::vbar_stokes(:,:)
    real(rk),pointer,contiguous::ru(:,:,:,:)
    real(rk),pointer,contiguous::rv(:,:,:,:)
    real(rk),pointer,contiguous::DiaU2wrk(:,:,:)
    real(rk),pointer,contiguous::DiaV2wrk(:,:,:)
    real(rk),pointer,contiguous::DiaU2int(:,:,:)
    real(rk),pointer,contiguous::DiaV2int(:,:,:)
    real(rk),pointer,contiguous::DiaU3wrk(:,:,:,:)
    real(rk),pointer,contiguous::DiaV3wrk(:,:,:,:)
    real(rk),pointer,contiguous::DiaRU(:,:,:,:,:)
    real(rk),pointer,contiguous::DiaRV(:,:,:,:,:)
    real(rk),pointer,contiguous::u(:,:,:,:)
    real(rk),pointer,contiguous::v(:,:,:,:)
    real(rk),pointer,contiguous::u_stokes(:,:,:)
    real(rk),pointer,contiguous::v_stokes(:,:,:)
    real(rk),pointer,contiguous::ubar(:,:,:)
    real(rk),pointer,contiguous::vbar(:,:,:)
    real(rk),pointer,contiguous::Huon(:,:,:)
    real(rk),pointer,contiguous::Hvom(:,:,:)
    real(rk),pointer,contiguous::AK(:,:)
    real(rk),pointer,contiguous::BC(:,:)
    real(rk),pointer,contiguous::CF(:,:)
    real(rk),pointer,contiguous::DC(:,:)
    real(rk),pointer,contiguous::FC(:,:)
    real(rk),pointer,contiguous::CFs(:,:)
    real(rk),pointer,contiguous::DCs(:,:)
    real(rk),pointer,contiguous::Hzk(:,:)
    real(rk),pointer,contiguous::oHz(:,:)
    real(rk),pointer,contiguous::wrk(:,:)
    real(rk),pointer,contiguous::Dwrk(:,:)
    integer::ng,tile,LBi,UBi,LBj,UBj,IminS,ImaxS,JminS,JmaxS,nrhs,nstp,nnew
    call status%clear()
    if (.not.ctx%valid().or..not.workspace%valid()) then
      call status%set(BCL_INVALID_ARGUMENT,'DuckNC kernel: invalid context/workspace')
      return
    end if
    lbi=ctx%bounds%lbi
    ubi=ctx%bounds%ubi
    lbj=ctx%bounds%lbj
    ubj=ctx%bounds%ubj
    imins=ctx%bounds%imin_s
    imaxs=ctx%bounds%imax_s
    jmins=ctx%bounds%jmin_s
    jmaxs=ctx%bounds%jmax_s
    istr=ctx%bounds%istr
    iend=ctx%bounds%iend
    jstr=ctx%bounds%jstr
    jend=ctx%bounds%jend
    Istr=ctx%bounds%istr
    IstrB=ctx%bounds%istr_b
    IstrM=ctx%bounds%istr_m1
    IstrP=ctx%bounds%istr_p
    IstrR=ctx%bounds%istr_r
    IstrT=ctx%bounds%istr_t
    IstrU=ctx%bounds%istr_u
    Iend=ctx%bounds%iend
    IendB=ctx%bounds%iend_b
    IendP=ctx%bounds%iend_p
    IendR=ctx%bounds%iend_r
    IendT=ctx%bounds%iend_t
    Jstr=ctx%bounds%jstr
    JstrB=ctx%bounds%jstr_b
    JstrM=ctx%bounds%jstr_m1
    JstrP=ctx%bounds%jstr_p
    JstrR=ctx%bounds%jstr_r
    JstrT=ctx%bounds%jstr_t
    JstrV=ctx%bounds%jstr_v
    Jend=ctx%bounds%jend
    JendB=ctx%bounds%jend_b
    JendP=ctx%bounds%jend_p
    JendR=ctx%bounds%jend_r
    JendT=ctx%bounds%jend_t
    Istrm3=ctx%bounds%istr_m3
    Istrm2=ctx%bounds%istr_m2
    Istrm1=ctx%bounds%istr_m1
    IstrUm2=ctx%bounds%istr_u_m2
    IstrUm1=ctx%bounds%istr_u_m1
    Iendp1=ctx%bounds%iend_p1
    Iendp2=ctx%bounds%iend_p2
    Iendp2i=ctx%bounds%iend_p2i
    Iendp3=ctx%bounds%iend_p3
    Jstrm3=ctx%bounds%jstr_m3
    Jstrm2=ctx%bounds%jstr_m2
    Jstrm1=ctx%bounds%jstr_m1
    JstrVm2=ctx%bounds%jstr_v_m2
    JstrVm1=ctx%bounds%jstr_v_m1
    Jendp1=ctx%bounds%jend_p1
    Jendp2=ctx%bounds%jend_p2
    Jendp2i=ctx%bounds%jend_p2i
    Jendp3=ctx%bounds%jend_p3
    ng=ctx%grid_id;tile=ctx%tile_id
    nrhs=ctx%nrhs;nstp=ctx%nstp;nnew=ctx%nnew
    umask=>grid%umask
    vmask=>grid%vmask
    umask_wet=>grid%umask_wet
    vmask_wet=>grid%vmask_wet
    om_v=>grid%om_v
    on_u=>grid%on_u
    pm=>grid%pm
    pn=>grid%pn
    Hz=>grid%hz
    z_r=>grid%z_r
    z_w=>grid%z_w
    Akv=>mixing%akv
    DU_avg1=>transport%du_avg1
    DV_avg1=>transport%dv_avg1
    DU_avg2=>transport%du_avg2
    DV_avg2=>transport%dv_avg2
    ubar_stokes=>state%ubar_stokes
    vbar_stokes=>state%vbar_stokes
    ru=>tendency%ru
    rv=>tendency%rv
    DiaU2wrk=>diagnostics%u2_work
    DiaV2wrk=>diagnostics%v2_work
    DiaU2int=>diagnostics%u2_integral
    DiaV2int=>diagnostics%v2_integral
    DiaU3wrk=>diagnostics%u3_work
    DiaV3wrk=>diagnostics%v3_work
    DiaRU=>diagnostics%ru
    DiaRV=>diagnostics%rv
    u=>state%u
    v=>state%v
    u_stokes=>state%u_stokes
    v_stokes=>state%v_stokes
    ubar=>state%ubar
    vbar=>state%vbar
    Huon=>state%huon
    Hvom=>state%hvom
    AK(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,1)
    BC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,2)
    CF(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,3)
    DC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,4)
    FC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,5)
    CFs(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,6)
    DCs(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,7)
    Hzk(ctx%bounds%imin_s:ctx%bounds%imax_s,1:ctx%config%nlev)=>workspace%line_n(:,:,1)
    oHz(ctx%bounds%imin_s:ctx%bounds%imax_s,1:ctx%config%nlev)=>workspace%line_n(:,:,2)
    wrk(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,8)
    Dwrk(ctx%bounds%imin_s:ctx%bounds%imax_s,1:ctx%config%ndm2d-1)=>workspace%diag_line
      DO j=Jstr,Jend
        DO i=IstrU,Iend
          AK(i,0)=0.5_rk*(Akv(i-1,j,0)+                                 &
     &                    Akv(i  ,j,0))
          DO k=1,ctx%config%nlev
            AK(i,k)=0.5_rk*(Akv(i-1,j,k)+                               &
     &                      Akv(i  ,j,k))
            Hzk(i,k)=0.5_rk*(Hz(i-1,j,k)+                               &
     &                       Hz(i  ,j,k))
            oHz(i,k)=1.0_rk/Hzk(i,k)
          END DO
        END DO
!
!  Time step right-hand-side terms.
!
        IF (ctx%step.eq.ctx%first_step) THEN
          cff=0.25_rk*ctx%config%dt
        ELSE IF (ctx%step.eq.(ctx%first_step+1)) THEN
          cff=0.25_rk*ctx%config%dt*3.0_rk/2.0_rk
        ELSE
          cff=0.25_rk*ctx%config%dt*23.0_rk/12.0_rk
        END IF
        DO i=IstrU,Iend
          DC(i,0)=cff*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
        END DO
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            u(i,j,k,nnew)=u(i,j,k,nnew)+                                &
     &                    DC(i,0)*ru(i,j,k,nrhs)
            u(i,j,k,nnew)=u(i,j,k,nnew)*oHz(i,k)
            DO idiag=1,ctx%diag%m3pgrd
              DiaU3wrk(i,j,k,idiag)=(DiaU3wrk(i,j,k,idiag)+             &
     &                               DC(i,0)*DiaRU(i,j,k,nrhs,idiag))*  &
     &                              oHz(i,k)
            END DO
            DiaU3wrk(i,j,k,ctx%diag%m3xvis)=DiaU3wrk(i,j,k,ctx%diag%m3xvis)*oHz(i,k)
            DiaU3wrk(i,j,k,ctx%diag%m3yvis)=DiaU3wrk(i,j,k,ctx%diag%m3yvis)*oHz(i,k)
            DiaU3wrk(i,j,k,ctx%diag%m3hvis)=DiaU3wrk(i,j,k,ctx%diag%m3hvis)*oHz(i,k)
            DiaU3wrk(i,j,k,ctx%diag%m3vvis)=DiaU3wrk(i,j,k,ctx%diag%m3vvis)*oHz(i,k)
            DiaU3wrk(i,j,k,ctx%diag%m3rate)=DiaU3wrk(i,j,k,ctx%diag%m3rate)*oHz(i,k)
          END DO
        END DO
!
!  Use conservative, parabolic spline reconstruction of vertical
!  viscosity derivatives.  Then, time step vertical viscosity term
!  implicitly by solving a tridiagonal system.
!
        cff1=1.0_rk/6.0_rk
        DO k=1,ctx%config%nlev-1
          DO i=IstrU,Iend
            FC(i,k)=cff1*Hzk(i,k  )-ctx%config%dt*AK(i,k-1)*oHz(i,k  )
            CF(i,k)=cff1*Hzk(i,k+1)-ctx%config%dt*AK(i,k+1)*oHz(i,k+1)
          END DO
        END DO
        DO i=IstrU,Iend
          CF(i,0)=0.0_rk
          DC(i,0)=0.0_rk
        END DO
!
!  LU decomposition and forward substitution.
!
        cff1=1.0_rk/3.0_rk
        DO k=1,ctx%config%nlev-1
          DO i=IstrU,Iend
            BC(i,k)=cff1*(Hzk(i,k)+Hzk(i,k+1))+                         &
     &              ctx%config%dt*AK(i,k)*(oHz(i,k)+oHz(i,k+1))
            cff=1.0_rk/(BC(i,k)-FC(i,k)*CF(i,k-1))
            CF(i,k)=cff*CF(i,k)
            DC(i,k)=cff*(u(i,j,k+1,nnew)-u(i,j,k,nnew)-                 &
     &                   FC(i,k)*DC(i,k-1))
          END DO
        END DO
!
!  Backward substitution.
!
        DO i=IstrU,Iend
          DC(i,ctx%config%nlev)=0.0_rk
        END DO
        DO k=ctx%config%nlev-1,1,-1
          DO i=IstrU,Iend
            DC(i,k)=DC(i,k)-CF(i,k)*DC(i,k+1)
          END DO
        END DO
!
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            DC(i,k)=DC(i,k)*AK(i,k)
            cff=ctx%config%dt*oHz(i,k)*(DC(i,k)-DC(i,k-1))
            u(i,j,k,nnew)=u(i,j,k,nnew)+cff
            DiaU3wrk(i,j,k,ctx%diag%m3vvis)=DiaU3wrk(i,j,k,ctx%diag%m3vvis)+cff
          END DO
        END DO
!
!  Replace INTERIOR POINTS incorrect vertical mean with more accurate
!  barotropic component, ubar=DU_avg1/(D*on_u). Recall that, D=CF(:,0).
!
        DO i=IstrU,Iend
          CF(i,0)=Hzk(i,1)
          DC(i,0)=u(i,j,1,nnew)*Hzk(i,1)
          DCs(i,0)=u_stokes(i,j,1)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2pgrd)=DiaU3wrk(i,j,1,ctx%diag%m3pgrd)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2bstr)=DiaU3wrk(i,j,1,ctx%diag%m3vvis)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2xvis)=DiaU3wrk(i,j,1,ctx%diag%m3xvis)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2yvis)=DiaU3wrk(i,j,1,ctx%diag%m3yvis)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2hvis)=DiaU3wrk(i,j,1,ctx%diag%m3hvis)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2xadv)=DiaU3wrk(i,j,1,ctx%diag%m3xadv)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2yadv)=DiaU3wrk(i,j,1,ctx%diag%m3yadv)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2hadv)=DiaU3wrk(i,j,1,ctx%diag%m3hadv)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2hjvf)=DiaU3wrk(i,j,1,ctx%diag%m3hjvf)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2kvrf)=DiaU3wrk(i,j,1,ctx%diag%m3kvrf)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2wrol)=DiaU3wrk(i,j,1,ctx%diag%m3wrol)*Hzk(i,1)
          Dwrk(i,ctx%diag%m2wbrk)=DiaU3wrk(i,j,1,ctx%diag%m3wbrk)*Hzk(i,1)
        END DO
        DO k=2,ctx%config%nlev
          DO i=IstrU,Iend
            CF(i,0)=CF(i,0)+Hzk(i,k)
            DC(i,0)=DC(i,0)+u(i,j,k,nnew)*Hzk(i,k)
            DCs(i,0)=DCs(i,0)+u_stokes(i,j,k)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2pgrd)=Dwrk(i,ctx%diag%m2pgrd)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3pgrd)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2bstr)=Dwrk(i,ctx%diag%m2bstr)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3vvis)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2xvis)=Dwrk(i,ctx%diag%m2xvis)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3xvis)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2yvis)=Dwrk(i,ctx%diag%m2yvis)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3yvis)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2hvis)=Dwrk(i,ctx%diag%m2hvis)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3hvis)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2xadv)=Dwrk(i,ctx%diag%m2xadv)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3xadv)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2yadv)=Dwrk(i,ctx%diag%m2yadv)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3yadv)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2hadv)=Dwrk(i,ctx%diag%m2hadv)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3hadv)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2hjvf)=Dwrk(i,ctx%diag%m2hjvf)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3hjvf)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2kvrf)=Dwrk(i,ctx%diag%m2kvrf)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3kvrf)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2wrol)=Dwrk(i,ctx%diag%m2wrol)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3wrol)*Hzk(i,k)
            Dwrk(i,ctx%diag%m2wbrk)=Dwrk(i,ctx%diag%m2wbrk)+                              &
     &                     DiaU3wrk(i,j,k,ctx%diag%m3wbrk)*Hzk(i,k)
          END DO
        END DO
        DO i=IstrU,Iend
          cff1=1.0_rk/(CF(i,0)*on_u(i,j))
          DC(i,0)=(DC(i,0)*on_u(i,j)-DU_avg1(i,j))*cff1      ! recursive
          cff2=1.0_rk/CF(i,0)
          DCs(i,0)=DCs(i,0)*cff2-ubar_stokes(i,j)            ! recursive
          DO idiag=1,ctx%diag%m2pgrd
            Dwrk(i,idiag)=(Dwrk(i,idiag)*on_u(i,j)-                     &
     &                     DiaU2wrk(i,j,idiag))*cff1
          END DO
          Dwrk(i,ctx%diag%m2bstr)=(Dwrk(i,ctx%diag%m2bstr)*on_u(i,j)-                     &
     &                    DiaU2wrk(i,j,ctx%diag%m2bstr)-DiaU2wrk(i,j,ctx%diag%m2sstr))*   &
     &                   cff1
        END DO
!
!  Couple and update new solution.
!
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            u(i,j,k,nnew)=u(i,j,k,nnew)-DC(i,0)
            u(i,j,k,nnew)=u(i,j,k,nnew)*umask(i,j)
            u(i,j,k,nnew)=u(i,j,k,nnew)*umask_wet(i,j)
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)*umask_wet(i,j)
            u_stokes(i,j,k)=u_stokes(i,j,k)-DCs(i,0)
            u_stokes(i,j,k)=u_stokes(i,j,k)*umask(i,j)
            u_stokes(i,j,k)=u_stokes(i,j,k)*umask_wet(i,j)
            DiaU3wrk(i,j,k,ctx%diag%m3pgrd)=DiaU3wrk(i,j,k,ctx%diag%m3pgrd)-              &
     &                             Dwrk(i,ctx%diag%m2pgrd)
            DiaU3wrk(i,j,k,ctx%diag%m3vvis)=DiaU3wrk(i,j,k,ctx%diag%m3vvis)-              &
     &                             Dwrk(i,ctx%diag%m2bstr)
            DiaU3wrk(i,j,k,ctx%diag%m3xvis)=DiaU3wrk(i,j,k,ctx%diag%m3xvis)-              &
     &                             Dwrk(i,ctx%diag%m2xvis)
            DiaU3wrk(i,j,k,ctx%diag%m3yvis)=DiaU3wrk(i,j,k,ctx%diag%m3yvis)-              &
     &                             Dwrk(i,ctx%diag%m2yvis)
            DiaU3wrk(i,j,k,ctx%diag%m3hvis)=DiaU3wrk(i,j,k,ctx%diag%m3hvis)-              &
     &                             Dwrk(i,ctx%diag%m2hvis)
            DiaU3wrk(i,j,k,ctx%diag%m3xadv)=DiaU3wrk(i,j,k,ctx%diag%m3xadv)-              &
     &                             Dwrk(i,ctx%diag%m2xadv)
            DiaU3wrk(i,j,k,ctx%diag%m3yadv)=DiaU3wrk(i,j,k,ctx%diag%m3yadv)-              &
     &                             Dwrk(i,ctx%diag%m2yadv)
            DiaU3wrk(i,j,k,ctx%diag%m3hadv)=DiaU3wrk(i,j,k,ctx%diag%m3hadv)-              &
     &                             Dwrk(i,ctx%diag%m2hadv)
            DiaU3wrk(i,j,k,ctx%diag%m3hjvf)=DiaU3wrk(i,j,k,ctx%diag%m3hjvf)-              &
     &                             Dwrk(i,ctx%diag%m2hjvf)
            DiaU3wrk(i,j,k,ctx%diag%m3kvrf)=DiaU3wrk(i,j,k,ctx%diag%m3kvrf)-              &
     &                             Dwrk(i,ctx%diag%m2kvrf)
            DiaU3wrk(i,j,k,ctx%diag%m3wrol)=DiaU3wrk(i,j,k,ctx%diag%m3wrol)-              &
     &                             Dwrk(i,ctx%diag%m2wrol)
            DiaU3wrk(i,j,k,ctx%diag%m3wbrk)=DiaU3wrk(i,j,k,ctx%diag%m3wbrk)-              &
     &                             Dwrk(i,ctx%diag%m2wbrk)
          END DO
        END DO
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            DO idiag=1,ctx%config%ndm3d
              DiaU3wrk(i,j,k,idiag)=DiaU3wrk(i,j,k,idiag)*umask(i,j)
            END DO
          END DO
        END DO
!
!-----------------------------------------------------------------------
!  Time step momentum equation in the ETA-direction.
!-----------------------------------------------------------------------
!
        IF (j.ge.JstrV) THEN
          DO i=Istr,Iend
            AK(i,0)=0.5_rk*(Akv(i,j-1,0)+                               &
     &                      Akv(i,j  ,0))
            DO k=1,ctx%config%nlev
              AK(i,k)=0.5_rk*(Akv(i,j-1,k)+                             &
     &                        Akv(i,j  ,k))
              Hzk(i,k)=0.5_rk*(Hz(i,j-1,k)+                             &
     &                         Hz(i,j  ,k))
              oHz(i,k)=1.0_rk/Hzk(i,k)
            END DO
          END DO
!
!  Time step right-hand-side terms.
!
          IF (ctx%step.eq.ctx%first_step) THEN
            cff=0.25_rk*ctx%config%dt
          ELSE IF (ctx%step.eq.(ctx%first_step+1)) THEN
            cff=0.25_rk*ctx%config%dt*3.0_rk/2.0_rk
          ELSE
            cff=0.25_rk*ctx%config%dt*23.0_rk/12.0_rk
          END IF
          DO i=Istr,Iend
            DC(i,0)=cff*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
          END DO
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              v(i,j,k,nnew)=v(i,j,k,nnew)+DC(i,0)*rv(i,j,k,nrhs)
              v(i,j,k,nnew)=v(i,j,k,nnew)*oHz(i,k)
              DO idiag=1,ctx%diag%m3pgrd
                DiaV3wrk(i,j,k,idiag)=(DiaV3wrk(i,j,k,idiag)+           &
     &                                 DC(i,0)*                         &
     &                                 DiaRV(i,j,k,nrhs,idiag))*        &
     &                                oHz(i,k)
              END DO
              DiaV3wrk(i,j,k,ctx%diag%m3xvis)=DiaV3wrk(i,j,k,ctx%diag%m3xvis)*oHz(i,k)
              DiaV3wrk(i,j,k,ctx%diag%m3yvis)=DiaV3wrk(i,j,k,ctx%diag%m3yvis)*oHz(i,k)
              DiaV3wrk(i,j,k,ctx%diag%m3hvis)=DiaV3wrk(i,j,k,ctx%diag%m3hvis)*oHz(i,k)
              DiaV3wrk(i,j,k,ctx%diag%m3vvis)=DiaV3wrk(i,j,k,ctx%diag%m3vvis)*oHz(i,k)
              DiaV3wrk(i,j,k,ctx%diag%m3rate)=DiaV3wrk(i,j,k,ctx%diag%m3rate)*oHz(i,k)
            END DO
          END DO
!
!  Use conservative, parabolic spline reconstruction of vertical
!  viscosity derivatives.  Then, time step vertical viscosity term
!  implicitly by solving a tridiagonal system.
!
          cff1=1.0_rk/6.0_rk
          DO k=1,ctx%config%nlev-1
            DO i=Istr,Iend
              FC(i,k)=cff1*Hzk(i,k  )-ctx%config%dt*AK(i,k-1)*oHz(i,k  )
              CF(i,k)=cff1*Hzk(i,k+1)-ctx%config%dt*AK(i,k+1)*oHz(i,k+1)
            END DO
          END DO
          DO i=Istr,Iend
            CF(i,0)=0.0_rk
            DC(i,0)=0.0_rk
          END DO
!
!  LU decomposition and forward substitution.
!
          cff1=1.0_rk/3.0_rk
          DO k=1,ctx%config%nlev-1
            DO i=Istr,Iend
              BC(i,k)=cff1*(Hzk(i,k)+Hzk(i,k+1))+                       &
     &                ctx%config%dt*AK(i,k)*(oHz(i,k)+oHz(i,k+1))
              cff=1.0_rk/(BC(i,k)-FC(i,k)*CF(i,k-1))
              CF(i,k)=cff*CF(i,k)
              DC(i,k)=cff*(v(i,j,k+1,nnew)-v(i,j,k,nnew)-               &
     &                     FC(i,k)*DC(i,k-1))
            END DO
          END DO
!
!  Backward substitution.
!
          DO i=Istr,Iend
            DC(i,ctx%config%nlev)=0.0_rk
          END DO
          DO k=ctx%config%nlev-1,1,-1
            DO i=Istr,Iend
              DC(i,k)=DC(i,k)-CF(i,k)*DC(i,k+1)
            END DO
          END DO
!
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              DC(i,k)=DC(i,k)*AK(i,k)
              cff=ctx%config%dt*oHz(i,k)*(DC(i,k)-DC(i,k-1))
              v(i,j,k,nnew)=v(i,j,k,nnew)+cff
              DiaV3wrk(i,j,k,ctx%diag%m3vvis)=DiaV3wrk(i,j,k,ctx%diag%m3vvis)+cff
            END DO
          END DO
!
!  Replace INTERIOR POINTS incorrect vertical mean with more accurate
!  barotropic component, vbar=DV_avg1/(D*om_v). Recall that, D=CF(:,0).
!
          DO i=Istr,Iend
            CF(i,0)=Hzk(i,1)
            DC(i,0)=v(i,j,1,nnew)*Hzk(i,1)
            DCs(i,0)=v_stokes(i,j,1)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2pgrd)=DiaV3wrk(i,j,1,ctx%diag%m3pgrd)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2bstr)=DiaV3wrk(i,j,1,ctx%diag%m3vvis)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2xvis)=DiaV3wrk(i,j,1,ctx%diag%m3xvis)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2yvis)=DiaV3wrk(i,j,1,ctx%diag%m3yvis)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2hvis)=DiaV3wrk(i,j,1,ctx%diag%m3hvis)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2xadv)=DiaV3wrk(i,j,1,ctx%diag%m3xadv)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2yadv)=DiaV3wrk(i,j,1,ctx%diag%m3yadv)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2hadv)=DiaV3wrk(i,j,1,ctx%diag%m3hadv)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2hjvf)=DiaV3wrk(i,j,1,ctx%diag%m3hjvf)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2kvrf)=DiaV3wrk(i,j,1,ctx%diag%m3kvrf)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2wrol)=DiaV3wrk(i,j,1,ctx%diag%m3wrol)*Hzk(i,1)
            Dwrk(i,ctx%diag%m2wbrk)=DiaV3wrk(i,j,1,ctx%diag%m3wbrk)*Hzk(i,1)
          END DO
          DO k=2,ctx%config%nlev
            DO i=Istr,Iend
              CF(i,0)=CF(i,0)+Hzk(i,k)
              DC(i,0)=DC(i,0)+v(i,j,k,nnew)*Hzk(i,k)
              DCs(i,0)=DCs(i,0)+v_stokes(i,j,k)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2pgrd)=Dwrk(i,ctx%diag%m2pgrd)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3pgrd)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2bstr)=Dwrk(i,ctx%diag%m2bstr)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3vvis)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2xvis)=Dwrk(i,ctx%diag%m2xvis)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3xvis)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2yvis)=Dwrk(i,ctx%diag%m2yvis)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3yvis)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2hvis)=Dwrk(i,ctx%diag%m2hvis)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3hvis)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2xadv)=Dwrk(i,ctx%diag%m2xadv)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3xadv)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2yadv)=Dwrk(i,ctx%diag%m2yadv)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3yadv)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2hadv)=Dwrk(i,ctx%diag%m2hadv)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3hadv)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2hjvf)=Dwrk(i,ctx%diag%m2hjvf)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3hjvf)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2kvrf)=Dwrk(i,ctx%diag%m2kvrf)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3kvrf)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2wrol)=Dwrk(i,ctx%diag%m2wrol)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3wrol)*Hzk(i,k)
              Dwrk(i,ctx%diag%m2wbrk)=Dwrk(i,ctx%diag%m2wbrk)+                            &
     &                       DiaV3wrk(i,j,k,ctx%diag%m3wbrk)*Hzk(i,k)
            END DO
          END DO
          DO i=Istr,Iend
            cff1=1.0_rk/(CF(i,0)*om_v(i,j))
            DC(i,0)=(DC(i,0)*om_v(i,j)-DV_avg1(i,j))*cff1    ! recursive
            cff2=1.0_rk/CF(i,0)
            DCs(i,0)=DCs(i,0)*cff2-vbar_stokes(i,j)          ! recursive
            DO idiag=1,ctx%diag%m2pgrd
              Dwrk(i,idiag)=(Dwrk(i,idiag)*om_v(i,j)-                   &
     &                       DiaV2wrk(i,j,idiag))*cff1
            END DO
            Dwrk(i,ctx%diag%m2bstr)=(Dwrk(i,ctx%diag%m2bstr)*om_v(i,j)-                   &
     &                      DiaV2wrk(i,j,ctx%diag%m2bstr)-DiaV2wrk(i,j,ctx%diag%m2sstr))* &
     &                     cff1
          END DO
!
!  Couple and update new solution.
!
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              v(i,j,k,nnew)=v(i,j,k,nnew)-DC(i,0)
              v(i,j,k,nnew)=v(i,j,k,nnew)*vmask(i,j)
              v(i,j,k,nnew)=v(i,j,k,nnew)*vmask_wet(i,j)
              rv(i,j,k,nrhs)=rv(i,j,k,nrhs)*vmask_wet(i,j)
              v_stokes(i,j,k)=v_stokes(i,j,k)-DCs(i,0)
              v_stokes(i,j,k)=v_stokes(i,j,k)*vmask(i,j)
              v_stokes(i,j,k)=v_stokes(i,j,k)*vmask_wet(i,j)
              DiaV3wrk(i,j,k,ctx%diag%m3pgrd)=DiaV3wrk(i,j,k,ctx%diag%m3pgrd)-            &
     &                               Dwrk(i,ctx%diag%m2pgrd)
              DiaV3wrk(i,j,k,ctx%diag%m3vvis)=DiaV3wrk(i,j,k,ctx%diag%m3vvis)-            &
     &                               Dwrk(i,ctx%diag%m2bstr)
              DiaV3wrk(i,j,k,ctx%diag%m3xvis)=DiaV3wrk(i,j,k,ctx%diag%m3xvis)-            &
     &                               Dwrk(i,ctx%diag%m2xvis)
              DiaV3wrk(i,j,k,ctx%diag%m3yvis)=DiaV3wrk(i,j,k,ctx%diag%m3yvis)-            &
     &                               Dwrk(i,ctx%diag%m2yvis)
              DiaV3wrk(i,j,k,ctx%diag%m3hvis)=DiaV3wrk(i,j,k,ctx%diag%m3hvis)-            &
     &                               Dwrk(i,ctx%diag%m2hvis)
              DiaV3wrk(i,j,k,ctx%diag%m3xadv)=DiaV3wrk(i,j,k,ctx%diag%m3xadv)-            &
     &                               Dwrk(i,ctx%diag%m2xadv)
              DiaV3wrk(i,j,k,ctx%diag%m3yadv)=DiaV3wrk(i,j,k,ctx%diag%m3yadv)-            &
     &                               Dwrk(i,ctx%diag%m2yadv)
              DiaV3wrk(i,j,k,ctx%diag%m3hadv)=DiaV3wrk(i,j,k,ctx%diag%m3hadv)-            &
     &                               Dwrk(i,ctx%diag%m2hadv)
              DiaV3wrk(i,j,k,ctx%diag%m3hjvf)=DiaV3wrk(i,j,k,ctx%diag%m3hjvf)-            &
     &                               Dwrk(i,ctx%diag%m2hjvf)
              DiaV3wrk(i,j,k,ctx%diag%m3kvrf)=DiaV3wrk(i,j,k,ctx%diag%m3kvrf)-            &
     &                               Dwrk(i,ctx%diag%m2kvrf)
              DiaV3wrk(i,j,k,ctx%diag%m3wrol)=DiaV3wrk(i,j,k,ctx%diag%m3wrol)-            &
     &                               Dwrk(i,ctx%diag%m2wrol)
              DiaV3wrk(i,j,k,ctx%diag%m3wbrk)=DiaV3wrk(i,j,k,ctx%diag%m3wbrk)-            &
     &                               Dwrk(i,ctx%diag%m2wbrk)
            END DO
          END DO
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              DO idiag=1,ctx%config%ndm3d
                DiaV3wrk(i,j,k,idiag)=DiaV3wrk(i,j,k,idiag)*vmask(i,j)
              END DO
            END DO
          END DO
        END IF
      END DO
!
!-----------------------------------------------------------------------
!  Set lateral boundary conditions.
!-----------------------------------------------------------------------
!
      CALL services%apply_momentum_boundaries(ctx,u,v,status)
      IF (.not.status%ok()) RETURN

!
!-----------------------------------------------------------------------
!  Apply momentum transport point sources (like river runoff), if any.
!-----------------------------------------------------------------------
!
      IF (ctx%config%enable_sources) THEN
        DO is=1,sources%count()
          i=sources%isrc(is)
          j=sources%jsrc(is)
          IF (((IstrR.le.i).and.(i.le.IendR)).and.                      &
     &        ((JstrR.le.j).and.(j.le.JendR))) THEN
            IF (INT(sources%direction(is)).eq.0) THEN
              DO k=1,ctx%config%nlev
                cff1=1.0_rk/(on_u(i,j)*                                 &
     &                       0.5_rk*(z_w(i-1,j,k)-z_w(i-1,j,k-1)+       &
     &                               z_w(i  ,j,k)-z_w(i  ,j,k-1)))
                u(i,j,k,nnew)=sources%transport(is,k)*cff1
              END DO
            ELSE IF (INT(sources%direction(is)).eq.1) THEN
              DO k=1,ctx%config%nlev
                cff1=1.0_rk/(om_v(i,j)*                                 &
     &                       0.5_rk*(z_w(i,j-1,k)-z_w(i,j-1,k-1)+       &
     &                               z_w(i,j  ,k)-z_w(i,j  ,k-1)))
                v(i,j,k,nnew)=sources%transport(is,k)*cff1
              END DO
            END IF
          END IF
        END DO
      END IF
!
!-----------------------------------------------------------------------
!  Couple 2D and 3D momentum equations.
!-----------------------------------------------------------------------
!
!  Couple velocity component in the XI-direction.
!
      DO j=JstrT,JendT
        DO i=IstrP,IendT
          DC(i,0)=0.0_rk
          CF(i,0)=0.0_rk
          CFs(i,0)=0.0_rk
          FC(i,0)=0.0_rk
        END DO
!
!  Compute thicknesses of U-boxes DC(i,1:N), total depth of the water
!  column DC(i,0), and incorrect vertical mean CF(i,0).  Notice that
!  barotropic component is replaced with its fast-time averaged
!  values.
!
        DO k=1,ctx%config%nlev
          DO i=IstrP,IendT
            cff=0.5_rk*on_u(i,j)
            DC(i,k)=cff*(Hz(i,j,k)+Hz(i-1,j,k))
            DC(i,0)=DC(i,0)+DC(i,k)
            CF(i,0)=CF(i,0)+                                            &
     &              DC(i,k)*u(i,j,k,nnew)
            CFs(i,0)=CFs(i,0)+                                          &
     &               DC(i,k)*u_stokes(i,j,k)
          END DO
        END DO
        DO i=IstrP,IendT
          cff1=DC(i,0)                                  ! intermediate
          cff2=DC(i,0)*ubar_stokes(i,j)
          DC(i,0)=1.0_rk/DC(i,0)                        ! recursive
          CF(i,0)=DC(i,0)*(CF(i,0)-DU_avg1(i,j))        ! recursive
          CFs(i,0)=DC(i,0)*(CFs(i,0)-cff2)              ! recursive
          ubar(i,j,1)=DC(i,0)*DU_avg1(i,j)
          ubar(i,j,1)=ubar(i,j,1)*umask_wet(i,j)
          ubar(i,j,2)=ubar(i,j,1)
          DiaU2wrk(i,j,ctx%diag%m2rate)=ubar(i,j,1)-DiaU2int(i,j,ctx%diag%m2rate)*DC(i,0)
          DiaU2int(i,j,ctx%diag%m2rate)=ubar(i,j,1)*cff1
        END DO
!
!  Convert the units of the fast-time integrated change in mass flux
!  diagnostic values to change in velocity (m s-1).
!
        DO idiag=1,ctx%config%ndm2d-1
          DO i=IstrP,IendT
            DiaU2wrk(i,j,idiag)=DC(i,0)*DiaU2wrk(i,j,idiag)
            DiaU2wrk(i,j,idiag)=DiaU2wrk(i,j,idiag)*umask(i,j)
          END DO
        END DO
!
!  Replace only BOUNDARY POINTS incorrect vertical mean with more
!  accurate barotropic component, ubar=DU_avg1/(D*on_u). Recall that,
!  D=CF(:,0).
!
!  NOTE:  Only the BOUNDARY POINTS need to be replaced. Avoid redundant
!         update in the interior again for computational purposes which
!         will not affect the nonlinear code.  However, the adjoint
!         code is wrong because the interior solution is corrected
!         twice. The replacement is avoided if the boundary edge is
!         periodic. The J-loop is pipelined, so we need to do a special
!         test for the southern and northern domain edges.
!
        IF (.not.(ctx%topology%composite_west.or.ctx%config%ew_periodic)) THEN
          IF (ctx%topology%western_edge) THEN
            DO k=1,ctx%config%nlev
              u(Istr,j,k,nnew)=u(Istr,j,k,nnew)-CF(Istr,0)
              u(Istr,j,k,nnew)=u(Istr,j,k,nnew)*                        &
     &                         umask(Istr,j)
              u(Istr,j,k,nnew)=u(Istr,j,k,nnew)*                        &
     &                         umask_wet(Istr,j)
              u_stokes(Istr,j,k)=u_stokes(Istr,j,k)-CFs(Istr,0)
              u_stokes(Istr,j,k)=u_stokes(Istr,j,k)*                    &
     &                           umask(Istr,j)
              u_stokes(Istr,j,k)=u_stokes(Istr,j,k)*                    &
     &                           umask_wet(Istr,j)
            END DO
          END IF
        END IF
!
        IF (.not.(ctx%topology%composite_east.or.ctx%config%ew_periodic)) THEN
          IF (ctx%topology%eastern_edge) THEN
            DO k=1,ctx%config%nlev
              u(Iend+1,j,k,nnew)=u(Iend+1,j,k,nnew)-CF(Iend+1,0)
              u(Iend+1,j,k,nnew)=u(Iend+1,j,k,nnew)*                    &
     &                           umask(Iend+1,j)
              u(Iend+1,j,k,nnew)=u(Iend+1,j,k,nnew)*                    &
     &                           umask_wet(Iend+1,j)
              u_stokes(Iend+1,j,k)=u_stokes(Iend+1,j,k)-CFs(Iend+1,0)
              u_stokes(Iend+1,j,k)=u_stokes(Iend+1,j,k)*                &
     &                             umask(Iend+1,j)
              u_stokes(Iend+1,j,k)=u_stokes(Iend+1,j,k)*                &
     &                             umask_wet(Iend+1,j)
            END DO
          END IF
        END IF
!
        IF (.not.(ctx%topology%composite_south.or.ctx%config%ns_periodic)) THEN
          IF (j.eq.0) THEN                           ! southern boundary
            DO k=1,ctx%config%nlev                             ! J-loop pipelined
              DO i=IstrU,Iend
                u(i,j,k,nnew)=u(i,j,k,nnew)-CF(i,0)
                u(i,j,k,nnew)=u(i,j,k,nnew)*                            &
     &                        umask(i,j)
                u(i,j,k,nnew)=u(i,j,k,nnew)*                            &
     &                        umask_wet(i,j)
                u_stokes(i,j,k)=u_stokes(i,j,k)-CFs(i,0)
                u_stokes(i,j,k)=u_stokes(i,j,k)*                        &
     &                          umask(i,j)
                u_stokes(i,j,k)=u_stokes(i,j,k)*                        &
     &                          umask_wet(i,j)
              END DO
            END DO
          END IF
        END IF
!
        IF (.not.(ctx%topology%composite_north.or.ctx%config%ns_periodic)) THEN
          IF (j.eq.ctx%config%mm+1) THEN                    ! northern boundary
            DO k=1,ctx%config%nlev                             ! J-loop pipelined
              DO i=IstrU,Iend
                u(i,j,k,nnew)=u(i,j,k,nnew)-CF(i,0)
                u(i,j,k,nnew)=u(i,j,k,nnew)*                            &
     &                        umask(i,j)
                u(i,j,k,nnew)=u(i,j,k,nnew)*                            &
     &                        umask_wet(i,j)
                u_stokes(i,j,k)=u_stokes(i,j,k)-CFs(i,0)
                u_stokes(i,j,k)=u_stokes(i,j,k)*                        &
     &                          umask(i,j)
                u_stokes(i,j,k)=u_stokes(i,j,k)*                        &
     &                          umask_wet(i,j)
              END DO
            END DO
          END IF
        END IF
!
!  Compute correct mass flux, Hz*u/n.
!
        DO k=ctx%config%nlev,1,-1
          DO i=IstrP,IendT
            Huon(i,j,k)=0.5_rk*(Huon(i,j,k)+u(i,j,k,nnew)*DC(i,k))
            Huon(i,j,k)=Huon(i,j,k)+0.5_rk*u_stokes(i,j,k)*DC(i,k)
            FC(i,0)=FC(i,0)+Huon(i,j,k)
            DiaU3wrk(i,j,k,ctx%diag%m3rate)=u(i,j,k,nnew)-DiaU3wrk(i,j,k,ctx%diag%m3rate)
          END DO
        END DO
        DO i=IstrP,IendT
          FC(i,0)=DC(i,0)*(FC(i,0)-DU_avg2(i,j))        ! recursive
        END DO
        DO k=1,ctx%config%nlev
          DO i=IstrP,IendT
            Huon(i,j,k)=Huon(i,j,k)-DC(i,k)*FC(i,0)
          END DO
        END DO
!
!  Couple velocity component in the ETA-direction.
!
        IF (j.ge.Jstr) THEN
          DO i=IstrT,IendT
            DC(i,0)=0.0_rk
            CF(i,0)=0.0_rk
            CFs(i,0)=0.0_rk
            FC(i,0)=0.0_rk
          END DO
!
!  Compute thicknesses of V-boxes DC(i,1:N), total depth of the water
!  column DC(i,0), and incorrect vertical mean CF(i,0).  Notice that
!  barotropic component is replaced with its fast-time averaged
!  values.
!
          DO k=1,ctx%config%nlev
            DO i=IstrT,IendT
              cff=0.5_rk*om_v(i,j)
              DC(i,k)=cff*(Hz(i,j,k)+Hz(i,j-1,k))
              DC(i,0)=DC(i,0)+DC(i,k)
              CF(i,0)=CF(i,0)+                                          &
     &                DC(i,k)*v(i,j,k,nnew)
              CFs(i,0)=CFs(i,0)+                                        &
     &                 DC(i,k)*v_stokes(i,j,k)
            END DO
          END DO
          DO i=IstrT,IendT
            cff1=DC(i,0)                                 ! Intermediate
            cff2=DC(i,0)*vbar_stokes(i,j)
            DC(i,0)=1.0_rk/DC(i,0)                       ! recursive
            CF(i,0)=DC(i,0)*(CF(i,0)-DV_avg1(i,j))       ! recursive
            CFs(i,0)=DC(i,0)*(CFs(i,0)-cff2)             ! recursive
            vbar(i,j,1)=DC(i,0)*DV_avg1(i,j)
            vbar(i,j,1)=vbar(i,j,1)*vmask_wet(i,j)
            vbar(i,j,2)=vbar(i,j,1)
            DiaV2wrk(i,j,ctx%diag%m2rate)=vbar(i,j,1)-                           &
     &                           DiaV2int(i,j,ctx%diag%m2rate)*DC(i,0)
            DiaV2int(i,j,ctx%diag%m2rate)=vbar(i,j,1)*cff1
          END DO
!
!  Convert the units of the fast-time integrated change in mass flux
!  diagnostic values to change in velocity (m s-1).
!
          DO idiag=1,ctx%config%ndm2d-1
            DO i=IstrT,IendT
              DiaV2wrk(i,j,idiag)=DC(i,0)*DiaV2wrk(i,j,idiag)
              DiaV2wrk(i,j,idiag)=DiaV2wrk(i,j,idiag)*vmask(i,j)
            END DO
          END DO
!
!  Replace only BOUNDARY POINTS incorrect vertical mean with more
!  accurate barotropic component, vbar=DV_avg1/(D*om_v).  Recall that,
!  D=CF(:,0).
!
!  NOTE:  Only the BOUNDARY POINTS need to be replaced. Avoid redundant
!         update in the interior again for computational purposes which
!         will not affect the nonlinear code.  However, the adjoint
!         code is wrong because the interior solution is corrected
!         twice. The replacement is avoided if the boundary edge is
!         periodic. The J-loop is pipelined, so we need to do a special
!         test for the southern and northern domain edges.
!
          IF (.not.(ctx%topology%composite_west.or.ctx%config%ew_periodic)) THEN
            IF (ctx%topology%western_edge) THEN
              DO k=1,ctx%config%nlev
                v(Istr-1,j,k,nnew)=v(Istr-1,j,k,nnew)-CF(Istr-1,0)
                v(Istr-1,j,k,nnew)=v(Istr-1,j,k,nnew)*                  &
     &                             vmask(Istr-1,j)
                v(Istr-1,j,k,nnew)=v(Istr-1,j,k,nnew)*                  &
     &                             vmask_wet(Istr-1,j)
                v_stokes(Istr-1,j,k)=v_stokes(Istr-1,j,k)-              &
     &                               CFs(Istr-1,0)
                v_stokes(Istr-1,j,k)=v_stokes(Istr-1,j,k)*              &
     &                               vmask(Istr-1,j)
                v_stokes(Istr-1,j,k)=v_stokes(Istr-1,j,k)*              &
     &                               vmask_wet(Istr-1,j)
              END DO
            END IF
          END IF
!
          IF (.not.(ctx%topology%composite_east.or.ctx%config%ew_periodic)) THEN
            IF (ctx%topology%eastern_edge) THEN
              DO k=1,ctx%config%nlev
                v(Iend+1,j,k,nnew)=v(Iend+1,j,k,nnew)-CF(Iend+1,0)
                v(Iend+1,j,k,nnew)=v(Iend+1,j,k,nnew)*                  &
     &                             vmask(Iend+1,j)
                v(Iend+1,j,k,nnew)=v(Iend+1,j,k,nnew)*                  &
     &                             vmask_wet(Iend+1,j)
                v_stokes(Iend+1,j,k)=v_stokes(Iend+1,j,k)-              &
     &                               CFs(Iend+1,0)
                v_stokes(Iend+1,j,k)=v_stokes(Iend+1,j,k)*              &
     &                               vmask(Iend+1,j)
                v_stokes(Iend+1,j,k)=v_stokes(Iend+1,j,k)*              &
     &                               vmask_wet(Iend+1,j)
              END DO
            END IF
          END IF
!
          IF (.not.(ctx%topology%composite_south.or.ctx%config%ns_periodic)) THEN
            IF (j.eq.1) THEN                         ! southern boundary
              DO k=1,ctx%config%nlev                           ! J-loop pipelined
                DO i=Istr,Iend
                  v(i,j,k,nnew)=v(i,j,k,nnew)-CF(i,0)
                  v(i,j,k,nnew)=v(i,j,k,nnew)*                          &
     &                          vmask(i,j)
                  v(i,j,k,nnew)=v(i,j,k,nnew)*                          &
     &                          vmask_wet(i,j)
                  v_stokes(i,j,k)=v_stokes(i,j,k)-CFs(i,0)
                  v_stokes(i,j,k)=v_stokes(i,j,k)*                      &
     &                            vmask(i,j)
                  v_stokes(i,j,k)=v_stokes(i,j,k)*                      &
     &                            vmask_wet(i,j)
                END DO
              END DO
            END IF
          END IF
!
          IF (.not.(ctx%topology%composite_north.or.ctx%config%ns_periodic)) THEN
            IF (j.eq.ctx%config%mm+1) THEN                  ! northern boundary
              DO k=1,ctx%config%nlev                           ! J-loop pipelined
                DO i=Istr,Iend
                  v(i,j,k,nnew)=v(i,j,k,nnew)-CF(i,0)
                  v(i,j,k,nnew)=v(i,j,k,nnew)*                          &
     &                          vmask(i,j)
                  v(i,j,k,nnew)=v(i,j,k,nnew)*                          &
     &                          vmask_wet(i,j)
                  v_stokes(i,j,k)=v_stokes(i,j,k)-CFs(i,0)
                  v_stokes(i,j,k)=v_stokes(i,j,k)*                      &
     &                            vmask(i,j)
                  v_stokes(i,j,k)=v_stokes(i,j,k)*                      &
     &                            vmask_wet(i,j)
                END DO
              END DO
            END IF
          END IF
!
!  Compute correct mass flux, Hz*v/m.
!
          DO k=ctx%config%nlev,1,-1
            DO i=IstrT,IendT
              Hvom(i,j,k)=0.5_rk*(Hvom(i,j,k)+v(i,j,k,nnew)*DC(i,k))
              Hvom(i,j,k)=Hvom(i,j,k)+0.5_rk*v_stokes(i,j,k)*DC(i,k)
              FC(i,0)=FC(i,0)+Hvom(i,j,k)
              DiaV3wrk(i,j,k,ctx%diag%m3rate)=v(i,j,k,nnew)-                     &
     &                               DiaV3wrk(i,j,k,ctx%diag%m3rate)
            END DO
          END DO
          DO i=IstrT,IendT
            FC(i,0)=DC(i,0)*(FC(i,0)-DV_avg2(i,j))      ! recursive
          END DO
          DO k=1,ctx%config%nlev
            DO i=IstrT,IendT
              Hvom(i,j,k)=Hvom(i,j,k)-DC(i,k)*FC(i,0)
            END DO
          END DO
        END IF
      END DO
!
!-----------------------------------------------------------------------
!  Exchange boundary data.
!-----------------------------------------------------------------------
!
      CALL services%exchange_momentum(ctx,u(:,:,:,nnew),v(:,:,:,nnew), &
     &                                  Huon,Hvom,ubar,vbar,status)
      IF (.not.status%ok()) RETURN

  end subroutine baroclinic_step_uv
end module baroclinic_step_uv_kernel

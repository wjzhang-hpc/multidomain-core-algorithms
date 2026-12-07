module baroclinic_rhs_momentum_kernel
  use baroclinic_kinds, only : rk
  use baroclinic_context, only : baroclinic_context_type
  use baroclinic_views, only : baroclinic_grid_view_type, &
       baroclinic_state_view_type, baroclinic_forcing_view_type, &
       baroclinic_tendency_view_type, baroclinic_climatology_view_type, &
       baroclinic_diagnostics_view_type
  use baroclinic_workspace, only : baroclinic_workspace_type
  use baroclinic_status, only : baroclinic_status_type, &
       BCL_INVALID_ARGUMENT, BCL_UNBOUND_VIEW, BCL_WORKSPACE_ERROR
  implicit none
  private
  public :: baroclinic_rhs_momentum
contains
  subroutine baroclinic_rhs_momentum(ctx, grid, state, forcing, tendency, &
                                     climatology, diagnostics, workspace, status)
    type(baroclinic_context_type), intent(in) :: ctx
    type(baroclinic_grid_view_type), intent(in) :: grid
    type(baroclinic_state_view_type), intent(in) :: state
    type(baroclinic_forcing_view_type), intent(in) :: forcing
    type(baroclinic_tendency_view_type), intent(inout) :: tendency
    type(baroclinic_climatology_view_type), intent(in) :: climatology
    type(baroclinic_diagnostics_view_type), intent(inout) :: diagnostics
    type(baroclinic_workspace_type), intent(inout), target :: workspace
    type(baroclinic_status_type), intent(inout) :: status

    integer :: i, j, k, nrhs
    integer :: Istr, IstrU, Iend, Jstr, JstrV, Jend
    integer :: Istrm1, IstrUm1, Iendp1, Jstrm1, JstrVm1, Jendp1
    real(rk), parameter :: Gadv=-0.25_rk
    real(rk) :: cff, cff1, cff2
    real(rk), pointer, contiguous :: Hz(:,:,:), Huon(:,:,:), Hvom(:,:,:)
    real(rk), pointer, contiguous :: fomn(:,:), om_u(:,:), om_v(:,:)
    real(rk), pointer, contiguous :: on_u(:,:), on_v(:,:)
    real(rk), pointer, contiguous :: bustr(:,:), bvstr(:,:), sustr(:,:), svstr(:,:)
    real(rk), pointer, contiguous :: u(:,:,:,:), v(:,:,:,:), W(:,:,:)
    real(rk), pointer, contiguous :: ru(:,:,:,:), rv(:,:,:,:)
    real(rk), pointer, contiguous :: rufrc(:,:), rvfrc(:,:)
    real(rk), pointer, contiguous :: DiaRUfrc(:,:,:,:), DiaRVfrc(:,:,:,:)
    real(rk), pointer, contiguous :: DiaRU(:,:,:,:,:), DiaRV(:,:,:,:,:)
    real(rk), pointer, contiguous :: FC(:,:)
    real(rk), pointer, contiguous :: Huee(:,:), Huxx(:,:), Hvee(:,:), Hvxx(:,:)
    real(rk), pointer, contiguous :: UFx(:,:), UFe(:,:), VFx(:,:), VFe(:,:)
    real(rk), pointer, contiguous :: uee(:,:), uxx(:,:), vee(:,:), vxx(:,:)

    call status%clear()
    if (.not.ctx%valid()) then
      call status%set(BCL_INVALID_ARGUMENT,'rhs momentum: invalid context'); return
    end if
    if (.not.associated(grid%hz).or..not.associated(grid%fomn).or. &
        .not.associated(grid%om_u).or..not.associated(grid%om_v).or. &
        .not.associated(grid%on_u).or..not.associated(grid%on_v).or. &
        .not.associated(state%u).or..not.associated(state%v).or. &
        .not.associated(state%w).or..not.associated(state%huon).or. &
        .not.associated(state%hvom).or..not.associated(forcing%bustr).or. &
        .not.associated(forcing%bvstr).or..not.associated(forcing%sustr).or. &
        .not.associated(forcing%svstr).or..not.tendency%valid().or. &
        .not.diagnostics%valid()) then
      call status%set(BCL_UNBOUND_VIEW,'rhs momentum: required view is unbound'); return
    end if
    if (ctx%config%enable_m3_nudging.and..not.climatology%valid()) then
      call status%set(BCL_UNBOUND_VIEW,'rhs momentum: climatology view is unbound'); return
    end if
    if (.not.workspace%valid().or.size(workspace%plane,3)<12.or. &
        size(workspace%line_0n,3)<1) then
      call status%set(BCL_WORKSPACE_ERROR,'rhs momentum: insufficient workspace'); return
    end if

    nrhs=ctx%nrhs
    Istr=ctx%bounds%istr; IstrU=ctx%bounds%istr_u; Iend=ctx%bounds%iend
    Jstr=ctx%bounds%jstr; JstrV=ctx%bounds%jstr_v; Jend=ctx%bounds%jend
    Istrm1=ctx%bounds%istr_m1; IstrUm1=ctx%bounds%istr_u_m1
    Iendp1=ctx%bounds%iend_p1
    Jstrm1=ctx%bounds%jstr_m1; JstrVm1=ctx%bounds%jstr_v_m1
    Jendp1=ctx%bounds%jend_p1

    Hz=>grid%hz; fomn=>grid%fomn; om_u=>grid%om_u; om_v=>grid%om_v
    on_u=>grid%on_u; on_v=>grid%on_v
    Huon=>state%huon; Hvom=>state%hvom; u=>state%u; v=>state%v; W=>state%w
    bustr=>forcing%bustr; bvstr=>forcing%bvstr
    sustr=>forcing%sustr; svstr=>forcing%svstr
    ru=>tendency%ru; rv=>tendency%rv; rufrc=>tendency%rufrc; rvfrc=>tendency%rvfrc
    DiaRUfrc=>diagnostics%ru_force; DiaRVfrc=>diagnostics%rv_force
    DiaRU=>diagnostics%ru; DiaRV=>diagnostics%rv
    FC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,1)
    Huee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,1)
    Huxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,2)
    Hvee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,3)
    Hvxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,4)
    UFx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,5)
    UFe(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,6)
    VFx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,7)
    VFe(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,8)
    uee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,9)
    uxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,10)
    vee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,11)
    vxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,12)
      K_LOOP : DO k=1,ctx%config%nlev
!
!-----------------------------------------------------------------------
!  Add in Coriolis terms.
!-----------------------------------------------------------------------
!
        DO j=JstrV-1,Jend
          DO i=IstrU-1,Iend
            cff=0.5_rk*Hz(i,j,k)*fomn(i,j)
            UFx(i,j)=cff*(v(i,j  ,k,nrhs)+                              &
     &                    v(i,j+1,k,nrhs))
            VFe(i,j)=cff*(u(i  ,j,k,nrhs)+                              &
     &                    u(i+1,j,k,nrhs))
          END DO
        END DO
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff1=0.5_rk*(UFx(i,j)+UFx(i-1,j))
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)+cff1
            DiaRU(i,j,k,nrhs,ctx%diag%m3fcor)=cff1
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff1=0.5_rk*(VFe(i,j)+VFe(i,j-1))
            rv(i,j,k,nrhs)=rv(i,j,k,nrhs)-cff1
            DiaRV(i,j,k,nrhs,ctx%diag%m3fcor)=-cff1
          END DO
        END DO
!
!-----------------------------------------------------------------------
!  Add in nudging of 3D momentum climatology.
!-----------------------------------------------------------------------
!
        IF (ctx%config%enable_m3_nudging) THEN
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              cff=0.25_rk*(climatology%M3nudgcof(i-1,j,k)+                &
     &                     climatology%M3nudgcof(i  ,j,k))*               &
     &            om_u(i,j)*on_u(i,j)
              ru(i,j,k,nrhs)=ru(i,j,k,nrhs)+                            &
     &                       cff*(Hz(i-1,j,k)+Hz(i,j,k))*               &
     &                       (climatology%uclm(i,j,k)-                    &
     &                        u(i,j,k,nrhs))
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              cff=0.25_rk*(climatology%M3nudgcof(i,j-1,k)+                &
     &                     climatology%M3nudgcof(i,j  ,k))*               &
     &            om_v(i,j)*on_v(i,j)
              rv(i,j,k,nrhs)=rv(i,j,k,nrhs)+                            &
     &                       cff*(Hz(i,j-1,k)+Hz(i,j,k))*               &
     &                       (climatology%vclm(i,j,k)-                    &
     &                        v(i,j,k,nrhs))
            END DO
          END DO
        END IF
!
!-----------------------------------------------------------------------
!  Add in horizontal advection of momentum.
!-----------------------------------------------------------------------
!
!  Compute diagonal [UFx,VFe] and off-diagonal [UFe,VFx] components
!  of tensor of momentum flux due to horizontal advection.
!
        DO j=Jstr,Jend
          DO i=IstrUm1,Iendp1
            uxx(i,j)=u(i-1,j,k,nrhs)-2.0_rk*u(i,j,k,nrhs)+              &
     &               u(i+1,j,k,nrhs)
            Huxx(i,j)=Huon(i-1,j,k)-2.0_rk*Huon(i,j,k)+Huon(i+1,j,k)
          END DO
        END DO
        IF (.not.(ctx%topology%composite_west.or.ctx%config%ew_periodic)) THEN
          IF (ctx%topology%western_edge) THEN
            DO j=Jstr,Jend
              uxx (Istr,j)=uxx (Istr+1,j)
              Huxx(Istr,j)=Huxx(Istr+1,j)
            END DO
          END IF
        END IF
        IF (.not.(ctx%topology%composite_east.or.ctx%config%ew_periodic)) THEN
          IF (ctx%topology%eastern_edge) THEN
            DO j=Jstr,Jend
              uxx (Iend+1,j)=uxx (Iend,j)
              Huxx(Iend+1,j)=Huxx(Iend,j)
            END DO
          END IF
        END IF
!
!  Third-order, upstream bias u-momentum advection with velocity
!  dependent hyperdiffusion.
!
        DO j=Jstr,Jend
          DO i=IstrU-1,Iend
            cff1=u(i  ,j,k,nrhs)+                                       &
     &           u(i+1,j,k,nrhs)
            IF (cff1.gt.0.0_rk) THEN
              cff=uxx(i,j)
            ELSE
              cff=uxx(i+1,j)
            END IF
            UFx(i,j)=0.25_rk*(cff1+Gadv*cff)*                           &
     &               (Huon(i  ,j,k)+                                    &
     &                Huon(i+1,j,k)+                                    &
     &                Gadv*0.5_rk*(Huxx(i  ,j)+                         &
     &                             Huxx(i+1,j)))
          END DO
        END DO
        DO j=Jstrm1,Jendp1
          DO i=IstrU,Iend
            uee(i,j)=u(i,j-1,k,nrhs)-2.0_rk*u(i,j,k,nrhs)+              &
     &               u(i,j+1,k,nrhs)
          END DO
        END DO
        IF (.not.(ctx%topology%composite_south.or.ctx%config%ns_periodic)) THEN
          IF (ctx%topology%southern_edge) THEN
            DO i=IstrU,Iend
              uee(i,Jstr-1)=uee(i,Jstr)
            END DO
          END IF
        END IF
        IF (.not.(ctx%topology%composite_north.or.ctx%config%ns_periodic)) THEN
          IF (ctx%topology%northern_edge) THEN
            DO i=IstrU,Iend
              uee(i,Jend+1)=uee(i,Jend)
            END DO
          END IF
        END IF
        DO j=Jstr,Jend+1
          DO i=IstrU-1,Iend
           Hvxx(i,j)=Hvom(i-1,j,k)-2.0_rk*Hvom(i,j,k)+Hvom(i+1,j,k)
          END DO
        END DO
        DO j=Jstr,Jend+1
          DO i=IstrU,Iend
            cff1=u(i,j  ,k,nrhs)+                                       &
     &           u(i,j-1,k,nrhs)
            cff2=Hvom(i,j,k)+Hvom(i-1,j,k)
            IF (cff2.gt.0.0_rk) THEN
              cff=uee(i,j-1)
            ELSE
              cff=uee(i,j)
            END IF
            UFe(i,j)=0.25_rk*(cff1+Gadv*cff)*                           &
     &               (cff2+Gadv*0.5_rk*(Hvxx(i  ,j)+                    &
     &                                  Hvxx(i-1,j)))
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istrm1,Iendp1
            vxx(i,j)=v(i-1,j,k,nrhs)-2.0_rk*v(i,j,k,nrhs)+              &
     &               v(i+1,j,k,nrhs)
          END DO
        END DO
        IF (.not.(ctx%topology%composite_west.or.ctx%config%ew_periodic)) THEN
          IF (ctx%topology%western_edge) THEN
            DO j=JstrV,Jend
              vxx(Istr-1,j)=vxx(Istr,j)
            END DO
          END IF
        END IF
        IF (.not.(ctx%topology%composite_east.or.ctx%config%ew_periodic)) THEN
          IF (ctx%topology%eastern_edge) THEN
            DO j=JstrV,Jend
              vxx(Iend+1,j)=vxx(Iend,j)
            END DO
          END IF
        END IF
        DO j=JstrV-1,Jend
          DO i=Istr,Iend+1
           Huee(i,j)=Huon(i,j-1,k)-2.0_rk*Huon(i,j,k)+Huon(i,j+1,k)
          END DO
        END DO
!
!  Third-order, upstream bias v-momentum advection with velocity
!  dependent hyperdiffusion.
!
        DO j=JstrV,Jend
          DO i=Istr,Iend+1
            cff1=v(i  ,j,k,nrhs)+                                       &
     &           v(i-1,j,k,nrhs)
            cff2=Huon(i,j,k)+Huon(i,j-1,k)
            IF (cff2.gt.0.0_rk) THEN
              cff=vxx(i-1,j)
            ELSE
              cff=vxx(i,j)
            END IF
            VFx(i,j)=0.25_rk*(cff1+Gadv*cff)*                           &
     &               (cff2+Gadv*0.5_rk*(Huee(i,j  )+                    &
     &                                  Huee(i,j-1)))
          END DO
        END DO
        DO j=JstrVm1,Jendp1
          DO i=Istr,Iend
            vee(i,j)=v(i,j-1,k,nrhs)-2.0_rk*v(i,j,k,nrhs)+              &
     &               v(i,j+1,k,nrhs)
            Hvee(i,j)=Hvom(i,j-1,k)-2.0_rk*Hvom(i,j,k)+Hvom(i,j+1,k)
          END DO
        END DO
        IF (.not.(ctx%topology%composite_south.or.ctx%config%ns_periodic)) THEN
          IF (ctx%topology%southern_edge) THEN
            DO i=Istr,Iend
              vee (i,Jstr)=vee (i,Jstr+1)
              Hvee(i,Jstr)=Hvee(i,Jstr+1)
            END DO
          END IF
        END IF
        IF (.not.(ctx%topology%composite_north.or.ctx%config%ns_periodic)) THEN
          IF (ctx%topology%northern_edge) THEN
            DO i=Istr,Iend
              vee (i,Jend+1)=vee (i,Jend)
              Hvee(i,Jend+1)=Hvee(i,Jend)
            END DO
          END IF
        END IF
        DO j=JstrV-1,Jend
          DO i=Istr,Iend
            cff1=v(i,j  ,k,nrhs)+                                       &
     &           v(i,j+1,k,nrhs)
            IF (cff1.gt.0.0_rk) THEN
              cff=vee(i,j)
            ELSE
              cff=vee(i,j+1)
            END IF
            VFe(i,j)=0.25_rk*(cff1+Gadv*cff)*                           &
     &               (Hvom(i,j  ,k)+                                    &
     &                Hvom(i,j+1,k)+                                    &
     &                Gadv*0.5_rk*(Hvee(i,j  )+                         &
     &                             Hvee(i,j+1)))
          END DO
        END DO
!
!  Add in horizontal advection.
!
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff1=UFx(i,j)-UFx(i-1,j)
            cff2=UFe(i,j+1)-UFe(i,j)
            cff=cff1+cff2
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)-cff
            DiaRU(i,j,k,nrhs,ctx%diag%m3xadv)=-cff1
            DiaRU(i,j,k,nrhs,ctx%diag%m3yadv)=-cff2
            DiaRU(i,j,k,nrhs,ctx%diag%m3hadv)=-cff
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff1=VFx(i+1,j)-VFx(i,j)
            cff2=VFe(i,j)-VFe(i,j-1)
            cff=cff1+cff2
            rv(i,j,k,nrhs)=rv(i,j,k,nrhs)-cff
            DiaRV(i,j,k,nrhs,ctx%diag%m3xadv)=-cff1
            DiaRV(i,j,k,nrhs,ctx%diag%m3yadv)=-cff2
            DiaRV(i,j,k,nrhs,ctx%diag%m3hadv)=-cff
          END DO
        END DO
      END DO K_LOOP
!
      J_LOOP : DO j=Jstr,Jend
!
!-----------------------------------------------------------------------
!  Add in vertical advection.
!-----------------------------------------------------------------------
!
        cff1=9.0_rk/16.0_rk
        cff2=1.0_rk/16.0_rk
        DO k=2,ctx%config%nlev-2
          DO i=IstrU,Iend
            FC(i,k)=(cff1*(u(i,j,k  ,nrhs)+                             &
     &                     u(i,j,k+1,nrhs))-                            &
     &               cff2*(u(i,j,k-1,nrhs)+                             &
     &                     u(i,j,k+2,nrhs)))*                           &
     &              (cff1*(W(i  ,j,k)+                                  &
     &                     W(i-1,j,k))-                                 &
     &               cff2*(W(i+1,j,k)+                                  &
     &                     W(i-2,j,k)))
          END DO
        END DO
        DO i=IstrU,Iend
          FC(i,ctx%config%nlev)=0.0_rk
          FC(i,ctx%config%nlev-1)=(cff1*(u(i,j,ctx%config%nlev-1,nrhs)+                     &
     &                         u(i,j,ctx%config%nlev  ,nrhs))-                    &
     &                   cff2*(u(i,j,ctx%config%nlev-2,nrhs)+                     &
     &                         u(i,j,ctx%config%nlev  ,nrhs)))*                   &
     &                  (cff1*(W(i  ,j,ctx%config%nlev-1)+                        &
     &                         W(i-1,j,ctx%config%nlev-1))-                       &
     &                   cff2*(W(i+1,j,ctx%config%nlev-1)+                        &
     &                         W(i-2,j,ctx%config%nlev-1)))
          FC(i,1)=(cff1*(u(i,j,1,nrhs)+                                 &
     &                   u(i,j,2,nrhs))-                                &
     &             cff2*(u(i,j,1,nrhs)+                                 &
     &                   u(i,j,3,nrhs)))*                               &
     &            (cff1*(W(i  ,j,1)+                                    &
     &                   W(i-1,j,1))-                                   &
     &             cff2*(W(i+1,j,1)+                                    &
     &                   W(i-2,j,1)))
          FC(i,0)=0.0_rk
        END DO
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            cff=FC(i,k)-FC(i,k-1)
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)-cff
            DiaRU(i,j,k,nrhs,ctx%diag%m3vadv)=-cff
          END DO
        END DO
        IF (j.ge.JstrV) THEN
          cff1=9.0_rk/16.0_rk
          cff2=1.0_rk/16.0_rk
          DO k=2,ctx%config%nlev-2
            DO i=Istr,Iend
              FC(i,k)=(cff1*(v(i,j,k  ,nrhs)+                           &
     &                       v(i,j,k+1,nrhs))-                          &
     &                 cff2*(v(i,j,k-1,nrhs)+                           &
     &                       v(i,j,k+2,nrhs)))*                         &
     &                (cff1*(W(i,j  ,k)+                                &
     &                       W(i,j-1,k))-                               &
     &                 cff2*(W(i,j+1,k)+                                &
     &                       W(i,j-2,k)))
            END DO
          END DO
          DO i=Istr,Iend
            FC(i,ctx%config%nlev)=0.0_rk
            FC(i,ctx%config%nlev-1)=(cff1*(v(i,j,ctx%config%nlev-1,nrhs)+                   &
     &                           v(i,j,ctx%config%nlev  ,nrhs))-                  &
     &                     cff2*(v(i,j,ctx%config%nlev-2,nrhs)+                   &
     &                           v(i,j,ctx%config%nlev  ,nrhs)))*                 &
     &                    (cff1*(W(i,j  ,ctx%config%nlev-1)+                      &
     &                           W(i,j-1,ctx%config%nlev-1))-                     &
     &                     cff2*(W(i,j+1,ctx%config%nlev-1)+                      &
     &                           W(i,j-2,ctx%config%nlev-1)))
            FC(i,1)=(cff1*(v(i,j,1,nrhs)+                               &
     &                     v(i,j,2,nrhs))-                              &
     &               cff2*(v(i,j,1,nrhs)+                               &
     &                     v(i,j,3,nrhs)))*                             &
     &              (cff1*(W(i,j  ,1)+                                  &
     &                     W(i,j-1,1))-                                 &
     &               cff2*(W(i,j+1,1)+                                  &
     &                     W(i,j-2,1)))
            FC(i,0)=0.0_rk
          END DO
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              cff=FC(i,k)-FC(i,k-1)
              rv(i,j,k,nrhs)=rv(i,j,k,nrhs)-cff
              DiaRV(i,j,k,nrhs,ctx%diag%m3vadv)=-cff
            END DO
          END DO
        END IF
!
!-----------------------------------------------------------------------
!  Compute forcing term for the 2D momentum equations.
!-----------------------------------------------------------------------
!
!  Vertically integrate baroclinic right-hand-side terms. If not
!  body force stresses, add in the difference between surface and
!  bottom stresses.
!
        DO i=IstrU,Iend
          rufrc(i,j)=ru(i,j,1,nrhs)
          DiaRUfrc(i,j,3,ctx%diag%m2pgrd)=DiaRU(i,j,1,nrhs,ctx%diag%m3pgrd)
          DiaRUfrc(i,j,3,ctx%diag%m2fcor)=DiaRU(i,j,1,nrhs,ctx%diag%m3fcor)
          DiaRUfrc(i,j,3,ctx%diag%m2xadv)=DiaRU(i,j,1,nrhs,ctx%diag%m3xadv)
          DiaRUfrc(i,j,3,ctx%diag%m2yadv)=DiaRU(i,j,1,nrhs,ctx%diag%m3yadv)
          DiaRUfrc(i,j,3,ctx%diag%m2hadv)=DiaRU(i,j,1,nrhs,ctx%diag%m3hadv)
          DiaRUfrc(i,j,3,ctx%diag%m2xvis)=0.0_rk
          DiaRUfrc(i,j,3,ctx%diag%m2yvis)=0.0_rk
          DiaRUfrc(i,j,3,ctx%diag%m2hvis)=0.0_rk
        END DO
        DO k=2,ctx%config%nlev
          DO i=IstrU,Iend
            rufrc(i,j)=rufrc(i,j)+ru(i,j,k,nrhs)
            DiaRUfrc(i,j,3,ctx%diag%m2pgrd)=DiaRUfrc(i,j,3,ctx%diag%m2pgrd)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3pgrd)
            DiaRUfrc(i,j,3,ctx%diag%m2fcor)=DiaRUfrc(i,j,3,ctx%diag%m2fcor)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3fcor)
            DiaRUfrc(i,j,3,ctx%diag%m2xadv)=DiaRUfrc(i,j,3,ctx%diag%m2xadv)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3xadv)
            DiaRUfrc(i,j,3,ctx%diag%m2yadv)=DiaRUfrc(i,j,3,ctx%diag%m2yadv)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3yadv)
            DiaRUfrc(i,j,3,ctx%diag%m2hadv)=DiaRUfrc(i,j,3,ctx%diag%m2hadv)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3hadv)
          END DO
        END DO
        DO i=IstrU,Iend
          cff=om_u(i,j)*on_u(i,j)
          cff1= sustr(i,j)*cff
          cff2=-bustr(i,j)*cff
          rufrc(i,j)=rufrc(i,j)+cff1+cff2
          DiaRUfrc(i,j,3,ctx%diag%m2sstr)=cff1
          DiaRUfrc(i,j,3,ctx%diag%m2bstr)=cff2
        END DO
        IF (j.ge.JstrV) THEN
          DO i=Istr,Iend
            rvfrc(i,j)=rv(i,j,1,nrhs)
            DiaRVfrc(i,j,3,ctx%diag%m2pgrd)=DiaRV(i,j,1,nrhs,ctx%diag%m3pgrd)
            DiaRVfrc(i,j,3,ctx%diag%m2fcor)=DiaRV(i,j,1,nrhs,ctx%diag%m3fcor)
            DiaRVfrc(i,j,3,ctx%diag%m2xadv)=DiaRV(i,j,1,nrhs,ctx%diag%m3xadv)
            DiaRVfrc(i,j,3,ctx%diag%m2yadv)=DiaRV(i,j,1,nrhs,ctx%diag%m3yadv)
            DiaRVfrc(i,j,3,ctx%diag%m2hadv)=DiaRV(i,j,1,nrhs,ctx%diag%m3hadv)
            DiaRVfrc(i,j,3,ctx%diag%m2hvis)=0.0_rk
            DiaRVfrc(i,j,3,ctx%diag%m2xvis)=0.0_rk
            DiaRVfrc(i,j,3,ctx%diag%m2yvis)=0.0_rk
          END DO
          DO k=2,ctx%config%nlev
            DO i=Istr,Iend
              rvfrc(i,j)=rvfrc(i,j)+rv(i,j,k,nrhs)
              DiaRVfrc(i,j,3,ctx%diag%m2pgrd)=DiaRVfrc(i,j,3,ctx%diag%m2pgrd)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3pgrd)
              DiaRVfrc(i,j,3,ctx%diag%m2fcor)=DiaRVfrc(i,j,3,ctx%diag%m2fcor)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3fcor)
              DiaRVfrc(i,j,3,ctx%diag%m2xadv)=DiaRVfrc(i,j,3,ctx%diag%m2xadv)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3xadv)
              DiaRVfrc(i,j,3,ctx%diag%m2yadv)=DiaRVfrc(i,j,3,ctx%diag%m2yadv)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3yadv)
              DiaRVfrc(i,j,3,ctx%diag%m2hadv)=DiaRVfrc(i,j,3,ctx%diag%m2hadv)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3hadv)
            END DO
          END DO
          DO i=Istr,Iend
            cff=om_v(i,j)*on_v(i,j)
            cff1= svstr(i,j)*cff
            cff2=-bvstr(i,j)*cff
            rvfrc(i,j)=rvfrc(i,j)+cff1+cff2
            DiaRVfrc(i,j,3,ctx%diag%m2sstr)=cff1
            DiaRVfrc(i,j,3,ctx%diag%m2bstr)=cff2
          END DO
        END IF
      END DO J_LOOP
!

  end subroutine baroclinic_rhs_momentum
end module baroclinic_rhs_momentum_kernel

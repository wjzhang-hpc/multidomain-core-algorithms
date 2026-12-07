module baroclinic_pressure_gradient_kernel
  use baroclinic_kinds,only:rk
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_views
  use baroclinic_workspace,only:baroclinic_workspace_type
  use baroclinic_status,only:baroclinic_status_type,BCL_INVALID_ARGUMENT, &
       BCL_UNBOUND_VIEW,BCL_WORKSPACE_ERROR
  implicit none
  private
  public::baroclinic_pressure_gradient
contains
  subroutine baroclinic_pressure_gradient(ctx,grid,state,tendency,diagnostics,workspace,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(in)::state
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_status_type),intent(inout)::status
    integer::i,j,k,nrhs
    integer::Istr,IstrB,IstrP,IstrR,IstrT,IstrM,IstrU
    integer::Iend,IendB,IendP,IendR,IendT
    integer::Jstr,JstrB,JstrP,JstrR,JstrT,JstrM,JstrV
    integer::Jend,JendB,JendP,JendR,JendT
    integer::Istrm3,Istrm2,Istrm1,IstrUm2,IstrUm1,Iendp1,Iendp2,Iendp2i,Iendp3
    integer::Jstrm3,Jstrm2,Jstrm1,JstrVm2,JstrVm1,Jendp1,Jendp2,Jendp2i,Jendp3
    real(rk),parameter::OneFifth=0.2_rk,OneTwelfth=1.0_rk/12.0_rk,eps=1.0e-10_rk
    real(rk)::GRho,GRho0,HalfGRho,cff,cff1,cff2
    real(rk),pointer,contiguous::om_v(:,:),on_u(:,:),Hz(:,:,:),z_r(:,:,:),z_w(:,:,:),rho(:,:,:)
    real(rk),pointer,contiguous::DiaRU(:,:,:,:,:),DiaRV(:,:,:,:,:),ru(:,:,:,:),rv(:,:,:,:)
    real(rk),pointer,contiguous::P(:,:,:),dR(:,:),dZ(:,:),FC(:,:),aux(:,:),dRx(:,:),dZx(:,:)
    call status%clear()
    if(.not.ctx%valid().or.ctx%config%gravity<=0.0_rk.or.ctx%config%rho0<=0.0_rk)then
      call status%set(BCL_INVALID_ARGUMENT,'pressure gradient: invalid context');return
    end if
    if(.not.associated(grid%om_v).or..not.associated(grid%on_u).or. &
       .not.associated(grid%hz).or..not.associated(grid%z_r).or. &
       .not.associated(grid%z_w).or..not.associated(state%rho).or. &
       .not.associated(tendency%ru).or..not.associated(tendency%rv).or. &
       .not.associated(diagnostics%ru).or..not.associated(diagnostics%rv))then
      call status%set(BCL_UNBOUND_VIEW,'pressure gradient: required view unbound');return
    end if
    if(.not.workspace%valid())then
      call status%set(BCL_WORKSPACE_ERROR,'pressure gradient: workspace invalid');return
    end if
    nrhs=ctx%nrhs
    Istr=ctx%bounds%istr;IstrB=ctx%bounds%istr_b;IstrP=ctx%bounds%istr_p;IstrR=ctx%bounds%istr_r
    IstrT=ctx%bounds%istr_t;IstrM=ctx%bounds%istr_m1;IstrU=ctx%bounds%istr_u
    Iend=ctx%bounds%iend;IendB=ctx%bounds%iend_b;IendP=ctx%bounds%iend_p
    IendR=ctx%bounds%iend_r;IendT=ctx%bounds%iend_t
    Jstr=ctx%bounds%jstr;JstrB=ctx%bounds%jstr_b;JstrP=ctx%bounds%jstr_p;JstrR=ctx%bounds%jstr_r
    JstrT=ctx%bounds%jstr_t;JstrM=ctx%bounds%jstr_m1;JstrV=ctx%bounds%jstr_v
    Jend=ctx%bounds%jend;JendB=ctx%bounds%jend_b;JendP=ctx%bounds%jend_p
    JendR=ctx%bounds%jend_r;JendT=ctx%bounds%jend_t
    Istrm3=ctx%bounds%istr_m3;Istrm2=ctx%bounds%istr_m2;Istrm1=ctx%bounds%istr_m1
    IstrUm2=ctx%bounds%istr_u_m2;IstrUm1=ctx%bounds%istr_u_m1
    Iendp1=ctx%bounds%iend_p1;Iendp2=ctx%bounds%iend_p2;Iendp2i=ctx%bounds%iend_p2i;Iendp3=ctx%bounds%iend_p3
    Jstrm3=ctx%bounds%jstr_m3;Jstrm2=ctx%bounds%jstr_m2;Jstrm1=ctx%bounds%jstr_m1
    JstrVm2=ctx%bounds%jstr_v_m2;JstrVm1=ctx%bounds%jstr_v_m1
    Jendp1=ctx%bounds%jend_p1;Jendp2=ctx%bounds%jend_p2;Jendp2i=ctx%bounds%jend_p2i;Jendp3=ctx%bounds%jend_p3
    om_v=>grid%om_v;on_u=>grid%on_u;Hz=>grid%hz;z_r=>grid%z_r;z_w=>grid%z_w;rho=>state%rho
    ru=>tendency%ru;rv=>tendency%rv;DiaRU=>diagnostics%ru;DiaRV=>diagnostics%rv
    P(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s, &
      1:ctx%config%nlev)=>workspace%volume(:,:,:,1)
    dR(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,1)
    dZ(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,2)
    FC(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,1)
    aux(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,2)
    dRx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,3)
    dZx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,4)
      GRho=ctx%config%gravity/ctx%config%rho0
      GRho0=1000.0_rk*GRho
      HalfGRho=0.5_rk*GRho
!
!  Compute kinematic pressure: P/rho0 (m2/s2).
!
      DO j=JstrV-1,Jend
        DO k=1,ctx%config%nlev-1
          DO i=IstrU-1,Iend
            dR(i,k)=rho(i,j,k+1)-rho(i,j,k)
            dZ(i,k)=z_r(i,j,k+1)-z_r(i,j,k)
          END DO
        END DO
        DO i=IstrU-1,Iend
          dR(i,ctx%config%nlev)=dR(i,ctx%config%nlev-1)
          dZ(i,ctx%config%nlev)=dZ(i,ctx%config%nlev-1)
          dR(i,0)=dR(i,1)
          dZ(i,0)=dZ(i,1)
        END DO
        DO k=ctx%config%nlev,1,-1
          DO i=IstrU-1,Iend
            cff=2.0_rk*dR(i,k)*dR(i,k-1)
            IF (cff.gt.eps) THEN
              dR(i,k)=cff/(dR(i,k)+dR(i,k-1))
            ELSE
              dR(i,k)=0.0_rk
            END IF
            dZ(i,k)=2.0_rk*dZ(i,k)*dZ(i,k-1)/(dZ(i,k)+dZ(i,k-1))
          END DO
        END DO
        DO i=IstrU-1,Iend
          cff1=1.0_rk/(z_r(i,j,ctx%config%nlev)-z_r(i,j,ctx%config%nlev-1))
          cff2=0.5_rk*(rho(i,j,ctx%config%nlev)-rho(i,j,ctx%config%nlev-1))*                &
     &         (z_w(i,j,ctx%config%nlev)-z_r(i,j,ctx%config%nlev))*cff1
          P(i,j,ctx%config%nlev)=ctx%config%gravity*z_w(i,j,ctx%config%nlev)+                                &
     &                 GRho*(rho(i,j,ctx%config%nlev)+cff2)*                      &
     &                 (z_w(i,j,ctx%config%nlev)-z_r(i,j,ctx%config%nlev))
        END DO
        DO k=ctx%config%nlev-1,1,-1
          DO i=IstrU-1,Iend
            P(i,j,k)=P(i,j,k+1)+                                        &
     &               HalfGRho*((rho(i,j,k+1)+rho(i,j,k))*               &
     &                         (z_r(i,j,k+1)-z_r(i,j,k))-               &
     &                         OneFifth*                                &
     &                         ((dR(i,k+1)-dR(i,k))*                    &
     &                          (z_r(i,j,k+1)-z_r(i,j,k)-               &
     &                           OneTwelfth*                            &
     &                           (dZ(i,k+1)+dZ(i,k)))-                  &
     &                          (dZ(i,k+1)-dZ(i,k))*                    &
     &                          (rho(i,j,k+1)-rho(i,j,k)-               &
     &                           OneTwelfth*                            &
     &                           (dR(i,k+1)+dR(i,k)))))
          END DO
        END DO
      END DO
!
!-----------------------------------------------------------------------
!  Compute XI-component pressure gradient term.
!-----------------------------------------------------------------------
!
      DO k=ctx%config%nlev,1,-1
        DO j=Jstr,Jend
          DO i=IstrU-1,Iend+1
            aux(i,j)=z_r(i,j,k)-z_r(i-1,j,k)
            FC(i,j)=rho(i,j,k)-rho(i-1,j,k)
          END DO
        END DO
!
        DO j=Jstr,Jend
          DO i=IstrU-1,Iend
            cff=2.0_rk*aux(i,j)*aux(i+1,j)
            IF (cff.gt.eps) THEN
              cff1=1.0_rk/(aux(i,j)+aux(i+1,j))
              dZx(i,j)=cff*cff1
            ELSE
              dZx(i,j)=0.0_rk
            END IF
            cff1=2.0_rk*FC(i,j)*FC(i+1,j)
            IF (cff1.gt.eps) THEN
              cff2=1.0_rk/(FC(i,j)+FC(i+1,j))
              dRx(i,j)=cff1*cff2
            ELSE
              dRx(i,j)=0.0_rk
            END IF
          END DO
        END DO
!
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            ru(i,j,k,nrhs)=on_u(i,j)*0.5_rk*                            &
     &                     (Hz(i,j,k)+Hz(i-1,j,k))*                     &
     &                     (P(i-1,j,k)-P(i,j,k)-                        &
     &                      HalfGRho*                                   &
     &                      ((rho(i,j,k)+rho(i-1,j,k))*                 &
     &                       (z_r(i,j,k)-z_r(i-1,j,k))-                 &
     &                        OneFifth*                                 &
     &                        ((dRx(i,j)-dRx(i-1,j))*                   &
     &                         (z_r(i,j,k)-z_r(i-1,j,k)-                &
     &                          OneTwelfth*                             &
     &                          (dZx(i,j)+dZx(i-1,j)))-                 &
     &                         (dZx(i,j)-dZx(i-1,j))*                   &
     &                         (rho(i,j,k)-rho(i-1,j,k)-                &
     &                          OneTwelfth*                             &
     &                          (dRx(i,j)+dRx(i-1,j))))))
            DiaRU(i,j,k,nrhs,ctx%diag%m3pgrd)=ru(i,j,k,nrhs)
          END DO
        END DO
      END DO
!
!-----------------------------------------------------------------------
!  ETA-component pressure gradient term.
!-----------------------------------------------------------------------
!
      DO k=ctx%config%nlev,1,-1
        DO j=JstrV-1,Jend+1
          DO i=Istr,Iend
            aux(i,j)=z_r(i,j,k)-z_r(i,j-1,k)
            FC(i,j)=rho(i,j,k)-rho(i,j-1,k)
          END DO
        END DO
!
        DO j=JstrV-1,Jend
          DO i=Istr,Iend
            cff=2.0_rk*aux(i,j)*aux(i,j+1)
            IF (cff.gt.eps) THEN
              cff1=1.0_rk/(aux(i,j)+aux(i,j+1))
              dZx(i,j)=cff*cff1
            ELSE
              dZx(i,j)=0.0_rk
            END IF
            cff1=2.0_rk*FC(i,j)*FC(i,j+1)
            IF (cff1.gt.eps) THEN
              cff2=1.0_rk/(FC(i,j)+FC(i,j+1))
              dRx(i,j)=cff1*cff2
            ELSE
              dRx(i,j)=0.0_rk
            END IF
          END DO
        END DO
!
        DO j=JstrV,Jend
          DO i=Istr,Iend
            rv(i,j,k,nrhs)=om_v(i,j)*0.5_rk*                            &
     &                     (Hz(i,j,k)+Hz(i,j-1,k))*                     &
     &                     (P(i,j-1,k)-P(i,j,k)-                        &
     &                      HalfGRho*                                   &
     &                      ((rho(i,j,k)+rho(i,j-1,k))*                 &
     &                       (z_r(i,j,k)-z_r(i,j-1,k))-                 &
     &                        OneFifth*                                 &
     &                        ((dRx(i,j)-dRx(i,j-1))*                   &
     &                         (z_r(i,j,k)-z_r(i,j-1,k)-                &
     &                          OneTwelfth*                             &
     &                          (dZx(i,j)+dZx(i,j-1)))-                 &
     &                         (dZx(i,j)-dZx(i,j-1))*                   &
     &                         (rho(i,j,k)-rho(i,j-1,k)-                &
     &                          OneTwelfth*                             &
     &                          (dRx(i,j)+dRx(i,j-1))))))
            DiaRV(i,j,k,nrhs,ctx%diag%m3pgrd)=rv(i,j,k,nrhs)
          END DO
        END DO
      END DO
!

  end subroutine baroclinic_pressure_gradient
end module baroclinic_pressure_gradient_kernel

module barotropic_transport_kernel
  use barotropic_kinds,only:rk
  use barotropic_context,only:barotropic_context_type
  use barotropic_views
  use barotropic_workspace,only:barotropic_workspace_type
  use barotropic_service_api,only:barotropic_services_type,BARO_RHO_POINT,BARO_U_POINT,BARO_V_POINT
  use barotropic_status,only:barotropic_status_type
  implicit none
  private
  public::barotropic_prepare_transport
contains
  subroutine barotropic_prepare_transport(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status,active)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state
    type(barotropic_coupling_view_type),intent(inout)::coupling
    type(barotropic_mixing_view_type),intent(in)::mixing
    type(barotropic_tendency_view_type),intent(inout)::tendency
    type(barotropic_climatology_view_type),intent(in)::climatology
    type(barotropic_diagnostics_view_type),intent(inout)::diagnostics
    type(barotropic_source_view_type),intent(in)::sources
    type(barotropic_workspace_type),intent(inout),target::workspace
    type(barotropic_services_type),intent(in)::services
    type(barotropic_status_type),intent(inout)::status
    logical,intent(out)::active

    logical :: CORRECTOR_2D_STEP
    integer :: i,is,j,ptsk,idiag,krhs,kstp,knew,nstp,nnew
    integer :: LBi,UBi,LBj,UBj,IminS,ImaxS,JminS,JmaxS
    integer :: Istr,IstrB,IstrP,IstrR,IstrT,IstrM,IstrU
    integer :: Iend,IendB,IendP,IendR,IendT
    integer :: Jstr,JstrB,JstrP,JstrR,JstrT,JstrM,JstrV
    integer :: Jend,JendB,JendP,JendR,JendT
    integer :: Istrm3,Istrm2,Istrm1,IstrUm2,IstrUm1
    integer :: Iendp1,Iendp2,Iendp2i,Iendp3
    integer :: Jstrm3,Jstrm2,Jstrm1,JstrVm2,JstrVm1
    integer :: Jendp1,Jendp2,Jendp2i,Jendp3
    real(rk) :: cff,cff1,cff2,cff3,cff4,cff5,cff6,cff7,cff8
    real(rk) :: fac,fac1,fac2,fac3

    LBi=ctx%bounds%lbi;UBi=ctx%bounds%ubi;LBj=ctx%bounds%lbj;UBj=ctx%bounds%ubj
    krhs=ctx%krhs;kstp=ctx%kstp;knew=ctx%knew;nstp=ctx%nstp;nnew=ctx%nnew
    IminS=ctx%bounds%imin_s;ImaxS=ctx%bounds%imax_s
    JminS=ctx%bounds%jmin_s;JmaxS=ctx%bounds%jmax_s
    Istr=ctx%bounds%istr;Iend=ctx%bounds%iend;Jstr=ctx%bounds%jstr;Jend=ctx%bounds%jend
    IstrB=ctx%bounds%istr_b;IendB=ctx%bounds%iend_b;JstrB=ctx%bounds%jstr_b;JendB=ctx%bounds%jend_b
    IstrP=ctx%bounds%istr_p;IendP=ctx%bounds%iend_p;JstrP=ctx%bounds%jstr_p;JendP=ctx%bounds%jend_p
    IstrR=ctx%bounds%istr_r;IendR=ctx%bounds%iend_r;JstrR=ctx%bounds%jstr_r;JendR=ctx%bounds%jend_r
    IstrT=ctx%bounds%istr_t;IendT=ctx%bounds%iend_t;JstrT=ctx%bounds%jstr_t;JendT=ctx%bounds%jend_t
    IstrU=ctx%bounds%istr_u;JstrV=ctx%bounds%jstr_v
    Istrm3=ctx%bounds%istr_m3;Istrm2=ctx%bounds%istr_m2;Istrm1=ctx%bounds%istr_m1
    IstrUm2=ctx%bounds%istr_u_m2;IstrUm1=ctx%bounds%istr_u_m1
    Iendp1=ctx%bounds%iend_p1;Iendp2=ctx%bounds%iend_p2;Iendp2i=ctx%bounds%iend_p2i;Iendp3=ctx%bounds%iend_p3
    Jstrm3=ctx%bounds%jstr_m3;Jstrm2=ctx%bounds%jstr_m2;Jstrm1=ctx%bounds%jstr_m1
    JstrVm2=ctx%bounds%jstr_v_m2;JstrVm1=ctx%bounds%jstr_v_m1
    Jendp1=ctx%bounds%jend_p1;Jendp2=ctx%bounds%jend_p2;Jendp2i=ctx%bounds%jend_p2i;Jendp3=ctx%bounds%jend_p3
    ptsk=3-ctx%kstp
    CORRECTOR_2D_STEP=.not.ctx%predictor_2d_step

    associate(fomn=>grid%fomn,h=>grid%h,om_u=>grid%om_u,om_v=>grid%om_v, &
      on_u=>grid%on_u,on_v=>grid%on_v,omn=>grid%omn,pm=>grid%pm,pn=>grid%pn, &
      pmon_r=>grid%pmon_r,pnom_r=>grid%pnom_r,pmon_p=>grid%pmon_p,pnom_p=>grid%pnom_p, &
      om_r=>grid%om_r,on_r=>grid%on_r,om_p=>grid%om_p,on_p=>grid%on_p, &
      visc2_p=>mixing%visc2_p,visc2_r=>mixing%visc2_r,rhoA=>coupling%rho_a,rhoS=>coupling%rho_s, &
      DU_avg1=>coupling%du_avg1,DU_avg2=>coupling%du_avg2,DV_avg1=>coupling%dv_avg1,DV_avg2=>coupling%dv_avg2, &
      Zt_avg1=>coupling%zt_avg1,rufrc=>coupling%rufrc,rvfrc=>coupling%rvfrc, &
      ru=>tendency%ru,rv=>tendency%rv,DiaU2wrk=>diagnostics%u2wrk,DiaV2wrk=>diagnostics%v2wrk, &
      DiaRUbar=>diagnostics%rubar,DiaRVbar=>diagnostics%rvbar,DiaU2int=>diagnostics%u2int,DiaV2int=>diagnostics%v2int, &
      DiaRUfrc=>diagnostics%rufrc,DiaRVfrc=>diagnostics%rvfrc,rubar=>state%rubar,rvbar=>state%rvbar, &
      rzeta=>state%rzeta,ubar=>state%ubar,vbar=>state%vbar,zeta=>state%zeta, &
      Dgrad=>workspace%dgrad,Dnew=>workspace%dnew,Drhs=>workspace%drhs,Drhs_p=>workspace%drhs_p,Dstp=>workspace%dstp, &
      DUon=>workspace%duon,DVom=>workspace%dvom,UFe=>workspace%ufe,UFx=>workspace%ufx,VFe=>workspace%vfe,VFx=>workspace%vfx, &
      grad=>workspace%grad,gzeta=>workspace%gzeta,gzeta2=>workspace%gzeta2,gzetaSA=>workspace%gzetasa, &
      rhs_ubar=>workspace%rhs_ubar,rhs_vbar=>workspace%rhs_vbar,rhs_zeta=>workspace%rhs_zeta, &
      zeta_new=>workspace%zeta_new,zwrk=>workspace%zwrk,Uwrk=>workspace%uwrk,Vwrk=>workspace%vwrk, &
      DiaU2rhs=>workspace%dia_u2_rhs,DiaV2rhs=>workspace%dia_v2_rhs, &
      pmask=>grid%pmask, &
      rmask=>grid%rmask, &
      umask=>grid%umask, &
      vmask=>grid%vmask, &
      rurol2d=>mixing%rurol2d, &
      rvrol2d=>mixing%rvrol2d, &
      rubrk2d=>mixing%rubrk2d, &
      rvbrk2d=>mixing%rvbrk2d, &
      rukvf2d=>mixing%rukvf2d, &
      rvkvf2d=>mixing%rvkvf2d, &
      bh=>state%bh, &
      qsp=>state%qsp, &
      zetaw=>state%zetaw, &
      ubar_stokes=>state%ubar_stokes, &
      vbar_stokes=>state%vbar_stokes, &
      pmask_full=>grid%pmask_full, &
      rmask_full=>grid%rmask_full, &
      umask_full=>grid%umask_full, &
      vmask_full=>grid%vmask_full, &
      pmask_wet=>grid%pmask_wet, &
      rmask_wet=>grid%rmask_wet, &
      umask_wet=>grid%umask_wet, &
      vmask_wet=>grid%vmask_wet, &
      rmask_wet_avg=>grid%rmask_wet_avg, &
      DUSon=>workspace%duson, &
      DVSom=>workspace%dvsom, &
      DUSom=>workspace%dusom, &
      DVSon=>workspace%dvson, &
      wetdry=>workspace%wetdry)
    active=.true.
      ptsk=3-kstp
      CORRECTOR_2D_STEP=.not.ctx%predictor_2d_step
!
!-----------------------------------------------------------------------
!  Compute total depth (m) and vertically integrated mass fluxes.
!-----------------------------------------------------------------------
!
!  In distributed-memory, the I- and J-ranges are different and a
!  special exchange is done to avoid having three ghost points for
!  high order numerical stencils. Notice that a private array is
!  passed below to the exchange routine. It also applies periodic
!  boundary conditions, if appropriate and no partitions in I- or
!  J-directions.
!
      DO j=JstrV-2,Jendp2
        DO i=IstrU-2,Iendp2
          Drhs(i,j)=zeta(i,j,krhs)+h(i,j)
        END DO
      END DO
      DO j=JstrV-2,Jendp2
        DO i=IstrU-1,Iendp2
          cff=0.5_rk*on_u(i,j)
          cff1=cff*(Drhs(i,j)+Drhs(i-1,j))
          DUon(i,j)=ubar(i,j,krhs)*cff1
          cff5=ABS(ABS(umask_wet(i,j))-1.0_rk)
          cff6=0.5_rk+DSIGN(0.5_rk,ubar_stokes(i,j))*umask_wet(i,j)
          cff7=0.5_rk*umask_wet(i,j)*cff5+cff6*(1.0_rk-cff5)
          cff1=cff1*cff7
          DUSon(i,j)=ubar_stokes(i,j)*cff1
          DUon(i,j)=DUon(i,j)+DUSon(i,j)
        END DO
      END DO
      DO j=JstrV-1,Jendp2
        DO i=IstrU-2,Iendp2
          cff=0.5_rk*om_v(i,j)
          cff1=cff*(Drhs(i,j)+Drhs(i,j-1))
          DVom(i,j)=vbar(i,j,krhs)*cff1
          cff5=ABS(ABS(vmask_wet(i,j))-1.0_rk)
          cff6=0.5_rk+DSIGN(0.5_rk,vbar_stokes(i,j))*vmask_wet(i,j)
          cff7=0.5_rk*vmask_wet(i,j)*cff5+cff6*(1.0_rk-cff5)
          cff1=cff1*cff7
          DVSom(i,j)=vbar_stokes(i,j)*cff1
          DVom(i,j)=DVom(i,j)+DVSom(i,j)
        END DO
      END DO
!
      IF (ctx%ew_periodic.or.ctx%ns_periodic) THEN
      call services%exchange_2d(ctx,IminS,ImaxS,JminS,JmaxS,DUon,BARO_U_POINT,status)
      if(.not.status%ok())return
      call services%exchange_2d(ctx,IminS,ImaxS,JminS,JmaxS,DVom,BARO_V_POINT,status)
      if(.not.status%ok())return
      END IF
      call services%mp_exchange_2d(ctx,IminS,ImaxS,JminS,JmaxS,DUon,DVom,status=status)
      if(.not.status%ok())return
!
!  Set vertically integrated mass fluxes DUon and DVom along the open
!  boundaries in such a way that the integral volume is conserved.
!
      IF (ctx%volume_conservation) THEN
      call services%set_duv_boundary_flux(ctx,grid,state,Drhs,DUon,DVom,status)
      if(.not.status%ok())return
      END IF
!
!-----------------------------------------------------------------------
!  Compute time averaged fields over all short time-steps.
!-----------------------------------------------------------------------
!
      IF (ctx%predictor_2d_step) THEN
        IF (ctx%iif.eq.1) THEN
!
!  Reset arrays for 2D fields averaged within the short time-steps.
!
          cff2=(-1.0_rk/12.0_rk)*ctx%weight(2,ctx%iif+1)
          DO j=JstrR,JendR
            DO i=IstrR,IendR
              Zt_avg1(i,j)=0.0_rk
            END DO
            DO i=Istr,IendR
              DU_avg1(i,j)=0.0_rk
              DU_avg2(i,j)=cff2*DUon(i,j)
            END DO
          END DO
          DO j=Jstr,JendR
            DO i=IstrR,IendR
              DV_avg1(i,j)=0.0_rk
              DV_avg2(i,j)=cff2*DVom(i,j)
            END DO
          END DO
        ELSE
!
!  Accumulate field averages of previous time-step after they are
!  computed in the previous corrector step, updated their boundaries,
!  and synchronized.
!
          cff1=ctx%weight(1,ctx%iif-1)
          cff2=(8.0_rk/12.0_rk)*ctx%weight(2,ctx%iif  )-                 &
     &         (1.0_rk/12.0_rk)*ctx%weight(2,ctx%iif+1)
          DO j=JstrR,JendR
            DO i=IstrR,IendR
              Zt_avg1(i,j)=Zt_avg1(i,j)+cff1*zeta(i,j,krhs)
            END DO
            DO i=Istr,IendR
              DU_avg1(i,j)=DU_avg1(i,j)+cff1*DUon(i,j)
              DU_avg1(i,j)=DU_avg1(i,j)-cff1*DUSon(i,j)
              DU_avg2(i,j)=DU_avg2(i,j)+cff2*DUon(i,j)
            END DO
          END DO
          DO j=Jstr,JendR
            DO i=IstrR,IendR
              DV_avg1(i,j)=DV_avg1(i,j)+cff1*DVom(i,j)
              DV_avg1(i,j)=DV_avg1(i,j)-cff1*DVSom(i,j)
              DV_avg2(i,j)=DV_avg2(i,j)+cff2*DVom(i,j)
            END DO
          END DO
        END IF
      ELSE
        IF (ctx%iif.eq.1) THEN
          cff2=ctx%weight(2,ctx%iif)
        ELSE
          cff2=(5.0_rk/12.0_rk)*ctx%weight(2,ctx%iif)
        END IF
        DO j=JstrR,JendR
          DO i=Istr,IendR
            DU_avg2(i,j)=DU_avg2(i,j)+cff2*DUon(i,j)
          END DO
        END DO
        DO j=Jstr,JendR
          DO i=IstrR,IendR
            DV_avg2(i,j)=DV_avg2(i,j)+cff2*DVom(i,j)
          END DO
        END DO
      END IF
!
!  After all fast time steps are completed, apply boundary conditions
!  to time averaged fields.
!
      IF ((ctx%iif.eq.(ctx%nfast+1)).and.ctx%predictor_2d_step) THEN
        IF (ctx%ew_periodic.or.ctx%ns_periodic) THEN
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,Zt_avg1,BARO_RHO_POINT,status)
      if(.not.status%ok())return
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,DU_avg1,BARO_U_POINT,status)
      if(.not.status%ok())return
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,DV_avg1,BARO_V_POINT,status)
      if(.not.status%ok())return
        END IF
      call services%mp_exchange_2d(ctx,LBi,UBi,LBj,UBj,Zt_avg1,DU_avg1,DV_avg1,status=status)
      if(.not.status%ok())return
      END IF
!
!-----------------------------------------------------------------------
!  Compute new wet/dry masks.
!-----------------------------------------------------------------------
!
      call services%update_wetdry(ctx,grid,state,coupling,status)
      if(.not.status%ok())return
!
!  Do not perform the actual time stepping during the auxiliary
!  (ctx%nfast+1) time step.
!
      IF (ctx%iif.gt.ctx%nfast) THEN
        active=.false.
        RETURN
      END IF
!
    end associate
  end subroutine barotropic_prepare_transport
end module barotropic_transport_kernel

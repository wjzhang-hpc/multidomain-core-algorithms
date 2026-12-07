module barotropic_momentum_kernel
  use barotropic_kinds,only:rk
  use barotropic_context,only:barotropic_context_type
  use barotropic_views
  use barotropic_workspace,only:barotropic_workspace_type
  use barotropic_service_api,only:barotropic_services_type,BARO_RHO_POINT,BARO_U_POINT,BARO_V_POINT
  use barotropic_status,only:barotropic_status_type
  implicit none
  private
  public::barotropic_advance_momentum
contains
  subroutine barotropic_advance_momentum(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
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
      DiaU2rhs=>workspace%dia_u2_rhs,DiaV2rhs=>workspace%dia_v2_rhs)
!=======================================================================
!  Compute right-hand-side for the 2D momentum equations.
!=======================================================================
!
!-----------------------------------------------------------------------
!  Compute pressure gradient terms.
!-----------------------------------------------------------------------
!
      cff1=0.5_rk*ctx%gravity
      cff2=1.0_rk/3.0_rk
      DO j=Jstr,Jend
        DO i=IstrU,Iend
          rhs_ubar(i,j)=cff1*on_u(i,j)*                                 &
     &                  ((h(i-1,j)+                                     &
     &                    h(i ,j))*                                     &
     &                   (gzeta(i-1,j)-                                 &
     &                    gzeta(i  ,j))+                                &
     &                   (h(i-1,j)-                                     &
     &                    h(i  ,j))*                                    &
     &                   (gzetaSA(i-1,j)+                               &
     &                    gzetaSA(i  ,j)+                               &
     &                    cff2*(rhoA(i-1,j)-                            &
     &                          rhoA(i  ,j))*                           &
     &                         (zwrk(i-1,j)-                            &
     &                          zwrk(i  ,j)))+                          &
     &                   (gzeta2(i-1,j)-                                &
     &                    gzeta2(i  ,j)))
          DiaU2rhs(i,j,ctx%diag%m2pgrd)=rhs_ubar(i,j)
        END DO
        IF (j.ge.JstrV) THEN
          DO i=Istr,Iend
            rhs_vbar(i,j)=cff1*om_v(i,j)*                               &
     &                    ((h(i,j-1)+                                   &
     &                      h(i,j  ))*                                  &
     &                     (gzeta(i,j-1)-                               &
     &                      gzeta(i,j  ))+                              &
     &                     (h(i,j-1)-                                   &
     &                      h(i,j  ))*                                  &
     &                     (gzetaSA(i,j-1)+                             &
     &                      gzetaSA(i,j  )+                             &
     &                      cff2*(rhoA(i,j-1)-                          &
     &                            rhoA(i,j  ))*                         &
     &                           (zwrk(i,j-1)-                          &
     &                            zwrk(i,j  )))+                        &
     &                     (gzeta2(i,j-1)-                              &
     &                      gzeta2(i,j  )))
            DiaV2rhs(i,j,ctx%diag%m2pgrd)=rhs_vbar(i,j)
          END DO
        END IF
      END DO
!
!-----------------------------------------------------------------------
!  Add in horizontal advection of momentum.
!-----------------------------------------------------------------------
!
!  Fourth-order, centered differences advection fluxes.
!
      DO j=Jstr,Jend
        DO i=IstrUm1,Iendp1
          grad (i,j)=ubar(i-1,j,krhs)-2.0_rk*ubar(i,j,krhs)+            &
     &               ubar(i+1,j,krhs)
          Dgrad(i,j)=DUon(i-1,j)-2.0_rk*DUon(i,j)+DUon(i+1,j)
        END DO
      END DO
      IF (.not.(ctx%topology%composite_west.or.ctx%ew_periodic)) THEN
        IF (ctx%topology%western_edge) THEN
          DO j=Jstr,Jend
            grad (Istr,j)=grad (Istr+1,j)
            Dgrad(Istr,j)=Dgrad(Istr+1,j)
          END DO
        END IF
      END IF
      IF (.not.(ctx%topology%composite_east.or.ctx%ew_periodic)) THEN
        IF (ctx%topology%eastern_edge) THEN
          DO j=Jstr,Jend
            grad (Iend+1,j)=grad (Iend,j)
            Dgrad(Iend+1,j)=Dgrad(Iend,j)
          END DO
        END IF
      END IF
      cff=1.0_rk/6.0_rk
      DO j=Jstr,Jend
        DO i=IstrU-1,Iend
          UFx(i,j)=0.25_rk*(ubar(i  ,j,krhs)+                           &
     &                      ubar(i+1,j,krhs)-                           &
     &                      cff*(grad (i,j)+grad (i+1,j)))*             &
     &                     (DUon(i,j)+DUon(i+1,j)-                      &
     &                      cff*(Dgrad(i,j)+Dgrad(i+1,j)))
        END DO
      END DO
!
      DO j=Jstrm1,Jendp1
        DO i=IstrU,Iend
          grad(i,j)=ubar(i,j-1,krhs)-2.0_rk*ubar(i,j,krhs)+             &
     &              ubar(i,j+1,krhs)
        END DO
      END DO
      IF (.not.(ctx%topology%composite_south.or.ctx%ns_periodic)) THEN
        IF (ctx%topology%southern_edge) THEN
          DO i=IstrU,Iend
            grad(i,Jstr-1)=grad(i,Jstr)
          END DO
        END IF
      END IF
      IF (.not.(ctx%topology%composite_north.or.ctx%ns_periodic)) THEN
        IF (ctx%topology%northern_edge) THEN
          DO i=IstrU,Iend
            grad(i,Jend+1)=grad(i,Jend)
          END DO
        END IF
      END IF
      DO j=Jstr,Jend+1
        DO i=IstrU-1,Iend
          Dgrad(i,j)=DVom(i-1,j)-2.0_rk*DVom(i,j)+DVom(i+1,j)
        END DO
      END DO
      cff=1.0_rk/6.0_rk
      DO j=Jstr,Jend+1
        DO i=IstrU,Iend
          UFe(i,j)=0.25_rk*(ubar(i,j  ,krhs)+                           &
     &                      ubar(i,j-1,krhs)-                           &
     &                      cff*(grad (i,j)+grad (i,j-1)))*             &
     &                     (DVom(i,j)+DVom(i-1,j)-                      &
     &                      cff*(Dgrad(i,j)+Dgrad(i-1,j)))
        END DO
      END DO
!
      DO j=JstrV,Jend
        DO i=Istrm1,Iendp1
          grad(i,j)=vbar(i-1,j,krhs)-2.0_rk*vbar(i,j,krhs)+             &
     &              vbar(i+1,j,krhs)
        END DO
      END DO
      IF (.not.(ctx%topology%composite_west.or.ctx%ew_periodic)) THEN
        IF (ctx%topology%western_edge) THEN
          DO j=JstrV,Jend
            grad(Istr-1,j)=grad(Istr,j)
          END DO
        END IF
      END IF
      IF (.not.(ctx%topology%composite_east.or.ctx%ew_periodic)) THEN
        IF (ctx%topology%eastern_edge) THEN
          DO j=JstrV,Jend
            grad(Iend+1,j)=grad(Iend,j)
          END DO
        END IF
      END IF
      DO j=JstrV-1,Jend
        DO i=Istr,Iend+1
          Dgrad(i,j)=DUon(i,j-1)-2.0_rk*DUon(i,j)+DUon(i,j+1)
        END DO
      END DO
      cff=1.0_rk/6.0_rk
      DO j=JstrV,Jend
        DO i=Istr,Iend+1
          VFx(i,j)=0.25_rk*(vbar(i  ,j,krhs)+                           &
     &                      vbar(i-1,j,krhs)-                           &
     &                      cff*(grad (i,j)+grad (i-1,j)))*             &
     &                     (DUon(i,j)+DUon(i,j-1)-                      &
     &                      cff*(Dgrad(i,j)+Dgrad(i,j-1)))
        END DO
      END DO
!
      DO j=JstrVm1,Jendp1
        DO i=Istr,Iend
          grad(i,j)=vbar(i,j-1,krhs)-2.0_rk*vbar(i,j,krhs)+             &
     &              vbar(i,j+1,krhs)
          Dgrad(i,j)=DVom(i,j-1)-2.0_rk*DVom(i,j)+DVom(i,j+1)
        END DO
      END DO
      IF (.not.(ctx%topology%composite_south.or.ctx%ns_periodic)) THEN
        IF (ctx%topology%southern_edge) THEN
          DO i=Istr,Iend
            grad (i,Jstr)=grad (i,Jstr+1)
            Dgrad(i,Jstr)=Dgrad(i,Jstr+1)
          END DO
        END IF
      END IF
      IF (.not.(ctx%topology%composite_north.or.ctx%ns_periodic)) THEN
        IF (ctx%topology%northern_edge) THEN
          DO i=Istr,Iend
            grad (i,Jend+1)=grad (i,Jend)
            Dgrad(i,Jend+1)=Dgrad(i,Jend)
          END DO
        END IF
      END IF
      cff=1.0_rk/6.0_rk
      DO j=JstrV-1,Jend
        DO i=Istr,Iend
          VFe(i,j)=0.25_rk*(vbar(i,j  ,krhs)+                           &
     &                      vbar(i,j+1,krhs)-                           &
     &                      cff*(grad (i,j)+grad (i,j+1)))*             &
     &                     (DVom(i,j)+DVom(i,j+1)-                      &
     &                      cff*(Dgrad(i,j)+Dgrad(i,j+1)))
        END DO
      END DO
!
!  Add advection to RHS terms.
!
      DO j=Jstr,Jend
        DO i=IstrU,Iend
          cff1=UFx(i,j)-UFx(i-1,j)
          cff2=UFe(i,j+1)-UFe(i,j)
          fac=cff1+cff2
          rhs_ubar(i,j)=rhs_ubar(i,j)-fac
          DiaU2rhs(i,j,ctx%diag%m2xadv)=-cff1
          DiaU2rhs(i,j,ctx%diag%m2yadv)=-cff2
          DiaU2rhs(i,j,ctx%diag%m2hadv)=-fac
        END DO
      END DO
      DO j=JstrV,Jend
        DO i=Istr,Iend
          cff1=VFx(i+1,j)-VFx(i,j)
          cff2=VFe(i,j)-VFe(i,j-1)
          fac=cff1+cff2
          rhs_vbar(i,j)=rhs_vbar(i,j)-fac
          DiaV2rhs(i,j,ctx%diag%m2xadv)=-cff1
          DiaV2rhs(i,j,ctx%diag%m2yadv)=-cff2
          DiaV2rhs(i,j,ctx%diag%m2hadv)=-fac
        END DO
      END DO
!
!-----------------------------------------------------------------------
!  Add in Coriolis term.
!-----------------------------------------------------------------------
!
      DO j=JstrV-1,Jend
        DO i=IstrU-1,Iend
          cff=0.5_rk*Drhs(i,j)*fomn(i,j)
          UFx(i,j)=cff*(vbar(i,j  ,krhs)+                               &
     &                  vbar(i,j+1,krhs))
          VFe(i,j)=cff*(ubar(i  ,j,krhs)+                               &
     &                  ubar(i+1,j,krhs))
        END DO
      END DO
      DO j=Jstr,Jend
        DO i=IstrU,Iend
          fac1=0.5_rk*(UFx(i,j)+UFx(i-1,j))
          rhs_ubar(i,j)=rhs_ubar(i,j)+fac1
          DiaU2rhs(i,j,ctx%diag%m2fcor)=fac1
        END DO
      END DO
      DO j=JstrV,Jend
        DO i=Istr,Iend
          fac1=0.5_rk*(VFe(i,j)+VFe(i,j-1))
          rhs_vbar(i,j)=rhs_vbar(i,j)-fac1
          DiaV2rhs(i,j,ctx%diag%m2fcor)=-fac1
        END DO
      END DO
!
!
!-----------------------------------------------------------------------
!  If horizontal mixing, compute total depth at PSI-points.
!-----------------------------------------------------------------------
!
      DO j=Jstr,Jend+1
        DO i=Istr,Iend+1
          Drhs_p(i,j)=0.25_rk*(Drhs(i,j  )+Drhs(i-1,j  )+               &
     &                         Drhs(i,j-1)+Drhs(i-1,j-1))
        END DO
      END DO
!
!-----------------------------------------------------------------------
!  Add in horizontal harmonic viscosity.
!-----------------------------------------------------------------------
!
!  Compute flux-components of the horizontal divergence of the stress
!  tensor (m5/s2) in XI- and ETA-directions.
!
      DO j=JstrV-1,Jend
        DO i=IstrU-1,Iend
          cff=visc2_r(i,j)*Drhs(i,j)*0.5_rk*                            &
     &        (pmon_r(i,j)*                                             &
     &         ((pn(i  ,j)+pn(i+1,j))*ubar(i+1,j,krhs)-                 &
     &          (pn(i-1,j)+pn(i  ,j))*ubar(i  ,j,krhs))-                &
     &         pnom_r(i,j)*                                             &
     &         ((pm(i,j  )+pm(i,j+1))*vbar(i,j+1,krhs)-                 &
     &          (pm(i,j-1)+pm(i,j  ))*vbar(i,j  ,krhs)))
          UFx(i,j)=on_r(i,j)*on_r(i,j)*cff
          VFe(i,j)=om_r(i,j)*om_r(i,j)*cff
        END DO
      END DO
      DO j=Jstr,Jend+1
        DO i=Istr,Iend+1
          cff=visc2_p(i,j)*Drhs_p(i,j)*0.5_rk*                          &
     &        (pmon_p(i,j)*                                             &
     &         ((pn(i  ,j-1)+pn(i  ,j))*vbar(i  ,j,krhs)-               &
     &          (pn(i-1,j-1)+pn(i-1,j))*vbar(i-1,j,krhs))+              &
     &         pnom_p(i,j)*                                             &
     &         ((pm(i-1,j  )+pm(i,j  ))*ubar(i,j  ,krhs)-               &
     &          (pm(i-1,j-1)+pm(i,j-1))*ubar(i,j-1,krhs)))
          UFe(i,j)=om_p(i,j)*om_p(i,j)*cff
          VFx(i,j)=on_p(i,j)*on_p(i,j)*cff
        END DO
      END DO
!
!  Add in harmonic viscosity.
!
      DO j=Jstr,Jend
        DO i=IstrU,Iend
          cff1=0.5_rk*(pn(i-1,j)+pn(i,j))*(UFx(i,j  )-UFx(i-1,j))
          cff2=0.5_rk*(pm(i-1,j)+pm(i,j))*(UFe(i,j+1)-UFe(i  ,j))
          fac=cff1+cff2
          rhs_ubar(i,j)=rhs_ubar(i,j)+fac
          DiaU2rhs(i,j,ctx%diag%m2hvis)=fac
          DiaU2rhs(i,j,ctx%diag%m2xvis)=cff1
          DiaU2rhs(i,j,ctx%diag%m2yvis)=cff2
        END DO
      END DO
      DO j=JstrV,Jend
        DO i=Istr,Iend
          cff1=0.5_rk*(pn(i,j-1)+pn(i,j))*(VFx(i+1,j)-VFx(i,j  ))
          cff2=0.5_rk*(pm(i,j-1)+pm(i,j))*(VFe(i  ,j)-VFe(i,j-1))
          fac=cff1-cff2
          rhs_vbar(i,j)=rhs_vbar(i,j)+fac
          DiaV2rhs(i,j,ctx%diag%m2hvis)=fac
          DiaV2rhs(i,j,ctx%diag%m2xvis)= cff1
          DiaV2rhs(i,j,ctx%diag%m2yvis)=-cff2
        END DO
      END DO
!
!  Initialize the stress term if no bottom friction is defined.
!
      DO j=Jstr,Jend
        DO i=IstrU,Iend
          DiaU2rhs(i,j,ctx%diag%m2bstr)=0.0_rk
        END DO
      END DO
      DO j=JstrV,Jend
        DO i=Istr,Iend
          DiaV2rhs(i,j,ctx%diag%m2bstr)=0.0_rk
        END DO
      END DO
!
!-----------------------------------------------------------------------
!  Add in nudging of 2D momentum climatology.
!-----------------------------------------------------------------------
!
      IF (ctx%enable_m2_nudging) THEN
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff=0.25_rk*(climatology%m2nudgcof(i-1,j)+                    &
     &                   climatology%m2nudgcof(i  ,j))*                   &
     &          om_u(i,j)*on_u(i,j)
            rhs_ubar(i,j)=rhs_ubar(i,j)+                                &
     &                    cff*(Drhs(i-1,j)+Drhs(i,j))*                  &
     &                        (climatology%ubarclm(i,j)-                  &
     &                         ubar(i,j,krhs))
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff=0.25_rk*(climatology%m2nudgcof(i,j-1)+                    &
     &                   climatology%m2nudgcof(i,j  ))*                   &
     &          om_v(i,j)*on_v(i,j)
            rhs_vbar(i,j)=rhs_vbar(i,j)+                                &
     &                    cff*(Drhs(i,j-1)+Drhs(i,j))*                  &
     &                        (climatology%vbarclm(i,j)-                  &
     &                         vbar(i,j,krhs))
          END DO
        END DO
      END IF
!
!-----------------------------------------------------------------------
!  Coupling between 2D and 3D equations.
!-----------------------------------------------------------------------
!
!  Before the predictor step of the first barotropic time-step,
!  arrays "rufrc" and "rvfrc" contain the vertical integrals of
!  the 3D right-hand-side terms for momentum equations (including
!  surface and bottom stresses, if so prescribed).
!
!  Convert them into forcing terms by subtracting the fast time
!  "rhs_ubar" and "rhs_vbar" from them; Also, immediately apply
!  these forcing terms "rhs_ubar" and "rhs_vbar".
!
!  From now on, these newly computed forcing terms will remain
!  constant during the fast time stepping and will added to
!  "rhs_ubar" and "rhs_vbar" during all subsequent time steps.
!
      IF (ctx%iif.eq.1.and.ctx%predictor_2d_step) THEN
        IF (ctx%iic.eq.ctx%ntfirst) THEN
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              rufrc(i,j)=rufrc(i,j)-rhs_ubar(i,j)
              rhs_ubar(i,j)=rhs_ubar(i,j)+rufrc(i,j)
              ru(i,j,0,nstp)=rufrc(i,j)
              DO idiag=1,ctx%diag%m2pgrd
                DiaRUfrc(i,j,3,idiag)=DiaRUfrc(i,j,3,idiag)-            &
     &                                DiaU2rhs(i,j,idiag)
                DiaU2rhs(i,j,idiag)=DiaU2rhs(i,j,idiag)+                &
     &                              DiaRUfrc(i,j,3,idiag)
                DiaRUfrc(i,j,nstp,idiag)=DiaRUfrc(i,j,3,idiag)
              END DO
              DiaU2rhs(i,j,ctx%diag%m2sstr)=DiaRUfrc(i,j,3,ctx%diag%m2sstr)
              DiaRUfrc(i,j,nstp,ctx%diag%m2sstr)=DiaRUfrc(i,j,3,ctx%diag%m2sstr)
              DiaU2rhs(i,j,ctx%diag%m2bstr)=DiaRUfrc(i,j,3,ctx%diag%m2bstr)
              DiaRUfrc(i,j,nstp,ctx%diag%m2bstr)=DiaRUfrc(i,j,3,ctx%diag%m2bstr)
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              rvfrc(i,j)=rvfrc(i,j)-rhs_vbar(i,j)
              rhs_vbar(i,j)=rhs_vbar(i,j)+rvfrc(i,j)
              rv(i,j,0,nstp)=rvfrc(i,j)
              DO idiag=1,ctx%diag%m2pgrd
                DiaRVfrc(i,j,3,idiag)=DiaRVfrc(i,j,3,idiag)-            &
     &                                DiaV2rhs(i,j,idiag)
                DiaV2rhs(i,j,idiag)=DiaV2rhs(i,j,idiag)+                &
     &                              DiaRVfrc(i,j,3,idiag)
                DiaRVfrc(i,j,nstp,idiag)=DiaRVfrc(i,j,3,idiag)
              END DO
              DiaV2rhs(i,j,ctx%diag%m2sstr)=DiaRVfrc(i,j,3,ctx%diag%m2sstr)
              DiaRVfrc(i,j,nstp,ctx%diag%m2sstr)=DiaRVfrc(i,j,3,ctx%diag%m2sstr)
              DiaV2rhs(i,j,ctx%diag%m2bstr)=DiaRVfrc(i,j,3,ctx%diag%m2bstr)
              DiaRVfrc(i,j,nstp,ctx%diag%m2bstr)=DiaRVfrc(i,j,3,ctx%diag%m2bstr)
            END DO
          END DO
        ELSE IF (ctx%iic.eq.(ctx%ntfirst+1)) THEN
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              rufrc(i,j)=rufrc(i,j)-rhs_ubar(i,j)
              rhs_ubar(i,j)=rhs_ubar(i,j)+                              &
     &                      1.5_rk*rufrc(i,j)-0.5_rk*ru(i,j,0,nnew)
              ru(i,j,0,nstp)=rufrc(i,j)
              DO idiag=1,ctx%diag%m2pgrd
                DiaRUfrc(i,j,3,idiag)=DiaRUfrc(i,j,3,idiag)-            &
     &                                DiaU2rhs(i,j,idiag)
                DiaU2rhs(i,j,idiag)=DiaU2rhs(i,j,idiag)+                &
     &                              1.5_rk*DiaRUfrc(i,j,3,idiag)-       &
     &                              0.5_rk*DiaRUfrc(i,j,nnew,idiag)
                DiaRUfrc(i,j,nstp,idiag)=DiaRUfrc(i,j,3,idiag)
              END DO
              DiaU2rhs(i,j,ctx%diag%m2sstr)=1.5_rk*DiaRUfrc(i,j,3,ctx%diag%m2sstr)-       &
     &                             0.5_rk*DiaRUfrc(i,j,nnew,ctx%diag%m2sstr)
              DiaRUfrc(i,j,nstp,ctx%diag%m2sstr)=DiaRUfrc(i,j,3,ctx%diag%m2sstr)
              DiaU2rhs(i,j,ctx%diag%m2bstr)=1.5_rk*DiaRUfrc(i,j,3,ctx%diag%m2bstr)-       &
     &                             0.5_rk*DiaRUfrc(i,j,nnew,ctx%diag%m2bstr)
              DiaRUfrc(i,j,nstp,ctx%diag%m2bstr)=DiaRUfrc(i,j,3,ctx%diag%m2bstr)
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              rvfrc(i,j)=rvfrc(i,j)-rhs_vbar(i,j)
              rhs_vbar(i,j)=rhs_vbar(i,j)+                              &
     &                      1.5_rk*rvfrc(i,j)-0.5_rk*rv(i,j,0,nnew)
              rv(i,j,0,nstp)=rvfrc(i,j)
              DO idiag=1,ctx%diag%m2pgrd
                DiaRVfrc(i,j,3,idiag)=DiaRVfrc(i,j,3,idiag)-            &
     &                                DiaV2rhs(i,j,idiag)
                DiaV2rhs(i,j,idiag)=DiaV2rhs(i,j,idiag)+                &
     &                              1.5_rk*DiaRVfrc(i,j,3,idiag)-       &
     &                              0.5_rk*DiaRVfrc(i,j,nnew,idiag)
                DiaRVfrc(i,j,nstp,idiag)=DiaRVfrc(i,j,3,idiag)
              END DO
              DiaV2rhs(i,j,ctx%diag%m2sstr)=1.5_rk*DiaRVfrc(i,j,3,ctx%diag%m2sstr)-       &
     &                             0.5_rk*DiaRVfrc(i,j,nnew,ctx%diag%m2sstr)
              DiaRVfrc(i,j,nstp,ctx%diag%m2sstr)=DiaRVfrc(i,j,3,ctx%diag%m2sstr)
              DiaV2rhs(i,j,ctx%diag%m2bstr)=1.5_rk*DiaRVfrc(i,j,3,ctx%diag%m2bstr)-       &
     &                             0.5_rk*DiaRVfrc(i,j,nnew,ctx%diag%m2bstr)
              DiaRVfrc(i,j,nstp,ctx%diag%m2bstr)=DiaRVfrc(i,j,3,ctx%diag%m2bstr)
            END DO
          END DO
        ELSE
          cff1=23.0_rk/12.0_rk
          cff2=16.0_rk/12.0_rk
          cff3= 5.0_rk/12.0_rk
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              rufrc(i,j)=rufrc(i,j)-rhs_ubar(i,j)
              rhs_ubar(i,j)=rhs_ubar(i,j)+                              &
     &                      cff1*rufrc(i,j)-                            &
     &                      cff2*ru(i,j,0,nnew)+                        &
     &                      cff3*ru(i,j,0,nstp)
              ru(i,j,0,nstp)=rufrc(i,j)
              DO idiag=1,ctx%diag%m2pgrd
                DiaRUfrc(i,j,3,idiag)=DiaRUfrc(i,j,3,idiag)-            &
     &                                DiaU2rhs(i,j,idiag)
                DiaU2rhs(i,j,idiag)=DiaU2rhs(i,j,idiag)+                &
     &                              cff1*DiaRUfrc(i,j,3,idiag)-         &
     &                              cff2*DiaRUfrc(i,j,nnew,idiag)+      &
     &                              cff3*DiaRUfrc(i,j,nstp,idiag)
                DiaRUfrc(i,j,nstp,idiag)=DiaRUfrc(i,j,3,idiag)
              END DO
              DiaU2rhs(i,j,ctx%diag%m2sstr)=cff1*DiaRUfrc(i,j,3,ctx%diag%m2sstr)-         &
     &                             cff2*DiaRUfrc(i,j,nnew,ctx%diag%m2sstr)+      &
     &                             cff3*DiaRUfrc(i,j,nstp,ctx%diag%m2sstr)
              DiaRUfrc(i,j,nstp,ctx%diag%m2sstr)=DiaRUfrc(i,j,3,ctx%diag%m2sstr)
              DiaU2rhs(i,j,ctx%diag%m2bstr)=cff1*DiaRUfrc(i,j,3,ctx%diag%m2bstr)-         &
     &                             cff2*DiaRUfrc(i,j,nnew,ctx%diag%m2bstr)+      &
     &                             cff3*DiaRUfrc(i,j,nstp,ctx%diag%m2bstr)
              DiaRUfrc(i,j,nstp,ctx%diag%m2bstr)=DiaRUfrc(i,j,3,ctx%diag%m2bstr)
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              rvfrc(i,j)=rvfrc(i,j)-rhs_vbar(i,j)
              rhs_vbar(i,j)=rhs_vbar(i,j)+                              &
     &                      cff1*rvfrc(i,j)-                            &
     &                      cff2*rv(i,j,0,nnew)+                        &
     &                      cff3*rv(i,j,0,nstp)
              rv(i,j,0,nstp)=rvfrc(i,j)
              DO idiag=1,ctx%diag%m2pgrd
                DiaRVfrc(i,j,3,idiag)=DiaRVfrc(i,j,3,idiag)-            &
     &                                DiaV2rhs(i,j,idiag)
                DiaV2rhs(i,j,idiag)=DiaV2rhs(i,j,idiag)+                &
     &                              cff1*DiaRVfrc(i,j,3,idiag)-         &
     &                              cff2*DiaRVfrc(i,j,nnew,idiag)+      &
     &                              cff3*DiaRVfrc(i,j,nstp,idiag)
                DiaRVfrc(i,j,nstp,idiag)=DiaRVfrc(i,j,3,idiag)
              END DO
              DiaV2rhs(i,j,ctx%diag%m2sstr)=cff1*DiaRVfrc(i,j,3,ctx%diag%m2sstr)-         &
     &                             cff2*DiaRVfrc(i,j,nnew,ctx%diag%m2sstr)+      &
     &                             cff3*DiaRVfrc(i,j,nstp,ctx%diag%m2sstr)
              DiaRVfrc(i,j,nstp,ctx%diag%m2sstr)=DiaRVfrc(i,j,3,ctx%diag%m2sstr)
              DiaV2rhs(i,j,ctx%diag%m2bstr)=cff1*DiaRVfrc(i,j,3,ctx%diag%m2bstr)-         &
     &                             cff2*DiaRVfrc(i,j,nnew,ctx%diag%m2bstr)+      &
     &                             cff3*DiaRVfrc(i,j,nstp,ctx%diag%m2bstr)
              DiaRVfrc(i,j,nstp,ctx%diag%m2bstr)=DiaRVfrc(i,j,3,ctx%diag%m2bstr)
            END DO
          END DO
        END IF
      ELSE
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            rhs_ubar(i,j)=rhs_ubar(i,j)+rufrc(i,j)
            DO idiag=1,ctx%diag%m2pgrd
              DiaU2rhs(i,j,idiag)=DiaU2rhs(i,j,idiag)+                  &
     &                            DiaRUfrc(i,j,3,idiag)
            END DO
            DiaU2rhs(i,j,ctx%diag%m2sstr)=DiaRUfrc(i,j,3,ctx%diag%m2sstr)
            DiaU2rhs(i,j,ctx%diag%m2bstr)=DiaRUfrc(i,j,3,ctx%diag%m2bstr)
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            rhs_vbar(i,j)=rhs_vbar(i,j)+rvfrc(i,j)
            DO idiag=1,ctx%diag%m2pgrd
              DiaV2rhs(i,j,idiag)=DiaV2rhs(i,j,idiag)+                  &
     &                            DiaRVfrc(i,j,3,idiag)
            END DO
            DiaV2rhs(i,j,ctx%diag%m2sstr)=DiaRVfrc(i,j,3,ctx%diag%m2sstr)
            DiaV2rhs(i,j,ctx%diag%m2bstr)=DiaRVfrc(i,j,3,ctx%diag%m2bstr)
          END DO
        END DO
      END IF
!
!=======================================================================
!  Time step 2D momentum equations.
!=======================================================================
!
!  Compute total water column depth.
!
      DO j=JstrV-1,Jend
        DO i=IstrU-1,Iend
          Dstp(i,j)=zeta(i,j,kstp)+h(i,j)
        END DO
      END DO
!
!  During the first time-step, the predictor step is Forward-Euler
!  and the corrector step is Backward-Euler. Otherwise, the predictor
!  step is Leap-frog and the corrector step is Adams-Moulton.
!
      IF (ctx%iif.eq.1) THEN
        cff1=0.5_rk*ctx%dtfast
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff=(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
            fac=1.0_rk/(Dnew(i,j)+Dnew(i-1,j))
            ubar(i,j,knew)=(ubar(i,j,kstp)*                             &
     &                      (Dstp(i,j)+Dstp(i-1,j))+                    &
     &                      cff*cff1*rhs_ubar(i,j))*fac
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff=(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
            fac=1.0_rk/(Dnew(i,j)+Dnew(i,j-1))
            vbar(i,j,knew)=(vbar(i,j,kstp)*                             &
     &                      (Dstp(i,j)+Dstp(i,j-1))+                    &
     &                      cff*cff1*rhs_vbar(i,j))*fac
          END DO
        END DO
      ELSE IF (ctx%predictor_2d_step) THEN
        cff1=ctx%dtfast
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff=(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
            fac=1.0_rk/(Dnew(i,j)+Dnew(i-1,j))
            ubar(i,j,knew)=(ubar(i,j,kstp)*                             &
     &                      (Dstp(i,j)+Dstp(i-1,j))+                    &
     &                      cff*cff1*rhs_ubar(i,j))*fac
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff=(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
            fac=1.0_rk/(Dnew(i,j)+Dnew(i,j-1))
            vbar(i,j,knew)=(vbar(i,j,kstp)*                             &
     &                      (Dstp(i,j)+Dstp(i,j-1))+                    &
     &                      cff*cff1*rhs_vbar(i,j))*fac
          END DO
        END DO
      ELSE IF (CORRECTOR_2D_STEP) THEN
        cff1=0.5_rk*ctx%dtfast*5.0_rk/12.0_rk
        cff2=0.5_rk*ctx%dtfast*8.0_rk/12.0_rk
        cff3=0.5_rk*ctx%dtfast*1.0_rk/12.0_rk
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff=(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
            fac=1.0_rk/(Dnew(i,j)+Dnew(i-1,j))
            ubar(i,j,knew)=(ubar(i,j,kstp)*                             &
     &                      (Dstp(i,j)+Dstp(i-1,j))+                    &
     &                      cff*(cff1*rhs_ubar(i,j)+                    &
     &                           cff2*rubar(i,j,kstp)-                  &
     &                           cff3*rubar(i,j,ptsk)))*fac
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff=(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
            fac=1.0_rk/(Dnew(i,j)+Dnew(i,j-1))
            vbar(i,j,knew)=(vbar(i,j,kstp)*                             &
     &                      (Dstp(i,j)+Dstp(i,j-1))+                    &
     &                      cff*(cff1*rhs_vbar(i,j)+                    &
     &                           cff2*rvbar(i,j,kstp)-                  &
     &                           cff3*rvbar(i,j,ptsk)))*fac
          END DO
        END DO
      END IF
!
!-----------------------------------------------------------------------
!  Time step 2D momentum diagnostic terms.
!-----------------------------------------------------------------------
!
!  The arrays "DiaU2rhs" and "DiaV2rhs" contain the contributions of
!  each of the 2D right-hand-side terms for the momentum equations.
!
!  These values are integrated, time-stepped and converted to mass flux
!  units (m3 s-1) for coupling with the 3D diagnostic terms.
!
      fac=ctx%weight(1,ctx%iif)
      IF (ctx%iif.eq.1.and.CORRECTOR_2D_STEP) THEN
        cff1=0.5_rk*ctx%dtfast
        DO idiag=1,ctx%ndm2d-1
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              DiaU2int(i,j,idiag)=cff1*DiaU2rhs(i,j,idiag)
              DiaU2wrk(i,j,idiag)=DiaU2int(i,j,idiag)*                  &
     &                            (pm(i-1,j)+pm(i,j))*fac
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              DiaV2int(i,j,idiag)=cff1*DiaV2rhs(i,j,idiag)
              DiaV2wrk(i,j,idiag)=DiaV2int(i,j,idiag)*                  &
     &                            (pn(i,j)+pn(i,j-1))*fac
            END DO
          END DO
        END DO
      ELSE IF (CORRECTOR_2D_STEP) THEN
        cff1=0.5_rk*ctx%dtfast*5.0_rk/12.0_rk
        cff2=0.5_rk*ctx%dtfast*8.0_rk/12.0_rk
        cff3=0.5_rk*ctx%dtfast*1.0_rk/12.0_rk
        DO idiag=1,ctx%ndm2d-1
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              DiaU2int(i,j,idiag)=DiaU2int(i,j,idiag)+                  &
     &                            (cff1*DiaU2rhs(i,j,idiag)+            &
     &                             cff2*DiaRUbar(i,j,kstp,idiag)-       &
     &                             cff3*DiaRUbar(i,j,ptsk,idiag))
              DiaU2wrk(i,j,idiag)=DiaU2wrk(i,j,idiag)+                  &
     &                            DiaU2int(i,j,idiag)*                  &
     &                            (pm(i-1,j)+pm(i,j))*fac
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              DiaV2int(i,j,idiag)=DiaV2int(i,j,idiag)+                  &
     &                            (cff1*DiaV2rhs(i,j,idiag)+            &
     &                             cff2*DiaRVbar(i,j,kstp,idiag)-       &
     &                             cff3*DiaRVbar(i,j,ptsk,idiag))
              DiaV2wrk(i,j,idiag)=DiaV2wrk(i,j,idiag)+                  &
     &                            DiaV2int(i,j,idiag)*                  &
     &                            (pn(i,j)+pn(i,j-1))*fac
            END DO
          END DO
        END DO
      END IF
!
!  If predictor step, load right-side-term into shared arrays for
!  future use during the subsequent corrector step.
!
      IF (ctx%predictor_2d_step) THEN
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            rubar(i,j,krhs)=rhs_ubar(i,j)
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            rvbar(i,j,krhs)=rhs_vbar(i,j)
          END DO
        END DO
        DO idiag=1,ctx%ndm2d-1
          DO j=Jstr,Jend
            DO i=IstrU,Iend
              DiaRUbar(i,j,krhs,idiag)=DiaU2rhs(i,j,idiag)
            END DO
          END DO
          DO j=JstrV,Jend
            DO i=Istr,Iend
              DiaRVbar(i,j,krhs,idiag)=DiaV2rhs(i,j,idiag)
            END DO
          END DO
        END DO
      END IF
!
!-----------------------------------------------------------------------
!  Apply lateral boundary conditions.
!-----------------------------------------------------------------------
!
      call services%apply_u_boundary(ctx,state%ubar,state%vbar,state%zeta,status)
      if(.not.status%ok())return
      call services%apply_v_boundary(ctx,state%ubar,state%vbar,state%zeta,status)
      if(.not.status%ok())return
!
!  Compute integral mass flux across open boundaries and adjust
!  for volume conservation.
!
      IF (ctx%volume_conservation) THEN
      call services%apply_obc_volume_flux(ctx,grid,state,status)
      if(.not.status%ok())return
      END IF
!
!-----------------------------------------------------------------------
!  Apply momentum transport point sources (like river runoff), if any.
!
!    Dsrc(is) = 0,  flow across grid cell u-face (positive or negative)
!    Dsrc(is) = 1,  flow across grid cell v-face (positive or negative)
!-----------------------------------------------------------------------
!
      IF (ctx%enable_momentum_sources) THEN
        DO is=1,sources%count()
          i=sources%isrc(is)
          j=sources%jsrc(is)
          IF (((IstrR.le.i).and.(i.le.IendR)).and.                      &
     &        ((JstrR.le.j).and.(j.le.JendR))) THEN
            IF (INT(sources%direction(is)).eq.0) THEN
              cff=1.0_rk/(on_u(i,j)*                                    &
     &                    0.5_rk*(zeta(i-1,j,knew)+h(i-1,j)+            &
     &                            zeta(i  ,j,knew)+h(i  ,j)))
              ubar(i,j,knew)=sources%qbar(is)*cff
            ELSE IF (INT(sources%direction(is)).eq.1) THEN
              cff=1.0_rk/(om_v(i,j)*                                    &
     &                    0.5_rk*(zeta(i,j-1,knew)+h(i,j-1)+            &
     &                            zeta(i,j  ,knew)+h(i,j  )))
              vbar(i,j,knew)=sources%qbar(is)*cff
            END IF
          END IF
        END DO
      END IF
!
!-----------------------------------------------------------------------
!  Exchange boundary information.
!-----------------------------------------------------------------------
!
      IF (ctx%ew_periodic.or.ctx%ns_periodic) THEN
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,ubar(:,:,knew),BARO_U_POINT,status)
      if(.not.status%ok())return
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,vbar(:,:,knew),BARO_V_POINT,status)
      if(.not.status%ok())return
      END IF
!
      call services%mp_exchange_2d(ctx,LBi,UBi,LBj,UBj,ubar(:,:,knew),vbar(:,:,knew),status=status)
      if(.not.status%ok())return
!
    end associate
  end subroutine barotropic_advance_momentum
end module barotropic_momentum_kernel

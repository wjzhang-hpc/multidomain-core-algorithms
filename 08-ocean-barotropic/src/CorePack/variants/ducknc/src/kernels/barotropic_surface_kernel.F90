module barotropic_surface_kernel
  use barotropic_kinds,only:rk
  use barotropic_context,only:barotropic_context_type
  use barotropic_views
  use barotropic_workspace,only:barotropic_workspace_type
  use barotropic_service_api,only:barotropic_services_type,BARO_RHO_POINT,BARO_U_POINT,BARO_V_POINT
  use barotropic_status,only:barotropic_status_type
  implicit none
  private
  public::barotropic_advance_surface
contains
  subroutine barotropic_advance_surface(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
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
!=======================================================================
!  Time step free-surface equation.
!=======================================================================
!
!  During the first time-step, the predictor step is Forward-Euler
!  and the corrector step is Backward-Euler. Otherwise, the predictor
!  step is Leap-frog and the corrector step is Adams-Moulton.
!  Recall that the vertical averaged density (rhoA) and density
!  pertubation (rhoS) are nondimensional quantities.
!
      fac=1000.0_rk/ctx%rho0                                ! nondimensional
!
      IF (ctx%iif.eq.1) THEN
        cff1=ctx%dtfast
        DO j=JstrV-1,Jend
          DO i=IstrU-1,Iend
            rhs_zeta(i,j)=(DUon(i,j)-DUon(i+1,j))+                      &
     &                    (DVom(i,j)-DVom(i,j+1))
            zeta_new(i,j)=zeta(i,j,kstp)+                               &
     &                    pm(i,j)*pn(i,j)*cff1*rhs_zeta(i,j)
            zeta_new(i,j)=zeta_new(i,j)*rmask(i,j)
            Dnew(i,j)=zeta_new(i,j)+h(i,j)
!
            zwrk(i,j)=0.5_rk*(zeta(i,j,kstp)+zeta_new(i,j))
            gzeta(i,j)=(fac+rhoS(i,j))*zwrk(i,j)
            gzeta2(i,j)=gzeta(i,j)*zwrk(i,j)
            gzetaSA(i,j)=zwrk(i,j)*(rhoS(i,j)-rhoA(i,j))
          END DO
        END DO
      ELSE IF (ctx%predictor_2d_step) THEN
        cff1=2.0_rk*ctx%dtfast
        cff4=4.0_rk/25.0_rk
        cff5=1.0_rk-2.0_rk*cff4
        DO j=JstrV-1,Jend
          DO i=IstrU-1,Iend
            rhs_zeta(i,j)=(DUon(i,j)-DUon(i+1,j))+                      &
     &                    (DVom(i,j)-DVom(i,j+1))
            zeta_new(i,j)=zeta(i,j,kstp)+                               &
     &                    pm(i,j)*pn(i,j)*cff1*rhs_zeta(i,j)
            zeta_new(i,j)=zeta_new(i,j)*rmask(i,j)
            Dnew(i,j)=zeta_new(i,j)+h(i,j)
!
            zwrk(i,j)=cff5*zeta(i,j,krhs)+                              &
     &                cff4*(zeta(i,j,kstp)+zeta_new(i,j))
            gzeta(i,j)=(fac+rhoS(i,j))*zwrk(i,j)
            gzeta2(i,j)=gzeta(i,j)*zwrk(i,j)
            gzetaSA(i,j)=zwrk(i,j)*(rhoS(i,j)-rhoA(i,j))
          END DO
        END DO
      ELSE IF (CORRECTOR_2D_STEP) THEN
        cff1=ctx%dtfast*5.0_rk/12.0_rk
        cff2=ctx%dtfast*8.0_rk/12.0_rk
        cff3=ctx%dtfast*1.0_rk/12.0_rk
        cff4=2.0_rk/5.0_rk
        cff5=1.0_rk-cff4
        DO j=JstrV-1,Jend
          DO i=IstrU-1,Iend
            cff=cff1*((DUon(i,j)-DUon(i+1,j))+                          &
     &                (DVom(i,j)-DVom(i,j+1)))
            zeta_new(i,j)=zeta(i,j,kstp)+                               &
     &                    pm(i,j)*pn(i,j)*(cff+                         &
     &                                     cff2*rzeta(i,j,kstp)-        &
     &                                     cff3*rzeta(i,j,ptsk))
            zeta_new(i,j)=zeta_new(i,j)*rmask(i,j)
            Dnew(i,j)=zeta_new(i,j)+h(i,j)
!
            zwrk(i,j)=cff5*zeta_new(i,j)+cff4*zeta(i,j,krhs)
            gzeta(i,j)=(fac+rhoS(i,j))*zwrk(i,j)
            gzeta2(i,j)=gzeta(i,j)*zwrk(i,j)
            gzetaSA(i,j)=zwrk(i,j)*(rhoS(i,j)-rhoA(i,j))
          END DO
        END DO
      END IF
!
!  Load new free-surface values into shared array at both predictor
!  and corrector steps.
!  Modify new free-surface to Ensure that depth is > Dcrit for masked
!  cells.
!
      DO j=Jstr,Jend
        DO i=Istr,Iend
          zeta(i,j,knew)=zeta_new(i,j)
          zeta(i,j,knew)=zeta(i,j,knew)+                                &
     &                   (ctx%dcrit-h(i,j))*(1.0_rk-rmask(i,j))
        END DO
      END DO
!
!  If predictor step, load right-side-term into shared array.
!
      IF (ctx%predictor_2d_step) THEN
        DO j=Jstr,Jend
          DO i=Istr,Iend
            rzeta(i,j,krhs)=rhs_zeta(i,j)
          END DO
        END DO
        IF (ctx%ew_periodic.or.ctx%ns_periodic) THEN
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,rzeta(:,:,krhs),BARO_RHO_POINT,status)
      if(.not.status%ok())return
        END IF
      call services%mp_exchange_2d(ctx,LBi,UBi,LBj,UBj,rzeta(:,:,krhs),status=status)
      if(.not.status%ok())return
      END IF
!
!  Apply mass point sources (volume vertical influx), if any.
!
!    Dsrc(is) = 2,  flow across grid cell w-face (positive or negative)
!
      IF (ctx%enable_vertical_sources) THEN
        DO is=1,sources%count()
          IF (INT(sources%direction(is)).eq.2) THEN
            i=sources%isrc(is)
            j=sources%jsrc(is)
            IF (((IstrR.le.i).and.(i.le.IendR)).and.                    &
     &          ((JstrR.le.j).and.(j.le.JendR))) THEN
              zeta(i,j,knew)=zeta(i,j,knew)+                            &
     &                       sources%qbar(is)*                      &
     &                       pm(i,j)*pn(i,j)*ctx%dtfast
            END IF
          END IF
        END DO
      END IF
!
!  Set free-surface lateral boundary conditions.
!
      call services%apply_zeta_boundary(ctx,state%zeta,status)
      if(.not.status%ok())return
      IF (ctx%ew_periodic.or.ctx%ns_periodic) THEN
      call services%exchange_2d(ctx,LBi,UBi,LBj,UBj,zeta(:,:,knew),BARO_RHO_POINT,status)
      if(.not.status%ok())return
      END IF
      call services%mp_exchange_2d(ctx,LBi,UBi,LBj,UBj,zeta(:,:,knew),status=status)
      if(.not.status%ok())return
!
    end associate
  end subroutine barotropic_advance_surface
end module barotropic_surface_kernel

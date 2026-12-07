module baroclinic_step_t_kernel
  use baroclinic_kinds,only:rk
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_views
  use baroclinic_workspace,only:baroclinic_workspace_type
  use baroclinic_service_api,only:baroclinic_services_type
  use baroclinic_status
  implicit none
  private
  public::baroclinic_step_t
contains
  subroutine baroclinic_step_t(ctx,grid,state,mixing,diagnostics,climatology, &
                               sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_mixing_view_type),intent(inout)::mixing
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_climatology_view_type),intent(in)::climatology
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
      logical :: LapplySrc, Lhsimt, Lmpdata
      integer :: IminT, ImaxT, JminT, JmaxT
      integer :: Isrc, Jsrc
      integer :: i, ic, ii, is, itrc, j, jj, k, ltrc
      integer :: idiag
      real(rk) :: eps = 1.0E-16_rk
      real(rk) :: eps1 = 1.0E-12_rk
      real(rk) :: cff, cff1, cff2, cff3
      real(rk) :: betaL, betaR, betaD, betaU
      real(rk) :: rL, rR, rD, rU, rkaL, rkaR, rkaD, rkaU
      real(rk) :: a1, b1, sw, sw_eta, sw_xi
      real(rk), allocatable :: Dhadv(:,:,:)
      real(rk), allocatable :: Dvadv(:,:,:,:)
      real(rk), allocatable :: Ta(:,:,:,:)
      real(rk), allocatable :: Ua(:,:,:)
      real(rk), allocatable :: Va(:,:,:)
      real(rk), allocatable :: Wa(:,:,:)
      integer :: Istr, IstrB, IstrP, IstrR, IstrT, IstrM, IstrU
      integer :: Iend, IendB, IendP, IendR, IendT
      integer :: Jstr, JstrB, JstrP, JstrR, JstrT, JstrM, JstrV
      integer :: Jend, JendB, JendP, JendR, JendT
      integer :: Istrm3, Istrm2, Istrm1, IstrUm2, IstrUm1
      integer :: Iendp1, Iendp2, Iendp2i, Iendp3
      integer :: Jstrm3, Jstrm2, Jstrm1, JstrVm2, JstrVm1
      integer :: Jendp1, Jendp2, Jendp2i, Jendp3
    real(rk),pointer,contiguous::rmask(:,:)
    real(rk),pointer,contiguous::umask(:,:)
    real(rk),pointer,contiguous::vmask(:,:)
    real(rk),pointer,contiguous::rmask_wet(:,:)
    real(rk),pointer,contiguous::umask_wet(:,:)
    real(rk),pointer,contiguous::vmask_wet(:,:)
    real(rk),pointer,contiguous::omn(:,:)
    real(rk),pointer,contiguous::om_u(:,:)
    real(rk),pointer,contiguous::om_v(:,:)
    real(rk),pointer,contiguous::on_u(:,:)
    real(rk),pointer,contiguous::on_v(:,:)
    real(rk),pointer,contiguous::pm(:,:)
    real(rk),pointer,contiguous::pn(:,:)
    real(rk),pointer,contiguous::Hz(:,:,:)
    real(rk),pointer,contiguous::Huon(:,:,:)
    real(rk),pointer,contiguous::Hvom(:,:,:)
    real(rk),pointer,contiguous::z_r(:,:,:)
    real(rk),pointer,contiguous::Akt(:,:,:,:)
    real(rk),pointer,contiguous::W(:,:,:)
    real(rk),pointer,contiguous::W_stokes(:,:,:)
    real(rk),pointer,contiguous::DiaTwrk(:,:,:,:,:)
    real(rk),pointer,contiguous::t(:,:,:,:,:)
    real(rk),pointer,contiguous::gradX(:)
    real(rk),pointer,contiguous::KaX(:)
    real(rk),pointer,contiguous::oKaX(:)
    real(rk),pointer,contiguous::gradE(:)
    real(rk),pointer,contiguous::KaE(:)
    real(rk),pointer,contiguous::oKaE(:)
    real(rk),pointer,contiguous::gradZ(:)
    real(rk),pointer,contiguous::KaZ(:)
    real(rk),pointer,contiguous::oKaZ(:)
    real(rk),pointer,contiguous::CF(:,:)
    real(rk),pointer,contiguous::BC(:,:)
    real(rk),pointer,contiguous::DC(:,:)
    real(rk),pointer,contiguous::FC(:,:)
    real(rk),pointer,contiguous::FE(:,:)
    real(rk),pointer,contiguous::FX(:,:)
    real(rk),pointer,contiguous::curv(:,:)
    real(rk),pointer,contiguous::grad(:,:)
    real(rk),pointer,contiguous::oHz(:,:,:)
    integer::ng,tile,LBi,UBi,LBj,UBj,IminS,ImaxS,JminS,JmaxS,nrhs,nstp,nnew
    call status%clear()
    if (.not.ctx%valid().or..not.workspace%valid()) then
      call status%set(BCL_INVALID_ARGUMENT,'DuckNC kernel: invalid context/workspace')
      return
    end if
    if(ctx%config%enable_mpdata) then
      call status%set(BCL_UNSUPPORTED_CONFIG,'DuckNC validation: MPDATA not supported')
      return
    end if
    if(.not.associated(services%periodic_3d)) then
      call status%set(BCL_INVALID_ARGUMENT,'DuckNC periodic service not bound')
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
    rmask=>grid%rmask
    umask=>grid%umask
    vmask=>grid%vmask
    rmask_wet=>grid%rmask_wet
    umask_wet=>grid%umask_wet
    vmask_wet=>grid%vmask_wet
    omn=>grid%omn
    om_u=>grid%om_u
    om_v=>grid%om_v
    on_u=>grid%on_u
    on_v=>grid%on_v
    pm=>grid%pm
    pn=>grid%pn
    Hz=>grid%hz
    Huon=>state%huon
    Hvom=>state%hvom
    z_r=>grid%z_r
    Akt=>mixing%akt
    W=>state%w
    W_stokes=>state%w_stokes
    DiaTwrk=>diagnostics%tracer_work
    t=>state%tracer
    gradX(ctx%bounds%imin_s:ctx%bounds%imax_s)=>workspace%line_i(:,1)
    KaX(ctx%bounds%imin_s:ctx%bounds%imax_s)=>workspace%line_i(:,2)
    oKaX(ctx%bounds%imin_s:ctx%bounds%imax_s)=>workspace%line_i(:,3)
    gradE(ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%line_j(:,1)
    KaE(ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%line_j(:,2)
    oKaE(ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%line_j(:,3)
    gradZ(0:ctx%config%nlev)=>workspace%vertical_line(:,1)
    KaZ(0:ctx%config%nlev)=>workspace%vertical_line(:,2)
    oKaZ(0:ctx%config%nlev)=>workspace%vertical_line(:,3)
    CF(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,1)
    BC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,2)
    DC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,3)
    FC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,4)
    FE(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,1)
    FX(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,2)
    curv(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,3)
    grad(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,4)
    oHz(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s,1:ctx%config%nlev)=>workspace%volume(:,:,:,1)
      Lhsimt =ANY(ctx%hadvection(:)%hsimt).and.                          &
     &        ANY(ctx%vadvection(:)%hsimt)
      Lmpdata=ANY(ctx%hadvection(:)%mpdata).and.                         &
     &        ANY(ctx%vadvection(:)%mpdata)
!
!  Compute reciprocal thickness, 1/Hz.
!
      IF (Lmpdata.or.Lhsimt) THEN
        DO k=1,ctx%config%nlev
          DO j=Jstrm2,Jendp2
            DO i=Istrm2,Iendp2
              oHz(i,j,k)=1.0_rk/Hz(i,j,k)
            END DO
          END DO
        END DO
      ELSE
        DO k=1,ctx%config%nlev
          DO j=Jstr,Jend
            DO i=Istr,Iend
              oHz(i,j,k)=1.0_rk/Hz(i,j,k)
            END DO
          END DO
        END DO
      END IF
!
!  Horizontal tracer advection.  It is possible to have a different
!  advection schme for each tracer.
!
      T_LOOP1 : DO itrc=1,ctx%config%ntracer
!
!  The MPDATA and HSIMT algorithms requires a three-point footprint, so
!  exchange boundary data on t(:,:,:,nnew,:) so other processes computed
!  earlier (horizontal diffusion, biology, or sediment) are accounted.
!
        IF ((ctx%hadvection(itrc)%MPDATA).or.                            &
     &      (ctx%hadvection(itrc)%HSIMT)) THEN
          IF (ctx%config%ew_periodic.or.ctx%config%ns_periodic) THEN

        CALL services%periodic_3d(ctx,t(:,:,:,nnew,itrc),status)
        IF (.not.status%ok()) RETURN

          END IF

        CALL services%exchange_3d(ctx,t(:,:,:,nnew,itrc),status)
        IF (.not.status%ok()) RETURN

        END IF
!
!  Compute horizontal tracer advection fluxes.
!
        K_LOOP : DO k=1,ctx%config%nlev
!
          HADV_FLUX : IF (ctx%hadvection(itrc)%CENTERED2) THEN
!
!  Second-order, centered differences horizontal advective fluxes.
!
            DO j=Jstr,Jend
              DO i=Istr,Iend+1
                FX(i,j)=Huon(i,j,k)*                                    &
     &                  0.5_rk*(t(i-1,j,k,3,itrc)+                      &
     &                          t(i  ,j,k,3,itrc))
              END DO
            END DO
            DO j=Jstr,Jend+1
              DO i=Istr,Iend
                FE(i,j)=Hvom(i,j,k)*                                    &
     &                  0.5_rk*(t(i,j-1,k,3,itrc)+                      &
     &                          t(i,j  ,k,3,itrc))
              END DO
            END DO
!
          ELSE IF (ctx%hadvection(itrc)%MPDATA) THEN
!
!  First-order, upstream differences horizontal advective fluxes.
!
            DO j=JstrVm2,Jendp2i
              DO i=IstrUm2,Iendp3
                cff1=MAX(Huon(i,j,k),0.0_rk)
                cff2=MIN(Huon(i,j,k),0.0_rk)
                FX(i,j)=cff1*t(i-1,j,k,3,itrc)+                         &
     &                  cff2*t(i  ,j,k,3,itrc)
              END DO
            END DO
            DO j=JstrVm2,Jendp3
              DO i=IstrUm2,Iendp2i
                cff1=MAX(Hvom(i,j,k),0.0_rk)
                cff2=MIN(Hvom(i,j,k),0.0_rk)
                FE(i,j)=cff1*t(i,j-1,k,3,itrc)+                         &
     &                  cff2*t(i,j  ,k,3,itrc)
              END DO
            END DO
!
          ELSE IF (ctx%hadvection(itrc)%HSIMT) THEN
!
!  Third High-order Spatial Interpolation at the Middle Temporal level
!  (HSIMT; Wu and Zhu, 2010) with a Total Variation Diminishing (TVD)
!  limiter horizontal advection fluxes.
!
!  Hui Wu and Jianrong Zhu, 2010: Advection scheme with 3rd high-order
!    spatial interpolation at the middle temporal level and its
!    application to saltwater intrusion in the Changjiang Estuary,
!    Ocean Modelling 33, 33-51, doi:10.1016/j.ocemod.2009.12.001
!
            DO j=Jstr,Jend
              DO i=IstrU-1,Iendp2
                cff=0.125_rk*(pm(i-1,j)+pm(i,j))*(pn(i-1,j)+pn(i,j))*   &
     &              ctx%config%dt
                cff1=cff*(oHz(i-1,j,k)+oHz(i,j,k))
                gradX(i)=t(i,j,k,3,itrc)-t(i-1,j,k,3,itrc)
                KaX(i)=1.0_rk-ABS(Huon(i,j,k)*cff1)
                gradX(i)=gradX(i)*umask(i,j)
                KaX(i)=KaX(i)*umask(i,j)
              END DO
              IF (.not.ctx%config%ew_periodic) THEN
                IF (ctx%topology%western_edge) THEN
                  IF (Huon(Istr,j,k).ge.0.0_rk) THEN
                    gradX(Istr-1)=0.0_rk
                    KaX(Istr-1)=0.0_rk
                  END IF
                END IF
                IF (ctx%topology%eastern_edge) THEN
                  IF (Huon(Iend+1,j,k).lt.0.0_rk) THEN
                    gradX(Iend+2)=0.0_rk
                    KaX(Iend+2)=0.0_rk
                  END IF
                END IF
              END IF
              DO i=Istr,Iend+1
                IF (KaX(i).le.eps1) THEN
                  oKaX(i)=0.0_rk
                ELSE
                  oKaX(i)=1.0_rk/MAX(KaX(i),eps1)
                END IF
                IF (Huon(i,j,k).ge.0.0_rk) THEN
                  IF (ABS(gradX(i)).le.eps1) THEN
                    rL=0.0_rk
                    rkaL=0.0_rk
                  ELSE
                    rL=gradX(i-1)/gradX(i)
                    rkaL=KaX(i-1)*oKaX(i)
                  END IF
                  a1= ctx%config%cc1*KaX(i)+ctx%config%cc2-ctx%config%cc3*oKaX(i)
                  b1=-ctx%config%cc1*KaX(i)+ctx%config%cc2+ctx%config%cc3*oKaX(i)
                  betaL=a1+b1*rL
                  cff=0.5_rk*MAX(0.0_rk,                                &
     &                           MIN(2.0_rk, 2.0_rk*rL*rkaL, betaL))*   &
     &                gradX(i)*KaX(i)
                  ii=MAX(i-2,0)
                  cff=cff*rmask(ii,j)
                  sw_xi=t(i-1,j,k,3,itrc)+cff
                ELSE
                  IF (ABS(gradX(i)).le.eps1) THEN
                    rR=0.0_rk
                    rkaR=0.0_rk
                  ELSE
                    rR=gradX(i+1)/gradX(i)
                    rkaR=KaX(i+1)*oKaX(i)
                  END IF
                  a1= ctx%config%cc1*KaX(i)+ctx%config%cc2-ctx%config%cc3*oKaX(i)
                  b1=-ctx%config%cc1*KaX(i)+ctx%config%cc2+ctx%config%cc3*oKaX(i)
                  betaR=a1+b1*rR
                  cff=0.5_rk*MAX(0.0_rk,                                &
     &                           MIN(2.0_rk, 2.0_rk*rR*rkaR, betaR))*   &
     &                gradX(i)*KaX(i)
                  ii=MIN(i+1,ctx%config%lm+1)
                  cff=cff*rmask(ii,j)
                  sw_xi=t(i,j,k,3,itrc)-cff
                END IF
                FX(i,j)=sw_xi*Huon(i,j,k)
              END DO
            END DO
!
            DO i=Istr,Iend
              DO j=JstrV-1,Jendp2
                cff=0.125_rk*(pn(i,j)+pn(i,j-1))*(pm(i,j)+pm(i,j-1))*   &
     &              ctx%config%dt
                cff1=cff*(oHz(i,j,k)+oHz(i,j-1,k))
                gradE(j)=t(i,j,k,3,itrc)-t(i,j-1,k,3,itrc)
                KaE(j)=1.0_rk-ABS(Hvom(i,j,k)*cff1)
                gradE(j)=gradE(j)*vmask(i,j)
                KaE(j)=KaE(j)*vmask(i,j)
              END DO
              IF (.not.ctx%config%ns_periodic) THEN
                IF (ctx%topology%southern_edge) THEN
                  IF (Hvom(i,Jstr,k).ge.0.0_rk) THEN
                    gradE(Jstr-1)=0.0_rk
                    KaE(Jstr-1)=0.0_rk
                  END IF
                END IF
                IF (ctx%topology%northern_edge) THEN
                  IF (Hvom(i,Jend+1,k).lt.0.0_rk) THEN
                    gradE(Jend+2)=0.0_rk
                    KaE(Jend+2)=0.0_rk
                  END IF
                END IF
              END IF
              DO j=Jstr,Jend+1
                IF (KaE(j).le.eps1) THEN
                  oKaE(j)=0.0_rk
                ELSE
                  oKaE(j)=1.0_rk/MAX(KaE(j),eps1)
                END IF
                IF (Hvom(i,j,k).ge.0.0_rk) THEN
                  IF (ABS(gradE(j)).le.eps1) THEN
                    rD=0.0_rk
                    rkaD=0.0_rk
                  ELSE
                    rD=gradE(j-1)/gradE(j)
                    rkaD=KaE(j-1)*oKaE(j)
                  END IF
                  a1= ctx%config%cc1*KaE(j)+ctx%config%cc2-ctx%config%cc3*oKaE(j)
                  b1=-ctx%config%cc1*KaE(j)+ctx%config%cc2+ctx%config%cc3*oKaE(j)
                  betaD=a1+b1*rD
                  cff=0.5_rk*MAX(0.0_rk,                                &
     &                           MIN(2.0_rk, 2.0_rk*rD*rkaD, betaD))*   &
     &                gradE(j)*KaE(j)
                  jj=MAX(j-2,0)
                  cff=cff*rmask(i,jj)
                  sw_eta=t(i,j-1,k,3,itrc)+cff
                ELSE
                  IF (ABS(gradE(j)).le.eps1) THEN
                    rU=0.0_rk
                    rkaU=0.0_rk
                  ELSE
                    rU=gradE(j+1)/gradE(j)
                    rkaU=KaE(j+1)*oKaE(j)
                  END IF
                  a1= ctx%config%cc1*KaE(j)+ctx%config%cc2-ctx%config%cc3*oKaE(j)
                  b1=-ctx%config%cc1*KaE(j)+ctx%config%cc2+ctx%config%cc3*oKaE(j)
                  betaU=a1+b1*rU
                  cff=0.5*MAX(0.0_rk,                                   &
     &                        MIN(2.0_rk, 2.0_rk*rU*rkaU, betaU))*      &
     &                gradE(j)*KaE(j)
                  jj=MIN(j+1,ctx%config%mm+1)
                  cff=cff*rmask(i,jj)
                  sw_eta=t(i,j,k,3,itrc)-cff
                END IF
                FE(i,j)=sw_eta*Hvom(i,j,k)
              END DO
            END DO
!
          ELSE IF ((ctx%hadvection(itrc)%AKIMA4).or.                     &
     &             (ctx%hadvection(itrc)%CENTERED4).or.                  &
     &             (ctx%hadvection(itrc)%SPLIT_U3).or.                   &
     &             (ctx%hadvection(itrc)%UPSTREAM3)) THEN
!
!  Fourth-order Akima, fourth-order centered differences, or third-order
!  upstream-biased horizontal advective fluxes.
!
            DO j=Jstr,Jend
              DO i=Istrm1,Iendp2
                FX(i,j)=t(i  ,j,k,3,itrc)-                              &
     &                  t(i-1,j,k,3,itrc)
                FX(i,j)=FX(i,j)*umask(i,j)
              END DO
            END DO
            IF (.not.(ctx%topology%composite_west.or.ctx%config%ew_periodic)) THEN
              IF (ctx%topology%western_edge) THEN
                DO j=Jstr,Jend
                  FX(Istr-1,j)=FX(Istr,j)
                END DO
              END IF
            END IF
            IF (.not.(ctx%topology%composite_east.or.ctx%config%ew_periodic)) THEN
              IF (ctx%topology%eastern_edge) THEN
                DO j=Jstr,Jend
                  FX(Iend+2,j)=FX(Iend+1,j)
                END DO
              END IF
            END IF
!
            DO j=Jstr,Jend
              DO i=Istr-1,Iend+1
                IF (ctx%hadvection(itrc)%UPSTREAM3) THEN
                  curv(i,j)=FX(i+1,j)-FX(i,j)
                ELSE IF (ctx%hadvection(itrc)%AKIMA4) THEN
                  cff=2.0_rk*FX(i+1,j)*FX(i,j)
                  IF (cff.gt.eps) THEN
                    grad(i,j)=cff/(FX(i+1,j)+FX(i,j))
                  ELSE
                    grad(i,j)=0.0_rk
                  END IF
                ELSE IF ((ctx%hadvection(itrc)%CENTERED4).or.            &
     &                   (ctx%hadvection(itrc)%SPLIT_U3)) THEN
                  grad(i,j)=0.5_rk*(FX(i+1,j)+FX(i,j))
                END IF
              END DO
            END DO
!
            cff1=1.0_rk/6.0_rk
            cff2=1.0_rk/3.0_rk
            DO j=Jstr,Jend
              DO i=Istr,Iend+1
                IF (ctx%hadvection(itrc)%UPSTREAM3) THEN
                  FX(i,j)=Huon(i,j,k)*0.5_rk*                           &
     &                    (t(i-1,j,k,3,itrc)+                           &
     &                     t(i  ,j,k,3,itrc))-                          &
     &                    cff1*(curv(i-1,j)*MAX(Huon(i,j,k),0.0_rk)+    &
     &                          curv(i  ,j)*MIN(Huon(i,j,k),0.0_rk))
                ELSE IF ((ctx%hadvection(itrc)%AKIMA4).or.               &
     &                   (ctx%hadvection(itrc)%CENTERED4).or.            &
     &                   (ctx%hadvection(itrc)%SPLIT_U3)) THEN
                  FX(i,j)=Huon(i,j,k)*0.5_rk*                           &
     &                    (t(i-1,j,k,3,itrc)+                           &
     &                     t(i  ,j,k,3,itrc)-                           &
     &                     cff2*(grad(i  ,j)-                           &
     &                           grad(i-1,j)))
                END IF
              END DO
            END DO
!
            DO j=Jstrm1,Jendp2
              DO i=Istr,Iend
                FE(i,j)=t(i,j  ,k,3,itrc)-                              &
     &                  t(i,j-1,k,3,itrc)
                FE(i,j)=FE(i,j)*vmask(i,j)
              END DO
            END DO
            IF (.not.(ctx%topology%composite_south.or.ctx%config%ns_periodic)) THEN
              IF (ctx%topology%southern_edge) THEN
                DO i=Istr,Iend
                  FE(i,Jstr-1)=FE(i,Jstr)
                END DO
              END IF
            END IF
            IF (.not.(ctx%topology%composite_north.or.ctx%config%ns_periodic)) THEN
              IF (ctx%topology%northern_edge) THEN
                DO i=Istr,Iend
                  FE(i,Jend+2)=FE(i,Jend+1)
                END DO
              END IF
            END IF
!
            DO j=Jstr-1,Jend+1
              DO i=Istr,Iend
                IF (ctx%hadvection(itrc)%UPSTREAM3) THEN
                  curv(i,j)=FE(i,j+1)-FE(i,j)
                ELSE IF (ctx%hadvection(itrc)%AKIMA4) THEN
                  cff=2.0_rk*FE(i,j+1)*FE(i,j)
                  IF (cff.gt.eps) THEN
                    grad(i,j)=cff/(FE(i,j+1)+FE(i,j))
                  ELSE
                    grad(i,j)=0.0_rk
                  END IF
                ELSE IF ((ctx%hadvection(itrc)%CENTERED4).or.            &
     &                   (ctx%hadvection(itrc)%SPLIT_U3)) THEN
                  grad(i,j)=0.5_rk*(FE(i,j+1)+FE(i,j))
                END IF
              END DO
            END DO
!
            cff1=1.0_rk/6.0_rk
            cff2=1.0_rk/3.0_rk
            DO j=Jstr,Jend+1
              DO i=Istr,Iend
                IF (ctx%hadvection(itrc)%UPSTREAM3) THEN
                  FE(i,j)=Hvom(i,j,k)*0.5_rk*                           &
     &                    (t(i,j-1,k,3,itrc)+                           &
     &                     t(i,j  ,k,3,itrc))-                          &
     &                    cff1*(curv(i,j-1)*MAX(Hvom(i,j,k),0.0_rk)+    &
     &                          curv(i,j  )*MIN(Hvom(i,j,k),0.0_rk))
                ELSE IF ((ctx%hadvection(itrc)%AKIMA4).or.               &
     &                   (ctx%hadvection(itrc)%CENTERED4).or.            &
     &                   (ctx%hadvection(itrc)%SPLIT_U3)) THEN
                  FE(i,j)=Hvom(i,j,k)*0.5_rk*                           &
     &                    (t(i,j-1,k,3,itrc)+                           &
     &                     t(i,j  ,k,3,itrc)-                           &
     &                     cff2*(grad(i,j  )-                           &
     &                           grad(i,j-1)))
                END IF
              END DO
            END DO
          END IF HADV_FLUX
!
!  Apply tracers point sources to the horizontal advection terms,
!  if any.
!
!    Dsrc(is) = 0,  flow across grid cell u-face (positive or negative)
!    Dsrc(is) = 1,  flow across grid cell v-face (positive or negative)
!
          IF (ctx%config%enable_sources) THEN
            DO is=1,sources%count()
              Isrc=sources%isrc(is)
              Jsrc=sources%jsrc(is)
              IF (INT(sources%direction(is)).eq.0) THEN
                IF ((ctx%hadvection(itrc)%MPDATA).or.                    &
     &              (ctx%hadvection(itrc)%HSIMT)) THEN
                  LapplySrc=(IstrUm2.le.Isrc).and.                      &
     &                      (Isrc.le.Iendp3).and.                       &
     &                      (JstrVm2.le.Jsrc).and.                      &
     &                      (Jsrc.le.Jendp2i)
                ELSE
                  LapplySrc=(Istr.le.Isrc).and.                         &
     &                      (Isrc.le.Iend+1).and.                       &
     &                      (Jstr.le.Jsrc).and.                         &
     &                      (Jsrc.le.Jend)
                END IF
                IF (LapplySrc) THEN
                  IF (ctx%tracer_source(itrc)) THEN
                    FX(Isrc,Jsrc)=Huon(Isrc,Jsrc,k)*                    &
     &                            sources%tracer_value(is,k,itrc)
                  ELSE
                    IF ((rmask(Isrc  ,Jsrc).eq.0.0_rk).and.             &
     &                  (rmask(Isrc-1,Jsrc).eq.1.0_rk)) THEN
                      FX(Isrc,Jsrc)=Huon(Isrc,Jsrc,k)*                  &
     &                              t(Isrc-1,Jsrc,k,3,itrc)
                    ELSE IF ((rmask(Isrc  ,Jsrc).eq.1.0_rk).and.        &
     &                       (rmask(Isrc-1,Jsrc).eq.0.0_rk)) THEN
                      FX(Isrc,Jsrc)=Huon(Isrc,Jsrc,k)*                  &
     &                              t(Isrc  ,Jsrc,k,3,itrc)
                    END IF
                  END IF
                END IF
              ELSE IF (INT(sources%direction(is)).eq.1) THEN
                IF ((ctx%hadvection(itrc)%MPDATA).or.                    &
     &              (ctx%hadvection(itrc)%HSIMT)) THEN
                  LapplySrc=(IstrUm2.le.Isrc).and.                      &
     &                      (Isrc.le.Iendp2i).and.                      &
     &                      (JstrVm2.le.Jsrc).and.                      &
     &                      (Jsrc.le.Jendp3)
                ELSE
                  LapplySrc=(Istr.le.Isrc).and.                         &
     &                      (Isrc.le.Iend).and.                         &
     &                      (Jstr.le.Jsrc).and.                         &
     &                      (Jsrc.le.Jend+1)
                END IF
                IF (LapplySrc) THEN
                  IF (ctx%tracer_source(itrc)) THEN
                    FE(Isrc,Jsrc)=Hvom(Isrc,Jsrc,k)*                    &
     &                            sources%tracer_value(is,k,itrc)
                  ELSE
                    IF ((rmask(Isrc,Jsrc  ).eq.0.0_rk).and.             &
     &                  (rmask(Isrc,Jsrc-1).eq.1.0_rk)) THEN
                      FE(Isrc,Jsrc)=Hvom(Isrc,Jsrc,k)*                  &
     &                              t(Isrc,Jsrc-1,k,3,itrc)
                    ELSE IF ((rmask(Isrc,Jsrc  ).eq.1.0_rk).and.        &
     &                       (rmask(Isrc,Jsrc-1).eq.0.0_rk)) THEN
                      FE(Isrc,Jsrc)=Hvom(Isrc,Jsrc,k)*                  &
     &                              t(Isrc,Jsrc  ,k,3,itrc)
                    END IF
                  END IF
                END IF
              END IF
            END DO
          END IF
!
!  If MPDATA, time-step horizontal advection for intermediate diffusive
!  tracer, Ta (m Tunits).
!
          HADV_STEPPING : IF (ctx%hadvection(itrc)%MPDATA) THEN
            DO j=JstrVm2,Jendp2i
              DO i=IstrUm2,Iendp2i
                cff=ctx%config%dt*pm(i,j)*pn(i,j)
                cff1=cff*(FX(i+1,j)-FX(i,j))
                cff2=cff*(FE(i,j+1)-FE(i,j))
                cff3=cff1+cff2
                Ta(i,j,k,itrc)=t(i,j,k,nnew,itrc)-cff3
                Dhadv(i,j,ctx%diag%itxadv)=-cff1
                Dhadv(i,j,ctx%diag%ityadv)=-cff2
                Dhadv(i,j,ctx%diag%ithadv)=-cff3
              END DO
            END DO
!
            DO j=Jstr,Jend
              DO i=Istr,Iend
                DiaTwrk(i,j,k,itrc,ctx%diag%itxadv)=Dhadv(i,j,ctx%diag%itxadv)
                DiaTwrk(i,j,k,itrc,ctx%diag%ityadv)=Dhadv(i,j,ctx%diag%ityadv)
                DiaTwrk(i,j,k,itrc,ctx%diag%ithadv)=Dhadv(i,j,ctx%diag%ithadv)
              END DO
            END DO
!
!  OTHERWISE, time-step horizontal advection term.  Advective fluxes
!  have units of Tunits m3/s.  The new tracer has units of m Tunits.
!
          ELSE
            DO j=Jstr,Jend
              DO i=Istr,Iend
                cff=ctx%config%dt*pm(i,j)*pn(i,j)
                cff1=cff*(FX(i+1,j)-FX(i,j))
                cff2=cff*(FE(i,j+1)-FE(i,j))
                cff3=cff1+cff2
                t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)-cff3
                DiaTwrk(i,j,k,itrc,ctx%diag%itxadv)=-cff1
                DiaTwrk(i,j,k,itrc,ctx%diag%ityadv)=-cff2
                DiaTwrk(i,j,k,itrc,ctx%diag%ithadv)=-cff3
              END DO
            END DO
          END IF HADV_STEPPING
        END DO K_LOOP
      END DO T_LOOP1
!
!-----------------------------------------------------------------------
!  Time-step vertical advection term.
!-----------------------------------------------------------------------
!
      T_LOOP2 : DO itrc=1,ctx%config%ntracer
        IF (ctx%vadvection(itrc)%MPDATA) THEN
          JminT=JstrVm2
          JmaxT=Jendp2i
        ELSE
          JminT=Jstr
          JmaxT=Jend
        END IF
!
        J_LOOP1 : DO j=JminT,JmaxT              ! start pipelined J-loop
!
          VADV_FLUX : IF (ctx%vadvection(itrc)%SPLINES) THEN
!
!  Build conservative parabolic splines for the vertical derivatives
!  "FC" of the tracer.  Then, the interfacial "FC" values are
!  converted to vertical advective flux (Tunits m3/s).
!
            DO i=Istr,Iend
              FC(i,0)=2.0_rk*t(i,j,1,3,itrc)
              CF(i,1)=1.0_rk
            END DO
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                cff=1.0_rk/(2.0_rk*Hz(i,j,k)+                           &
     &                      Hz(i,j,k+1)*(2.0_rk-CF(i,k)))
                CF(i,k+1)=cff*Hz(i,j,k)
                FC(i,k)=cff*(3.0_rk*(Hz(i,j,k  )*t(i,j,k+1,3,itrc)+     &
     &                               Hz(i,j,k+1)*t(i,j,k  ,3,itrc))-    &
     &                       Hz(i,j,k+1)*FC(i,k-1))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,ctx%config%nlev)=(2.0_rk*t(i,j,ctx%config%nlev,3,itrc)-FC(i,ctx%config%nlev-1))/   &
     &                    (1.0_rk-CF(i,ctx%config%nlev))
            END DO
            DO k=ctx%config%nlev-1,0,-1
              DO i=Istr,Iend
                FC(i,k)=FC(i,k)-CF(i,k+1)*FC(i,k+1)
                FC(i,k+1)=(W(i,j,k+1)+W_stokes(i,j,k+1))*FC(i,k+1)
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,ctx%config%nlev)=0.0_rk
              FC(i,0)=0.0_rk
            END DO
!
          ELSE IF (ctx%vadvection(itrc)%AKIMA4) THEN
!
!  Fourth-order, Akima vertical advective flux (Tunits m3/s).
!
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                FC(i,k)=t(i,j,k+1,3,itrc)-                              &
     &                  t(i,j,k  ,3,itrc)
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=FC(i,1)
              FC(i,ctx%config%nlev)=FC(i,ctx%config%nlev-1)
            END DO
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                cff=2.0_rk*FC(i,k)*FC(i,k-1)
                IF (cff.gt.eps) THEN
                  CF(i,k)=cff/(FC(i,k)+FC(i,k-1))
                ELSE
                  CF(i,k)=0.0_rk
                END IF
              END DO
            END DO
            cff1=1.0_rk/3.0_rk
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                FC(i,k)=(W(i,j,k)+W_stokes(i,j,k))*                     &
     &                  0.5_rk*(t(i,j,k  ,3,itrc)+                      &
     &                          t(i,j,k+1,3,itrc)-                      &
     &                          cff1*(CF(i,k+1)-CF(i,k)))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
          ELSE IF (ctx%vadvection(itrc)%CENTERED2) THEN
!
!  Second-order, central differences vertical advective flux
!  (Tunits m3/s).
!
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                FC(i,k)=(W(i,j,k)+W_stokes(i,j,k))*                     &
     &                  0.5_rk*(t(i,j,k  ,3,itrc)+                      &
     &                          t(i,j,k+1,3,itrc))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
          ELSE IF (ctx%vadvection(itrc)%MPDATA) THEN
!
!  First_order, upstream differences vertical advective flux
!  (Tunits m3/s).
!
            DO i=IstrUm2,Iendp2i
              DO k=1,ctx%config%nlev-1
                cff1=MAX(W(i,j,k)+W_stokes(i,j,k),0.0_rk)
                cff2=MIN(W(i,j,k)+W_stokes(i,j,k),0.0_rk)
                FC(i,k)=cff1*t(i,j,k  ,3,itrc)+                         &
     &                  cff2*t(i,j,k+1,3,itrc)
              END DO
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
          ELSE IF (ctx%vadvection(itrc)%HSIMT) THEN
!
!  Third High-order Spatial Interpolation at the Middle Temporal level
!  (HSIMT; Wu and Zhu, 2010) with a Total Variation Diminishing (TVD)
!  limiter vertical advection flux (Tunits m3/s).
!
            DO i=Istr,Iend
              KaZ(0)=0.0_rk
              oKaZ(0)=0.0_rk
              gradZ(0)=0.0_rk
              DO k=1,ctx%config%nlev-1
                cff=pm(i,j)*pn(i,j)*ctx%config%dt
                KaZ(k)=1.0_rk-ABS(cff*(W(i,j,k)+W_stokes(i,j,k))/       &
     &                            (z_r(i,j,k+1)-z_r(i,j,k)))
                oKaZ(k)=1.0_rk/KaZ(k)
                gradZ(k)=t(i,j,k+1,3,itrc)-t(i,j,k,3,itrc)
              END DO
              KaZ(ctx%config%nlev)=0.0_rk
              okaZ(ctx%config%nlev)=0.0_rk
              gradZ(ctx%config%nlev)=0.0_rk
!
              DO k=1,ctx%config%nlev-1
                cff1=W(i,j,k)+W_stokes(i,j,k)
                IF ((k.eq.1).and.(cff1.ge.0.0_rk)) THEN
                  FC(i,k)=cff1*t(i,j,k,3,itrc)
                ELSE IF ((k.eq.ctx%config%nlev-1).and.(cff1.lt.0.0_rk)) THEN
                  FC(i,k)=cff1*t(i,j,k+1,3,itrc)
                ELSE
                  IF (cff1.ge.0) THEN
                    IF (ABS(gradZ(k)).le.eps1) THEN
                      rD=0.0_rk
                      rkaD=0.0_rk
                    ELSE
                      rD=gradZ(k-1)/gradZ(k)
                      rkaD=KaZ(k-1)*oKaZ(k)
                    END IF
                    a1= ctx%config%cc1*KaZ(k)+ctx%config%cc2-ctx%config%cc3*oKaZ(k)
                    b1=-ctx%config%cc1*KaZ(k)+ctx%config%cc2+ctx%config%cc3*oKaZ(k)
                    betaD=a1+b1*rD
                    cff=0.5_rk*MAX(0.0_rk,                              &
     &                             MIN(2.0_rk, 2.0_rk*rD*rkaD, betaD))* &
     &                  gradZ(k)*KaZ(k)
                    sw=t(i,j,k,3,itrc)+cff
                  ELSE
                    IF (ABS(gradZ(k)).le.eps1) THEN
                      rU=0.0_rk
                      rkaU=0.0_rk
                    ELSE
                      rU=gradZ(k+1)/gradZ(k)
                      rkaU=KaZ(k+1)*oKaZ(k)
                    END IF
                    a1= ctx%config%cc1*KaZ(k)+ctx%config%cc2-ctx%config%cc3*oKaZ(k)
                    b1=-ctx%config%cc1*KaZ(k)+ctx%config%cc2+ctx%config%cc3*oKaZ(k)
                    betaU=a1+b1*rU
                    cff=0.5_rk*MAX(0.0_rk,                              &
     &                             MIN(2.0_rk, 2.0_rk*rU*rkaU, betaU))* &
     &                  gradZ(k)*KaZ(k)
                    sw=t(i,j,k+1,3,itrc)-cff
                  END IF
                  FC(i,k)=cff1*sw
                END IF
              END DO
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
          ELSE IF ((ctx%vadvection(itrc)%CENTERED4).or.                  &
     &             (ctx%vadvection(itrc)%SPLIT_U3)) THEN
!
!  Fourth-order, central differences vertical advective flux
!  (Tunits m3/s).
!
            cff1=0.5_rk
            cff2=7.0_rk/12.0_rk
            cff3=1.0_rk/12.0_rk
            DO k=2,ctx%config%nlev-2
              DO i=Istr,Iend
                FC(i,k)=(W(i,j,k)+W_stokes(i,j,k))*                     &
     &                  (cff2*(t(i,j,k  ,3,itrc)+                       &
     &                         t(i,j,k+1,3,itrc))-                      &
     &                   cff3*(t(i,j,k-1,3,itrc)+                       &
     &                         t(i,j,k+2,3,itrc)))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,1)=(W(i,j,1)+W_stokes(i,j,1))*                       &
     &                (cff1*t(i,j,1,3,itrc)+                            &
     &                 cff2*t(i,j,2,3,itrc)-                            &
     &                 cff3*t(i,j,3,3,itrc))
              FC(i,ctx%config%nlev-1)=(W(i,j,ctx%config%nlev-1)+W_stokes(i,j,ctx%config%nlev-1))*     &
     &                    (cff1*t(i,j,ctx%config%nlev  ,3,itrc)+                  &
     &                     cff2*t(i,j,ctx%config%nlev-1,3,itrc)-                  &
     &                     cff3*t(i,j,ctx%config%nlev-2,3,itrc))
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
          END IF VADV_FLUX
!
!  If MPDATA and cell-centered point source (LwSrc), augment the
!  intermediate tracer, Ta, with the tracer divergence. For other
!  advection schemes LwSrc is applied after the vertical advection
!  is completed (J. Wilkin).
!
!    Dsrc(is) = 2,  flow across grid cell w-face (positive or negative)
!
          IF (ctx%config%enable_vertical_sources) THEN
            IF (ctx%vadvection(itrc)%MPDATA) THEN
              DO is=1,sources%count()
                IF (INT(sources%direction(is)).eq.2) THEN
                  Isrc=sources%isrc(is)
                  Jsrc=sources%jsrc(is)
                  IF (((Istr.le.Isrc).and.(Isrc.le.Iend+1)).and.        &
     &                 ((Jstr.le.Jsrc).and.(Jsrc.le.Jend+1)).and.       &
     &                 (j.eq.Jsrc)) THEN
                    DO k=1,ctx%config%nlev
                      cff=ctx%config%dt*pm(Isrc,Jsrc)*pn(Isrc,Jsrc)
                      IF (ctx%tracer_source(itrc)) THEN
                        cff3=sources%tracer_value(is,k,itrc)
                      ELSE
                        cff3=t(Isrc,Jsrc,k,3,itrc)
                      END IF
                      Ta(Isrc,Jsrc,k,itrc)=Ta(Isrc,Jsrc,k,itrc)+        &
     &                                     cff*sources%transport(is,k)*  &
     &                                     cff3
                    END DO
                  END IF
                END IF
              END DO
            END IF
          END IF
!
!  If MPDATA, time-step vertical advection for intermediate diffusive
!  tracer, Ta (Tunits).
!  Convert units of tracer diagnostic terms to Tunits.
!
          VADV_STEPPING : IF (ctx%vadvection(itrc)%MPDATA) THEN
            DO i=IstrUm2,Iendp2i
              CF(i,0)=ctx%config%dt*pm(i,j)*pn(i,j)
            END DO
            DO k=1,ctx%config%nlev
              DO i=IstrUm2,Iendp2i
                cff1=CF(i,0)*(FC(i,k)-FC(i,k-1))
                Ta(i,j,k,itrc)=(Ta(i,j,k,itrc)-cff1)*oHz(i,j,k)
                Dvadv(i,j,k,itrc)=-cff1
              END DO
            END DO
!
!  OTHERWISE, time-step vertical advection term (m Tunits, or Tunits if
!  conservative, parabolic splines diffusion).
!  Convert units of tracer diagnostic terms to Tunits.
!
          ELSE
            DO i=Istr,Iend
              CF(i,0)=ctx%config%dt*pm(i,j)*pn(i,j)
            END DO
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                cff1=CF(i,0)*(FC(i,k)-FC(i,k-1))
                t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)-cff1
                t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)*oHz(i,j,k)
                DiaTwrk(i,j,k,itrc,ctx%diag%itvadv)=-cff1
                DO idiag=1,ctx%config%ndt
                  DiaTwrk(i,j,k,itrc,idiag)=DiaTwrk(i,j,k,itrc,idiag)*  &
     &                                      oHz(i,j,k)
                END DO
              END DO
            END DO
          END IF VADV_STEPPING
        END DO J_LOOP1
      END DO T_LOOP2
!
!-----------------------------------------------------------------------
!  Compute anti-diffusive velocities to corrected advected tracers
!  using MPDATA recursive method.  Notice that pipelined J-loop ended.
!-----------------------------------------------------------------------
!
      T_LOOP3 : DO itrc=1,ctx%config%ntracer
        MPDATA : IF ((ctx%hadvection(itrc)%MPDATA).and.                  &
     &               (ctx%vadvection(itrc)%MPDATA)) THEN

          CALL status%set(BCL_UNSUPPORTED_CONFIG,'DuckNC validation: MPDATA not supported')
          RETURN

!
!  Compute anti-diffusive corrected advection fluxes.
!
          DO k=1,ctx%config%nlev
            DO j=Jstr,Jend
              DO i=Istr,Iend+1
                cff1=MAX(Ua(i,j,k),0.0_rk)
                cff2=MIN(Ua(i,j,k),0.0_rk)
                FX(i,j)=(cff1*Ta(i-1,j,k,itrc)+                         &
     &                   cff2*Ta(i  ,j,k,itrc))*                        &
     &                  0.5_rk*(Hz(i,j,k)+Hz(i-1,j,k))*on_u(i,j)
              END DO
            END DO
            DO j=Jstr,Jend+1
              DO i=Istr,Iend
                cff1=MAX(Va(i,j,k),0.0_rk)
                cff2=MIN(Va(i,j,k),0.0_rk)
                FE(i,j)=(cff1*Ta(i,j-1,k,itrc)+                         &
     &                   cff2*Ta(i,j  ,k,itrc))*                        &
     &                  0.5_rk*(Hz(i,j,k)+Hz(i,j-1,k))*om_v(i,j)
              END DO
            END DO
!
!  Time-step corrected horizontal advection (Tunits m).
!
            DO j=Jstr,Jend
              DO i=Istr,Iend
                cff=ctx%config%dt*pm(i,j)*pn(i,j)
                cff1=cff*(FX(i+1,j)-FX(i,j))
                cff2=cff*(FE(i,j+1)-FE(i,j))
                cff3=cff1+cff2
                t(i,j,k,nnew,itrc)=Ta(i,j,k,itrc)*Hz(i,j,k)-cff3
                DiaTwrk(i,j,k,itrc,ctx%diag%itxadv)=DiaTwrk(i,j,k,itrc,ctx%diag%itxadv)-  &
     &                                     cff1
                DiaTwrk(i,j,k,itrc,ctx%diag%ityadv)=DiaTwrk(i,j,k,itrc,ctx%diag%ityadv)-  &
     &                                     cff2
                DiaTwrk(i,j,k,itrc,ctx%diag%ithadv)=DiaTwrk(i,j,k,itrc,ctx%diag%ithadv)-  &
     &                                     cff3
              END DO
            END DO
          END DO
!
!  Compute anti-diffusive corrected vertical advection flux.
!
          DO j=Jstr,Jend
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                cff1=MAX(Wa(i,j,k),0.0_rk)
                cff2=MIN(Wa(i,j,k),0.0_rk)
                FC(i,k)=cff1*Ta(i,j,k  ,itrc)+                          &
     &                  cff2*Ta(i,j,k+1,itrc)
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
!  Time-step corrected vertical advection (Tunits).
!  Convert units of tracer diagnostic terms to Tunits.
!
            DO i=Istr,Iend
              CF(i,0)=ctx%config%dt*pm(i,j)*pn(i,j)
            END DO
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                cff1=CF(i,0)*(FC(i,k)-FC(i,k-1))
                t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)-cff1
                DiaTwrk(i,j,k,itrc,ctx%diag%itvadv)=Dvadv(i,j,k,itrc)-           &
     &                                     cff1
                DO idiag=1,ctx%config%ndt
                  DiaTwrk(i,j,k,itrc,idiag)=DiaTwrk(i,j,k,itrc,idiag)*  &
     &                                      oHz(i,j,k)
                END DO
              END DO
            END DO
          END DO
        END IF MPDATA
      END DO T_LOOP3
!
!-----------------------------------------------------------------------
!  Add tracer divergence due to cell-centered (LwSrc) point sources.
!-----------------------------------------------------------------------
!
!  When LTracerSrc is .true. the inflowing concentration is Tsrc.
!  When LtracerSrc is .false. we add tracer mass to compensate for the
!  added volume to keep the receiving cell concentration unchanged.
!  J. Levin (Jupiter Intelligence Inc.) and J. Wilkin
!
!    Dsrc(is) = 2,  flow across grid cell w-face (positive or negative)
!
      IF (ctx%config%enable_vertical_sources) THEN
        DO itrc=1,ctx%config%ntracer
          IF (.not.((ctx%hadvection(itrc)%MPDATA).and.                   &
     &              (ctx%vadvection(itrc)%MPDATA))) THEN
            DO is=1,sources%count()
             IF (INT(sources%direction(is)).eq.2) THEN
                Isrc=sources%isrc(is)
                Jsrc=sources%jsrc(is)
                IF (((Istr.le.Isrc).and.(Isrc.le.Iend+1)).and.          &
     &              ((Jstr.le.Jsrc).and.(Jsrc.le.Jend+1))) THEN
                  DO k=1,ctx%config%nlev
                    cff=ctx%config%dt*pm(Isrc,Jsrc)*pn(Isrc,Jsrc)
                    cff=cff*oHz(Isrc,Jsrc,k)
                    IF (ctx%tracer_source(itrc)) THEN
                      cff3=sources%tracer_value(is,k,itrc)
                    ELSE
                      cff3=t(Isrc,Jsrc,k,3,itrc)
                    END IF
                    t(Isrc,Jsrc,k,nnew,itrc)=t(Isrc,Jsrc,k,nnew,itrc)+  &
     &                                       cff*sources%transport(is,k)*&
     &                                       cff3
                  END DO
                END IF
              END IF
            END DO
          END IF
        END DO
      END IF
!
!-----------------------------------------------------------------------
!  Time-step vertical diffusion term.
!-----------------------------------------------------------------------
!
      J_LOOP2 : DO j=Jstr,Jend                  ! start pipelined J-loop
        DO itrc=1,ctx%config%ntracer
          ltrc=MIN(ctx%config%nactive_tracer,itrc)
          IF (.not.((ctx%hadvection(itrc)%MPDATA).and.                   &
     &              (ctx%vadvection(itrc)%MPDATA))) THEN
!
!  Use conservative, parabolic spline reconstruction of vertical
!  diffusion derivatives.  Then, time step vertical diffusion term
!  implicitly.
!
            cff1=1.0_rk/6.0_rk
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                FC(i,k)=cff1*Hz(i,j,k  )-                               &
     &                  ctx%config%dt*Akt(i,j,k-1,ltrc)*oHz(i,j,k  )
                CF(i,k)=cff1*Hz(i,j,k+1)-                               &
     &                  ctx%config%dt*Akt(i,j,k+1,ltrc)*oHz(i,j,k+1)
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
                BC(i,k)=cff1*(Hz(i,j,k)+Hz(i,j,k+1))+                   &
     &                  ctx%config%dt*Akt(i,j,k,ltrc)*(oHz(i,j,k)+oHz(i,j,k+1))
                cff=1.0_rk/(BC(i,k)-FC(i,k)*CF(i,k-1))
                CF(i,k)=cff*CF(i,k)
                DC(i,k)=cff*(t(i,j,k+1,nnew,itrc)-t(i,j,k,nnew,itrc)-   &
     &                       FC(i,k)*DC(i,k-1))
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
                DC(i,k)=DC(i,k)*Akt(i,j,k,ltrc)
                cff1=ctx%config%dt*oHz(i,j,k)*(DC(i,k)-DC(i,k-1))
                t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)+cff1
                DiaTwrk(i,j,k,itrc,ctx%diag%itvdif)=DiaTwrk(i,j,k,itrc,ctx%diag%itvdif)+  &
     &                                     cff1
              END DO
            END DO
          ELSE
!
!  Compute off-diagonal coefficients FC [ctx%config%lambda*dt*Akt/Hz] for the
!  implicit vertical diffusion terms at future time step, located
!  at horizontal RHO-points and vertical W-points.
!  Also set FC at the top and bottom levels.
!
            cff=-ctx%config%dt*ctx%config%lambda
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                cff1=1.0_rk/(z_r(i,j,k+1)-z_r(i,j,k))
                FC(i,k)=cff*cff1*Akt(i,j,k,ltrc)
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
!  Compute diagonal matrix coefficients BC and load right-hand-side
!  terms for the tracer equation into DC.
!
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                BC(i,k)=Hz(i,j,k)-FC(i,k)-FC(i,k-1)
                DC(i,k)=t(i,j,k,nnew,itrc)
              END DO
            END DO
!
!  Solve the tridiagonal system.
!
            DO i=Istr,Iend
              cff=1.0_rk/BC(i,1)
              CF(i,1)=cff*FC(i,1)
              DC(i,1)=cff*DC(i,1)
            END DO
            DO k=2,ctx%config%nlev-1
              DO i=Istr,Iend
                cff=1.0_rk/(BC(i,k)-FC(i,k-1)*CF(i,k-1))
                CF(i,k)=cff*FC(i,k)
                DC(i,k)=cff*(DC(i,k)-FC(i,k-1)*DC(i,k-1))
              END DO
            END DO
!
!  Compute new solution by back substitution.
!
            DO i=Istr,Iend
               cff1=t(i,j,ctx%config%nlev,nnew,itrc)*oHz(i,j,ctx%config%nlev)
               DC(i,ctx%config%nlev)=(DC(i,ctx%config%nlev)-FC(i,ctx%config%nlev-1)*DC(i,ctx%config%nlev-1))/   &
     &                     (BC(i,ctx%config%nlev)-FC(i,ctx%config%nlev-1)*CF(i,ctx%config%nlev-1))
               t(i,j,ctx%config%nlev,nnew,itrc)=DC(i,ctx%config%nlev)
               DiaTwrk(i,j,ctx%config%nlev,itrc,ctx%diag%itvdif)=                          &
     &                              DiaTwrk(i,j,ctx%config%nlev,itrc,ctx%diag%itvdif)+     &
     &                              t(i,j,ctx%config%nlev,nnew,itrc)-cff1
            END DO
            DO k=ctx%config%nlev-1,1,-1
              DO i=Istr,Iend
                cff1=t(i,j,k,nnew,itrc)*oHz(i,j,k)
                DC(i,k)=DC(i,k)-CF(i,k)*DC(i,k+1)
                t(i,j,k,nnew,itrc)=DC(i,k)
                DiaTwrk(i,j,k,itrc,ctx%diag%itvdif)=DiaTwrk(i,j,k,itrc,ctx%diag%itvdif)+  &
     &                                     t(i,j,k,nnew,itrc)-cff1
              END DO
            END DO
          END IF
        END DO
      END DO J_LOOP2
!
!-----------------------------------------------------------------------
!  Apply lateral boundary conditions and, if appropriate, nudge
!  to tracer data and apply Land/Sea mask.
!-----------------------------------------------------------------------
!
!  Initialize tracer counter index. The "tclm" array is only allocated
!  to the NTCLM fields that need to be processed. This is done to
!  reduce memory.
!
      ic=0
!
      DO itrc=1,ctx%config%ntracer
!
!  Set compact reduced memory tracer index for nudging coefficients and
!  climatology arrays.
!
        IF (ctx%tracer_climatology(itrc).and.ctx%tracer_nudging(itrc)) THEN
          ic=ic+1
        END IF
!
!  Set lateral boundary conditions.
!

        CALL services%apply_tracer_boundary(ctx,t,itrc,nnew,status)
        IF (.not.status%ok()) RETURN

!
!  Nudge towards tracer climatology.
!
        IF (ctx%tracer_climatology(itrc).and.ctx%tracer_nudging(itrc)) THEN
          DO k=1,ctx%config%nlev
            DO j=JstrR,JendR
              DO i=IstrR,IendR
                t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)+                  &
     &                             ctx%config%dt*                              &
     &                             climatology%Tnudgcof(i,j,k,ic)*        &
     &                             (climatology%tclm(i,j,k,ic)-           &
     &                              t(i,j,k,nnew,itrc))
              END DO
            END DO
          END DO
        END IF
!
!  Apply Land/Sea mask.
!
        DO k=1,ctx%config%nlev
          DO j=JstrR,JendR
            DO i=IstrR,IendR
              t(i,j,k,nnew,itrc)=t(i,j,k,nnew,itrc)*rmask(i,j)
            END DO
          END DO
        END DO
!
!  Compute time-rate-of-change diagnostic term.
!
        DO k=1,ctx%config%nlev
          DO j=JstrR,JendR
            DO i=IstrR,IendR
              DiaTwrk(i,j,k,itrc,ctx%diag%itrate)=t(i,j,k,nnew,itrc)-            &
     &                                   DiaTwrk(i,j,k,itrc,ctx%diag%itrate)
            END DO
          END DO
        END DO
!
!  Apply periodic boundary conditions.
!
        IF (ctx%config%ew_periodic.or.ctx%config%ns_periodic) THEN

        CALL services%periodic_3d(ctx,t(:,:,:,nnew,itrc),status)
        IF (.not.status%ok()) RETURN

        END IF
      END DO
!
!  Exchange boundary data.
!

      CALL services%exchange_tracers(ctx,t,nnew,status)
      IF (.not.status%ok()) RETURN

!
!-----------------------------------------------------------------------

  end subroutine baroclinic_step_t
end module baroclinic_step_t_kernel

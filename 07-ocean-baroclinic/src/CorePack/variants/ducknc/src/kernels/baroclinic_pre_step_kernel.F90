module baroclinic_pre_step_kernel
  use baroclinic_kinds,only:rk
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_views
  use baroclinic_workspace,only:baroclinic_workspace_type
  use baroclinic_service_api,only:baroclinic_services_type
  use baroclinic_status
  implicit none
  private
  public::baroclinic_pre_step
contains
  subroutine baroclinic_pre_step(ctx,grid,state,forcing,mixing,tendency,diagnostics,sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_forcing_view_type),intent(in)::forcing
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(in)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
      integer :: Isrc, Jsrc
      integer :: i, ic, indx, is, itrc, j, k, ltrc
      integer :: idiag
      real(rk), parameter :: eps = 1.0E-16_rk
      real(rk) :: cff, cff1, cff2, cff3, cff4
      real(rk) :: Gamma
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
    real(rk),pointer,contiguous::pm(:,:)
    real(rk),pointer,contiguous::pn(:,:)
    real(rk),pointer,contiguous::Hz(:,:,:)
    real(rk),pointer,contiguous::Huon(:,:,:)
    real(rk),pointer,contiguous::Hvom(:,:,:)
    real(rk),pointer,contiguous::z_r(:,:,:)
    real(rk),pointer,contiguous::z_w(:,:,:)
    real(rk),pointer,contiguous::btflx(:,:,:)
    real(rk),pointer,contiguous::bustr(:,:)
    real(rk),pointer,contiguous::bvstr(:,:)
    real(rk),pointer,contiguous::stflx(:,:,:)
    real(rk),pointer,contiguous::sustr(:,:)
    real(rk),pointer,contiguous::svstr(:,:)
    real(rk),pointer,contiguous::Akt(:,:,:,:)
    real(rk),pointer,contiguous::Akv(:,:,:)
    real(rk),pointer,contiguous::W(:,:,:)
    real(rk),pointer,contiguous::W_stokes(:,:,:)
    real(rk),pointer,contiguous::ru(:,:,:,:)
    real(rk),pointer,contiguous::rv(:,:,:,:)
    real(rk),pointer,contiguous::DiaTwrk(:,:,:,:,:)
    real(rk),pointer,contiguous::DiaU3wrk(:,:,:,:)
    real(rk),pointer,contiguous::DiaV3wrk(:,:,:,:)
    real(rk),pointer,contiguous::DiaRU(:,:,:,:,:)
    real(rk),pointer,contiguous::DiaRV(:,:,:,:,:)
    real(rk),pointer,contiguous::t(:,:,:,:,:)
    real(rk),pointer,contiguous::u(:,:,:,:)
    real(rk),pointer,contiguous::v(:,:,:,:)
    real(rk),pointer,contiguous::CF(:,:)
    real(rk),pointer,contiguous::DC(:,:)
    real(rk),pointer,contiguous::FC(:,:)
    real(rk),pointer,contiguous::FE(:,:)
    real(rk),pointer,contiguous::FX(:,:)
    real(rk),pointer,contiguous::curv(:,:)
    real(rk),pointer,contiguous::grad(:,:)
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
    pm=>grid%pm
    pn=>grid%pn
    Hz=>grid%hz
    Huon=>state%huon
    Hvom=>state%hvom
    z_r=>grid%z_r
    z_w=>grid%z_w
    btflx=>forcing%btflx
    bustr=>forcing%bustr
    bvstr=>forcing%bvstr
    stflx=>forcing%stflx
    sustr=>forcing%sustr
    svstr=>forcing%svstr
    Akt=>mixing%akt
    Akv=>mixing%akv
    W=>state%w
    W_stokes=>state%w_stokes
    ru=>tendency%ru
    rv=>tendency%rv
    DiaTwrk=>diagnostics%tracer_work
    DiaU3wrk=>diagnostics%u3_work
    DiaV3wrk=>diagnostics%v3_work
    DiaRU=>diagnostics%ru
    DiaRV=>diagnostics%rv
    t=>state%tracer
    u=>state%u
    v=>state%v
    CF(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,1)
    DC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,2)
    FC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,3)
    FE(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,1)
    FX(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,2)
    curv(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,3)
    grad(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,4)
      T_LOOP1 :DO itrc=1,ctx%config%ntracer
        K_LOOP: DO k=1,ctx%config%nlev
!
          HADV_FLUX : IF (ctx%hadvection(itrc)%CENTERED2) THEN
!
!  Second-order, centered differences horizontal advective fluxes.
!
            DO j=Jstr,Jend
              DO i=Istr,Iend+1
                FX(i,j)=Huon(i,j,k)*                                    &
     &                  0.5_rk*(t(i-1,j,k,nstp,itrc)+                   &
     &                          t(i  ,j,k,nstp,itrc))
              END DO
            END DO
            DO j=Jstr,Jend+1
              DO i=Istr,Iend
                FE(i,j)=Hvom(i,j,k)*                                    &
     &                  0.5_rk*(t(i,j-1,k,nstp,itrc)+                   &
     &                          t(i,j  ,k,nstp,itrc))
              END DO
            END DO
!
          ELSE IF ((ctx%hadvection(itrc)%MPDATA).or.                     &
     &             (ctx%hadvection(itrc)%HSIMT)) THEN
!
!  First-order, upstream differences horizontal advective fluxes.
!
            DO j=Jstr,Jend
              DO i=Istr,Iend+1
                cff1=MAX(Huon(i,j,k),0.0_rk)
                cff2=MIN(Huon(i,j,k),0.0_rk)
                FX(i,j)=cff1*t(i-1,j,k,nstp,itrc)+                      &
     &                  cff2*t(i  ,j,k,nstp,itrc)
              END DO
            END DO
            DO j=Jstr,Jend+1
              DO i=Istr,Iend
                cff1=MAX(Hvom(i,j,k),0.0_rk)
                cff2=MIN(Hvom(i,j,k),0.0_rk)
                FE(i,j)=cff1*t(i,j-1,k,nstp,itrc)+                      &
     &                  cff2*t(i,j  ,k,nstp,itrc)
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
                FX(i,j)=t(i  ,j,k,nstp,itrc)-                           &
     &                  t(i-1,j,k,nstp,itrc)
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
     &                    (t(i-1,j,k,nstp,itrc)+                        &
     &                     t(i  ,j,k,nstp,itrc))-                       &
     &                    cff1*(curv(i-1,j)*MAX(Huon(i,j,k),0.0_rk)+    &
     &                          curv(i  ,j)*MIN(Huon(i,j,k),0.0_rk))
                ELSE IF ((ctx%hadvection(itrc)%AKIMA4).or.               &
     &                   (ctx%hadvection(itrc)%CENTERED4).or.            &
     &                   (ctx%hadvection(itrc)%SPLIT_U3)) THEN
                  FX(i,j)=Huon(i,j,k)*0.5_rk*                           &
     &                    (t(i-1,j,k,nstp,itrc)+                        &
     &                     t(i  ,j,k,nstp,itrc)-                        &
     &                     cff2*(grad(i  ,j)-                           &
     &                           grad(i-1,j)))
                END IF
              END DO
            END DO
!
            DO j=Jstrm1,Jendp2
              DO i=Istr,Iend
                FE(i,j)=t(i,j  ,k,nstp,itrc)-                           &
     &                  t(i,j-1,k,nstp,itrc)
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
     &                    (t(i,j-1,k,nstp,itrc)+                        &
     &                     t(i,j  ,k,nstp,itrc))-                       &
     &                    cff1*(curv(i,j-1)*MAX(Hvom(i,j,k),0.0_rk)+    &
     &                          curv(i,j  )*MIN(Hvom(i,j,k),0.0_rk))
                ELSE IF ((ctx%hadvection(itrc)%AKIMA4).or.               &
     &                   (ctx%hadvection(itrc)%CENTERED4).or.            &
     &                   (ctx%hadvection(itrc)%SPLIT_U3)) THEN
                  FE(i,j)=Hvom(i,j,k)*0.5_rk*                           &
     &                    (t(i,j-1,k,nstp,itrc)+                        &
     &                     t(i,j  ,k,nstp,itrc)-                        &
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
              IF (((Istr.le.Isrc).and.(Isrc.le.Iend+1)).and.            &
     &            ((Jstr.le.Jsrc).and.(Jsrc.le.Jend+1))) THEN
                IF (INT(sources%direction(is)).eq.0) THEN
                  IF (ctx%tracer_source(itrc)) THEN
                    FX(Isrc,Jsrc)=Huon(Isrc,Jsrc,k)*                    &
     &                            sources%tracer_value(is,k,itrc)
                  ELSE
                    FX(Isrc,Jsrc)=0.0_rk
                  END IF
                ELSE IF (INT(sources%direction(is)).eq.1) THEN
                  IF (ctx%tracer_source(itrc)) THEN
                    FE(Isrc,Jsrc)=Hvom(Isrc,Jsrc,k)*                    &
     &                            sources%tracer_value(is,k,itrc)
                  ELSE
                     FE(Isrc,Jsrc)=0.0_rk
                  END IF
                END IF
              END IF
            END DO
          END IF
!
!  Time-step horizontal advection (m Tunits).
!
          IF ((ctx%hadvection(itrc)%MPDATA).or.                          &
     &        (ctx%hadvection(itrc)%HSIMT)) THEN
            Gamma=0.5_rk
          ELSE
            Gamma=1.0_rk/6.0_rk
          END IF
          IF (ctx%step.eq.ctx%first_step) THEN
            cff=0.5_rk*ctx%config%dt
            cff1=1.0_rk
            cff2=0.0_rk
          ELSE
            cff=(1.0_rk-Gamma)*ctx%config%dt
            cff1=0.5_rk+Gamma
            cff2=0.5_rk-Gamma
          END IF
          DO j=Jstr,Jend
            DO i=Istr,Iend
              t(i,j,k,3,itrc)=Hz(i,j,k)*(cff1*t(i,j,k,nstp,itrc)+       &
     &                                   cff2*t(i,j,k,nnew,itrc))-      &
     &                        cff*pm(i,j)*pn(i,j)*                      &
     &                        (FX(i+1,j)-FX(i,j)+                       &
     &                         FE(i,j+1)-FE(i,j))
            END DO
          END DO
        END DO K_LOOP
      END DO T_LOOP1
!
!-----------------------------------------------------------------------
!  Compute time rate of change of intermediate tracer due to vertical
!  advection.  Impose artificial continuity equation.
!-----------------------------------------------------------------------
!
      J_LOOP1 : DO j=Jstr,Jend
        T_LOOP2 : DO itrc=1,ctx%config%ntracer
!
          VADV_FLUX : IF (ctx%vadvection(itrc)%SPLINES) THEN
!
!  Build conservative parabolic splines for the vertical derivatives
!  "FC" of the tracer.  Then, the interfacial "FC" values are
!  converted to vertical advective flux.
!
            DO i=Istr,Iend
              FC(i,0)=1.5_rk*t(i,j,1,nstp,itrc)
              CF(i,1)=0.5_rk
            END DO
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                cff=1.0_rk/(2.0_rk*Hz(i,j,k)+                           &
     &                      Hz(i,j,k+1)*(2.0_rk-CF(i,k)))
                CF(i,k+1)=cff*Hz(i,j,k)
                FC(i,k)=cff*(3.0_rk*(Hz(i,j,k  )*t(i,j,k+1,nstp,itrc)+  &
     &                               Hz(i,j,k+1)*t(i,j,k  ,nstp,itrc))- &
     &                       Hz(i,j,k+1)*FC(i,k-1))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,ctx%config%nlev)=(3.0_rk*t(i,j,ctx%config%nlev,nstp,itrc)-               &
     &                     FC(i,ctx%config%nlev-1))/(2.0_rk-CF(i,ctx%config%nlev))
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
!  Fourth-order, Akima vertical advective flux.
!
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                FC(i,k)=t(i,j,k+1,nstp,itrc)-                           &
     &                  t(i,j,k  ,nstp,itrc)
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
     &                  0.5_rk*(t(i,j,k  ,nstp,itrc)+                   &
     &                          t(i,j,k+1,nstp,itrc)-                   &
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
!  Second-order, central differences vertical advective flux.
!
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                FC(i,k)=(W(i,j,k)+W_stokes(i,j,k))*                     &
     &                  0.5_rk*(t(i,j,k  ,nstp,itrc)+                   &
     &                          t(i,j,k+1,nstp,itrc))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
          ELSE IF ((ctx%vadvection(itrc)%MPDATA).or.                     &
     &             (ctx%vadvection(itrc)%HSIMT)) THEN
!
!  First_order, upstream differences vertical advective flux.
!
            DO k=1,ctx%config%nlev-1
              DO i=Istr,Iend
                cff1=MAX(W(i,j,k)+W_stokes(i,j,k),0.0_rk)
                cff2=MIN(W(i,j,k)+W_stokes(i,j,k),0.0_rk)
                FC(i,k)=cff1*t(i,j,k  ,nstp,itrc)+                      &
     &                  cff2*t(i,j,k+1,nstp,itrc)
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
!
          ELSE IF ((ctx%vadvection(itrc)%CENTERED4).or.                  &
     &             (ctx%vadvection(itrc)%SPLIT_U3)) THEN
!
!  Fourth-order, central differences vertical advective flux.
!
            cff1=0.5_rk
            cff2=7.0_rk/12.0_rk
            cff3=1.0_rk/12.0_rk
            DO k=2,ctx%config%nlev-2
              DO i=Istr,Iend
                FC(i,k)=(W(i,j,k)+W_stokes(i,j,k))*                     &
     &                  (cff2*(t(i,j,k  ,nstp,itrc)+                    &
     &                         t(i,j,k+1,nstp,itrc))-                   &
     &                   cff3*(t(i,j,k-1,nstp,itrc)+                    &
     &                         t(i,j,k+2,nstp,itrc)))
              END DO
            END DO
            DO i=Istr,Iend
              FC(i,0)=0.0_rk
              FC(i,1)=(W(i,j,1)+W_stokes(i,j,1))*                       &
     &                (cff1*t(i,j,1,nstp,itrc)+                         &
     &                 cff2*t(i,j,2,nstp,itrc)-                         &
     &                 cff3*t(i,j,3,nstp,itrc))
              FC(i,ctx%config%nlev-1)=(W(i,j,ctx%config%nlev-1)+W_stokes(i,j,ctx%config%nlev-1))*     &
     &                      (cff1*t(i,j,ctx%config%nlev  ,nstp,itrc)+             &
     &                       cff2*t(i,j,ctx%config%nlev-1,nstp,itrc)-             &
     &                       cff3*t(i,j,ctx%config%nlev-2,nstp,itrc))
              FC(i,ctx%config%nlev)=0.0_rk
            END DO
          END IF VADV_FLUX
!
!  Compute artificial continuity equation and load it into private
!  array DC (1/m). It is imposed to preserve tracer constancy. It is
!  not the same for all the tracer advection schemes because of the
!  Gamma value.
!
          IF ((ctx%vadvection(itrc)%MPDATA).or.                          &
     &        (ctx%vadvection(itrc)%HSIMT)) THEN
            Gamma=0.5_rk
          ELSE
            Gamma=1.0_rk/6.0_rk
          END IF
          IF (ctx%step.eq.ctx%first_step) THEN
            cff=0.5_rk*ctx%config%dt
          ELSE
            cff=(1.0_rk-Gamma)*ctx%config%dt
          END IF
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              DC(i,k)=1.0_rk/(Hz(i,j,k)-                                &
     &                        cff*pm(i,j)*pn(i,j)*                      &
     &                        (Huon(i+1,j,k)-Huon(i,j,k)+               &
     &                         Hvom(i,j+1,k)-Hvom(i,j,k)+               &
     &                        (W_stokes(i,j,k)-W_stokes(i,j,k-1))+      &
     &                        (W(i,j,k)-W(i,j,k-1))))
            END DO
          END DO
!
! Time-step vertical advection of tracers (Tunits). Impose artificial
! continuity equation.
!
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              cff1=cff*pm(i,j)*pn(i,j)
              t(i,j,k,3,itrc)=DC(i,k)*                                  &
     &                        (t(i,j,k,3,itrc)-                         &
     &                         cff1*(FC(i,k)-FC(i,k-1)))
            END DO
          END DO
        END DO T_LOOP2
      END DO J_LOOP1
!
!-----------------------------------------------------------------------
!  Start computation of tracers at n+1 time-step, t(i,j,k,nnew,itrc).
!-----------------------------------------------------------------------
!
!  Compute vertical diffusive fluxes "FC" of the tracer fields at
!  current time step n, and at horizontal RHO-points and vertical
!  W-points.  Notice that the vertical diffusion coefficients for
!  passive tracers is the same as that for salinity (ltrc=ctx%config%nactive_tracer).
!
      DO j=Jstr,Jend
        cff3=ctx%config%dt*(1.0_rk-ctx%config%lambda)
        DO itrc=1,ctx%config%ntracer
          ltrc=MIN(ctx%config%nactive_tracer,itrc)
          DO k=1,ctx%config%nlev-1
            DO i=Istr,Iend
              cff=1.0_rk/(z_r(i,j,k+1)-z_r(i,j,k))
              FC(i,k)=cff3*cff*Akt(i,j,k,ltrc)*                         &
     &                (t(i,j,k+1,nstp,itrc)-                            &
     &                 t(i,j,k  ,nstp,itrc))
            END DO
          END DO
!
!  Apply bottom and surface tracer flux conditions.
!
          DO i=Istr,Iend
            FC(i,0)=ctx%config%dt*btflx(i,j,itrc)
            FC(i,ctx%config%nlev)=ctx%config%dt*stflx(i,j,itrc)
          END DO
!
!  Compute new tracer field (m Tunits).
!
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              cff1=Hz(i,j,k)*t(i,j,k,nstp,itrc)
              cff2=FC(i,k)-FC(i,k-1)
              t(i,j,k,nnew,itrc)=cff1+cff2
              DiaTwrk(i,j,k,itrc,ctx%diag%itrate)=cff1
              DiaTwrk(i,j,k,itrc,ctx%diag%itvdif)=cff2
            END DO
          END DO
        END DO
      END DO
!
!=======================================================================
!  3D momentum equation in the XI-direction.
!=======================================================================
!
!  Compute U-component viscous vertical momentum fluxes "FC" at
!  current time-step n, and at horizontal U-points and vertical
!  W-points.
!
      J_LOOP2: DO j=Jstr,Jend
        cff3=ctx%config%dt*(1.0_rk-ctx%config%lambda)
        DO k=1,ctx%config%nlev-1
          DO i=IstrU,Iend
            cff=1.0_rk/(z_r(i,j,k+1)+z_r(i-1,j,k+1)-                    &
     &                  z_r(i,j,k  )-z_r(i-1,j,k  ))
            FC(i,k)=cff3*cff*(u(i,j,k+1,nstp)-u(i,j,k,nstp))*           &
     &              (Akv(i,j,k)+Akv(i-1,j,k))
          END DO
        END DO
!
!  Apply bottom and surface stresses, if so is prescribed.
!
        DO i=IstrU,Iend
          FC(i,0)=ctx%config%dt*bustr(i,j)
          FC(i,ctx%config%nlev)=ctx%config%dt*sustr(i,j)
        END DO
!
!  Compute new U-momentum (m m/s).
!
        cff=ctx%config%dt*0.25_rk
        DO i=IstrU,Iend
          DC(i,0)=cff*(pm(i,j)+pm(i-1,j))*(pn(i,j)+pn(i-1,j))
        END DO
        indx=3-nrhs
        IF (ctx%step.eq.ctx%first_step) THEN
          DO k=1,ctx%config%nlev
            DO i=IstrU,Iend
              cff1=u(i,j,k,nstp)*0.5_rk*(Hz(i,j,k)+Hz(i-1,j,k))
              cff2=FC(i,k)-FC(i,k-1)
              u(i,j,k,nnew)=cff1+cff2
              DO idiag=1,ctx%diag%m3pgrd
                DiaU3wrk(i,j,k,idiag)=0.0_rk
              END DO
              DiaU3wrk(i,j,k,ctx%diag%m3vvis)=cff2
              DiaU3wrk(i,j,k,ctx%diag%m3rate)=cff1
            END DO
          END DO
        ELSE IF (ctx%step.eq.(ctx%first_step+1)) THEN
          DO k=1,ctx%config%nlev
            DO i=IstrU,Iend
              cff1=u(i,j,k,nstp)*0.5_rk*(Hz(i,j,k)+Hz(i-1,j,k))
              cff2=FC(i,k)-FC(i,k-1)
              cff3=0.5_rk*DC(i,0)
              u(i,j,k,nnew)=cff1-                                       &
     &                      cff3*ru(i,j,k,indx)+                        &
     &                      cff2
              DO idiag=1,ctx%diag%m3pgrd
                DiaU3wrk(i,j,k,idiag)=-cff3*DiaRU(i,j,k,indx,idiag)
              END DO
              DiaU3wrk(i,j,k,ctx%diag%m3vvis)=cff2
              DiaU3wrk(i,j,k,ctx%diag%m3rate)=cff1
            END DO
          END DO
        ELSE
          cff1= 5.0_rk/12.0_rk
          cff2=16.0_rk/12.0_rk
          DO k=1,ctx%config%nlev
            DO i=IstrU,Iend
              cff3=u(i,j,k,nstp)*0.5_rk*(Hz(i,j,k)+Hz(i-1,j,k))
              cff4=FC(i,k)-FC(i,k-1)
              u(i,j,k,nnew)=cff3+                                       &
     &                      DC(i,0)*(cff1*ru(i,j,k,nrhs)-               &
     &                               cff2*ru(i,j,k,indx))+              &
     &                      cff4
              DO idiag=1,ctx%diag%m3pgrd
                DiaU3wrk(i,j,k,idiag)=DC(i,0)*                          &
     &                                (cff1*DiaRU(i,j,k,nrhs,idiag)-    &
     &                                 cff2*DiaRU(i,j,k,indx,idiag))
              END DO
              DiaU3wrk(i,j,k,ctx%diag%m3vvis)=cff4
              DiaU3wrk(i,j,k,ctx%diag%m3rate)=cff3
            END DO
          END DO
        END IF
!
!=======================================================================
!  3D momentum equation in the ETA-direction.
!=======================================================================
!
!  Compute V-component viscous vertical momentum fluxes "FC" at
!  current time-step n, and at horizontal V-points and vertical
!  W-points.
!
        IF (j.ge.JstrV) THEN
          cff3=ctx%config%dt*(1.0_rk-ctx%config%lambda)
          DO k=1,ctx%config%nlev-1
            DO i=Istr,Iend
              cff=1.0_rk/(z_r(i,j,k+1)+z_r(i,j-1,k+1)-                  &
     &                    z_r(i,j,k  )-z_r(i,j-1,k  ))
              FC(i,k)=cff3*cff*(v(i,j,k+1,nstp)-v(i,j,k,nstp))*         &
     &                (Akv(i,j,k)+Akv(i,j-1,k))
            END DO
          END DO
!
!  Apply bottom and surface stresses, if so is prescribed.
!
          DO i=Istr,Iend
            FC(i,0)=ctx%config%dt*bvstr(i,j)
            FC(i,ctx%config%nlev)=ctx%config%dt*svstr(i,j)
          END DO
!
!  Compute new V-momentum (m m/s).
!
          cff=ctx%config%dt*0.25_rk
          DO i=Istr,Iend
            DC(i,0)=cff*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
          END DO
          IF (ctx%step.eq.ctx%first_step) THEN
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                cff1=v(i,j,k,nstp)*0.5_rk*(Hz(i,j,k)+Hz(i,j-1,k))
                cff2=FC(i,k)-FC(i,k-1)
                v(i,j,k,nnew)=cff1+cff2
                DO idiag=1,ctx%diag%m3pgrd
                  DiaV3wrk(i,j,k,idiag)=0.0_rk
                END DO
                DiaV3wrk(i,j,k,ctx%diag%m3vvis)=cff2
                DiaV3wrk(i,j,k,ctx%diag%m3rate)=cff1
              END DO
            END DO
          ELSE IF (ctx%step.eq.(ctx%first_step+1)) THEN
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                cff1=v(i,j,k,nstp)*0.5_rk*(Hz(i,j,k)+Hz(i,j-1,k))
                cff2=FC(i,k)-FC(i,k-1)
                cff3=0.5_rk*DC(i,0)
                v(i,j,k,nnew)=cff1-                                     &
     &                        cff3*rv(i,j,k,indx)+                      &
     &                        cff2
                DO idiag=1,ctx%diag%m3pgrd
                  DiaV3wrk(i,j,k,idiag)=-cff3*DiaRV(i,j,k,indx,idiag)
                END DO
                DiaV3wrk(i,j,k,ctx%diag%m3vvis)=cff2
                DiaV3wrk(i,j,k,ctx%diag%m3rate)=cff1
              END DO
            END DO
          ELSE
            cff1= 5.0_rk/12.0_rk
            cff2=16.0_rk/12.0_rk
            DO k=1,ctx%config%nlev
              DO i=Istr,Iend
                cff3=v(i,j,k,nstp)*0.5_rk*(Hz(i,j,k)+Hz(i,j-1,k))
                cff4=FC(i,k)-FC(i,k-1)
                v(i,j,k,nnew)=cff3+                                     &
     &                        DC(i,0)*(cff1*rv(i,j,k,nrhs)-             &
     &                                 cff2*rv(i,j,k,indx))+            &
     &                        cff4
                DO idiag=1,ctx%diag%m3pgrd
                  DiaV3wrk(i,j,k,idiag)=DC(i,0)*                        &
     &                                  (cff1*DiaRV(i,j,k,nrhs,idiag)-  &
     &                                   cff2*DiaRV(i,j,k,indx,idiag))
                END DO
                DiaV3wrk(i,j,k,ctx%diag%m3vvis)=cff4
                DiaV3wrk(i,j,k,ctx%diag%m3rate)=cff3
              END DO
            END DO
          END IF
        END IF
      END DO J_LOOP2
!
!=======================================================================
!  Apply intermediate tracers lateral boundary conditions.
!=======================================================================
!
      ic=0
      DO itrc=1,ctx%config%ntracer
        IF (ctx%tracer_climatology(itrc).and.ctx%tracer_nudging(itrc)) THEN
          ic=ic+1
        END IF

        CALL services%apply_tracer_boundary(ctx,t,itrc,3,status)
        IF (.not.status%ok()) RETURN

        IF (ctx%config%ew_periodic.or.ctx%config%ns_periodic) THEN

        CALL services%periodic_3d(ctx,t(:,:,:,3,itrc),status)
        IF (.not.status%ok()) RETURN

        END IF
      END DO

      CALL services%exchange_tracers(ctx,t,3,status)
      IF (.not.status%ok()) RETURN

!

  end subroutine baroclinic_pre_step
end module baroclinic_pre_step_kernel

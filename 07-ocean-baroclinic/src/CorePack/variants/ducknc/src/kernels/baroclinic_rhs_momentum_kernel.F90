module baroclinic_rhs_momentum_kernel
  use baroclinic_kinds, only : rk
  use baroclinic_context, only : baroclinic_context_type
  use baroclinic_views, only : baroclinic_grid_view_type, &
       baroclinic_state_view_type, baroclinic_forcing_view_type, &
       baroclinic_tendency_view_type, baroclinic_climatology_view_type, &
       baroclinic_diagnostics_view_type
  use baroclinic_workspace, only : baroclinic_workspace_type
  use baroclinic_status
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

      integer :: i, j, k
      real(rk), parameter :: Gadv = -0.25_rk
      real(rk) :: cff, cff1, cff2, cff3, cff4
      real(rk) :: cff5, cff6, cff7, cff8
      real(rk) :: fac, fac1, fac2
      integer :: Istr, IstrB, IstrP, IstrR, IstrT, IstrM, IstrU
      integer :: Iend, IendB, IendP, IendR, IendT
      integer :: Jstr, JstrB, JstrP, JstrR, JstrT, JstrM, JstrV
      integer :: Jend, JendB, JendP, JendR, JendT
      integer :: Istrm3, Istrm2, Istrm1, IstrUm2, IstrUm1
      integer :: Iendp1, Iendp2, Iendp2i, Iendp3
      integer :: Jstrm3, Jstrm2, Jstrm1, JstrVm2, JstrVm1
      integer :: Jendp1, Jendp2, Jendp2i, Jendp3
    real(rk),pointer,contiguous::Hz(:,:,:)
    real(rk),pointer,contiguous::Huon(:,:,:)
    real(rk),pointer,contiguous::Hvom(:,:,:)
    real(rk),pointer,contiguous::fomn(:,:)
    real(rk),pointer,contiguous::om_u(:,:)
    real(rk),pointer,contiguous::om_v(:,:)
    real(rk),pointer,contiguous::on_u(:,:)
    real(rk),pointer,contiguous::on_v(:,:)
    real(rk),pointer,contiguous::pm(:,:)
    real(rk),pointer,contiguous::pn(:,:)
    real(rk),pointer,contiguous::umask_wet(:,:)
    real(rk),pointer,contiguous::vmask_wet(:,:)
    real(rk),pointer,contiguous::bustr(:,:)
    real(rk),pointer,contiguous::bvstr(:,:)
    real(rk),pointer,contiguous::sustr(:,:)
    real(rk),pointer,contiguous::svstr(:,:)
    real(rk),pointer,contiguous::u(:,:,:,:)
    real(rk),pointer,contiguous::v(:,:,:,:)
    real(rk),pointer,contiguous::W(:,:,:)
    real(rk),pointer,contiguous::u_stokes(:,:,:)
    real(rk),pointer,contiguous::v_stokes(:,:,:)
    real(rk),pointer,contiguous::W_stokes(:,:,:)
    real(rk),pointer,contiguous::rustr3d(:,:,:)
    real(rk),pointer,contiguous::rvstr3d(:,:,:)
    real(rk),pointer,contiguous::ru(:,:,:,:)
    real(rk),pointer,contiguous::rv(:,:,:,:)
    real(rk),pointer,contiguous::DiaRUfrc(:,:,:,:)
    real(rk),pointer,contiguous::DiaRVfrc(:,:,:,:)
    real(rk),pointer,contiguous::DiaRU(:,:,:,:,:)
    real(rk),pointer,contiguous::DiaRV(:,:,:,:,:)
    real(rk),pointer,contiguous::rufrc(:,:)
    real(rk),pointer,contiguous::rvfrc(:,:)
    real(rk),pointer,contiguous::CF(:,:)
    real(rk),pointer,contiguous::DC(:,:)
    real(rk),pointer,contiguous::FC(:,:)
    real(rk),pointer,contiguous::FCs(:,:)
    real(rk),pointer,contiguous::Huee(:,:)
    real(rk),pointer,contiguous::Huxx(:,:)
    real(rk),pointer,contiguous::Hvee(:,:)
    real(rk),pointer,contiguous::Hvxx(:,:)
    real(rk),pointer,contiguous::UFx(:,:)
    real(rk),pointer,contiguous::UFe(:,:)
    real(rk),pointer,contiguous::Uwrk(:,:)
    real(rk),pointer,contiguous::VFx(:,:)
    real(rk),pointer,contiguous::VFe(:,:)
    real(rk),pointer,contiguous::Vwrk(:,:)
    real(rk),pointer,contiguous::uee(:,:)
    real(rk),pointer,contiguous::uxx(:,:)
    real(rk),pointer,contiguous::vee(:,:)
    real(rk),pointer,contiguous::vxx(:,:)
    real(rk),pointer,contiguous::wrk(:,:)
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
    Hz=>grid%hz
    Huon=>state%huon
    Hvom=>state%hvom
    fomn=>grid%fomn
    om_u=>grid%om_u
    om_v=>grid%om_v
    on_u=>grid%on_u
    on_v=>grid%on_v
    pm=>grid%pm
    pn=>grid%pn
    umask_wet=>grid%umask_wet
    vmask_wet=>grid%vmask_wet
    bustr=>forcing%bustr
    bvstr=>forcing%bvstr
    sustr=>forcing%sustr
    svstr=>forcing%svstr
    u=>state%u
    v=>state%v
    W=>state%w
    u_stokes=>state%u_stokes
    v_stokes=>state%v_stokes
    W_stokes=>state%w_stokes
    rustr3d=>forcing%rustr3d
    rvstr3d=>forcing%rvstr3d
    ru=>tendency%ru
    rv=>tendency%rv
    DiaRUfrc=>diagnostics%ru_force
    DiaRVfrc=>diagnostics%rv_force
    DiaRU=>diagnostics%ru
    DiaRV=>diagnostics%rv
    rufrc=>tendency%rufrc
    rvfrc=>tendency%rvfrc
    CF(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,1)
    DC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,2)
    FC(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,3)
    FCs(ctx%bounds%imin_s:ctx%bounds%imax_s,0:ctx%config%nlev)=>workspace%line_0n(:,:,4)
    Huee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,1)
    Huxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,2)
    Hvee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,3)
    Hvxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,4)
    UFx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,5)
    UFe(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,6)
    Uwrk(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,7)
    VFx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,8)
    VFe(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,9)
    Vwrk(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,10)
    uee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,11)
    uxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,12)
    vee(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,13)
    vxx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,14)
    wrk(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,15)
      K_LOOP : DO k=1,ctx%config%nlev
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
!
!  Second-order, centered differences advection.
!
        DO j=Jstr,Jend
          DO i=IstrU-1,Iend
            UFx(i,j)=0.25_rk*(u(i  ,j,k,nrhs)+                          &
     &                        u(i+1,j,k,nrhs))*                         &
     &                       (Huon(i  ,j,k)+                            &
     &                        Huon(i+1,j,k))
          END DO
        END DO
        DO j=Jstr,Jend+1
          DO i=IstrU,Iend
            UFe(i,j)=0.25_rk*(u(i,j-1,k,nrhs)+                          &
     &                        u(i,j  ,k,nrhs))*                         &
     &                       (Hvom(i-1,j,k)+                            &
     &                        Hvom(i  ,j,k))
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend+1
            VFx(i,j)=0.25_rk*(v(i-1,j,k,nrhs)+                          &
     &                        v(i  ,j,k,nrhs))*                         &
     &                       (Huon(i,j-1,k)+                            &
     &                        Huon(i,j  ,k))
          END DO
        END DO
        DO j=JstrV-1,Jend
          DO i=Istr,Iend
            VFe(i,j)=0.25_rk*(v(i,j  ,k,nrhs)+                          &
     &                        v(i,j+1,k,nrhs))*                         &
     &                       (Hvom(i,j  ,k)+                            &
     &                        Hvom(i,j+1,k))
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
            DiaRU(i,j,k,nrhs,ctx%diag%m3xadv)=DiaRU(i,j,k,nrhs,ctx%diag%m3xadv)-cff1
            DiaRU(i,j,k,nrhs,ctx%diag%m3yadv)=DiaRU(i,j,k,nrhs,ctx%diag%m3yadv)-cff2
            DiaRU(i,j,k,nrhs,ctx%diag%m3hadv)=DiaRU(i,j,k,nrhs,ctx%diag%m3hadv)-cff
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff1=VFx(i+1,j)-VFx(i,j)
            cff2=VFe(i,j)-VFe(i,j-1)
            cff=cff1+cff2
            rv(i,j,k,nrhs)=rv(i,j,k,nrhs)-cff
            DiaRV(i,j,k,nrhs,ctx%diag%m3xadv)=DiaRV(i,j,k,nrhs,ctx%diag%m3xadv)-cff1
            DiaRV(i,j,k,nrhs,ctx%diag%m3yadv)=DiaRV(i,j,k,nrhs,ctx%diag%m3yadv)-cff2
            DiaRV(i,j,k,nrhs,ctx%diag%m3hadv)=DiaRV(i,j,k,nrhs,ctx%diag%m3hadv)-cff
          END DO
        END DO
!
!-----------------------------------------------------------------------
!  Add in radiation stress or Vortex Force terms.
!  Convert stresses to m4/s2.
!-----------------------------------------------------------------------
!
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)-                              &
     &                     rustr3d(i,j,k)*om_u(i,j)*on_u(i,j)
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            rv(i,j,k,nrhs)=rv(i,j,k,nrhs)-                              &
     &                     rvstr3d(i,j,k)*om_v(i,j)*on_v(i,j)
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
        DO k=1,ctx%config%nlev-1
          DO i=IstrU,Iend
            FC(i,k)=0.25_rk*(u(i,j,k  ,nrhs)+                           &
     &                       u(i,j,k+1,nrhs))*                          &
     &              (W(i  ,j,k)+                                        &
     &               W(i-1,j,k))
          END DO
        END DO
        DO i=IstrU,Iend
          FC(i,0)=0.0_rk
          FC(i,ctx%config%nlev)=0.0_rk
        END DO
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            cff=FC(i,k)-FC(i,k-1)
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)-cff
            DiaRU(i,j,k,nrhs,ctx%diag%m3vadv)=-cff
          END DO
        END DO
        IF (j.ge.JstrV) THEN
!
!  Second-order, centered differences vertical advection.
!
          DO k=1,ctx%config%nlev-1
            DO i=Istr,Iend
              FC(i,k)=0.25_rk*(v(i,j,k  ,nrhs)+                         &
     &                         v(i,j,k+1,nrhs))*                        &
     &                (W(i,j  ,k)+                                      &
     &                 W(i,j-1,k))
            END DO
          END DO
          DO i=Istr,Iend
            FC(i,0)=0.0_rk
            FC(i,ctx%config%nlev)=0.0_rk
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
!  Add in vertical advection from W_stokes.
!-----------------------------------------------------------------------
!
        DO k=1,ctx%config%nlev-1
          DO i=IstrU,Iend
            FC(i,k)=0.25_rk*(u(i,j,k  ,nrhs)+                           &
     &                       u(i,j,k+1,nrhs))*                          &
     &              (W_stokes(i  ,j,k)+                                 &
     &               W_stokes(i-1,j,k))
            FCs(i,k)=0.5_rk*(W_stokes(i  ,j,k)+                         &
     &                       W_stokes(i-1,j,k))
          END DO
        END DO
        DO i=IstrU,Iend
          FC(i,0)=0.0_rk
          FC(i,ctx%config%nlev)=0.0_rk
          FCs(i,0)=0.0_rk
          FCs(i,ctx%config%nlev)=0.0_rk
        END DO
        DO k=1,ctx%config%nlev
          DO i=IstrU,Iend
            cff=FC(i,k)-FC(i,k-1)
            cff1=u(i,j,k,nrhs)*(FCs(i,k)-FCs(i,k-1))
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)-cff
            DiaRU(i,j,k,nrhs,ctx%diag%m3vadv)=DiaRU(i,j,k,nrhs,ctx%diag%m3vadv)-cff1
            DiaRU(i,j,k,nrhs,ctx%diag%m3vjvf)=-(cff-cff1)
          END DO
        END DO
        IF (j.ge.JstrV) THEN
!
!  Second-order, centered differences vertical advection.
!
          DO k=1,ctx%config%nlev-1
            DO i=Istr,Iend
              FC(i,k)=0.25_rk*(v(i,j,k  ,nrhs)+                         &
     &                         v(i,j,k+1,nrhs))*                        &
     &                (W_stokes(i,j  ,k)+                               &
     &                 W_stokes(i,j-1,k))
              FCs(i,k)=0.5_rk*(W_stokes(i,j  ,k)+                       &
     &                         W_stokes(i,j-1,k))
            END DO
          END DO
          DO i=Istr,Iend
            FC(i,0)=0.0_rk
            FC(i,ctx%config%nlev)=0.0_rk
            FCs(i,0)=0.0_rk
            FCs(i,ctx%config%nlev)=0.0_rk
          END DO
          DO k=1,ctx%config%nlev
            DO i=Istr,Iend
              cff=FC(i,k)-FC(i,k-1)
              cff1=v(i,j,k,nrhs)*(FCs(i,k)-FCs(i,k-1))
              rv(i,j,k,nrhs)=rv(i,j,k,nrhs)-cff
              DiaRV(i,j,k,nrhs,ctx%diag%m3vadv)=DiaRV(i,j,k,nrhs,ctx%diag%m3vadv)-cff1
              DiaRV(i,j,k,nrhs,ctx%diag%m3vjvf)=-(cff-cff1)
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
          ru(i,j,1,nrhs)=ru(i,j,1,nrhs)*umask_wet(i,j)
          rufrc(i,j)=ru(i,j,1,nrhs)
          DiaRUfrc(i,j,3,ctx%diag%m2pgrd)=DiaRU(i,j,1,nrhs,ctx%diag%m3pgrd)
          DiaRUfrc(i,j,3,ctx%diag%m2xadv)=DiaRU(i,j,1,nrhs,ctx%diag%m3xadv)
          DiaRUfrc(i,j,3,ctx%diag%m2yadv)=DiaRU(i,j,1,nrhs,ctx%diag%m3yadv)
          DiaRUfrc(i,j,3,ctx%diag%m2hadv)=DiaRU(i,j,1,nrhs,ctx%diag%m3hadv)
          DiaRUfrc(i,j,3,ctx%diag%m2hjvf)=DiaRU(i,j,1,nrhs,ctx%diag%m3hjvf)
          DiaRUfrc(i,j,3,ctx%diag%m2kvrf)=DiaRU(i,j,1,nrhs,ctx%diag%m3kvrf)
          DiaRUfrc(i,j,3,ctx%diag%m2wrol)=DiaRU(i,j,1,nrhs,ctx%diag%m3wrol)
          DiaRUfrc(i,j,3,ctx%diag%m2wbrk)=DiaRU(i,j,1,nrhs,ctx%diag%m3wbrk)
          DiaRUfrc(i,j,3,ctx%diag%m2xvis)=0.0_rk
          DiaRUfrc(i,j,3,ctx%diag%m2yvis)=0.0_rk
          DiaRUfrc(i,j,3,ctx%diag%m2hvis)=0.0_rk
        END DO
        DO k=2,ctx%config%nlev
          DO i=IstrU,Iend
            ru(i,j,k,nrhs)=ru(i,j,k,nrhs)*umask_wet(i,j)
            rufrc(i,j)=rufrc(i,j)+ru(i,j,k,nrhs)
            DiaRUfrc(i,j,3,ctx%diag%m2pgrd)=DiaRUfrc(i,j,3,ctx%diag%m2pgrd)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3pgrd)
            DiaRUfrc(i,j,3,ctx%diag%m2xadv)=DiaRUfrc(i,j,3,ctx%diag%m2xadv)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3xadv)
            DiaRUfrc(i,j,3,ctx%diag%m2yadv)=DiaRUfrc(i,j,3,ctx%diag%m2yadv)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3yadv)
            DiaRUfrc(i,j,3,ctx%diag%m2hadv)=DiaRUfrc(i,j,3,ctx%diag%m2hadv)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3hadv)
            DiaRUfrc(i,j,3,ctx%diag%m2hjvf)=DiaRUfrc(i,j,3,ctx%diag%m2hjvf)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3hjvf)
            DiaRUfrc(i,j,3,ctx%diag%m2kvrf)=DiaRUfrc(i,j,3,ctx%diag%m2kvrf)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3kvrf)
            DiaRUfrc(i,j,3,ctx%diag%m2wrol)=DiaRUfrc(i,j,3,ctx%diag%m2wrol)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3wrol)
            DiaRUfrc(i,j,3,ctx%diag%m2wbrk)=DiaRUfrc(i,j,3,ctx%diag%m2wbrk)+              &
     &                             DiaRU(i,j,k,nrhs,ctx%diag%m3wbrk)
          END DO
        END DO
        DO i=IstrU,Iend
          cff=om_u(i,j)*on_u(i,j)
          cff1= sustr(i,j)*cff
          cff2=-bustr(i,j)*cff
          rufrc(i,j)=rufrc(i,j)+cff1+cff2
          rufrc(i,j)=rufrc(i,j)*umask_wet(i,j)
          DiaRUfrc(i,j,3,ctx%diag%m2sstr)=cff1
          DiaRUfrc(i,j,3,ctx%diag%m2bstr)=cff2
        END DO
        IF (j.ge.JstrV) THEN
          DO i=Istr,Iend
            rv(i,j,1,nrhs)=rv(i,j,1,nrhs)*vmask_wet(i,j)
            rvfrc(i,j)=rv(i,j,1,nrhs)
            DiaRVfrc(i,j,3,ctx%diag%m2pgrd)=DiaRV(i,j,1,nrhs,ctx%diag%m3pgrd)
            DiaRVfrc(i,j,3,ctx%diag%m2xadv)=DiaRV(i,j,1,nrhs,ctx%diag%m3xadv)
            DiaRVfrc(i,j,3,ctx%diag%m2yadv)=DiaRV(i,j,1,nrhs,ctx%diag%m3yadv)
            DiaRVfrc(i,j,3,ctx%diag%m2hadv)=DiaRV(i,j,1,nrhs,ctx%diag%m3hadv)
            DiaRVfrc(i,j,3,ctx%diag%m2hjvf)=DiaRV(i,j,1,nrhs,ctx%diag%m3hjvf)
            DiaRVfrc(i,j,3,ctx%diag%m2kvrf)=DiaRV(i,j,1,nrhs,ctx%diag%m3kvrf)
            DiaRVfrc(i,j,3,ctx%diag%m2wrol)=DiaRV(i,j,1,nrhs,ctx%diag%m3wrol)
            DiaRVfrc(i,j,3,ctx%diag%m2wbrk)=DiaRV(i,j,1,nrhs,ctx%diag%m3wbrk)
            DiaRVfrc(i,j,3,ctx%diag%m2hvis)=0.0_rk
            DiaRVfrc(i,j,3,ctx%diag%m2xvis)=0.0_rk
            DiaRVfrc(i,j,3,ctx%diag%m2yvis)=0.0_rk
          END DO
          DO k=2,ctx%config%nlev
            DO i=Istr,Iend
              rv(i,j,k,nrhs)=rv(i,j,k,nrhs)*vmask_wet(i,j)
              rvfrc(i,j)=rvfrc(i,j)+rv(i,j,k,nrhs)
              DiaRVfrc(i,j,3,ctx%diag%m2pgrd)=DiaRVfrc(i,j,3,ctx%diag%m2pgrd)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3pgrd)
              DiaRVfrc(i,j,3,ctx%diag%m2xadv)=DiaRVfrc(i,j,3,ctx%diag%m2xadv)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3xadv)
              DiaRVfrc(i,j,3,ctx%diag%m2yadv)=DiaRVfrc(i,j,3,ctx%diag%m2yadv)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3yadv)
              DiaRVfrc(i,j,3,ctx%diag%m2hadv)=DiaRVfrc(i,j,3,ctx%diag%m2hadv)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3hadv)
              DiaRVfrc(i,j,3,ctx%diag%m2hjvf)=DiaRVfrc(i,j,3,ctx%diag%m2hjvf)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3hjvf)
              DiaRVfrc(i,j,3,ctx%diag%m2kvrf)=DiaRVfrc(i,j,3,ctx%diag%m2kvrf)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3kvrf)
              DiaRVfrc(i,j,3,ctx%diag%m2wrol)=DiaRVfrc(i,j,3,ctx%diag%m2wrol)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3wrol)
              DiaRVfrc(i,j,3,ctx%diag%m2wbrk)=DiaRVfrc(i,j,3,ctx%diag%m2wbrk)+            &
     &                               DiaRV(i,j,k,nrhs,ctx%diag%m3wbrk)
            END DO
          END DO
          DO i=Istr,Iend
            cff=om_v(i,j)*on_v(i,j)
            cff1= svstr(i,j)*cff
            cff2=-bvstr(i,j)*cff
            rvfrc(i,j)=rvfrc(i,j)+cff1+cff2
            rvfrc(i,j)=rvfrc(i,j)*vmask_wet(i,j)
            DiaRVfrc(i,j,3,ctx%diag%m2sstr)=cff1
            DiaRVfrc(i,j,3,ctx%diag%m2bstr)=cff2
          END DO
        END IF
      END DO J_LOOP
!

  end subroutine baroclinic_rhs_momentum
end module baroclinic_rhs_momentum_kernel

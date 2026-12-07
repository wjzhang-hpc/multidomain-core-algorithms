module baroclinic_uv_mixing_kernel
  use baroclinic_kinds,only:rk
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_views
  use baroclinic_workspace,only:baroclinic_workspace_type
  use baroclinic_status,only:baroclinic_status_type,BCL_INVALID_ARGUMENT,BCL_UNBOUND_VIEW,BCL_WORKSPACE_ERROR
  implicit none
  private
  public::baroclinic_uv_mixing
contains
  subroutine baroclinic_uv_mixing(ctx,grid,state,mixing,tendency,diagnostics,workspace,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_status_type),intent(inout)::status
    integer::i,j,k,nrhs,nnew
    integer::Istr,IstrB,IstrP,IstrR,IstrT,IstrM,IstrU,Iend,IendB,IendP,IendR,IendT
    integer::Jstr,JstrB,JstrP,JstrR,JstrT,JstrM,JstrV,Jend,JendB,JendP,JendR,JendT
    integer::Istrm3,Istrm2,Istrm1,IstrUm2,IstrUm1,Iendp1,Iendp2,Iendp2i,Iendp3
    integer::Jstrm3,Jstrm2,Jstrm1,JstrVm2,JstrVm1,Jendp1,Jendp2,Jendp2i,Jendp3
    real(rk)::cff,cff1,cff2,cff3
    real(rk),pointer,contiguous::Hz(:,:,:),om_p(:,:),om_r(:,:),on_p(:,:),on_r(:,:),pm(:,:),pn(:,:)
    real(rk),pointer,contiguous::pmon_p(:,:),pmon_r(:,:),pnom_p(:,:),pnom_r(:,:),visc2_p(:,:),visc2_r(:,:)
    real(rk),pointer,contiguous::DiaRUfrc(:,:,:,:),DiaRVfrc(:,:,:,:),DiaU3wrk(:,:,:,:),DiaV3wrk(:,:,:,:)
    real(rk),pointer,contiguous::rufrc(:,:),rvfrc(:,:),u(:,:,:,:),v(:,:,:,:),UFe(:,:),VFe(:,:),UFx(:,:),VFx(:,:)
    call status%clear()
    if(.not.ctx%valid())then;call status%set(BCL_INVALID_ARGUMENT,'uv mixing: invalid context');return;end if
    if(.not.associated(grid%hz).or..not.associated(grid%om_p).or..not.associated(grid%om_r).or. &
       .not.associated(grid%on_p).or..not.associated(grid%on_r).or..not.associated(grid%pm).or. &
       .not.associated(grid%pn).or..not.associated(grid%pmon_p).or..not.associated(grid%pmon_r).or. &
       .not.associated(grid%pnom_p).or..not.associated(grid%pnom_r).or. &
       .not.associated(mixing%visc2_p).or..not.associated(mixing%visc2_r).or. &
       .not.associated(diagnostics%ru_force).or..not.associated(diagnostics%rv_force).or. &
       .not.associated(diagnostics%u3_work).or..not.associated(diagnostics%v3_work).or. &
       .not.associated(tendency%rufrc).or..not.associated(tendency%rvfrc).or. &
       .not.associated(state%u).or..not.associated(state%v))then
      call status%set(BCL_UNBOUND_VIEW,'uv mixing: required view unbound');return
    end if
    if(.not.workspace%valid())then;call status%set(BCL_WORKSPACE_ERROR,'uv mixing: workspace invalid');return;end if
    nrhs=ctx%nrhs;nnew=ctx%nnew
    Istr=ctx%bounds%istr;IstrB=ctx%bounds%istr_b;IstrP=ctx%bounds%istr_p;IstrR=ctx%bounds%istr_r
    IstrT=ctx%bounds%istr_t;IstrM=ctx%bounds%istr_m1;IstrU=ctx%bounds%istr_u
    Iend=ctx%bounds%iend;IendB=ctx%bounds%iend_b;IendP=ctx%bounds%iend_p;IendR=ctx%bounds%iend_r;IendT=ctx%bounds%iend_t
    Jstr=ctx%bounds%jstr;JstrB=ctx%bounds%jstr_b;JstrP=ctx%bounds%jstr_p;JstrR=ctx%bounds%jstr_r
    JstrT=ctx%bounds%jstr_t;JstrM=ctx%bounds%jstr_m1;JstrV=ctx%bounds%jstr_v
    Jend=ctx%bounds%jend;JendB=ctx%bounds%jend_b;JendP=ctx%bounds%jend_p;JendR=ctx%bounds%jend_r;JendT=ctx%bounds%jend_t
    Istrm3=ctx%bounds%istr_m3;Istrm2=ctx%bounds%istr_m2;Istrm1=ctx%bounds%istr_m1
    IstrUm2=ctx%bounds%istr_u_m2;IstrUm1=ctx%bounds%istr_u_m1;Iendp1=ctx%bounds%iend_p1
    Iendp2=ctx%bounds%iend_p2;Iendp2i=ctx%bounds%iend_p2i;Iendp3=ctx%bounds%iend_p3
    Jstrm3=ctx%bounds%jstr_m3;Jstrm2=ctx%bounds%jstr_m2;Jstrm1=ctx%bounds%jstr_m1
    JstrVm2=ctx%bounds%jstr_v_m2;JstrVm1=ctx%bounds%jstr_v_m1;Jendp1=ctx%bounds%jend_p1
    Jendp2=ctx%bounds%jend_p2;Jendp2i=ctx%bounds%jend_p2i;Jendp3=ctx%bounds%jend_p3
    Hz=>grid%hz;om_p=>grid%om_p;om_r=>grid%om_r;on_p=>grid%on_p;on_r=>grid%on_r;pm=>grid%pm;pn=>grid%pn
    pmon_p=>grid%pmon_p;pmon_r=>grid%pmon_r;pnom_p=>grid%pnom_p;pnom_r=>grid%pnom_r
    visc2_p=>mixing%visc2_p;visc2_r=>mixing%visc2_r
    DiaRUfrc=>diagnostics%ru_force;DiaRVfrc=>diagnostics%rv_force
    DiaU3wrk=>diagnostics%u3_work;DiaV3wrk=>diagnostics%v3_work
    rufrc=>tendency%rufrc;rvfrc=>tendency%rvfrc;u=>state%u;v=>state%v
    UFe(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,1)
    VFe(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,2)
    UFx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,3)
    VFx(ctx%bounds%imin_s:ctx%bounds%imax_s,ctx%bounds%jmin_s:ctx%bounds%jmax_s)=>workspace%plane(:,:,4)
      K_LOOP : DO k=1,ctx%config%nlev
!
!  Compute flux-components of the horizontal divergence of the stress
!  tensor (m5/s2) in XI- and ETA-directions.
!
        DO j=JstrV-1,Jend
          DO i=IstrU-1,Iend
            cff=Hz(i,j,k)*0.5_rk*                                       &
     &          (pmon_r(i,j)*                                           &
     &           ((pn(i  ,j)+pn(i+1,j))*u(i+1,j,k,nrhs)-                &
     &            (pn(i-1,j)+pn(i  ,j))*u(i  ,j,k,nrhs))-               &
     &           pnom_r(i,j)*                                           &
     &           ((pm(i,j  )+pm(i,j+1))*v(i,j+1,k,nrhs)-                &
     &            (pm(i,j-1)+pm(i,j  ))*v(i,j  ,k,nrhs)))
            UFx(i,j)=on_r(i,j)*on_r(i,j)*visc2_r(i,j)*cff
            VFe(i,j)=om_r(i,j)*om_r(i,j)*visc2_r(i,j)*cff
          END DO
        END DO
        DO j=Jstr,Jend+1
          DO i=Istr,Iend+1
            cff=0.125_rk*(Hz(i-1,j  ,k)+Hz(i,j  ,k)+                    &
     &                    Hz(i-1,j-1,k)+Hz(i,j-1,k))*                   &
     &          (pmon_p(i,j)*                                           &
     &           ((pn(i  ,j-1)+pn(i  ,j))*v(i  ,j,k,nrhs)-              &
     &            (pn(i-1,j-1)+pn(i-1,j))*v(i-1,j,k,nrhs))+             &
     &           pnom_p(i,j)*                                           &
     &           ((pm(i-1,j  )+pm(i,j  ))*u(i,j  ,k,nrhs)-              &
     &            (pm(i-1,j-1)+pm(i,j-1))*u(i,j-1,k,nrhs)))
            UFe(i,j)=om_p(i,j)*om_p(i,j)*visc2_p(i,j)*cff
            VFx(i,j)=on_p(i,j)*on_p(i,j)*visc2_p(i,j)*cff
          END DO
        END DO
!
! Time-step harmonic, S-surfaces viscosity term. Notice that momentum
! at this stage is HzU and HzV and has m2/s units. Add contribution for
! barotropic forcing terms.
!
        DO j=Jstr,Jend
          DO i=IstrU,Iend
            cff=ctx%config%dt*0.25_rk*(pm(i-1,j)+pm(i,j))*(pn(i-1,j)+pn(i,j))
            cff1=0.5_rk*(pn(i-1,j)+pn(i,j))*(UFx(i,j  )-UFx(i-1,j))
            cff2=0.5_rk*(pm(i-1,j)+pm(i,j))*(UFe(i,j+1)-UFe(i  ,j))
            cff3=cff*(cff1+cff2)
            rufrc(i,j)=rufrc(i,j)+cff1+cff2
            u(i,j,k,nnew)=u(i,j,k,nnew)+cff3
            DiaRUfrc(i,j,3,ctx%diag%m2hvis)=DiaRUfrc(i,j,3,ctx%diag%m2hvis)+cff1+cff2
            DiaRUfrc(i,j,3,ctx%diag%m2xvis)=DiaRUfrc(i,j,3,ctx%diag%m2xvis)+cff1
            DiaRUfrc(i,j,3,ctx%diag%m2yvis)=DiaRUfrc(i,j,3,ctx%diag%m2yvis)+cff2
            DiaU3wrk(i,j,k,ctx%diag%m3hvis)=cff3
            DiaU3wrk(i,j,k,ctx%diag%m3xvis)=cff*cff1
            DiaU3wrk(i,j,k,ctx%diag%m3yvis)=cff*cff2
          END DO
        END DO
        DO j=JstrV,Jend
          DO i=Istr,Iend
            cff=ctx%config%dt*0.25_rk*(pm(i,j)+pm(i,j-1))*(pn(i,j)+pn(i,j-1))
            cff1=0.5_rk*(pn(i,j-1)+pn(i,j))*(VFx(i+1,j)-VFx(i,j  ))
            cff2=0.5_rk*(pm(i,j-1)+pm(i,j))*(VFe(i  ,j)-VFe(i,j-1))
            cff3=cff*(cff1-cff2)
            rvfrc(i,j)=rvfrc(i,j)+cff1-cff2
            v(i,j,k,nnew)=v(i,j,k,nnew)+cff3
            DiaRVfrc(i,j,3,ctx%diag%m2hvis)=DiaRVfrc(i,j,3,ctx%diag%m2hvis)+cff1-cff2
            DiaRVfrc(i,j,3,ctx%diag%m2xvis)=DiaRVfrc(i,j,3,ctx%diag%m2xvis)+cff1
            DiaRVfrc(i,j,3,ctx%diag%m2yvis)=DiaRVfrc(i,j,3,ctx%diag%m2yvis)-cff2
            DiaV3wrk(i,j,k,ctx%diag%m3hvis)=cff3
            DiaV3wrk(i,j,k,ctx%diag%m3xvis)= cff*cff1
            DiaV3wrk(i,j,k,ctx%diag%m3yvis)=-cff*cff2
          END DO
        END DO
      END DO K_LOOP
!

  end subroutine baroclinic_uv_mixing
end module baroclinic_uv_mixing_kernel

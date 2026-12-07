module barotropic_workspace
  use barotropic_kinds,only:rk
  use barotropic_context,only:barotropic_context_type
  use barotropic_status,only:barotropic_status_type,BARO_WORKSPACE_ERROR
  implicit none
  private
  type,public::barotropic_workspace_type
    real(rk),allocatable::dgrad(:,:),dnew(:,:),drhs(:,:),drhs_p(:,:),dstp(:,:)
    real(rk),allocatable::duon(:,:),dvom(:,:),ufe(:,:),ufx(:,:),vfe(:,:),vfx(:,:)
    real(rk),allocatable::grad(:,:),gzeta(:,:),gzeta2(:,:),gzetasa(:,:)
    real(rk),allocatable::rhs_ubar(:,:),rhs_vbar(:,:),rhs_zeta(:,:),zeta_new(:,:)
    real(rk),allocatable::zwrk(:,:),uwrk(:,:),vwrk(:,:)
    real(rk),allocatable::dia_u2_rhs(:,:,:),dia_v2_rhs(:,:,:)
    real(rk),allocatable::duson(:,:)
    real(rk),allocatable::dvsom(:,:)
    real(rk),allocatable::dusom(:,:)
    real(rk),allocatable::dvson(:,:)
    real(rk),allocatable::wetdry(:,:)
    logical::owned=.false.
  contains
    procedure::allocate_for=>workspace_allocate
    procedure::clear=>workspace_clear
    procedure::valid=>workspace_valid
  end type
contains
  subroutine workspace_allocate(this,ctx,status)
    class(barotropic_workspace_type),intent(inout)::this
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_status_type),intent(inout)::status
    integer::s,loi,hii,loj,hij,nd
    call status%clear();call this%clear()
    if(.not.ctx%valid())then
      call status%set(BARO_WORKSPACE_ERROR,'invalid context for workspace allocation');return
    end if
    loi=ctx%bounds%imin_s;hii=ctx%bounds%imax_s
    loj=ctx%bounds%jmin_s;hij=ctx%bounds%jmax_s;nd=ctx%ndm2d-1
    allocate(this%dgrad(loi:hii,loj:hij),this%dnew(loi:hii,loj:hij), &
      this%drhs(loi:hii,loj:hij),this%drhs_p(loi:hii,loj:hij),this%dstp(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%duon(loi:hii,loj:hij),this%dvom(loi:hii,loj:hij), &
      this%ufe(loi:hii,loj:hij),this%ufx(loi:hii,loj:hij), &
      this%vfe(loi:hii,loj:hij),this%vfx(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%grad(loi:hii,loj:hij),this%gzeta(loi:hii,loj:hij), &
      this%gzeta2(loi:hii,loj:hij),this%gzetasa(loi:hii,loj:hij), &
      this%rhs_ubar(loi:hii,loj:hij),this%rhs_vbar(loi:hii,loj:hij), &
      this%rhs_zeta(loi:hii,loj:hij),this%zeta_new(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%zwrk(loi:hii,loj:hij),this%uwrk(loi:hii,loj:hij), &
      this%vwrk(loi:hii,loj:hij),this%dia_u2_rhs(loi:hii,loj:hij,1:nd), &
      this%dia_v2_rhs(loi:hii,loj:hij,1:nd),stat=s)
    if(s/=0)goto 900
    allocate(this%duson(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%dvsom(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%dusom(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%dvson(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    allocate(this%wetdry(loi:hii,loj:hij),stat=s)
    if(s/=0)goto 900
    this%owned=.true.;return
900 continue
    call this%clear();call status%set(BARO_WORKSPACE_ERROR,'barotropic workspace allocation failed')
  end subroutine
  subroutine workspace_clear(this)
    class(barotropic_workspace_type),intent(inout)::this
    if(allocated(this%dgrad))deallocate(this%dgrad)
    if(allocated(this%dnew))deallocate(this%dnew)
    if(allocated(this%drhs))deallocate(this%drhs)
    if(allocated(this%drhs_p))deallocate(this%drhs_p)
    if(allocated(this%dstp))deallocate(this%dstp)
    if(allocated(this%duon))deallocate(this%duon)
    if(allocated(this%dvom))deallocate(this%dvom)
    if(allocated(this%ufe))deallocate(this%ufe)
    if(allocated(this%ufx))deallocate(this%ufx)
    if(allocated(this%vfe))deallocate(this%vfe)
    if(allocated(this%vfx))deallocate(this%vfx)
    if(allocated(this%grad))deallocate(this%grad)
    if(allocated(this%gzeta))deallocate(this%gzeta)
    if(allocated(this%gzeta2))deallocate(this%gzeta2)
    if(allocated(this%gzetasa))deallocate(this%gzetasa)
    if(allocated(this%rhs_ubar))deallocate(this%rhs_ubar)
    if(allocated(this%rhs_vbar))deallocate(this%rhs_vbar)
    if(allocated(this%rhs_zeta))deallocate(this%rhs_zeta)
    if(allocated(this%zeta_new))deallocate(this%zeta_new)
    if(allocated(this%zwrk))deallocate(this%zwrk)
    if(allocated(this%uwrk))deallocate(this%uwrk)
    if(allocated(this%vwrk))deallocate(this%vwrk)
    if(allocated(this%dia_u2_rhs))deallocate(this%dia_u2_rhs)
    if(allocated(this%dia_v2_rhs))deallocate(this%dia_v2_rhs)
    if(allocated(this%duson))deallocate(this%duson)
    if(allocated(this%dvsom))deallocate(this%dvsom)
    if(allocated(this%dusom))deallocate(this%dusom)
    if(allocated(this%dvson))deallocate(this%dvson)
    if(allocated(this%wetdry))deallocate(this%wetdry)
    this%owned=.false.
  end subroutine
  logical function workspace_valid(this)
    class(barotropic_workspace_type),intent(in)::this
    workspace_valid=this%owned.and.allocated(this%dgrad).and.allocated(this%duon).and. &
      allocated(this%rhs_ubar).and.allocated(this%dia_u2_rhs)
  end function
end module barotropic_workspace

module wrf_core_context
  use module_configure, only : grid_config_rec_type
  use wrf_core_workspace, only : wrf_core_workspace_type
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_INVALID_ARGUMENT, &
                              wrf_core_status_set
  implicit none
  private

  type, public :: wrf_core_context_type
    type(grid_config_rec_type) :: config
    logical :: config_loaded = .false.
    integer :: ids = 0, ide = -1
    integer :: jds = 0, jde = -1
    integer :: kds = 0, kde = -1
    integer :: ims = 0, ime = -1
    integer :: jms = 0, jme = -1
    integer :: kms = 0, kme = -1
    integer :: ips = 0, ipe = -1
    integer :: jps = 0, jpe = -1
    integer :: kps = 0, kpe = -1
    integer :: its = 0, ite = -1
    integer :: jts = 0, jte = -1
    integer :: kts = 0, kte = -1
    integer :: num_tiles = 0
    integer :: active_tile = 0
    integer, pointer :: tile_i_start(:) => null()
    integer, pointer :: tile_i_end(:) => null()
    integer, pointer :: tile_j_start(:) => null()
    integer, pointer :: tile_j_end(:) => null()
    integer :: rk_step = 0
    integer :: rk_order = 0
    integer :: acoustic_iteration = 0
    integer :: number_of_small_timesteps = 0
    real :: dt_rk = 0.0
    real :: dts_rk = 0.0
    logical :: non_hydrostatic = .true.
    logical :: dm_parallel = .false.
    logical :: periodic_x = .false.
    logical :: periodic_y = .false.
    integer :: momentum_adv_opt = 0
    integer :: moist_adv_opt = 0
    integer :: scalar_adv_opt = 0
    integer :: n_moist = 0
    integer :: diff_6th_opt = 0
    integer :: damp_opt = 0
    integer :: rad_nudge = 0
    real :: diff_6th_factor = 0.0
    real :: dt = 0.0
    real :: khdif = 0.0
    real :: kvdif = 0.0
    real :: cf1 = 0.0
    real :: cf2 = 0.0
    real :: cf3 = 0.0
    real :: cfn = 0.0
    real :: cfn1 = 0.0
    real :: dampcoef = 0.0
    real :: zdamp = 0.0
    real :: epssm = 0.0
    real :: smdiv = 0.0
    real :: emdiv = 0.0
    integer :: spec_zone = 0
    real :: u_frame = 0.0
    real :: v_frame = 0.0
    logical :: top_lid = .false.
    type(wrf_core_workspace_type), pointer :: workspace => null()
    logical :: initialized = .false.
  end type wrf_core_context_type

  public :: wrf_core_context_init
  public :: wrf_core_context_reset
  public :: wrf_core_context_validate
  public :: wrf_core_context_select_tile
  public :: wrf_core_context_attach_workspace
  public :: wrf_core_context_detach_workspace

contains

  subroutine wrf_core_context_init(ctx, rk_step, rk_order, dt_rk, &
                                   dts_rk, number_of_small_timesteps, &
                                   status)
    type(wrf_core_context_type), intent(inout) :: ctx
    integer, intent(in) :: rk_step
    integer, intent(in) :: rk_order
    integer, intent(in) :: number_of_small_timesteps
    real, intent(in) :: dt_rk
    real, intent(in) :: dts_rk
    type(wrf_core_status_type), intent(out) :: status

    ctx%rk_step = rk_step
    ctx%rk_order = rk_order
    ctx%dt_rk = dt_rk
    ctx%dts_rk = dts_rk
    ctx%number_of_small_timesteps = number_of_small_timesteps
    ctx%initialized = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_context_init

  subroutine wrf_core_context_reset(ctx)
    type(wrf_core_context_type), intent(out) :: ctx

    ctx%config_loaded = .false.
    ctx%ids = 0; ctx%ide = -1
    ctx%jds = 0; ctx%jde = -1
    ctx%kds = 0; ctx%kde = -1
    ctx%ims = 0; ctx%ime = -1
    ctx%jms = 0; ctx%jme = -1
    ctx%kms = 0; ctx%kme = -1
    ctx%ips = 0; ctx%ipe = -1
    ctx%jps = 0; ctx%jpe = -1
    ctx%kps = 0; ctx%kpe = -1
    ctx%its = 0; ctx%ite = -1
    ctx%jts = 0; ctx%jte = -1
    ctx%kts = 0; ctx%kte = -1
    ctx%num_tiles = 0
    ctx%active_tile = 0
    nullify(ctx%tile_i_start, ctx%tile_i_end)
    nullify(ctx%tile_j_start, ctx%tile_j_end)
    ctx%rk_step = 0
    ctx%rk_order = 0
    ctx%acoustic_iteration = 0
    ctx%number_of_small_timesteps = 0
    ctx%dt_rk = 0.0
    ctx%dts_rk = 0.0
    ctx%non_hydrostatic = .true.
    ctx%dm_parallel = .false.
    ctx%periodic_x = .false.
    ctx%periodic_y = .false.
    ctx%momentum_adv_opt = 0
    ctx%moist_adv_opt = 0
    ctx%scalar_adv_opt = 0
    ctx%n_moist = 0
    ctx%diff_6th_opt = 0
    ctx%damp_opt = 0
    ctx%rad_nudge = 0
    ctx%diff_6th_factor = 0.0
    ctx%dt = 0.0
    ctx%khdif = 0.0
    ctx%kvdif = 0.0
    ctx%cf1 = 0.0
    ctx%cf2 = 0.0
    ctx%cf3 = 0.0
    ctx%cfn = 0.0
    ctx%cfn1 = 0.0
    ctx%dampcoef = 0.0
    ctx%zdamp = 0.0
    ctx%epssm = 0.0
    ctx%smdiv = 0.0
    ctx%emdiv = 0.0
    ctx%spec_zone = 0
    ctx%u_frame = 0.0
    ctx%v_frame = 0.0
    ctx%top_lid = .false.
    nullify(ctx%workspace)
    ctx%initialized = .false.
  end subroutine wrf_core_context_reset

  subroutine wrf_core_context_validate(ctx, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_status_type), intent(out) :: status

    if (.not. ctx%initialized) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'WRF core context is not initialized')
    else if (ctx%rk_step < 1 .or. ctx%rk_step > ctx%rk_order) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid Runge-Kutta step')
    else
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_context_validate

  subroutine wrf_core_context_select_tile(ctx, tile, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    integer, intent(in) :: tile
    type(wrf_core_status_type), intent(out) :: status

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid WRF tile index')
    else if (.not. associated(ctx%tile_i_start) .or. &
             .not. associated(ctx%tile_i_end) .or. &
             .not. associated(ctx%tile_j_start) .or. &
             .not. associated(ctx%tile_j_end)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'WRF tile bounds are not associated')
    else
      ctx%its = ctx%tile_i_start(tile)
      ctx%ite = ctx%tile_i_end(tile)
      ctx%jts = ctx%tile_j_start(tile)
      ctx%jte = ctx%tile_j_end(tile)
      ctx%kts = ctx%kps
      ctx%kte = ctx%kpe
      ctx%active_tile = tile
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_context_select_tile

  subroutine wrf_core_context_attach_workspace(ctx, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_workspace_type), target, intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. workspace%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Cannot attach an unbound workspace')
    else
      ctx%workspace => workspace
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_context_attach_workspace

  subroutine wrf_core_context_detach_workspace(ctx)
    type(wrf_core_context_type), intent(inout) :: ctx

    nullify(ctx%workspace)
  end subroutine wrf_core_context_detach_workspace

end module wrf_core_context

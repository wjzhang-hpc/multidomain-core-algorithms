!=====================================================================
!
!                          S p e c f e m 3 D
!                          -----------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                              CNRS, France
!                       and Princeton University, USA
!                 (there are currently many more authors!)
!                           (c) October 2017
!
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
!=====================================================================


  subroutine iterate_time()

  use specfem_par
  use specfem_par_acoustic
  use specfem_par_elastic
  use specfem_par_poroelastic
  use specfem_par_movie
  use acoustic_wavefield_api_mod, only: acoustic_wavefield_primary_stage, &
                                        acoustic_wavefield_reconstructed_stage
  use acoustic_gradient_api_mod, only: acoustic_gradient_stage


  use gravity_perturbation, only: gravity_timeseries, GRAVITY_SIMULATION

  ! hdf5 i/o server
  use io_server_hdf5, only: do_io_start_idle,pass_info_to_io

  use mpi

  implicit none

  integer :: ierr
  real(8) :: t_iter_start, t_iter_end
  real(8) :: total_iter_time = 0.0
  integer :: iter_count = 0

  !!!====================================================================!!!
  !!! 计时模块: 新增的详细计时变量
  !!!====================================================================!!!
  ! 模块计时变量
  real(8) :: t_module_start, t_module_end
  
  ! 各功能模块总计时变量
  real(8) :: t_check_stability_total = 0.0
  real(8) :: t_compute_energy_total = 0.0
  real(8) :: t_update_fields_total = 0.0
  real(8) :: t_compute_forces_total = 0.0
  real(8) :: t_compute_forces_acoustic_total = 0.0  ! 新增：声学力计算总时间
  real(8) :: t_compute_forces_elastic_total = 0.0   ! 新增：弹塑性力计算总时间
  real(8) :: t_compute_forces_acoustic_adjoint_total = 0.0   ! 新增：声学伴随波场
  real(8) :: t_compute_forces_elastic_adjoint_total = 0.0    ! 新增：弹塑性伴随波场
  real(8) :: t_compute_forces_acoustic_backward_total = 0.0  ! 新增：声学向后波场
  real(8) :: t_compute_forces_elastic_backward_total = 0.0   ! 新增：弹塑性向后波场
  real(8) :: t_poroelastic_total = 0.0
  real(8) :: t_read_forward_total = 0.0
  real(8) :: t_gravity_total = 0.0
  real(8) :: t_write_seismo_total = 0.0
  real(8) :: t_compute_kernels_total = 0.0
  real(8) :: t_write_movie_total = 0.0
  real(8) :: t_noise_surface_total = 0.0
  real(8) :: t_vtk_total = 0.0
  real(8) :: t_integral_total = 0.0
  
  ! 各模块调用计数变量
  integer :: count_check_stability = 0
  integer :: count_compute_energy = 0
  integer :: count_update_fields = 0
  integer :: count_compute_forces = 0
  integer :: count_compute_forces_acoustic = 0  ! 新增：声学力计算调用次数
  integer :: count_compute_forces_elastic = 0   ! 新增：弹塑性力计算调用次数
  integer :: count_compute_forces_acoustic_adjoint = 0   ! 新增：声学伴随波场
  integer :: count_compute_forces_elastic_adjoint = 0    ! 新增：弹塑性伴随波场
  integer :: count_compute_forces_acoustic_backward = 0  ! 新增：声学向后波场
  integer :: count_compute_forces_elastic_backward = 0   ! 新增：弹塑性向后波场
  integer :: count_poroelastic = 0
  integer :: count_read_forward = 0
  integer :: count_gravity = 0
  integer :: count_write_seismo = 0
  integer :: count_compute_kernels = 0
  integer :: count_write_movie = 0
  integer :: count_noise_surface = 0
  integer :: count_vtk = 0
  integer :: count_integral = 0

  ! for EXACT_UNDOING_TO_DISK
  integer :: ispec,iglob,i,j,k,counter,record_length,ier
  integer, dimension(:), allocatable :: integer_mask_ibool_exact_undo
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: buffer_for_disk
  character(len=MAX_STRING_LEN) outputname
  ! timing
  double precision, external :: wtime
#ifdef VTK_VIS
  logical :: do_restart = .false.
#endif

  ! hdf5 i/o server
  if (HDF5_IO_NODES > 0) then
    ! start io server
    if (IO_storage_task) then
      call do_io_start_idle()
    else
      ! compute node passes necessary info to io node
      call pass_info_to_io()
    endif
    ! checks if anything to do
    if (.not. IO_compute_task) then
      ! i/o server synchronization
      call synchronize_inter()
      ! all done
      return
    endif
  endif

  !----  create a Gnuplot script to display the energy curve in log scale
  if (OUTPUT_ENERGY .and. myrank == 0) then
    open(unit=IOUT_ENERGY,file=trim(OUTPUT_FILES)//'plot_energy.gnu',status='unknown',action='write')
    write(IOUT_ENERGY,*) 'set terminal x11'
    write(IOUT_ENERGY,*) '#set terminal wxt'
    write(IOUT_ENERGY,*) '#set terminal postscript landscape color solid "Helvetica" 22'
    write(IOUT_ENERGY,*) '#set output "energy.ps"'
    write(IOUT_ENERGY,*) 'set logscale y'
    write(IOUT_ENERGY,*) 'set xlabel "Time step number"'
    write(IOUT_ENERGY,*) 'set ylabel "Energy (J)"'
    write(IOUT_ENERGY,'(a152)') 'plot "energy.dat" us 1:2 t "Kinetic Energy" w l lc 1, "energy.dat" us 1:3 &
                         &t "Potential Energy" w l lc 2, "energy.dat" us 1:4 t "Total Energy" w l lc 4'
    write(IOUT_ENERGY,*) 'pause -1 "Hit any key..."'
    write(IOUT_ENERGY,*) 'plot "energy.dat" us 1:2 t "Kinetic Energy" w l lc 1'
    write(IOUT_ENERGY,*) 'pause -1 "Hit any key..."'
    write(IOUT_ENERGY,*) 'plot "energy.dat" us 1:3 t "Potential Energy" w l lc 2'
    write(IOUT_ENERGY,*) 'pause -1 "Hit any key..."'
    write(IOUT_ENERGY,*) 'plot "energy.dat" us 1:4 t "Total Energy" w l lc 4'
    write(IOUT_ENERGY,*) 'pause -1 "Hit any key..."'
    close(IOUT_ENERGY)
  endif

 !! CD CD adds this (temporary)
  if (RECIPROCITY_AND_KH_INTEGRAL) open(unit=158,file='KH_integral',status='unknown')

  ! open the file in which we will store the energy curve
  if (OUTPUT_ENERGY .and. myrank == 0) &
    open(unit=IOUT_ENERGY,file=trim(OUTPUT_FILES)//'energy.dat',status='unknown',action='write')

#ifdef VTK_VIS
  ! restart: goto starting point
123 continue
  if (VTK_MODE) then
    if (do_restart) then
      if (myrank == 0) print *,'VTK_VIS: restarting simulation'
    endif
  endif
#endif

  ! synchronize all processes to make sure everybody is ready to start time loop
  call synchronize_all()
  if (myrank == 0) write(IMAIN,*) 'All processes are synchronized before the time loop'

!
!   s t a r t   t i m e   i t e r a t i o n s
!
  ! user output
  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) 'Starting time iteration loop...'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! create an empty file to monitor the start of the simulation
  if (myrank == 0) then
    open(unit=IOUT,file=trim(OUTPUT_FILES)//'/starttimeloop.txt',status='unknown',action='write')
    write(IOUT,*) 'hello, starting time loop'
    close(IOUT)
  endif

  ! *********************************************************
  ! ************* MAIN LOOP OVER THE TIME STEPS *************
  ! *********************************************************

  ! exact undoing of attenuation
  if (EXACT_UNDOING_TO_DISK) then

    if (GPU_MODE) call exit_MPI(myrank,'EXACT_UNDOING_TO_DISK not supported for GPUs')

    if (UNDO_ATTENUATION_AND_OR_PML) call exit_MPI(myrank,'EXACT_UNDOING_TO_DISK needs UNDO_ATTENUATION_AND_OR_PML &
               &to be off because it computes the kernel directly instead')

    if (SIMULATION_TYPE == 1 .and. .not. SAVE_FORWARD) &
      call exit_MPI(myrank,'EXACT_UNDOING_TO_DISK requires SAVE_FORWARD if SIMULATION_TYPE == 1')

    if (ANISOTROPIC_KL) call exit_MPI(myrank,'EXACT_UNDOING_TO_DISK requires ANISOTROPIC_KL to be turned off')

    ! determine the largest value of iglob that we need to save to disk,
    ! since we save the upper part of the mesh only in the case of surface-wave kernels
    ! crust_mantle
    allocate(integer_mask_ibool_exact_undo(NGLOB_AB),stat=ier)
    if (ier /= 0) call exit_MPI_without_rank('error allocating array 1359')
    integer_mask_ibool_exact_undo(:) = -1

    counter = 0
    do ispec = 1, NSPEC_AB
      do k = 1, NGLLZ
        do j = 1, NGLLY
          do i = 1, NGLLX
            iglob = ibool(i,j,k,ispec)
            ! save that element only if it is in the upper part of the mesh
            !height = xstore(iglob)
            !if (height >= 3000.d0) then
            if (.true.) then
              ! if this point has not yet been found before
              if (integer_mask_ibool_exact_undo(iglob) == -1) then
                ! create a new unique point
                counter = counter + 1
                integer_mask_ibool_exact_undo(iglob) = counter
              endif
            endif
          enddo
        enddo
      enddo
    enddo

    ! allocate the buffer used to dump a single time step
    allocate(buffer_for_disk(counter),stat=ier)
    if (ier /= 0) call exit_MPI_without_rank('error allocating array 1360')

    ! open the file in which we will dump all the time steps (in a single file)
    write(outputname,"('huge_dumps/proc',i6.6,'_huge_dump_of_all_time_steps.bin')") myrank
    inquire(iolength=record_length) buffer_for_disk
    ! we write to or read from the file depending on the simulation type
    if (SIMULATION_TYPE == 1) then
      open(file=outputname, unit=IFILE_FOR_EXACT_UNDOING, action='write', status='unknown', &
                      form='unformatted', access='direct', recl=record_length)
    else if (SIMULATION_TYPE == 3) then
      open(file=outputname, unit=IFILE_FOR_EXACT_UNDOING, action='read', status='old', &
                      form='unformatted', access='direct', recl=record_length)
    else
      call exit_MPI(myrank,'EXACT_UNDOING_TO_DISK can only be used with SIMULATION_TYPE == 1 or SIMULATION_TYPE == 3')
    endif
  endif ! of if (EXACT_UNDOING_TO_DISK)

  ! time loop increments begin/end
  it_begin = 1
  it_end = NSTEP

  ! initialize variables for writing seismograms
  seismo_offset = it_begin-1
  seismo_current = 0

  ! get MPI starting
  time_start = wtime()

  ! LTS
  if (LTS_MODE) then
    ! LTS steps through its own time iterations - for now
    call lts_iterate_time()
    ! all done, continue after time loop
    goto 777
  endif

  call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierr)

  ! 在时间循环开始前
  if (myrank == 0) then
    print *, "=== 开始时间迭代循环 ==="
  endif
  
  ! time loop
  do it = it_begin,it_end
    if (myrank == 0) then
      t_iter_start = MPI_Wtime()
    endif

    !!!====================================================================!!!
    !!! 计时模块: 稳定性检查
    !!!====================================================================!!!
    if (mod(it,NTSTEP_BETWEEN_OUTPUT_INFO) == 0 .or. it == it_begin + 4 .or. it == it_end) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call check_stability()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_check_stability_total = t_check_stability_total + (t_module_end - t_module_start)
        count_check_stability = count_check_stability + 1
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 能量计算
    !!!====================================================================!!!
    if (OUTPUT_ENERGY) then
      if (mod(it,NTSTEP_BETWEEN_OUTPUT_ENERGY) == 0 .or. it == 5 .or. it == NSTEP) then
        if (myrank == 0) t_module_start = MPI_Wtime()
        call compute_energy()
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_compute_energy_total = t_compute_energy_total + (t_module_end - t_module_start)
          count_compute_energy = count_compute_energy + 1
        endif
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 刚度项计算
    !!!====================================================================!!!
    ! calculates stiffness term
    ! note: the order of the computations for acoustic and elastic domains is crucial for coupled simulations
    if (SIMULATION_TYPE == 3) then
      ! kernel/adjoint simulations
      ! updates backward wavefields using Newmark time scheme
      if (.not. USE_LDDRK) then
        !!!====================================================================!!!
        !!! 计时模块: 更新位移场
        !!!====================================================================!!!
        if (myrank == 0) t_module_start = MPI_Wtime()
        ! forward fields
        call update_displ_Newmark()
        ! backward fields
        call update_displ_Newmark_backward()
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_update_fields_total = t_update_fields_total + (t_module_end - t_module_start)
          count_update_fields = count_update_fields + 1
        endif
      endif

      !!!====================================================================!!!
      !!! 计时模块: 计算力 (伴随波场)
      !!!====================================================================!!!
      ! adjoint wavefields
      if (ELASTIC_SIMULATION .and. ACOUSTIC_SIMULATION) then
        ! coupled acoustic-elastic simulations
        ! 1. elastic domain w/ adjoint wavefields
        if (myrank == 0) t_module_start = MPI_Wtime()
        call compute_forces_viscoelastic_calling()
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
          t_compute_forces_elastic_adjoint_total = t_compute_forces_elastic_adjoint_total + (t_module_end - t_module_start)
          count_compute_forces = count_compute_forces + 1
          count_compute_forces_elastic_adjoint = count_compute_forces_elastic_adjoint + 1
        endif
        
        ! 2. acoustic domain w/ adjoint wavefields
        if (myrank == 0) t_module_start = MPI_Wtime()
        call acoustic_wavefield_primary_stage()
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
          t_compute_forces_acoustic_adjoint_total = t_compute_forces_acoustic_adjoint_total + (t_module_end - t_module_start)
          count_compute_forces = count_compute_forces + 1
          count_compute_forces_acoustic_adjoint = count_compute_forces_acoustic_adjoint + 1
        endif
      else
        ! non-coupled simulations (purely acoustic or elastic)
        if (ACOUSTIC_SIMULATION) then
          if (myrank == 0) t_module_start = MPI_Wtime()
          call acoustic_wavefield_primary_stage()
          if (myrank == 0) then
            t_module_end = MPI_Wtime()
            t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
            t_compute_forces_acoustic_adjoint_total = t_compute_forces_acoustic_adjoint_total + (t_module_end - t_module_start)
            count_compute_forces = count_compute_forces + 1
            count_compute_forces_acoustic_adjoint = count_compute_forces_acoustic_adjoint + 1
          endif
        endif
        if (ELASTIC_SIMULATION) then
          if (myrank == 0) t_module_start = MPI_Wtime()
          call compute_forces_viscoelastic_calling()
          if (myrank == 0) then
            t_module_end = MPI_Wtime()
            t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
            t_compute_forces_elastic_adjoint_total = t_compute_forces_elastic_adjoint_total + (t_module_end - t_module_start)
            count_compute_forces = count_compute_forces + 1
            count_compute_forces_elastic_adjoint = count_compute_forces_elastic_adjoint + 1
          endif
        endif
      endif

      !!!====================================================================!!!
      !!! 计时模块: 计算力 (向后/重构波场)
      !!!====================================================================!!!
      ! backward/reconstructed wavefields
      ! acoustic solver
      ! (needs to be done after elastic one)
      if (ACOUSTIC_SIMULATION) then
        if (myrank == 0) t_module_start = MPI_Wtime()
        call acoustic_wavefield_reconstructed_stage()
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
          t_compute_forces_acoustic_backward_total = t_compute_forces_acoustic_backward_total + (t_module_end - t_module_start)
          count_compute_forces = count_compute_forces + 1
          count_compute_forces_acoustic_backward = count_compute_forces_acoustic_backward + 1
        endif
      endif
      
      ! elastic solver
      ! (needs to be done first, before poroelastic one)
      if (ELASTIC_SIMULATION) then
        if (myrank == 0) t_module_start = MPI_Wtime()
        call compute_forces_viscoelastic_backward_calling()
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
          t_compute_forces_elastic_backward_total = t_compute_forces_elastic_backward_total + (t_module_end - t_module_start)
          count_compute_forces = count_compute_forces + 1
          count_compute_forces_elastic_backward = count_compute_forces_elastic_backward + 1
        endif
      endif

    else
      ! forward simulations
      do istage = 1, NSTAGE_TIME_SCHEME   ! Newmark has only NSTAGE == 1
        !!!====================================================================!!!
        !!! 计时模块: 更新波场
        !!!====================================================================!!!
        if (myrank == 0) t_module_start = MPI_Wtime()
        ! updates wavefields
        if (USE_LDDRK) then
          ! LDDRK update
          call update_displ_lddrk()
        else
          ! Newmark update
          call update_displ_Newmark()
        endif
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_update_fields_total = t_update_fields_total + (t_module_end - t_module_start)
          count_update_fields = count_update_fields + 1
        endif

        !!!====================================================================!!!
        !!! 计时模块: 计算力 (前向模拟)
        !!!====================================================================!!!
        ! computes acoustic domain (first)
        if (ACOUSTIC_SIMULATION) then
          if (myrank == 0) t_module_start = MPI_Wtime()
          call acoustic_wavefield_primary_stage()
          if (myrank == 0) then
            t_module_end = MPI_Wtime()
            t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
            t_compute_forces_acoustic_total = t_compute_forces_acoustic_total + (t_module_end - t_module_start)
            count_compute_forces = count_compute_forces + 1
            count_compute_forces_acoustic = count_compute_forces_acoustic + 1
          endif
        endif
        
        ! computes elastic domain(未执行)
        if (ELASTIC_SIMULATION) then
          if (myrank == 0) t_module_start = MPI_Wtime()
          call compute_forces_viscoelastic_calling()
          if (myrank == 0) then
            t_module_end = MPI_Wtime()
            t_compute_forces_total = t_compute_forces_total + (t_module_end - t_module_start)
            t_compute_forces_elastic_total = t_compute_forces_elastic_total + (t_module_end - t_module_start)
            count_compute_forces = count_compute_forces + 1
            count_compute_forces_elastic = count_compute_forces_elastic + 1
          endif
        endif

      enddo
    endif

    !!!====================================================================!!!
    !!! 计时模块: 孔隙弹性求解器
    !!!====================================================================!!!
    if (POROELASTIC_SIMULATION) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call compute_forces_poroelastic_calling()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_poroelastic_total = t_poroelastic_total + (t_module_end - t_module_start)
        count_poroelastic = count_poroelastic + 1
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 读取前向数组
    !!!====================================================================!!!
    ! restores last time snapshot saved for backward/reconstruction of wavefields
    ! note: this must be read in after the Newmark time scheme
    if (SIMULATION_TYPE == 3 .and. it == 1) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call read_forward_arrays()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_read_forward_total = t_read_forward_total + (t_module_end - t_module_start)
        count_read_forward = count_read_forward + 1
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 计算重力场
    !!!====================================================================!!!
    ! calculating gravity field at current timestep
    if (GRAVITY_SIMULATION) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call gravity_timeseries()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_gravity_total = t_gravity_total + (t_module_end - t_module_start)
        count_gravity = count_gravity + 1
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 写入地震图
    !!!====================================================================!!!
    ! write the seismograms with time shift (GPU_MODE transfer included)
    if (myrank == 0) t_module_start = MPI_Wtime()
    call write_seismograms()
    if (myrank == 0) then
      t_module_end = MPI_Wtime()
      t_write_seismo_total = t_write_seismo_total + (t_module_end - t_module_start)
      count_write_seismo = count_write_seismo + 1
    endif

    !!!====================================================================!!!
    !!! 计时模块: 计算核
    !!!====================================================================!!!
    ! adjoint simulations: kernels
    if (SIMULATION_TYPE == 3) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call acoustic_gradient_stage()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_compute_kernels_total = t_compute_kernels_total + (t_module_end - t_module_start)
        count_compute_kernels = count_compute_kernels + 1
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 输出电影文件
    !!!====================================================================!!!
    ! outputs movie files
    if (MOVIE_SIMULATION) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call write_movie_output()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_write_movie_total = t_write_movie_total + (t_module_end - t_module_start)
        count_write_movie = count_write_movie + 1
      endif
    endif

    !!!====================================================================!!!
    !!! 计时模块: 噪声层析成像
    !!!====================================================================!!!
    ! first step of noise tomography, i.e., save a surface movie at every time step
    ! modified from the subroutine 'write_movie_surface'
    if (NOISE_TOMOGRAPHY == 1) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      call noise_save_surface_movie()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_noise_surface_total = t_noise_surface_total + (t_module_end - t_module_start)
        count_noise_surface = count_noise_surface + 1
      endif
    endif

#ifdef VTK_VIS
    !!!====================================================================!!!
    !!! 计时模块: VTK可视化
    !!!====================================================================!!!
    if (VTK_MODE) then
      if (myrank == 0) t_module_start = MPI_Wtime()
      ! updates VTK window
      call vtk_window_update()
      if (myrank == 0) then
        t_module_end = MPI_Wtime()
        t_vtk_total = t_vtk_total + (t_module_end - t_module_start)
        count_vtk = count_vtk + 1
      endif
    endif
#endif

    !!!====================================================================!!!
    !!! 计时模块: 积分计算
    !!!====================================================================!!!
    !! CD CD add this : under validation option
    if (RECIPROCITY_AND_KH_INTEGRAL) then
      if (.not. SAVE_RUN_BOUN_FOR_KH_INTEGRAL) then
        if (myrank == 0) t_module_start = MPI_Wtime()
        call surface_or_volume_integral_on_whole_domain()
        write(158,*) it*DT, integral_boun(1), integral_boun(2), integral_boun(3)
        if (myrank == 0) then
          t_module_end = MPI_Wtime()
          t_integral_total = t_integral_total + (t_module_end - t_module_start)
          count_integral = count_integral + 1
        endif
      endif
    endif

  !
  !---- end of time iteration loop
  !
    if (myrank == 0) then
      t_iter_end = MPI_Wtime()
      total_iter_time = total_iter_time + (t_iter_end - t_iter_start)
      iter_count = iter_count + 1
      
      ! 每100步输出一次平均时间
      ! if (mod(iter_count, 100) == 0) then
      !   print *, "已完成 ", iter_count, " 步, 平均每步时间: ", &
      !            total_iter_time/iter_count, "秒"
      ! endif
    endif
  enddo   ! end of main time loop

  if (myrank == 0) then
    print *, "=== 时间迭代循环结束 ==="
    print *, "总迭代步数: ", iter_count
    print *, "总迭代时间: ", total_iter_time, "秒"
    ! print *, "平均每步时间: ", total_iter_time/iter_count, "秒"
    
    !!!====================================================================!!!
    !!! 计时模块: 输出详细计时统计
    !!!====================================================================!!!
    print *, "=== 详细计时统计 ==="
    print *, "模块                       总时间(秒)     调用次数     平均时间(秒)"
    ! if (count_check_stability > 0) then
    !   print *, "check_stability           ", t_check_stability_total, count_check_stability, &
    !            t_check_stability_total/count_check_stability
    ! endif
    ! if (count_compute_energy > 0) then
    !   print *, "compute_energy            ", t_compute_energy_total, count_compute_energy, &
    !            t_compute_energy_total/count_compute_energy
    ! endif
    ! if (count_update_fields > 0) then
    !   print *, "update_fields             ", t_update_fields_total, count_update_fields, &
    !            t_update_fields_total/count_update_fields
    ! endif
    if (count_compute_forces > 0) then
      print *, "compute_forces            ", t_compute_forces_total, count_compute_forces, &
               t_compute_forces_total/count_compute_forces
    endif
    ! 新增：声学力计算统计
    if (count_compute_forces_acoustic > 0) then
      print *, "  - acoustic              ", t_compute_forces_acoustic_total, count_compute_forces_acoustic, &
               t_compute_forces_acoustic_total/count_compute_forces_acoustic
    endif
    ! 新增：弹塑性力计算统计
    ! if (count_compute_forces_elastic > 0) then
    !   print *, "  - elastic               ", t_compute_forces_elastic_total, count_compute_forces_elastic, &
    !            t_compute_forces_elastic_total/count_compute_forces_elastic
    ! endif
    if (count_compute_forces_acoustic_adjoint > 0) then
      print *, "    * acoustic adjoint    ", t_compute_forces_acoustic_adjoint_total, count_compute_forces_acoustic_adjoint, &
               t_compute_forces_acoustic_adjoint_total/count_compute_forces_acoustic_adjoint
    endif
    ! if (count_compute_forces_elastic_adjoint > 0) then
    !   print *, "    * elastic adjoint     ", t_compute_forces_elastic_adjoint_total, count_compute_forces_elastic_adjoint, &
    !            t_compute_forces_elastic_adjoint_total/count_compute_forces_elastic_adjoint
    ! endif
    if (count_compute_forces_acoustic_backward > 0) then
      print *, "    * acoustic backward   ", t_compute_forces_acoustic_backward_total, count_compute_forces_acoustic_backward, &
               t_compute_forces_acoustic_backward_total/count_compute_forces_acoustic_backward
    endif
    ! if (count_compute_forces_elastic_backward > 0) then
    !   print *, "    * elastic backward    ", t_compute_forces_elastic_backward_total, count_compute_forces_elastic_backward, &
    !            t_compute_forces_elastic_backward_total/count_compute_forces_elastic_backward
    ! endif
    ! if (count_poroelastic > 0) then
    !   print *, "poroelastic               ", t_poroelastic_total, count_poroelastic, &
    !            t_poroelastic_total/count_poroelastic
    ! endif
    ! if (count_read_forward > 0) then
    !   print *, "read_forward              ", t_read_forward_total, count_read_forward, &
    !            t_read_forward_total/count_read_forward
    ! endif
    ! if (count_gravity > 0) then
    !   print *, "gravity                   ", t_gravity_total, count_gravity, &
    !            t_gravity_total/count_gravity
    ! endif
    ! if (count_write_seismo > 0) then
    !   print *, "write_seismograms         ", t_write_seismo_total, count_write_seismo, &
    !            t_write_seismo_total/count_write_seismo
    ! endif
    if (count_compute_kernels > 0) then
      print *, "compute_kernels           ", t_compute_kernels_total, count_compute_kernels, &
               t_compute_kernels_total/count_compute_kernels
    endif
    ! if (count_write_movie > 0) then
    !   print *, "write_movie               ", t_write_movie_total, count_write_movie, &
    !            t_write_movie_total/count_write_movie
    ! endif
    ! if (count_noise_surface > 0) then
    !   print *, "noise_save_surface_movie  ", t_noise_surface_total, count_noise_surface, &
    !            t_noise_surface_total/count_noise_surface
    ! endif
    ! if (count_vtk > 0) then
    !   print *, "vtk_window_update         ", t_vtk_total, count_vtk, &
    !            t_vtk_total/count_vtk
    ! endif
    ! if (count_integral > 0) then
    !   print *, "surface_or_volume_integral", t_integral_total, count_integral, &
    !            t_integral_total/count_integral
    ! endif
    print *, "======================================================="
  endif

! goto point for LTS to finish time loop
777 continue

  ! close the huge file that contains a dump of all the time steps to disk
  if (EXACT_UNDOING_TO_DISK) close(IFILE_FOR_EXACT_UNDOING)

  ! user output of runtime
  call print_elapsed_time()

  !! CD CD added this
  if (RECIPROCITY_AND_KH_INTEGRAL) then
    close(158)
    close(237)
    close(238)
  endif

  ! Transfer fields from GPU card to host for further analysis
  if (GPU_MODE) call it_transfer_from_GPU()

  ! closes energy file
  if (OUTPUT_ENERGY .and. myrank == 0) close(IOUT_ENERGY)

#ifdef VTK_VIS
  if (VTK_MODE) then
    ! frees memory
    call vtk_window_cleanup(do_restart)

    ! check if restart time iterations
    if (do_restart) then
      goto 123
    endif
  endif
#endif

  ! hdf5 i/o server
  ! i/o server synchronization
  if (HDF5_IO_NODES > 0) call synchronize_inter()

  end subroutine iterate_time

!
!-------------------------------------------------------------------------------------------------
!

  subroutine it_transfer_from_GPU()

! transfers fields on GPU back onto CPU

  use specfem_par
  use specfem_par_elastic
  use specfem_par_acoustic
  use specfem_par_noise

  implicit none

  ! to store forward wave fields
  if (SIMULATION_TYPE == 1 .and. SAVE_FORWARD) then

    ! acoustic potentials
    if (ACOUSTIC_SIMULATION) &
      call transfer_fields_ac_from_device(NGLOB_AB,potential_acoustic, &
                                          potential_dot_acoustic, potential_dot_dot_acoustic, &
                                          Mesh_pointer)

    ! elastic wavefield
    if (ELASTIC_SIMULATION) then
      call transfer_fields_el_from_device(NDIM*NGLOB_AB,displ,veloc,accel,Mesh_pointer)

      if (ATTENUATION) then
        call transfer_rmemory_from_device(Mesh_pointer,R_xx,R_yy,R_xy,R_xz,R_yz, &
                                          R_trace,size(R_xx))
        call transfer_strain_from_device(Mesh_pointer,epsilondev_xx,epsilondev_yy,epsilondev_xy,epsilondev_xz,epsilondev_yz, &
                                         epsilondev_trace,size(epsilondev_xx))

      endif
    endif

  else if (SIMULATION_TYPE == 3) then

    ! to store kernels
    ! acoustic domains
    if (ACOUSTIC_SIMULATION) then
      ! only in case needed...
      !call transfer_b_fields_ac_from_device(NGLOB_AB,b_potential_acoustic, &
      !                      b_potential_dot_acoustic, b_potential_dot_dot_acoustic, Mesh_pointer)

      ! acoustic kernels
      call transfer_kernels_ac_to_host(Mesh_pointer,rho_ac_kl,kappa_ac_kl,NSPEC_AB)
    endif

    ! elastic domains
    if (ELASTIC_SIMULATION) then
      ! only in case needed...
      !call transfer_b_fields_from_device(NDIM*NGLOB_AB,b_displ,b_veloc,b_accel,Mesh_pointer)

      ! elastic kernels
      call transfer_kernels_el_to_host(Mesh_pointer,rho_kl,mu_kl,kappa_kl,cijkl_kl,NSPEC_AB)
    endif

    ! specific noise strength kernel
    if (NOISE_TOMOGRAPHY == 3) then
      call transfer_kernels_noise_to_host(Mesh_pointer,sigma_kl,NSPEC_AB)
    endif

    ! approximative Hessian for preconditioning kernels
    if (APPROXIMATE_HESS_KL) then
      if (ELASTIC_SIMULATION) &
        call transfer_kernels_hess_el_tohost(Mesh_pointer,hess_kl,hess_rho_kl,hess_kappa_kl,hess_mu_kl,NSPEC_AB)
      if (ACOUSTIC_SIMULATION) &
        call transfer_kernels_hess_ac_tohost(Mesh_pointer,hess_ac_kl,hess_rho_ac_kl,hess_kappa_ac_kl,NSPEC_AB)
    endif

  endif

  end subroutine it_transfer_from_GPU


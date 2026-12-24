module med_phases_post_rof_mod

  ! Post rof phase, if appropriate, map initial rof->lnd, rof->ocn, rof->ice

  use NUOPC_Mediator        , only : NUOPC_MediatorGet
  use NUOPC                 , only : NUOPC_CompAttributeGet
  use ESMF                  , only : ESMF_Clock, ESMF_ClockIsCreated
  use ESMF                  , only : ESMF_LogWrite, ESMF_LOGMSG_INFO, ESMF_SUCCESS
  use ESMF                  , only : ESMF_GridComp
  use ESMF                  , only : ESMF_Mesh, ESMF_MESHLOC_ELEMENT, ESMF_TYPEKIND_R8
  use ESMF                  , only : ESMF_Field
  use ESMF                  , only : ESMF_FieldBundle, ESMF_FieldBundleCreate
  use ESMF                  , only : ESMF_FieldBundleGet, ESMF_FieldBundleAdd
  use med_kind_mod          , only : CX=>SHR_KIND_CX, CS=>SHR_KIND_CS, CL=>SHR_KIND_CL, R8=>SHR_KIND_R8
  use med_internalstate_mod , only : complnd, compocn, compice, comprof
  use med_internalstate_mod , only : InternalState, maintask, logunit
  use med_utils_mod         , only : chkerr    => med_utils_ChkErr
  use med_global_sums_mod   , only : med_global_sums
  use med_constants_mod     , only : dbug_flag => med_constants_dbug_flag
  use med_phases_history_mod, only : med_phases_history_write_comp
  use med_map_mod           , only : med_map_field_packed
  use med_methods_mod       , only : fldbun_copy => med_methods_FB_copy
  use med_methods_mod       , only : fldbun_getdata1d => med_methods_FB_getdata1d
  use med_methods_mod       , only : fldbun_getdata2d => med_methods_FB_getdata2d
  use med_methods_mod       , only : fldbun_getmesh   => med_methods_FB_getmesh
  use med_methods_mod       , only : med_methods_FB_check_wtracers
  use wtracers_mod          , only : WTRACERS_SUFFIX
  use med_field_info_mod    , only : med_field_info_type, med_field_info_create_from_field
  use med_field_info_mod    , only : med_field_info_esmf_fieldcreate
  use perf_mod              , only : t_startf, t_stopf
  use shr_log_mod           , only : shr_log_error

  implicit none
  private

  public  :: med_phases_post_rof_init
  public  :: med_phases_post_rof
  private :: med_phases_post_rof_create_rof_field_bundle
  private :: med_phases_post_rof_remove_negative_runoff
  private :: remove_negative_runoff_compute_summands
  private :: remove_negative_runoff_apply
  private :: remove_negative_runoff_write_diags

  ! A local FieldBundle to hold a copy of rof fields, so that when we modify them, we
  ! aren't modifying the import fields in-place.
  type(ESMF_FieldBundle) :: FBrof_r
  integer :: num_rof_fields
  character(len=CS), allocatable :: rof_field_names(:)

  logical :: remove_negative_runoff_lnd_liq
  logical :: remove_negative_runoff_lnd_ice
  logical :: remove_negative_runoff_glc

  character(len=9), parameter :: fields_to_remove_negative_runoff_lnd_liq(1) = &
       ['Forr_rofl']
  character(len=9), parameter :: fields_to_remove_negative_runoff_lnd_ice(1) = &
       ['Forr_rofi']
  character(len=13), parameter :: fields_to_remove_negative_runoff_glc(2) = &
       ['Forr_rofl_glc', &
        'Forr_rofi_glc']

  character(*) , parameter :: u_FILE_u = &
       __FILE__

!================================================================================================
contains
!================================================================================================

  subroutine med_phases_post_rof_init(gcomp, rc)

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    character(CL) :: cvalue
    logical       :: isPresent, isSet

    character(len=*), parameter :: subname='(med_phases_post_rof_init)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > 20) then
       call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    call med_phases_post_rof_create_rof_field_bundle(gcomp, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call NUOPC_CompAttributeGet(gcomp, name='remove_negative_runoff_lnd_liq', value=cvalue, isPresent=isPresent, isSet=isSet, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    if (isPresent .and. isSet) then
      read(cvalue,*) remove_negative_runoff_lnd_liq
    else
      remove_negative_runoff_lnd_liq = .false.
    end if

    call NUOPC_CompAttributeGet(gcomp, name='remove_negative_runoff_lnd_ice', value=cvalue, isPresent=isPresent, isSet=isSet, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    if (isPresent .and. isSet) then
      read(cvalue,*) remove_negative_runoff_lnd_ice
    else
      remove_negative_runoff_lnd_ice = .false.
    end if

    call NUOPC_CompAttributeGet(gcomp, name='remove_negative_runoff_glc', value=cvalue, isPresent=isPresent, isSet=isSet, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    if (isPresent .and. isSet) then
      read(cvalue,*) remove_negative_runoff_glc
    else
      remove_negative_runoff_glc = .false.
    end if

    if (maintask) then
      write(logunit,'(a,l7)') trim(subname)//' remove_negative_runoff_lnd_liq = ', remove_negative_runoff_lnd_liq
      write(logunit,'(a,l7)') trim(subname)//' remove_negative_runoff_lnd_ice = ', remove_negative_runoff_lnd_ice
      write(logunit,'(a,l7)') trim(subname)//' remove_negative_runoff_glc     = ', remove_negative_runoff_glc
    end if

    if (dbug_flag > 20) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)
  end subroutine med_phases_post_rof_init

  !================================================================================================
  subroutine med_phases_post_rof(gcomp, rc)
    !---------------------------------------------------------------
    ! Post runoff phase

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    type(ESMF_Clock)    :: dClock
    integer             :: n
    logical             :: exists
    character(len=*), parameter :: subname='(med_phases_post_rof)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > 20) then
       call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Check water tracers (if there are no water tracers or these checks aren't enabled,
    ! this will return without doing anything)
    call med_methods_FB_check_wtracers(is_local%wrap%FBImp(comprof,comprof), rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return

    do n = 1, num_rof_fields
      call fldbun_copy(FBrof_r, is_local%wrap%FBImp(comprof,comprof), rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end do

    if (remove_negative_runoff_lnd_liq) then
      do n = 1, size(fields_to_remove_negative_runoff_lnd_liq)
        call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(fields_to_remove_negative_runoff_lnd_liq(n)), isPresent=exists, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
        if (exists) then
          call med_phases_post_rof_remove_negative_runoff(gcomp, fields_to_remove_negative_runoff_lnd_liq(n), rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        end if
      end do
    end if
    if (remove_negative_runoff_lnd_ice) then
      do n = 1, size(fields_to_remove_negative_runoff_lnd_ice)
        call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(fields_to_remove_negative_runoff_lnd_ice(n)), isPresent=exists, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
        if (exists) then
          call med_phases_post_rof_remove_negative_runoff(gcomp, fields_to_remove_negative_runoff_lnd_ice(n), rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        end if
      end do
    end if
    if (remove_negative_runoff_glc) then
      do n = 1, size(fields_to_remove_negative_runoff_glc)
        call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(fields_to_remove_negative_runoff_glc(n)), isPresent=exists, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
        if (exists) then
          call med_phases_post_rof_remove_negative_runoff(gcomp, fields_to_remove_negative_runoff_glc(n), rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        end if
      end do
    end if

    ! map rof to lnd
    if (is_local%wrap%med_coupling_active(comprof,complnd)) then
       call t_startf('MED:'//trim(subname)//' map_rof2lnd')
       call med_map_field_packed( &
            FBSrc=FBrof_r, &
            FBDst=is_local%wrap%FBImp(comprof,complnd), &
            FBFracSrc=is_local%wrap%FBFrac(comprof), &
            field_normOne=is_local%wrap%field_normOne(comprof,complnd,:), &
            packed_data=is_local%wrap%packed_data(comprof,complnd,:), &
            routehandles=is_local%wrap%RH(comprof,complnd,:), rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
       call t_stopf('MED:'//trim(subname)//' map_rof2lnd')
    end if
    ! map rof to ocn
    if (is_local%wrap%med_coupling_active(comprof,compocn)) then
       call t_startf('MED:'//trim(subname)//' map_rof2ocn')
       call med_map_field_packed( &
            FBSrc=FBrof_r, &
            FBDst=is_local%wrap%FBImp(comprof,compocn), &
            FBFracSrc=is_local%wrap%FBFrac(comprof), &
            field_normOne=is_local%wrap%field_normOne(comprof,compocn,:), &
            packed_data=is_local%wrap%packed_data(comprof,compocn,:), &
            routehandles=is_local%wrap%RH(comprof,compocn,:), rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
       call t_stopf('MED:'//trim(subname)//' map_rof2ocn')
    end if
    ! map rof to ice
    if (is_local%wrap%med_coupling_active(comprof,compice)) then
       call t_startf('MED:'//trim(subname)//' map_rof2ice')
       call med_map_field_packed( &
            FBSrc=FBrof_r, &
            FBDst=is_local%wrap%FBImp(comprof,compice), &
            FBFracSrc=is_local%wrap%FBFrac(comprof), &
            field_normOne=is_local%wrap%field_normOne(comprof,compice,:), &
            packed_data=is_local%wrap%packed_data(comprof,compice,:), &
            routehandles=is_local%wrap%RH(comprof,compice,:), rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
       call t_stopf('MED:'//trim(subname)//' map_rof2ice')
    end if

    ! Write rof inst, avg or aux if requested in mediator attributes
    call NUOPC_MediatorGet(gcomp, driverClock=dClock, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    if (ESMF_ClockIsCreated(dclock)) then
       call med_phases_history_write_comp(gcomp, comprof, rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end if

    if (dbug_flag > 20) then
       call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof

  !================================================================================================
  subroutine med_phases_post_rof_create_rof_field_bundle(gcomp, rc)
    !---------------------------------------------------------------
    ! Create FBrof_r

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    integer :: n
    type(ESMF_Mesh)  :: mesh
    type(ESMF_Field) :: field_template
    type(ESMF_Field) :: field
    type(med_field_info_type) :: field_info
    integer, parameter :: dbug_threshold = 20 ! threshold for writing debug information in this subroutine
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_create_rof_field_bundle)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call fldbun_getmesh(is_local%wrap%FBImp(comprof,comprof), mesh, rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return

    call ESMF_FieldBundleGet(is_local%wrap%FBImp(comprof,comprof), fieldCount=num_rof_fields, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    allocate(rof_field_names(num_rof_fields))
    call ESMF_FieldBundleGet(is_local%wrap%FBImp(comprof,comprof), fieldNameList=rof_field_names, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Note that, for simplicity, we'll add all rof fields to this local FieldBundle, even
    ! though we only need to modify a subset of the fields.
    FBrof_r = ESMF_FieldBundleCreate(name='FBrof_r', rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    do n = 1, num_rof_fields
      ! Add a Field to FBrof_r that matches the equivalent Field in
      ! is_local%wrap%FBImp(comprof,comprof), particularly in terms of the sizes of any
      ! ungridded dimensions.
      call ESMF_FieldBundleGet(is_local%wrap%FBImp(comprof,comprof), &
           fieldName=rof_field_names(n), &
           field=field_template, rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      field_info = med_field_info_create_from_field( &
           field=field_template, &
           name=rof_field_names(n), &
           rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      call med_field_info_esmf_fieldcreate(field_info=field_info, &
           mesh=mesh, meshloc=ESMF_MESHLOC_ELEMENT, field=field, rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      call ESMF_FieldBundleAdd(FBrof_r, (/field/), rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end do

    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof_create_rof_field_bundle

  !================================================================================================
  subroutine med_phases_post_rof_remove_negative_runoff(gcomp, field_name, rc)
    !---------------------------------------------------------------
    ! For one runoff field, remove negative runoff by downweighting all positive runoff to
    ! spread the negative runoff globally. If there is a water tracer version of this
    ! field, do the same for each water tracer.
    !
    ! Each water tracer is corrected independently, based on its own global positive and
    ! negative sums. This conserves each tracer, but can slightly change the tracer:bulk
    ! ratios; in particular, a tracer can remain nonzero in a cell where the bulk field
    ! has been set to zero. Downstream code needs to be robust to that possibility.

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    character(len=*), intent(in) :: field_name  ! name of runoff flux field to process
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    real(r8), pointer   :: runoff_flux(:)            ! temporary 1d pointer to the bulk field
    real(r8), pointer   :: runoff_flux_wtracers(:,:) ! temporary 2d pointer to the water tracer field, dimensioned [tracerNum, gridcell]
    logical             :: have_wtracers ! whether a water tracer version of this field exists
    integer             :: num_wtracers  ! number of water tracers for this field (0 if no water tracer version)
    real(r8), pointer   :: areas(:)

    ! The local_* variables below hold per-grid-cell contributions to the corresponding
    ! global sums. These are kept per grid cell, rather than being summed up locally here,
    ! so that the global sums can be computed in a manner that is independent of processor
    ! count if bfbflag is set.
    !
    ! For the local variables, the first dimension is over local grid cells and the second
    ! dimension is over bulk water plus water tracers; the global variables have just the
    ! latter dimension. For the latter dimension, the first element is for bulk water; the
    ! remaining elements are for water tracers.
    real(r8), allocatable :: local_positive(:,:), local_negative(:,:)
    real(r8), allocatable :: local_positive_final(:,:), local_negative_final(:,:)
    real(r8), allocatable :: global_positive(:), global_negative(:)
    real(r8), allocatable :: global_positive_final(:), global_negative_final(:)

    integer :: t

    integer, parameter :: dbug_threshold = 20 ! threshold for writing debug information in this subroutine
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_remove_negative_runoff)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Note that we don't use rof fractions in the global sum. This is consistent with the
    ! global budget calculations in med_diag_mod and is because the rof fractions are 1
    ! everywhere.
    areas => is_local%wrap%mesh_info(comprof)%areas

    call fldbun_getdata1d(FBrof_r, trim(field_name), runoff_flux, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(field_name)//WTRACERS_SUFFIX, isPresent=have_wtracers, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    if (have_wtracers) then
      call fldbun_getdata2d(FBrof_r, trim(field_name)//WTRACERS_SUFFIX, runoff_flux_wtracers, rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      num_wtracers = size(runoff_flux_wtracers, 1)
    else
      num_wtracers = 0
    end if

    allocate(local_positive(size(runoff_flux), 1+num_wtracers))
    allocate(local_negative(size(runoff_flux), 1+num_wtracers))
    allocate(global_positive(1+num_wtracers))
    allocate(global_negative(1+num_wtracers))

    call remove_negative_runoff_compute_summands(runoff_flux, areas, local_positive(:,1), local_negative(:,1))
    do t = 1, num_wtracers
      call remove_negative_runoff_compute_summands(runoff_flux_wtracers(t,:), areas, &
           local_positive(:,1+t), local_negative(:,1+t))
    end do

    call med_global_sums(gcomp, local_positive, global_positive, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    call med_global_sums(gcomp, local_negative, global_negative, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    deallocate(local_positive)
    deallocate(local_negative)
    if (maintask .and. dbug_flag > dbug_threshold) then
      call remove_negative_runoff_write_diags('Before correction: '//trim(field_name), &
           global_positive, global_negative)
    end if

    call remove_negative_runoff_apply(runoff_flux, global_positive(1), global_negative(1))
    do t = 1, num_wtracers
      call remove_negative_runoff_apply(runoff_flux_wtracers(t,:), global_positive(1+t), global_negative(1+t))
    end do

    if (dbug_flag > dbug_threshold) then
      ! Recompute positives, negatives and total sum for output diagnostic purposes
      allocate(local_positive_final(size(runoff_flux), 1+num_wtracers))
      allocate(local_negative_final(size(runoff_flux), 1+num_wtracers))
      allocate(global_positive_final(1+num_wtracers))
      allocate(global_negative_final(1+num_wtracers))
      call remove_negative_runoff_compute_summands(runoff_flux, areas, &
           local_positive_final(:,1), local_negative_final(:,1))
      do t = 1, num_wtracers
        call remove_negative_runoff_compute_summands(runoff_flux_wtracers(t,:), areas, &
             local_positive_final(:,1+t), local_negative_final(:,1+t))
      end do
      call med_global_sums(gcomp, local_positive_final, global_positive_final, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      call med_global_sums(gcomp, local_negative_final, global_negative_final, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      deallocate(local_positive_final)
      deallocate(local_negative_final)
      if (maintask) then
        call remove_negative_runoff_write_diags('After correction: '//trim(field_name), &
             global_positive_final, global_negative_final)
      end if
    end if

    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof_remove_negative_runoff

  subroutine remove_negative_runoff_compute_summands(runoff_flux, areas, local_positive, local_negative)
    !---------------------------------------------------------------
    ! Compute the per-grid-cell area-weighted summands of positive and negative runoff for
    ! one runoff field or one water tracer of a runoff field. They are returned per grid
    ! cell (rather than being summed here) so that the caller can compute the global sums
    ! in a processor-count-independent manner if desired.

    ! input/output variables
    real(r8), intent(in)  :: runoff_flux(:)
    real(r8), intent(in)  :: areas(:)
    real(r8), intent(out) :: local_positive(:)
    real(r8), intent(out) :: local_negative(:)

    ! local variables
    integer :: n
    !---------------------------------------

    local_positive(:) = 0.0_r8
    local_negative(:) = 0.0_r8
    do n = 1, size(runoff_flux)
      if (runoff_flux(n) >= 0.0_r8) then
        local_positive(n) = areas(n) * runoff_flux(n)
      else
        local_negative(n) = areas(n) * runoff_flux(n)
      end if
    end do

  end subroutine remove_negative_runoff_compute_summands

  subroutine remove_negative_runoff_apply(runoff_flux, global_positive, global_negative)
    !---------------------------------------------------------------
    ! Correct one runoff field or one water tracer of a runoff field based on the given
    ! global sums: remove negative runoff by downweighting all positive runoff to spread
    ! the negative runoff globally.

    ! input/output variables
    real(r8), intent(inout) :: runoff_flux(:)
    real(r8), intent(in)    :: global_positive
    real(r8), intent(in)    :: global_negative

    ! local variables
    real(r8) :: global_sum
    real(r8) :: multiplier
    integer  :: n
    !---------------------------------------

    global_sum = global_positive + global_negative

    if (global_sum > 0.0_r8) then
      ! There is enough positive runoff to absorb all of the negative runoff; so set
      ! negative runoff to 0 and downweight positive runoff to conserve.
      multiplier = global_sum/global_positive
      do n = 1, size(runoff_flux)
        if (runoff_flux(n) > 0.0_r8) then
          runoff_flux(n) = runoff_flux(n) * multiplier
        else
          runoff_flux(n) = 0.0_r8
        end if
      end do
    else if (global_sum < 0.0_r8) then
      ! There is more negative than positive runoff. Hopefully this happens rarely, if
      ! ever; so set positive runoff to 0 and downweight negative runoff to minimize
      ! negative runoff and conserve.
      multiplier = global_sum/global_negative
      do n = 1, size(runoff_flux)
        if (runoff_flux(n) < 0.0_r8) then
          runoff_flux(n) = runoff_flux(n) * multiplier
        else
          runoff_flux(n) = 0.0_r8
        end if
      end do
    else
      ! global_sum == 0 - i.e., positive and negative exactly balance (very rare, unless
      ! the fluxes are already 0 everywhere!); set all fluxes to 0 in this case.
      do n = 1, size(runoff_flux)
        runoff_flux(n) = 0.0_r8
      end do
    end if

  end subroutine remove_negative_runoff_apply

  subroutine remove_negative_runoff_write_diags(description, global_positive, global_negative)
    !---------------------------------------------------------------
    ! Write diagnostics of the global positive, negative and total runoff sums for one
    ! runoff field and its water tracers (if present)

    ! input/output variables
    character(len=*), intent(in) :: description ! e.g., 'Before correction: Forr_rofl'
    ! For each of the following, element 1 is for the bulk field and any remaining
    ! elements are for the water tracers:
    real(r8), intent(in) :: global_positive(:)
    real(r8), intent(in) :: global_negative(:)

    ! local variables
    integer :: t
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: remove_negative_runoff_write_diags)'
    !---------------------------------------

    write(logunit,'(a)') subname//' '//trim(description)
    write(logunit,'(a,e27.17)') subname//' global_positive = ', global_positive(1)
    write(logunit,'(a,e27.17)') subname//' global_negative = ', global_negative(1)
    write(logunit,'(a,e27.17)') subname//' global_sum      = ', global_positive(1) + global_negative(1)
    do t = 2, size(global_positive)
      write(logunit,'(a,i0,a,e27.17)') subname//' tracer #', t-1, ': global_positive = ', global_positive(t)
      write(logunit,'(a,i0,a,e27.17)') subname//' tracer #', t-1, ': global_negative = ', global_negative(t)
      write(logunit,'(a,i0,a,e27.17)') subname//' tracer #', t-1, ': global_sum      = ', global_positive(t) + global_negative(t)
    end do

  end subroutine remove_negative_runoff_write_diags

end module med_phases_post_rof_mod

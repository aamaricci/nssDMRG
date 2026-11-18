MODULE DMRG_MAIN
  USE DMRG_GLOBAL
  USE DMRG_GEOMETRY
  USE DMRG_CONNECT
  USE DMRG_SUPERBLOCK
  USE DMRG_RDM
  implicit none
  private

  public :: init_DMRG
  public :: finalize_DMRG
  public :: run_DMRG
  !
  public :: write_energy
  public :: write_truncation

contains


  !##################################################################
  !              INIT DMRG ALGORITHM
  !##################################################################
  ! Initialize the DMRG Hamiltonian, local-site geometry and target QNs.
  ! Hij is the replicated nearest-neighbour coupling matrix with shape
  ! [Nspin*Norb,Nspin*Norb]. ModelDot may contain one homogeneous site,
  ! fNlat sites in physical chain order for iDMRG, or iNlat sites in the
  ! historical explicit growth order. The physical layout is converted to
  ! symmetric left/right growth pairs by DMRG_GEOMETRY while dot remains in
  ! physical order for measurements. All ranks receive replicated inputs;
  ! MPI communicator setup is performed internally when MPI is active.
  ! TargetQNs is an optional explicit target schedule with shape
  ! [QNDIM,fNlat], indexed by physical superblock length.  It is currently
  ! supported by iDMRG and overrides the affine QN_DENSITY/QN_OFFSET rule at
  ! every warm-up step.  Invalid matrix shapes, site counts, local QN metadata,
  ! target schedules or unsupported layouts terminate before numerical work.
  subroutine init_dmrg(Hij,ModelDot,TargetQNs)
#ifdef _CMPLX
    complex(8),dimension(:,:),intent(in)       :: Hij
#else
    real(8),dimension(:,:),intent(in)          :: Hij
#endif
    type(site),dimension(:),intent(in)         :: ModelDot
    real(8),dimension(:,:),intent(in),optional :: TargetQNs
    integer                                    :: ilat
    !
    !
#ifdef _MPI
    if(check_MPI())call dmrg_set_MpiComm()
    if(check_MPI().AND.sparse_H)stop "INIT_DMRG ERROR: use of MPI is incompatible with sparse_H=T"
#endif
    !
    !
#ifdef _DEBUG
    if(MpiMaster)write(LOGfile,*)"DEBUG: init DMRG"
#endif
    !
    call wf_reset()
    if(allocated(target_qn_schedule))deallocate(target_qn_schedule)
    if(present(TargetQNs))allocate(target_qn_schedule,source=TargetQNs)
    !SETUP the Hopping Hamiltonian term:
    call assert_shape(Hij,[Nspin*Norb,Nspin*Norb],"Init_DMRG","Hij")
    allocate(HopH, source=Hij)
    !
    ! Keep dot in physical chain order for measurement APIs and store the
    ! independent physical position selected at each symmetric growth step.
    allocate(dot(iNlat))
    allocate(dot_growth_map(fNlat))
    select case(size(ModelDot))
    case (1)
       do ilat=1,iNlat
          dot(ilat) = ModelDot(1)
       enddo
       dot_growth_map=Build_DMRG_Growth_Map(fNlat,PBCdmrg)
    case default
       if(size(ModelDot)==fNlat)then
          if(to_lower(DMRGtype)/='i')&
               error stop 'Init_DMRG: physical ModelDot currently requires iDMRG'
          do ilat=1,fNlat
             dot(ilat)=ModelDot(ilat)
          enddo
          dot(fNlat+1)=dot(fNlat-1)
          dot(fNlat+2)=dot(fNlat)
          dot_growth_map=Build_DMRG_Growth_Map(fNlat,PBCdmrg)
       elseif(size(ModelDot)==iNlat)then
          do ilat=1,iNlat
             dot(ilat)=ModelDot(ilat)
          enddo
          ! Backwards-compatible expert input: ModelDot is already in growth
          ! order and cannot provide physical site metadata for measurements.
          dot_growth_map=[(ilat,ilat=1,fNlat)]
       else
          error stop 'Init_DMRG: ModelDot size must be 1, fNlat (physical), or iNlat (growth order)'
       endif
    end select
    !
    !Validate the physical QN metadata before constructing any block.
    call validate_model_dq(Hij)
    !
    !SETUP the initial DMRG structure
    call setup_target_qn()
    init_left   = block(dot(dot_growth_map(1)))
    init_right  = block(dot(dot_growth_map(2)))
    !
    call reset_profile()
    !
    init_called =.true.
    !
    left =init_left
    right=init_right
    call load_default_restart_blocks()
    !
  end subroutine init_dmrg





  !##################################################################
  !              FINALIZE DMRG ALGORITHM
  !##################################################################
  subroutine finalize_dmrg()
    integer                      :: ilat,command_status,exit_status
    logical                      :: restart_exists
    character(len=:),allocatable :: restart_dir,restart_archive
#ifdef _DEBUG
    if(MpiMaster)write(LOGfile,*)"DEBUG: Finalize DMRG"
#endif
    !Archive the checkpoint produced by this run before releasing the DMRG state.
    !Keep the directory if tar fails, so that a usable restart is not lost.
    if(MpiMaster .and. allocated(restart_output_dir))then
       restart_dir = trim(str(restart_output_dir))
       if(len_trim(restart_dir)>0 .and. restart_dir(len_trim(restart_dir):len_trim(restart_dir))=="/")&
            restart_dir = restart_dir(:len_trim(restart_dir)-1)
       inquire(file=restart_dir//"/.",exist=restart_exists)
       if(restart_exists)then
          restart_archive = restart_dir//".tgz"
          call execute_command_line("tar -czf "//restart_archive//" "//restart_dir//" && rm -rf -- "//restart_dir,&
               wait=.true.,exitstat=exit_status,cmdstat=command_status)
          if(command_status/=0)exit_status=command_status
          if(exit_status==0)then
             write(LOGfile,*)"finalize_dmrg: archived restart in ",restart_archive
          else
             write(LOGfile,*)"finalize_dmrg WARNING: cannot archive restart directory ",restart_dir
          endif
       endif
    endif
    if(allocated(HopH))deallocate(HopH)    
    do ilat=1,iNlat
       call dot(ilat)%free()
    enddo
    deallocate(dot)
    if(allocated(dot_growth_map))deallocate(dot_growth_map)
    call init_left%free()
    call init_right%free()
    call left%free()
    call right%free()
    call psi_left%free()
    call psi_right%free()
    !
    call sb_sector%free()
    if(allocated(gs_vector))deallocate(gs_vector)
    if(allocated(sb_states))deallocate(sb_states)
    if(allocated(target_density))deallocate(target_density)
    if(allocated(target_offset))deallocate(target_offset)
    if(allocated(target_qn_schedule))deallocate(target_qn_schedule)
    if(allocated(target_site_min))deallocate(target_site_min)
    if(allocated(target_site_max))deallocate(target_site_max)
    if(allocated(current_target_QN))deallocate(current_target_QN)
    init_called  = .false.
    !
    call reset_profile()
    !
#ifdef _MPI
    if(check_MPI())call dmrg_del_MpiComm()
#endif
  end subroutine finalize_dmrg









  !##################################################################
  !              RUN DMRG ALGORITHM
  !##################################################################
  subroutine run_DMRG()
    integer :: directory_status,command_status
#ifdef _DEBUG
    if(MpiMaster)write(LOGfile,*)"DEBUG: Launching DMRG"
#endif
    if(.not.init_called)&
         stop "DMRG ERROR: DMRG not initialized. Call init_dmrg first."
    !Create checkpoint output only when the DMRG algorithm is requested.
    directory_status=0
    if(MpiMaster)then
       call execute_command_line("mkdir -p "//str(restart_output_dir), &
            exitstat=directory_status,cmdstat=command_status)
       if(command_status/=0)directory_status=command_status
    endif
#ifdef _MPI
    if(MpiStatus)call Bcast_MPI(MpiComm,directory_status)
#endif
    if(directory_status/=0)then
       if(MpiMaster)write(LOGfile,*)"run_DMRG: cannot create checkpoint directory ",str(restart_output_dir)
       error stop 1
    endif
    !
    select case(to_lower(DMRGtype))
    case('i');call infinite_DMRG()
    case('f');call finite_DMRG()
    end select
  end subroutine RUN_DMRG




  !##################################################################
  !              INFINITE DMRG ALGORITHM
  !##################################################################
  subroutine infinite_DMRG()
    character(len=1) :: ilink
    !
#ifdef _DEBUG
    write(LOGfile,*)"DEBUG: Infinite Algorithm"
#endif
    !
    if(.not.init_called)&
         stop "infinite_DMRG ERROR: DMRG not initialized. Call init_dmrg first."
    !
    !User should gunzip the blocks file before. If files not found, just return.
    call left%load(str(suffix_dmrg('left')//".restart"))
    call right%load(str(suffix_dmrg('right')//".restart"))
    if(left%length/=right%length)stop "infinite_DMRG error: L.length != R.length"
    !
    ! Note that checkpoints contain the blocks BEFORE an enlargement. In
    ! PBC an even block length therefore resumes with p, an odd length
    ! resumes with n. Check the target after each enlargement, including
    ! a resumed half-pair. 
    !
    ! Here we use alternated steps (n,p,n,p) to
    ! reach the target length in PBC
    !'n'= [o-o...o-]-*.*-[-o...o-o] OBC=PBC_next
    !'p'= @-[-o...o-o].[o-o...o-]-@     PBC_prev
    do while (left%length < Ldmrg)
       ilink='n'
       if(PBCdmrg.and.mod(left%length,2)==0)ilink='p'
       call step_dmrg('i',link=ilink)
    enddo
  end subroutine infinite_DMRG





  !##################################################################
  !              FINITE DMRG ALGORITHM (2 b checked)
  !##################################################################
  subroutine finite_DMRG()
    integer                                :: i,j,im,right_label,left_label
    type(block),dimension(:,:),allocatable :: blocks_list
    type(block)                            :: tmp
    logical                                :: ExitSweep
    integer                                :: m_rleft,m_rright
    !
#ifdef _DEBUG
    if(MpiMaster)write(LOGfile,*)"DEBUG: Finite Algorithm"
#endif
    !
    if(PBCdmrg)&
         stop "finite_DMRG ERROR: Finite DMRG with PBC not yet implemented."
    !
    if(.not.init_called)&
         stop "finite_DMRG ERROR: DMRG not initialized. Call init_dmrg first."
    !
    left_label =1 
    right_label=2
    !
    !Infinite DMRG
    allocate(blocks_list(2,fNlat))
    blocks_list(left_label,1)=left
    blocks_list(right_label,1)=right
    !Attempt to read from files:
    do j=1,Ldmrg-1
       call left%load(str(suffix_dmrg('left',j,'i')//".restart"))
       call right%load(str(suffix_dmrg('right',j,'i')//".restart"))
       blocks_list(left_label , left%length)=left
       blocks_list(right_label,right%length)=right
    enddo
    if(left%length/=right%length)stop "infinite_DMRG error: L.length != R.length"
    !
    do while (left%length < Ldmrg)
       call step_dmrg('i',link='n')
       blocks_list(left_label , left%length)=left
       blocks_list(right_label,right%length)=right
    enddo
    if(MpiMaster)print*,""
    if(MpiMaster)print*,"START FINITE DMRG:"
    if(MpiMaster)print*,""
    !
    !Finite DMRG: start sweep forth&back:
    do j=1,fNlat-1
       call blocks_list(1,j)%load( str(suffix_dmrg('left',j,'f')//".restart") )
       call blocks_list(2,j)%load( str(suffix_dmrg('right',j,'f')//".restart") )
    enddo
    !
    do im=1,size(Msweep)
       !
       if(Esweep(im)==0)then
          if(MpiMaster)write(*,"(A,I3,I6)")"Sweep, M:",im,Msweep(im)
       else
          if(MpiMaster)write(*,"(A,I3,F8.4)")"Sweep, E:",im,Esweep(im)
       endif
       !
       do while(left%length < fNlat)
          right = blocks_list(right_label,fNlat - left%length)
          call step_dmrg('f',1,im)
          blocks_list(1,left%length) = left
       enddo
       do while(right%length < fNlat)
          left = blocks_list(left_label,fNlat - right%length)
          call step_dmrg('f',2,im)
          blocks_list(2,right%length)= right
       enddo
       do while(left%length <= Ldmrg) !Ldmrg=fNlat/2
          right = blocks_list(right_label,fNlat - left%length)
          call step_dmrg('f',1,im)
          blocks_list(1,left%length) = left
       enddo
    enddo
    !
  end subroutine finite_DMRG
















  
  !##################################################################
  !              WORKHORSE: STEP DMRG 
  !##################################################################
  subroutine step_dmrg(type,label,sweep,link)
    character(len=1)          :: type
    integer,optional          :: label,sweep
    character(len=1),optional :: link
    integer                   :: iLabel,unit,i,Ngs,Nrdm
    character(len=1)          :: ilink
    integer                   :: m_sb
    integer                   :: m_rleft,m_rright
    integer                   :: m_es,m_ee
    integer                   :: m_left,m_right
    integer                   :: m_eleft,m_eright
    integer                   :: Lleft,Lright
    logical                   :: bool1,bool2,renormalize
    !
    !just 4 DMRG_graphic
    iLabel=0  ;if(present(label))iLabel=label
    iLink ="n";if(present(Link))iLink=Link
    select case(iLink)
    case default;stop "step_dmrg ERROR: iLink not in ['n','p']"
    case ("n","p");continue
    end select
    !
    select case(to_lower(type))
    case default; stop "step_dmrg ERROR: unsupported type. Pick Finite or Infinite"
    case('f')
       if(.not.present(sweep))stop "step_dmrg ERROR: type=F but no sweep-index provided"
       if(sweep>Nsweep.OR.sweep<1)stop "step_dmrg ERROR: isweep < 1 OR isweep > Nsweep"
       Mstates = Msweep(sweep)
       Estates = Esweep(sweep)
       suffix  = label_DMRG(type,sweep)
    case('i')
       Mstates=Mdmrg
       Estates=Edmrg
       suffix = label_DMRG(type)
    end select
    !    
    !
    if(MpiMaster.AND.(.not.left%is_valid(.true.)))stop "single_dmrg_step error: left is not a valid block"
    if(MpiMaster.AND.(.not.right%is_valid(.true.)))stop "single_dmrg_step error: right is not a valid block"
    !
    !> dimension of the incoming L/R BLOCKS
    m_left  = left%dim
    m_right = right%dim
    !
    !> START DMRG STEP:
    if(MpiMaster)call dmrg_graphic(iLabel,link=iLink)
    if(save_block)then
       if(MpiMaster)then
          if(save_all_blocks)then
             call left%save(suffix_dmrg('left',left%length,type)//".restart",gzip=.false.,include_omatrices=.false.)
             call right%save(suffix_dmrg('right',right%length,type)//".restart",gzip=.false.,include_omatrices=.false.)
          else
             call left%save(suffix_dmrg('left',type=type)//".restart",gzip=.false.,include_omatrices=.false.)
             call right%save(suffix_dmrg('right',type=type)//".restart",gzip=.false.,include_omatrices=.false.)
          endif
       endif
    endif
    if(MpiMaster)call start_timer()
    t0=t_start()
    !
    !
    !#################################
    !    Enlarge L/R BLOCKS: +1 DOT
    !#################################
    Lleft =left%length
    Lright=right%length
    call enlarge_block(left,dot(dot_growth_map(2*Lleft+1)),&
         label='left',link=iLink)
    call enlarge_block(right,dot(dot_growth_map(2*Lleft+2)),&
         label='right',link=iLink)
    !
    !#################################
    !    Build SUPER-BLOCK Sector
    !#################################
    m_eleft   = left%dim
    m_eright  = right%dim
    call sb_set_current_QN()    !contains current_L
    !
    !In DMRG_SUPERBLOCK:
    call sb_get_states()
    call sb_get_shares()
    call wf_build_trial(iLink)
    m_sb = size(sb_states)
    rdcd_sb_dim=m_sb
    full_sb_dim=m_eleft*m_eright
    !
    !#################################
    !      WRITE AND EXIT
    !#################################
    if(MpiMaster)then
       write(LOGfile,"(A,I12,12X,I12)")&
            "         Blocks Length               :",Lleft,Lright
       write(LOGfile,"(A,I12,12X,I12)")&
            "Enlarged Blocks Length               :",left%length,right%length
       write(LOGfile,"(A,I12,12X,I12)")&
            "Enlarged Blocks Dim                  :",m_eleft,m_eright
       write(LOGfile,"(A,"//str(size(current_target_QN))//"F24.15)")&
            "Target_QN                            :",current_target_QN
       if(allocated(target_qn_schedule))then
          write(LOGfile,"(A)")&
               "QN target rule                       : explicit schedule"
       else
          write(LOGfile,"(A,"//str(size(target_density))//"F24.15)")&
               "QN density per site                  :",target_density
          write(LOGfile,"(A,"//str(size(target_offset))//"F24.15)")&
               "QN total offset                      :",target_offset
       endif
       write(LOGfile,"(A,I12)")&
            "SuperBlock Length                    :",current_L
       write(LOGfile,"(A,3x,G24.15)")&
            "Total                                :",sum(current_target_QN)
       write(LOGfile,"(A,3x,G24.15)")&
            "Total/L                              :",sum(current_target_QN)/current_L
       write(LOGfile,"(A,3x,G24.15)")&
            "Total/L/Norb                         :",sum(current_target_QN)/current_L/Norb
       write(LOGfile,"(A,I12,A2,I12,A1,F10.5,A1)")&
            "SuperBlock Dimension  (tot)          :", &
            m_sb," (",m_eleft*m_eright,")",100*dble(m_sb)/m_eleft/m_eright,"%"
    endif
    !
    !#################################
    !       DIAG SUPER-BLOCK
    !#################################
    !In DMRG_SUPERBLOCK:
    call sb_diag()
    Ngs=get_gs_degeneracy()
    Nrdm=get_rdm_target_nstates()
    if(MpiMaster)then
      if(Ngs==size(gs_energy).AND.size(gs_energy)<size(sb_states))then
         write(LOGfile,*)"WARNING: all computed eigenstates belong to the ground-state manifold."
         write(LOGfile,"(A,I12)")&
               "         Computed states (LANC_NEIGEN)  :",size(gs_energy)
         write(LOGfile,"(A,ES24.15)")&
               "         GS_DEG_THRESHOLD               :",gs_deg_threshold
         write(LOGfile,*)"         The degeneracy may be larger: consider increasing LANC_NEIGEN."
      endif
    endif
    if(save_measure_state)then
      call sb_save_measure_state()
      if(MpiMaster)call sb_save_measure_blocks()
    endif
    !
    !
    if(MpiMaster)then
       write(LOGfile,*)"- - - - - - - - - - - - - - - - - - - - -"
       write(LOGfile,"(A,"//str(Lanc_Neigen)//"F24.15)")&
            "Energies/L                           :",gs_energy/current_L
       write(LOGfile,"(A,I12)")&
            "Ground-state degeneracy              :",Ngs
       write(LOGfile,"(A,ES24.15)")&
            "GS degeneracy threshold              :",gs_deg_threshold
       write(LOGfile,"(A,I12)")&
            "RDM target states                    :",Nrdm
       if(Ngs<size(gs_energy))write(LOGfile,"(A,ES24.15)")&
            "First non-GS splitting               :",gs_energy(Ngs+1)-gs_energy(1)
       write(LOGfile,*)"- - - - - - - - - - - - - - - - - - - - -"
    endif
    !
    !#################################
    !      BUILD/DIAG RDM
    !#################################
    !In DMRG_RDM:
    call sb_get_rdm()
    !
    !#################################
    !    Renormalize BLOCKS
    !#################################
    if(to_lower(type)=='i')then
       renormalize = left%length/=Ldmrg
    else
       renormalize=.not.((left%length==Ldmrg+1).AND.(iLabel==1))
    endif
    !
    if(renormalize )then
       call renormalize_block('left',m_rleft)
       call renormalize_block('right',m_rright)
       call wf_prepare_center(iLink)
       if(MpiMaster)write(LOGfile,"(A,I12,12X,I12,3X,A3,I6,4X,I6,A1)")&
            "Renormalized Blocks Dim              :",m_rleft,m_rright,"< (",m_left,m_right,")"
       if(MpiMaster)write(LOGfile,"(A,L12,12X,L12)")&
            "Truncating                           :",Mstates<=m_left,Mstates<=m_right
       if(MpiMaster)write(LOGfile,"(A,2ES24.15)")&
            "Truncation Errors                    :",truncation_error_left,truncation_error_right
    endif
    !
    !> STOP DMRG STEP:
    if(MpiMaster)call stop_timer("dmrg_step")
    if(MpiMaster)then
       call write_energy()
       call write_truncation()
       call write_entanglement()
    endif
    !
    t_dmrg_step=t_stop()
    call set_profile()
    !
    !Clean memory:
    call spHsb%free()
    call rho_left%free()
    call rho_right%free()
    !...
    return
  end subroutine step_dmrg

















  !##################################################################
  !            VALIDATE MODEL QUANTUM-NUMBER SHIFTS
  !                             &
  !              CHECKING + READING RESTART BLOCKS
  !##################################################################
  subroutine validate_model_dq(Hij)
#ifdef _CMPLX
    complex(8),dimension(:,:),intent(in) :: Hij
#else
    real(8),dimension(:,:),intent(in)    :: Hij
#endif
    integer                              :: ilat,qDim,ilink,Nlinks
    integer                              :: io,jo,iorb,jorb,ispin,jspin
    real(8),parameter                    :: dq_tol=100d0*epsilon(1d0)
    real(8),dimension(:),allocatable     :: dqH,dqP,dqOi,dqOj,dqRef
    character(len=1),dimension(2)        :: links=["n","p"]
    character(len=:),allocatable         :: site_type,reference_type
    character(len=:),allocatable         :: pkey,ikey,jkey,refkey
    !
    !Density and offset must have the same number of entries.
    !Each operator must also specify a QN change (dq) with that many entries.
    qDim=size(QN_density)
    if(qDim<=0)stop "validate_model_dq ERROR: empty QN_DENSITY"
    if(size(QN_offset)/=qDim)error stop "validate_model_dq ERROR: QN_OFFSET dimension mismatch"
    Nlinks=1;if(PBCdmrg)Nlinks=2
    reference_type=to_lower(str(dot(1)%type()))
    !
    do ilat=1,size(dot)
       if(.not.dot(ilat)%operators%is_valid(dim=dot(ilat)%Dim,qdim=qDim))&
            stop "validate_model_dq ERROR: invalid operator list or dq dimension"
       !
       if(.not.dot(ilat)%operators%has_key("H"))&
            stop "validate_model_dq ERROR: missing local H operator"
       !
       dqH=dot(ilat)%operators%dq(key="H")
       if(any(abs(dqH)>dq_tol))&
            stop "validate_model_dq ERROR: local H must have dq=0"
       !
       site_type=to_lower(str(dot(ilat)%type()))
       if(site_type/=reference_type)&
            stop "validate_model_dq ERROR: all sites must have the same type"
       !
       select case(site_type(1:1))
       case("s")
          !The implemented spin interaction is
          !Hij(1,1) Sz_L.Sz_R + Hij(2,2) S+_L.S-_R + H.c.
          do io=1,size(Hij,1)
             do jo=1,size(Hij,2)
               if(io/=jo.AND.Hij(io,jo)/=zero)&
                  stop "validate_model_dq ERROR: off-diagonal spin Hij is not implemented"
             enddo
          enddo
          !
          do ilink=1,Nlinks
             ikey="S"//dot(ilat)%okey(0,1,ilink=links(ilink))
             jkey="S"//dot(ilat)%okey(0,2,ilink=links(ilink))
             if(.not.dot(ilat)%operators%has_key(ikey))&
                  stop "validate_model_dq ERROR: missing Sz operator"
             if(.not.dot(ilat)%operators%has_key(jkey))&
                  stop "validate_model_dq ERROR: missing S+ operator"
             dqOi=dot(ilat)%operators%dq(key=ikey)
             dqOj=dot(ilat)%operators%dq(key=jkey)
             if(ilat>1)then
                refkey="S"//dot(1)%okey(0,1,ilink=links(ilink))
                dqRef=dot(1)%operators%dq(key=refkey)
                if(any(abs(dqOi-dqRef)>dq_tol))&
                     stop "validate_model_dq ERROR: inconsistent dq(Sz) across sites"
                refkey="S"//dot(1)%okey(0,2,ilink=links(ilink))
                dqRef=dot(1)%operators%dq(key=refkey)
                if(any(abs(dqOj-dqRef)>dq_tol))&
                     stop "validate_model_dq ERROR: inconsistent dq(S+) across sites"
             endif
             if(Hij(1,1)/=zero.AND.any(abs(2d0*dqOi)>dq_tol))&
                  stop "validate_model_dq ERROR: Sz_L.Sz_R has nonzero total dq"
          enddo
          !
          !
       case("f","e")
          do ilink=1,Nlinks
             pkey="P"//dot(ilat)%okey(0,0,ilink=links(ilink))
             if(.not.dot(ilat)%operators%has_key(pkey))&
                  stop "validate_model_dq ERROR: missing fermionic sign operator"
             dqP=dot(ilat)%operators%dq(key=pkey)
             if(any(abs(dqP)>dq_tol))&
                  stop "validate_model_dq ERROR: fermionic sign P must have dq=0"
             !
             do io=1,Nspin*Norb
                iorb = mod(io-1,Norb)+1
                ispin= (io-1)/Norb+1
                ikey = "C"//dot(ilat)%okey(iorb,ispin,ilink=links(ilink))
                if(.not.dot(ilat)%operators%has_key(ikey))&
                     stop "validate_model_dq ERROR: missing C operator"
                !
                dqOi=dot(ilat)%operators%dq(key=ikey)
                !
                !HopH is global, so every site must use the same QN convention.
                if(ilat>1)then
                   refkey="C"//dot(1)%okey(iorb,ispin,ilink=links(ilink))
                   if(.not.dot(1)%operators%has_key(refkey))&
                        stop "validate_model_dq ERROR: incompatible site operator lists"
                   dqRef=dot(1)%operators%dq(key=refkey)
                   if(any(abs(dqOi-dqRef)>dq_tol))&
                        stop "validate_model_dq ERROR: inconsistent dq(C) across sites"
                endif
                !
                do jo=1,Nspin*Norb
                   if(Hij(io,jo)==zero)cycle
                   jorb = mod(jo-1,Norb)+1
                   jspin= (jo-1)/Norb+1
                   jkey="C"//dot(ilat)%okey(jorb,jspin,ilink=links(ilink))
                   if(.not.dot(ilat)%operators%has_key(jkey))&
                        stop "validate_model_dq ERROR: missing C operator"
                   dqOj=dot(ilat)%operators%dq(key=jkey)
                   if(any(abs((-dqOi+dqP)+dqOj)>dq_tol))then
                      if(MpiMaster)write(LOGfile,*)&
                           "validate_model_dq: non-conserving HopH entry",io,jo,&
                           " on site",ilat," link ",links(ilink)
                      stop "validate_model_dq ERROR: HopH term has nonzero total dq"
                   endif
                enddo
             enddo
          enddo
       case default
          stop "validate_model_dq ERROR: unsupported site type"
       end select
    enddo
  end subroutine validate_model_dq




  subroutine load_default_restart_blocks()
    logical :: left_file,right_file
    character(len=:),allocatable :: left_suffix,right_suffix
    !
    left_suffix  = suffix_dmrg('left',type='i')//".restart"
    right_suffix = suffix_dmrg('right',type='i')//".restart"
    inquire(file=str(block_restart_file)//str(left_suffix),exist=left_file)
    inquire(file=str(block_restart_file)//str(right_suffix),exist=right_file)
    !
    if(left_file.and.right_file)then
       call left%load(str(left_suffix))
       call right%load(str(right_suffix))
       if(left%length/=right%length)stop "load_default_restart_blocks error: L.length != R.length"
    elseif(left_file.neqv.right_file)then
       if(MpiMaster)write(LOGfile,*)"init_DMRG WARNING: incomplete default block restart pair found; using fresh initial blocks."
    endif
  end subroutine load_default_restart_blocks













  !##################################################################
  !                 WRITE TO FILE
  !##################################################################


  !-----------------------------------------------------------------!
  ! Purpose: write energy to file
  !-----------------------------------------------------------------!
  subroutine write_energy()
    integer                   :: current_L
    integer                   :: Eunit
    current_L = left%length + right%length
    Eunit     = fopen("energyVSblock.length"//str(suffix),append=.true.)
    write(Eunit,*)left%length,gs_energy/current_L/Norb,right%length
    close(Eunit)
  end subroutine write_energy


  !-----------------------------------------------------------------!
  ! Purpose: write entanglement entropy to file
  !-----------------------------------------------------------------!
  subroutine write_truncation()
    integer                   :: current_L
    integer                   :: Eunit
    current_L = left%length + right%length
    Eunit     = fopen("truncationVSblock.length"//str(suffix),append=.true.)
    write(Eunit,*)left%length,&
         truncation_error_left/current_L/Norb,&
         truncation_error_right/current_L/Norb,right%length
    close(Eunit)
  end subroutine write_truncation


  !-----------------------------------------------------------------!
  ! Purpose: write entanglement entropy to file
  !Get 
  !    S= -\sum_qi \lambda_q(i)log \lambda_q(i) 
  !and  
  !    S= S_N + S_c
  !Given:
  !Pq = sum_i \lambda_q(i)
  !Sq = \sum_i \lambda_q(i)/P_q \log \lambda_q(i)/P_q
  !
  !S_N = -\sum_q P_q \log P_q
  !S_c = \sum_q P_q S_q
  !-----------------------------------------------------------------!
  subroutine write_entanglement()
    integer             :: Eunit,i,q
    real(8)             :: entropyL,entropyR,SnL,SnR,ScL,ScR 
    type(sparse_matrix) :: LeftQ,RightQ
    real(8)             :: epsi=1d-32,uno=1d0
    real(8),dimension(:),allocatable :: PLq,PRq,SLq,SRq,ovals
    !
    if(.not.rho_left%status().OR..not.rho_right%status())return
    !
    !Get S = - \sum_i \lambda_i \log \lambda_i
    entropyL = 0d0
    entropyR = 0d0
    do i=1,size(rho_left_evals)
       entropyL = entropyL-rho_left_evals(i)*log(rho_left_evals(i)+epsi)
    enddo
    do i=1,size(rho_right_evals)
       entropyR = entropyR-rho_right_evals(i)*log(rho_right_evals(i)+epsi)
    enddo
    Eunit     = fopen("SentropyVSblock.length"//str(suffix),append=.true.)
    write(Eunit,*)left%length,entropyL,entropyR,right%length
    close(Eunit)
    !
    !Get S_N and S_c
    LeftQ = rho_left%lambda()
    Eunit=fopen("LambdaQ_left"//str(suffix),append=.false.)
    do q=1,LeftQ%Nrow
      call append(PLq,sum(dble(LeftQ%row(q)%vals)))
      allocate(ovals ,source=dble(LeftQ%row(q)%vals)/PLq(q))
      call append(SLq,sum( ovals*log(ovals+epsi)))      
      deallocate(ovals)
      !Print \lambda_q(i)
      write(Eunit,*)q,LeftQ%row(q)%size
      do i=1,LeftQ%row(q)%size
         write(Eunit,*)LeftQ%row(q)%vals(i)
      enddo
    enddo
    close(Eunit)
    !
    !
    RightQ = rho_right%lambda()
    Eunit=fopen("LambdaQ_right"//str(suffix),append=.false.)
    do q=1,RightQ%Nrow
      call append(PRq,sum(dble(RightQ%row(q)%vals)))
      allocate(ovals ,source=dble(RightQ%row(q)%vals)/PRq(q))
      call append(SRq,sum( ovals*log(ovals+epsi)))
      deallocate(ovals)
      !Print \lambda_q(i)
      write(Eunit,*)"",q,RightQ%row(q)%size
      do i=1,RightQ%row(q)%size
         write(Eunit,*)RightQ%row(q)%vals(i)
      enddo
    enddo
    close(Eunit)
    !
    SnL   = -sum(PLq*log(PLq+epsi))  
    SnR   = -sum(PRq*log(PRq+epsi))
    ScL   = -sum(PLq*SLq)
    ScR   = -sum(PRq*SRq)
    Eunit = fopen("SN_ScVSblock.length"//str(suffix),append=.true.)
    write(Eunit,*)left%length,SnL,ScL,SnR,ScR,right%length
    close(Eunit)
  end subroutine write_entanglement

END MODULE DMRG_MAIN












! !##################################################################
! !              WORKHORSE: STEP DMRG 
! !##################################################################
! subroutine step_dmrg(label,isweep)
!   integer,optional                   :: label,isweep
!   integer                            :: iLabel
!   integer                            :: Mstates,j_
!   real(8)                            :: Estates,e_,err
!   integer                            :: m_sb,m_s,m_e
!   integer                            :: m_left,m_right,Nleft,Nright
!   integer                            :: isb,m_err(1),m_threshold
!   integer                            :: i,j,r,l,iqn,im,unit,current_L,istate,pos
!   integer,dimension(:),allocatable   :: left_map,right_map,sb_map
!   real(8),dimension(:),allocatable   :: sb_qn,qn
!   type(tbasis)                       :: left_basis,right_basis
!   type(sparse_matrix)                :: trRho_left,trRho_right


!   real(8),dimension(:),allocatable   :: El,Er
!   real(8),dimension(:,:),allocatable   :: Ml,Mr

!   !
!   iLabel=0;if(present(label))iLabel=label
!   Mstates=Mdmrg
!   Estates=Edmrg
!   if(present(isweep))then
!      if(isweep>Nsweep)stop "step_dmrg ERROR: isweep > Nsweep"
!      if(isweep<1)stop "step_dmrg ERROR: isweep < 1"
!      Mstates = Msweep(isweep)
!      Estates = Esweep(isweep)
!   endif
!   !
!   !Start DMRG step timer
!   call start_timer()
!   !
!   !
!   !Check if blocks are valid ones
!   if(.not.left%is_valid(.true.))stop "single_dmrg_step error: left is not a valid block"
!   if(.not.right%is_valid(.true.))stop "single_dmrg_step error: right is not a valid block"
!   !
!   !Enlarge the Blocks:
!   call start_timer()
!   write(LOGfile,"(A22,2I12)")"Blocks Length (L-R) = ",left%length,right%length
!   call enlarge_block(left,dot,grow='left')
!   call enlarge_block(right,dot,grow='right')
!   call stop_timer("Enlarge blocks")
!   !
!   print*,"Enl LEFT:"
!   call left%show(file="EnlLEFT_"//str(left%length)//".dat")
!   print*,"Enl RIGHT:"
!   call right%show(file="EnlRIGHT_"//str(right%length)//".dat")

!   m_left  = left%dim
!   m_right = right%dim
!   if(.not.left%is_valid())stop "dmrg_step error: enlarged_left is not a valid block"
!   if(.not.right%is_valid())stop "dmrg_step error: enlarged_right is not a valid block"


!   !#################################
!   !    Build SUPER-BLOCK Sector
!   !#################################
!   current_L         = left%length + right%length
!   current_target_QN = int(target_density*current_L) + target_offset
!   write(LOGfile,"(A22,I12)")"SuperBlock Length = ",current_L
!   write(LOGfile,"(A22,"//str(size(current_target_QN))//"F12.7)")"Target_QN = ",current_target_QN
!   write(LOGfile,"(A22,G12.7)")"Total         = ",sum(current_target_QN)
!   write(LOGfile,"(A22,G12.7)")"Filling       = ",sum(current_target_QN)/current_L
!   write(LOGfile,"(A22,G12.7)")"Filling/Norb  = ",sum(current_target_QN)/current_L/Norb
!   !
!   call sb_get_states()
!   !
!   m_sb = size(sb_states)
!   write(LOGfile,"(A,I12,I12))")&
!        "Enlarged Blocks dimensions           :",m_left,m_right  
!   write(LOGfile,"(A,I12,A1,I12,A1,F10.5,A1)")&
!        "SuperBlock Dimension  (tot)          :", &
!        m_sb,"(",m_left*m_right,")",100*dble(m_sb)/m_left/m_right,"%"



!   !#################################
!   !       DIAG SUPER-BLOCK
!   !#################################
!   call sb_diag()





!   !#################################
!   !      BUILD RHO and PSI
!   !#################################
!   call start_timer()
!   call rho_left%free()
!   call rho_right%free()
!   call psi_left%free()
!   call psi_right%free()
!   do isb=1,size(sb_sector)
!      sb_qn  = sb_sector%qn(index=isb) !this is really the Left qn
!      sb_map = sb_sector%map(index=isb)
!      Nleft  = size(left%sectors(1)%map(qn=sb_qn))
!      Nright = size(right%sectors(1)%map(qn=(current_target_qn - sb_qn)))
!      if(Nleft*Nright==0)cycle
!      !
!      print*,sb_qn,current_target_qn - sb_qn,Nleft,Nright,Nleft*Nright,size(sb_map)
!      qn = sb_qn
!      call rho_left%append(&
!           build_density_matrix(Nleft,Nright,gs_vector(:,1),sb_map,'left'),&
!           qn=qn,map=left%sectors(1)%map(qn=qn))
!      call psi_left%append(&
!           build_PsiMat(Nleft,Nright,gs_vector(:,1),sb_map,'left'),&
!           qn=qn,map=left%sectors(1)%map(qn=qn))
!      !
!      qn = current_target_qn-sb_qn
!      call rho_right%append(&
!           build_density_matrix(Nleft,Nright,gs_vector(:,1),sb_map,'right'),&
!           qn=qn,map=right%sectors(1)%map(qn=qn))
!      call psi_right%append(&
!           build_PsiMat(Nleft,Nright,gs_vector(:,1),sb_map,'right'),&
!           qn=qn,map=right%sectors(1)%map(qn=qn))
!   enddo
!   !
!   print*,"rho_Left:"
!   call rho_left%show(file="Rho_L_"//str(left%length)//".dat")

!   print*,"rho_Right"
!   call rho_right%show(file="Rho_R_"//str(right%length)//".dat")
!   !


!   !Build Truncated Density Matrices:
!   call rho_left%eigh(sort=.true.,reverse=.true.)
!   call rho_right%eigh(sort=.true.,reverse=.true.)
!   rho_left_evals  = rho_left%evals()
!   rho_right_evals = rho_right%evals()
!   !
!   if(Mstates/=0)then
!      m_s   = min(Mstates,m_left,size(rho_left_evals))
!      m_e   = min(Mstates,m_right,size(rho_right_evals))
!   elseif(Estates/=0d0)then
!      m_err = minloc(abs(1d0-cumulate(rho_left_evals)-Estates))
!      m_s   = m_err(1)
!      m_err = minloc(abs(1d0-cumulate(rho_right_evals)-Estates))
!      m_e   = m_err(1)
!   else
!      stop "Mdmrg=Edmrg=0 can not fix a threshold for the RDM"
!   endif
!   !
!   e_=rho_left_evals(m_s)
!   j_=m_s
!   do i=j_+1,size(rho_left_evals)
!      err=abs(rho_left_evals(i)-e_)/e_
!      if(err<=1d-1)m_s=m_s+1
!   enddo
!   e_=rho_right_evals(m_e)
!   j_=m_e
!   do i=j_+1,size(rho_right_evals)
!      err=abs(rho_right_evals(i)-e_)/e_
!      if(err<=1d-1)m_e=m_e+1
!   enddo
!   !
!   !
!   truncation_error_left  = 1d0 - sum(rho_left_evals(1:m_s))
!   truncation_error_right = 1d0 - sum(rho_right_evals(1:m_e))
!   !
!   !
!   print*,"Left_RhoEig"
!   call rho_left%show(file="EighRho_L_"//str(left%length)//".dat")
!   print*,"RIght_RhoEig"
!   call rho_right%show(file="EighRho_R_"//str(right%length)//".dat")

!   !>truncation-rotation matrices:
!   trRho_left  = rho_left%sparse(m_left,m_s)
!   trRho_right = rho_right%sparse(m_right,m_e)

!   print*,"Left_RhoTr"
!   call trRho_left%show(file="TrRho_L_"//str(left%length)//".dat")
!   print*,"Right_RhoTr"
!   call trRho_right%show(file="TrRho_R_"//str(right%length)//".dat")
!   !
!   !>Store all the rotation/truncation matrices:
!   call left%put_omat(str(left%length),trRho_left)
!   call right%put_omat(str(right%length),trRho_right)
!   !
!   !>Renormalize Blocks:
!   call left%renormalize(as_matrix(trRho_left))
!   call right%renormalize(as_matrix(trRho_right))
!   !
!   !>Prepare output and update basis state
!   do im=1,m_s
!      call left_basis%append( qn=rho_left%qn(m=im) )
!   enddo
!   do im=1,m_e
!      call right_basis%append( qn=rho_right%qn(m=im) )
!   enddo
!   call left%set_basis(basis=left_basis)
!   call right%set_basis(basis=right_basis)


!   print*,"Left_NewBasis"
!   call rho_left%show(file="NewBasis_L_"//str(left%length)//".dat")
!   print*,"RIght_NewBasis"
!   call rho_right%show(file="NewBasis_R_"//str(right%length)//".dat")

!   call stop_timer("Get Rho, U->Renormalize, Setup New Basis")
!   !
!   !
!   !
!   write(LOGfile,"(A,L12,12X,L12)")&
!        "Truncating                           :",Mstates<=m_left,Mstates<=m_right
!   write(LOGfile,"(A,I12,12X,I12)")&
!        "Truncation Dim                       :",m_s,m_e
!   write(LOGfile,"(A,2ES24.15)")&
!        "Truncation Errors                    :",truncation_error_left,truncation_error_right
!   select case(left%type())
!   case ("fermion","f")
!      write(LOGfile,"(A,"//str(Lanc_Neigen)//"F24.15)")&
!           "Energies/N                           :",gs_energy/sum(current_target_QN)
!   case ("spin","s")
!      write(LOGfile,"(A,"//str(Lanc_Neigen)//"F24.15)")&
!           "Energies/L                           :",gs_energy/current_L
!   end select
!   call stop_timer("dmrg_step")
!   call dmrg_graphic(iLabel)
!   !
!   !Clean memory:
!   if(allocated(left_map))deallocate(left_map)
!   if(allocated(right_map))deallocate(right_map)
!   if(allocated(sb_map))deallocate(sb_map)
!   if(allocated(sb_qn))deallocate(sb_qn)
!   if(allocated(qn))deallocate(qn)
!   call rho_left%free()
!   call rho_right%free()
!   call left_basis%free()
!   call right_basis%free()
!   call trRho_left%free()
!   call trRho_right%free()
!   call spHsb%free()
!   !
!   return
! end subroutine step_dmrg






! !##################################################################
! !              RESHAPE GROUND STATE AS MATRIX 
! !##################################################################
! function build_PsiMat(Nleft,Nright,psi,map,direction) result(psi_mat)
!   integer                            :: Nleft,Nright
!   real(8),dimension(:)               :: psi
!   integer,dimension(nleft*nright)       :: map
!   character(len=*)                   :: direction
!   real(8),dimension(:,:),allocatable :: psi_mat
!   if(allocated(psi_mat))deallocate(psi_mat)
!   select case(to_lower(str(direction)))
!   case ('left','l')
!      allocate(psi_mat(nleft,nright));psi_mat=zero
!      psi_mat = transpose(reshape(psi(map), [nright,nleft]))
!   case ('right','r')
!      allocate(psi_mat(nright,nleft));psi_mat=zero
!      psi_mat = reshape(psi(map), [nright,nleft])
!   end select
! end function build_psimat





!     call start_timer("Get Rho")
!     call rho_left%free()
!     call rho_right%free()
!     do isb=1,size(sb_sector)
!        sb_qn  = sb_sector%qn(index=isb)
!        sb_map = sb_sector%map(index=isb)
!        Nleft   = size(left%sectors(1)%map(qn=sb_qn))
!        Nright  = size(right%sectors(1)%map(qn=(current_target_qn - sb_qn)))
!        if(Nleft*Nright==0)cycle
!        !
!        qn = sb_qn
!        call rho_left%append(&
!             build_density_matrix(Nleft,Nright,gs_vector(:,1),sb_map,'left'),&
!             qn=qn,map=left%sectors(1)%map(qn=qn))
!        !
!        qn = current_target_qn-sb_qn
!        call rho_right%append(&
!             build_density_matrix(Nleft,Nright,gs_vector(:,1),sb_map,'right'),&
!             qn=qn,map=right%sectors(1)%map(qn=qn))
!     enddo
!     call stop_timer()
! #ifdef _DEBUG
!     write(LOGfile,*)"Show Rho_L/R:"
!     call rho_left%show(file="Rho_L_"//str(left%length)//".dat")
!     call rho_right%show(file="Rho_R_"//str(right%length)//".dat")
! #endif






! !##################################################################
! !              BUILD REDUCED DENSITY MATRIX 
! !##################################################################
! function build_density_matrix(Nleft,Nright,psi,map,direction) result(rho)
!   integer                            :: Nleft,Nright
!   real(8),dimension(:)               :: psi
!   integer,dimension(nleft*nright)    :: map
!   character(len=*)                   :: direction
!   real(8),dimension(:,:),allocatable :: rho
!   real(8),dimension(nleft,nright)    :: psi_tmp
!   integer                            :: il,ir,i
!   !
!   if(allocated(rho))deallocate(rho)
!   !
!   !psi_tmp = transpose(reshape(psi(map), [nright,nleft]))
!   do concurrent(il=1:Nleft,ir=1:Nright)
!      i = map(ir + (il-1)*Nright)
!      psi_tmp(il,ir) = psi(i)
!   enddo
!   !
!   select case(to_lower(str(direction)))
!   case ('left','l')
!      allocate(rho(nleft,nleft));rho=zero
!      rho  = matmul(psi_tmp,  (transpose(psi_tmp)) )
!   case ('right','r')
!      allocate(rho(nright,nright));rho=zero
!      rho  = matmul((transpose(psi_tmp)), psi_tmp  )
!   end select
! end function build_density_matrix








!        call start_timer("Diag Rho")
!        call rho_left%eigh(sort=.true.,reverse=.true.)
!        call rho_right%eigh(sort=.true.,reverse=.true.)
!        rho_left_evals  = rho_left%evals()
!        rho_right_evals = rho_right%evals()
!        call stop_timer()
!        !
!        call start_timer("Renormalize Blocks + Setup Basis")
!        !Build Truncated Density Matrices:
!        if(Mstates/=0)then
!           m_s = min(Mstates,m_left,size(rho_left_evals))
!           m_e = min(Mstates,m_right,size(rho_right_evals))       
!        elseif(Estates/=0d0)then
!           m_err = minloc(abs(1d0-cumulate(rho_left_evals)-Estates))
!           m_s   = m_err(1)
!           m_err = minloc(abs(1d0-cumulate(rho_right_evals)-Estates))
!           m_e   = m_err(1)
!        else
!           stop "Mdmrg=Edmrg=0 can not fix a threshold for the RDM"
!        endif
!        !
!        e_=rho_left_evals(m_s)
!        j_=m_s
!        do i=j_+1,size(rho_left_evals)
!           err=abs(rho_left_evals(i)-e_)/e_
!           if(err<=1d-1)m_s=m_s+1
!        enddo
!        e_=rho_right_evals(m_e)
!        j_=m_e
!        do i=j_+1,size(rho_right_evals)          
!           err=abs(rho_right_evals(i)-e_)/e_
!           if(err<=1d-1)m_e=m_e+1
!        enddo
!        !
!        truncation_error_left  = 1d0 - sum(rho_left_evals(1:m_s))
!        truncation_error_right = 1d0 - sum(rho_right_evals(1:m_e))
!        !
!        !>truncation-rotation matrices:
!        trRho_left  = rho_left%sparse(m_left,m_s)
!        trRho_right = rho_right%sparse(m_right,m_e)
!        !
!        !
!        !>Store all the rotation/truncation matrices:
!        call left%put_omat(str(left%length),trRho_left)
!        call right%put_omat(str(right%length),trRho_right)
!        !
!        !>Renormalize Blocks:
!        call left%renormalize(as_matrix(trRho_left))
!        call right%renormalize(as_matrix(trRho_right))
!        !
!        !>Prepare output and update basis state
!        do im=1,m_s
!           call left_basis%append( qn=rho_left%qn(m=im) )
!        enddo
!        do im=1,m_e
!           call right_basis%append( qn=rho_right%qn(m=im) )
!        enddo
!        call left%set_basis(basis=left_basis)
!        call right%set_basis(basis=right_basis)
!        !
! #ifdef _DEBUG
!        unit     = fopen("lambdas_L_"//str(left%length)//".dat")       
!        do i=1,m_s
!           write(unit,*)i,rho_left_evals(i),floor(log10(abs(rho_left_evals(i))))
!        enddo
!        write(unit,*)" "
!        do i=m_s+1,size(rho_left_evals)
!           write(unit,*)i,rho_left_evals(i),floor(log10(abs(rho_left_evals(i))))
!        enddo
!        close(unit)
!        !
!        unit     = fopen("lambdas_R_"//str(left%length)//".dat")       
!        do i=1,m_e
!           write(unit,*)i,rho_right_evals(i),floor(log10(abs(rho_right_evals(i))))
!        enddo
!        write(unit,*)" "
!        do i=m_s+1,size(rho_right_evals)
!           write(unit,*)i,rho_right_evals(i),floor(log10(abs(rho_right_evals(i))))
!        enddo
!        close(unit)
!        !
!        call trRho_left%show(file="TrRho_L_"//str(left%length)//".dat")
!        call trRho_right%show(file="TrRho_R_"//str(right%length)//".dat")
!        !
!        call rho_left%show(file="NewBasis_L_"//str(left%length)//".dat")
!        call rho_right%show(file="NewBasis_R_"//str(right%length)//".dat")
! #endif
!        !
!        call stop_timer()
!        write(LOGfile,"(A,2ES24.15)")"Truncation Errors                    :",&
!             truncation_error_left,truncation_error_right
!        call left_basis%free()
!        call right_basis%free()
!        call trRho_left%free()
!        call trRho_right%free()
!        call rho_left%free()
!        call rho_right%free()

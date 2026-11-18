MODULE DMRG_GLOBAL
  USE, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  USE SF_TIMER
  USE SF_FONTS
  USE SF_MISC
  USE SF_IOTOOLS
  USE SF_CONSTANTS
  USE SF_LINALG
  USE SF_SP_LINALG
  USE SF_ARRAYS
  USE INPUT_VARS
  USE AUX_FUNCS
  USE MATRIX_GRAPH
  USE MATRIX_SPARSE, id=>sp_eye
  USE MATRIX_BLOCKS
  USE TUPLE_BASIS
  USE LIST_OPERATORS
  USE LIST_OMATRICES
  USE LIST_SECTORS
  USE SITES
  USE BLOCKS
#ifdef _MPI
  USE MPI
  USE SF_MPI
#endif
  implicit none


  ! abstract interface
  !    function UserHconnect(left,right) 
  !      USE BLOCKS
  !      implicit none
  !      type(block)                          :: left
  !      type(block)                          :: right
  !      real(8),dimension(:,:),allocatable :: UserHconnect ![Nso,Nso]
  !    end function UserHconnect
  ! end interface
  ! procedure(UserHconnect),pointer,public  :: Hmodel=>null()
  ! !

#ifdef _CMPLX
  complex(8),dimension(:,:),allocatable :: HopH
#else
  real(8),dimension(:,:),allocatable    :: HopH
#endif




  abstract interface
     subroutine sparse_HxV(Nloc,v,Hv)
       integer                          :: Nloc
#ifdef _CMPLX
       complex(8),dimension(Nloc)       :: v
       complex(8),dimension(Nloc)       :: Hv
#else
       real(8),dimension(Nloc)          :: v
       real(8),dimension(Nloc)          :: Hv
#endif
     end subroutine sparse_HxV
  end interface
  procedure(sparse_HxV),pointer,public  :: spHtimesV_p=>null()



  type(sparse_matrix)                            :: spHsb
  !
  real(8)                                        :: truncation_error_left,truncation_error_right
  character(len=:),allocatable                   :: suffix
  real(8),dimension(:),allocatable               :: target_density,target_offset,current_target_QN
  real(8),dimension(:,:),allocatable             :: target_qn_schedule
  real(8),dimension(:),allocatable               :: target_site_min,target_site_max
  logical                                        :: target_uniform_bounds
  integer                                        :: current_L
  type(block)                                    :: init_left,init_right
  logical                                        :: init_called=.false.
	logical                                        :: dims_set=.false.
#ifdef _CMPLX
  complex(8),dimension(:,:),allocatable          :: gs_vector
#else
  real(8),dimension(:,:),allocatable             :: gs_vector
#endif
  real(8),dimension(:),allocatable               :: gs_energy
  logical                                        :: wf_trial_correlated=.false.
  integer                                        :: wf_trial_nvalid=0
  ! Predicted target vectors in the current superblock sector. Root owns them.
#ifdef _CMPLX
  complex(8),dimension(:,:),allocatable           :: wf_trial
#else
  real(8),dimension(:,:),allocatable              :: wf_trial
#endif
  real(8),dimension(:),allocatable               :: rho_left_evals
  real(8),dimension(:),allocatable               :: rho_right_evals
  type(blocks_matrix)                            :: psi_left
  type(blocks_matrix)                            :: psi_right
  type(blocks_matrix)                            :: rho_left
  type(blocks_matrix)                            :: rho_right
  !GLOBAL LEFT & RIGHT & DOT 
  type(block)                                    :: left,right
  type(site),dimension(:),allocatable            :: dot
  integer,dimension(:),allocatable               :: dot_growth_map
  !
  !SUPERBLOCK SHARED THINGS
  integer,dimension(:),allocatable               :: sb_states
  type(sectors_list)                             :: sb_sector
  !
  integer                                        :: Mstates
  real(8)                                        :: Estates
  !
  !Block to Global Map M and its inverse
  !b2g_Map: maps BLOCK indices/labels set during iDMRG construction TO GLOBAL indices 1...N
  !g2b_Map: maps GLOBAL indices TO BLOCK indices/labels as obtained during iDMRG construction
  ! e.g.
  ! PBC:  [7,5,3,1,2,4,6]
  !       [1,2,3,4,5,6,7]
  !
  ! OBC:  [1,2,3,4,5,6,7]
  !       [1,2,3,4,5,6,7]
  !
  ! maps:
  !
  !block index:           1 -> global index           4
  !block index:           2 -> global index           5
  !block index:           3 -> global index           3
  !block index:           4 -> global index           6
  !block index:           5 -> global index           2
  !block index:           6 -> global index           7
  !block index:           7 -> global index           1
  !
  !global index:           1 -> block index           7
  !global index:           2 -> block index           5
  !global index:           3 -> block index           3
  !global index:           4 -> block index           1
  !global index:           5 -> block index           2
  !global index:           6 -> block index           4
  !global index:           7 -> block index           6
  !
  integer,dimension(:),allocatable               :: b2gMap,g2bMap
  !
  integer,dimension(:),allocatable               :: Dls,Drs,Offset


  !Profiling stuff
  character(len=100)                             :: prof_file="dmrg_profile.out"
  real(8),allocatable,dimension(:)               :: prof_times
  character(len=32),allocatable,dimension(:)     :: prof_names
  !
  real(8)                                        :: t0,t1

  real(8)                                        :: t_dmrg_step      !_MAIN
  real(8)                                        :: t_enlarge_blocks !_CONNECT
  real(8)                                        :: t_connect_blocks !_CONNECT
  real(8)                                        :: t_sb_get_states  !_SUPERBLOCK
  real(8)                                        :: t_sb_diag        !_SUPERBLOCK
  real(8)                                        :: t_setup_sb_sparse!_SUPERBLOC_SETUP
  real(8)                                        :: t_setup_sb_direct!_SUPERBLOC_SETUP
  real(8)                                        :: t_hxv_sparse     !_SUPERBLOC_SETUP
  real(8)                                        :: t_hxv_direct     !_SUPERBLOC_SETUP
  !Optional MPI lazy H*v breakdown; transpose time includes synchronization.
  real(8)                                        :: t_hxv_filter,t_hxv_local,t_hxv_mpi
  logical                                        :: hxv_detail_active=.false.
  real(8)                                        :: t_hxv_1LxHR      !_SUPERBLOC_SETUP
  real(8)                                        :: t_hxv_HLx1R      !_SUPERBLOC_SETUP
  real(8)                                        :: t_hxv_AxB        !_SUPERBLOC_SETUP
  real(8)                                        :: t_hxv_B          !_SUPERBLOC_SETUP
  real(8)                                        :: t_hxv_A          !_SUPERBLOC_SETUP  
  real(8)                                        :: t_rdm_get        !_RDM
  real(8)                                        :: t_rdm_diag       !_RDM
  real(8)                                        :: t_rdm_renorm     !_RDM
  !
  real(8)                                        :: rdcd_sb_dim
  real(8)                                        :: full_sb_dim
  real(8)                                        :: t_a2av           !_GLOBAL
  real(8)                                        :: t_sctr           !_GLOBAL
  real(8)                                        :: t_gthr           !_GLOBAL
  real(8)                                        :: t_agthr          !_GLOBAL
  real(8)                                        :: kb_vecDim
  real(8)                                        :: kb_sent_a2av
  real(8)                                        :: kb_recv_a2av
  real(8)                                        :: kb_sent_sctr
  real(8)                                        :: kb_recv_sctr
  real(8)                                        :: kb_sent_gthr
  real(8)                                        :: kb_recv_gthr
  real(8)                                        :: kb_sent_agthr
  real(8)                                        :: kb_recv_agthr
  real(8)                                        :: kb_agthr_sb_states
  real(8)                                        :: kb_sb_setup_bcast
  !
  real(8)                                        :: D_kb_size
  real(8)                                        :: C_kb_size
  real(8)                                        :: I_kb_size  
  real(8)                                        :: DATA_kb_size
  !
  integer                                        :: NumOp





  !This is the internal Mpi Communicator and variables.
  !=========================================================
#ifdef _MPI
  integer                                        :: MpiComm_Global=MPI_COMM_NULL
  integer                                        :: MpiComm=MPI_COMM_NULL
#else
  integer                                        :: MpiComm_Global=0
  integer                                        :: MpiComm=0

#endif
  logical                                        :: MpiStatus=.false.
  logical                                        :: MpiMaster=.true.
  integer                                        :: MpiRank=0
  integer                                        :: MpiSize=1
  integer,allocatable,dimension(:)               :: mpiDls
  integer,allocatable,dimension(:)               :: mpiDrs
  integer,allocatable,dimension(:)               :: mpiDl,mpiDr
  integer,allocatable,dimension(:)               :: mpiOffset
  integer,allocatable,dimension(:)               :: mpiSBComm ! sub-communicators for each sb sector
  integer,allocatable,dimension(:)               :: mpiNactive ! number of active ranks in each sb sector








#ifdef _MPI
  interface scatter_vector_MPI
     module procedure  :: scatter_vector_MPI_v1
     module procedure  :: scatter_vector_MPI_v2
  end interface scatter_vector_MPI

  interface gather_vector_MPI
     module procedure  :: gather_vector_MPI_v1
     module procedure  :: gather_vector_MPI_v2
  end interface gather_vector_MPI

  public :: scatter_vector_MPI
  public :: gather_vector_MPI
  public :: allgather_vector_MPI
#endif


  !-> used in DMRG_MEASURE to perform H|gs>
  public :: sb2block_states


contains


  !Return the number of computed eigenstates belonging to the ground-state
  !manifold.  The comparison is always made with the lowest energy, avoiding
  !a chain of individually small level spacings from enlarging the manifold.
  function get_gs_degeneracy() result(Ngs)
    integer :: Ngs
    if(.not.allocated(gs_energy))&
         error stop "get_gs_degeneracy ERROR: gs_energy is not allocated"
    if(size(gs_energy)==0)&
         error stop "get_gs_degeneracy ERROR: gs_energy is empty"
    if(gs_deg_threshold<0d0)&
         error stop "get_gs_degeneracy ERROR: GS_DEG_THRESHOLD must be non-negative"
    !
    Ngs=count(abs(gs_energy-gs_energy(1))<=gs_deg_threshold)
    !
  end function get_gs_degeneracy


  ! Return the number of low-energy states used to construct the truncation
  ! RDM.  The complete ground-state manifold is always retained.  A positive
  ! RDM_TARGET_NSTATES requests at least that many computed states, while zero
  ! preserves the ground-manifold-only behavior.  If a small superblock has
  ! fewer states than requested, all available states are used.
  function get_rdm_target_nstates() result(Ntarget)
    integer :: Ntarget,Navailable,Nrequested
    !
    ! Validate the available eigensystem and select the target count.
    if(.not.allocated(gs_energy))&
         error stop "get_rdm_target_nstates ERROR: gs_energy is not allocated"
    if(size(gs_energy)==0)&
         error stop "get_rdm_target_nstates ERROR: gs_energy is empty"
    if(rdm_target_nstates<0)&
         error stop "get_rdm_target_nstates ERROR: target must be non-negative"
    Navailable=size(gs_energy)
    Nrequested=min(rdm_target_nstates,Navailable)
    Ntarget=max(get_gs_degeneracy(),Nrequested)
    !
  end function get_rdm_target_nstates


  !Initialize the target QNs, find the local limits, and check the final target.
  !Call after the sites are ready, before constructing blocks or loading a restart.
  subroutine setup_target_qn()
    integer             :: ilat,i,check,nchecks,length
    real(8),allocatable :: local_min(:),local_max(:),local_qn(:)
    real(8),allocatable :: requested(:),lower(:),upper(:),lattice_index(:)
    logical             :: unit_charge_grid,outside,off_lattice
    real(8),parameter   :: tol=1d-12
    !
    allocate(target_density, source=QN_density)
    allocate(target_offset, source=QN_offset)
    !Validate the explicit API before any early return from the physical-bounds
    !analysis below.  The table is indexed directly by superblock length.
    if(allocated(target_qn_schedule))then
       if(to_lower(DMRGtype)/="i")&
            error stop "init_dmrg ERROR: TargetQNs currently requires iDMRG"
       if(size(target_qn_schedule,1)/=size(target_density))&
            error stop "init_dmrg ERROR: TargetQNs first dimension must equal QNDIM"
       if(size(target_qn_schedule,2)/=fNlat)&
            error stop "init_dmrg ERROR: TargetQNs second dimension must equal fNlat"
       if(.not.all(ieee_is_finite(target_qn_schedule)))&
            error stop "init_dmrg ERROR: TargetQNs contains a non-finite value"
    endif
    !Find the smallest and largest QN allowed on each site.
    !Use all states of the original local basis, before DMRG truncation.
    !Examples for one site (one orbital for fermions):
    !  spin 1/2: Sz from -1/2 to +1/2;
    !  normal:   n_up and n_down each from 0 to 1;
    !  nonsu2:   n_up+n_down from 0 to 2;
    !  superc:   n_up-n_down from -1 to 1 (this equals 2*Sz).
    !If every site has the same limits, the limits for L sites are L times these.
    !Fields and interactions may differ between sites: only the QN limits matter.
    !If the limits differ, block length alone is not enough to find the totals.
    !In that case we leave the target unchanged and check it when building the SB.
    allocate(target_site_min(size(target_density)))
    allocate(target_site_max(size(target_density)))
    !Start from large values; the scan below replaces them with the actual limits.
    target_site_min= huge(1d0)
    target_site_max=-huge(1d0)
    target_uniform_bounds=.true.
    unit_charge_grid=.true.
    allocate(local_min(size(target_density)))
    allocate(local_max(size(target_density)))
    do ilat=1,size(dot)
       local_min= huge(1d0)
       local_max=-huge(1d0)
       do i=1,size(dot(ilat)%sectors(1))
          local_qn =dot(ilat)%sectors(1)%qn(index=i)
          local_min=min(local_min,local_qn)
          local_max=max(local_max,local_qn)
       enddo
       !Check that QNs change in steps of one and no combinations are missing.
       !For normal fermions the four combinations are (0,0), (1,0), (0,1), (1,1).
       !For spin 1/2 the values are -1/2 and +1/2: their difference is also one.
       !With these bases we can check the allowed total QNs before running DMRG.
       !For a custom basis with missing combinations, the SB check is still needed.
       do i=1,size(dot(ilat)%sectors(1))
          local_qn=dot(ilat)%sectors(1)%qn(index=i)-local_min
          if(any(abs(local_qn-anint(local_qn))>1d-12))unit_charge_grid=.false.
       enddo
       if(abs(product(local_max-local_min+1d0)-dble(size(dot(ilat)%sectors(1))))>1d-12)&
            unit_charge_grid=.false.
       if(ilat==1)then
          target_site_min=local_min
          target_site_max=local_max
       else
          !Ignore differences smaller than 1d-12 when comparing site limits.
          !This tolerance does not change how INT(L*rho) is calculated.
          if(any(abs(local_min-target_site_min)>1d-12).or.&
             any(abs(local_max-target_site_max)>1d-12))target_uniform_bounds=.false.
       endif
    enddo
    !Check the final target now, before loading a restart or starting DMRG.
    !The check uses INT(L*rho)+offset. An approximate density is fine:
    !rho=1/3 does not require L to be a multiple of three.
    !
    !With equal site limits, check that the final target lies between L*q_min
    !and L*q_max. For the standard bases, also check that it is an allowed QN.
    !For example, electron numbers must be integers; three spin-1/2 sites
    !can have Sz=1/2, but not Sz=0.
    if(.not.target_uniform_bounds)then
       if(MpiMaster)write(LOGfile,*)&
            "Final QN precheck unavailable for mixed local charge bounds; SB construction checks the sector."
       return
    endif
    nchecks=1
    !An explicit schedule is currently supported by iDMRG and supplies one
    !target for each physical length.  Check every even length reached by the
    !symmetric warm-up, from the first four-site superblock to the final one.
    if(allocated(target_qn_schedule))then
       nchecks=(fNlat-2)/2
    !Growth reaches 2*Ldmrg sites. The current finite algorithm adds one site
    !to each block during a sweep, so also check the target at 2*Ldmrg+2.
    elseif(to_lower(DMRGtype)=="f")then
       nchecks=2
    endif
    do check=1,nchecks
       if(allocated(target_qn_schedule))then
          length=2+2*check
          requested=target_qn_schedule(:,length)
       else
          length=2*Ldmrg+2*(check-1)
          if(any(abs(target_density)>dble(huge(0))/dble(length)))&
               error stop "init_dmrg ERROR: final QN density exceeds integer conversion range"
          requested=dble(int(length*target_density))+target_offset
       endif
       lower=length*target_site_min
       upper=length*target_site_max
       outside=any(requested<lower-tol).or.any(requested>upper+tol)
       off_lattice=.false.
       if(unit_charge_grid)then
          !Starting from the smallest total QN, allowed values increase by one.
          !Thus requested-lower must be an integer. This also checks spin parity.
          lattice_index=requested-lower
          off_lattice=any(abs(lattice_index-anint(lattice_index))>tol)
       endif
       if(outside.or.off_lattice)then
          if(MpiMaster)then
             write(LOGfile,*)"Final QN precheck failed at length:",length
             write(LOGfile,*)"Requested target:",requested
             write(LOGfile,*)"Physical lower/upper bounds:",lower,upper
             if(allocated(target_qn_schedule))then
                write(LOGfile,*)"Target rule: explicit TargetQNs schedule"
             else
                write(LOGfile,*)"Density:",target_density," offset:",target_offset
             endif
          endif
          if(outside)error stop "init_dmrg ERROR: final QN target outside physical bounds"
          error stop "init_dmrg ERROR: final QN target off charge lattice"
       endif
    enddo
    if(.not.unit_charge_grid.and.MpiMaster)write(LOGfile,*)&
         "Final QN bounds checked; custom local charge constraints remain checked by SB construction."
  end subroutine setup_target_qn



  



  


  !##################################################################
  !              RETURN LEFT.states or RIGHT.states
  !              contributing to the SUPERBLOCK with
  !              a given QN
  !. sb_sector: inherited from VARS_GLOBAL
  !##################################################################
  function sb2block_states(q,label) result(states)
    real(8),dimension(:)             :: q
    character(len=*)                 :: label
    integer,dimension(:),allocatable :: tmp,states,sb_map
    integer                          :: i,istate,l,r,isb,m,Rdim
    !
    if(.not.associated(sb_sector%root))&
        stop "sb2block_states error: sb_sector is not allocated"
    !
    if(allocated(states))deallocate(states)
    !
    !> get the map from the QN of the sector:
    sb_map = sb_sector%map(qn=q)
    !
    !> left,right, sb_sector and sb_states have to be known at this time:
    ! add a check
#ifdef _MPI
    if(MpiStatus)then
      if(MpiMaster)rDim=right%Dim
      call Bcast_MPI(MpiComm,rDim)
    else
      rDim=right%Dim
    endif
#else
    rDim=right%Dim
#endif
    allocate(tmp(size(sb_map)))
    select case(to_lower(str(label)))
    case("left","l","sys","s")
      do i=1,size(sb_map)
          istate = sb_states(sb_map(i))
          l = (istate-1)/rDim+1
          tmp(i) = l
      enddo
    case("right","r","env","e")
      do i=1,size(sb_map)
          istate = sb_states(sb_map(i))
          r = mod(istate,rDim);if(r==0)r=rDim
          tmp(i)=r
      enddo
    end select
    allocate(states, source=uniq(tmp))
    deallocate(tmp)
  end function sb2block_states








  !##################################################################
  !##################################################################
  !                   MPI AUX FUNCTIONS
  !##################################################################
  !##################################################################
  subroutine dmrg_set_MpiComm()
#ifdef _MPI
    integer :: ierr
    integer :: typesize
    MpiComm_Global = MPI_COMM_WORLD
    MpiComm        = MPI_COMM_WORLD
    MpiStatus      = .true.
    MpiSize        = get_Size_MPI(MpiComm_Global)
    MpiRank        = get_Rank_MPI(MpiComm_Global)
    MpiMaster      = get_Master_MPI(MpiComm_Global)
    !
    !Returns the byte dimension for a single element of MPI_DOUBLE_PRECISION/COMPLEX type
    call MPI_Type_size(MPI_DOUBLE_COMPLEX, typesize, ierr);C_kb_size =dble(typesize)/1024d0
    call MPI_Type_size(MPI_DOUBLE_PRECISION,typesize,ierr);D_kb_size =dble(typesize)/1024d0
    call MPI_Type_size(MPI_INTEGER, typesize, ierr)       ;I_kb_size =dble(typesize)/1024d0
#ifdef _CMPLX
    DATA_kb_size=C_kb_size
#else
    DATA_kb_size=D_kb_size
#endif
#ifdef _DEBUG
    if(MpiMaster)write(Logfile,*)"DEBUG: dmrg_set_MpiComm - setting MPI comm"
#endif
#endif
  end subroutine dmrg_set_MpiComm

  subroutine dmrg_del_MpiComm()
#ifdef _MPI    
    MpiComm_Global = MPI_UNDEFINED
    MpiComm        = MPI_UNDEFINED
    MpiStatus      = .false.
    MpiSize        = 1
    MpiRank        = 0
#ifdef _DEBUG
    if(MpiMaster)write(Logfile,*)"DEBUG: dmrg_del_MpiComm - deleting MPI comm"
#endif
    MpiMaster      = .true.
#endif
  end subroutine dmrg_del_MpiComm



  !##################################################################
  !##################################################################
  !              MPI AUXILIARY FUNCTIONS
  !##################################################################
  !##################################################################
  !
  !####################################################################
  !               ALL-2-ALL-V VECTOR MPI TRANSPOSITION 
  !####################################################################
#ifdef _MPI
  subroutine vector_transpose_MPI(nrow,qcol,a,ncol,qrow,b,sub_comm)
    ! Transpose a distributed Nrow-by-Ncol matrix between two layouts.
    !
    ! On input, each rank owns A(Nrow,Qcol), where Qcol is its contiguous
    ! block of columns. On output, the same rank owns B(Ncol,Qrow), its
    ! contiguous block of rows in the transposed matrix. The active sector
    ! communicator contains the first active global ranks in global order.
    ! This routine is collective on Sub_comm; a null communicator is a no-op.
    ! The global dimensions and local extents must match the standard
    ! block distribution over MpiSize ranks.
    integer,intent(in)                  :: nrow,qcol,ncol,qrow,sub_comm
#ifdef _CMPLX
    complex(8),intent(in)               :: a(nrow,qcol)
    complex(8),intent(out)              :: b(ncol,qrow)
    complex(8),allocatable             :: sendbuf(:),recvbuf(:)
#else
    real(8),intent(in)                  :: a(nrow,qcol)
    real(8),intent(out)                 :: b(ncol,qrow)
    real(8),allocatable                :: sendbuf(:),recvbuf(:)
#endif
    integer,allocatable                 :: send_counts(:),send_offset(:)
    integer,allocatable                 :: recv_counts(:),recv_offset(:)
    integer                             :: comm_size,comm_rank,ierr
    integer                             :: irank,nrows,ncols,row_first,col_first
    integer                             :: ilocal,jlocal,first,last
    !
    if(sub_comm==MPI_COMM_NULL)return
    call MPI_Comm_size(sub_comm,comm_size,ierr)
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Comm_size failed"
    call MPI_Comm_rank(sub_comm,comm_rank,ierr)
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Comm_rank failed"
    if(comm_rank/=MpiRank)error stop "vector_transpose_MPI: unexpected sector rank order"
    if(qcol/=ncol/MpiSize+merge(1,0,comm_rank<mod(ncol,MpiSize)))&
         error stop "vector_transpose_MPI: wrong local column count"
    if(qrow/=nrow/MpiSize+merge(1,0,comm_rank<mod(nrow,MpiSize)))&
         error stop "vector_transpose_MPI: wrong local row count"
    !
    allocate(send_counts(0:comm_size-1),send_offset(0:comm_size-1))
    allocate(recv_counts(0:comm_size-1),recv_offset(0:comm_size-1))
    do irank=0,comm_size-1
       nrows=nrow/MpiSize+merge(1,0,irank<mod(nrow,MpiSize))
       ncols=ncol/MpiSize+merge(1,0,irank<mod(ncol,MpiSize))
       send_counts(irank)=nrows*qcol
       recv_counts(irank)=qrow*ncols
    enddo
    send_offset(0)=0
    recv_offset(0)=0
    do irank=1,comm_size-1
       send_offset(irank)=send_offset(irank-1)+send_counts(irank-1)
       recv_offset(irank)=recv_offset(irank-1)+recv_counts(irank-1)
    enddo
    if(sum(send_counts)/=nrow*qcol.or.sum(recv_counts)/=ncol*qrow)&
         error stop "vector_transpose_MPI: incomplete active communicator"
    ! MPI permits zero counts but some implementations still inspect buffers.
    allocate(sendbuf(max(1,nrow*qcol)),recvbuf(max(1,ncol*qrow)))
    ! Group all local columns by destination rank.  Within a destination,
    ! keep the original column order and the contiguous row block order.
    row_first=1
    do irank=0,comm_size-1
       nrows=nrow/MpiSize+merge(1,0,irank<mod(nrow,MpiSize))
       do jlocal=1,qcol
          first=send_offset(irank)+(jlocal-1)*nrows+1
          last=first+nrows-1
          if(nrows>0)sendbuf(first:last)=a(row_first:row_first+nrows-1,jlocal)
       enddo
       row_first=row_first+nrows
    enddo
    ! A single collective replaces one count exchange and one data exchange
    ! per possible local column in the legacy implementation.
    t0=t_start()
#ifdef _CMPLX
    call MPI_Alltoallv(sendbuf,send_counts,send_offset,MPI_DOUBLE_COMPLEX,&
         recvbuf,recv_counts,recv_offset,MPI_DOUBLE_COMPLEX,sub_comm,ierr)
#else
    call MPI_Alltoallv(sendbuf,send_counts,send_offset,MPI_DOUBLE_PRECISION,&
         recvbuf,recv_counts,recv_offset,MPI_DOUBLE_PRECISION,sub_comm,ierr)
#endif
    t_a2av=t_a2av+t_stop()
    if(ierr/=MPI_SUCCESS)error stop "vector_transpose_MPI: MPI_Alltoallv failed"
    ! Each source contributes its contiguous columns, with qrow elements per
    ! column.  Unpack directly into the transposed local output layout.
    col_first=1
    do irank=0,comm_size-1
       ncols=ncol/MpiSize+merge(1,0,irank<mod(ncol,MpiSize))
       do jlocal=1,ncols
          first=recv_offset(irank)+(jlocal-1)*qrow
          do ilocal=1,qrow
             b(col_first+jlocal-1,ilocal)=recvbuf(first+ilocal)
          enddo
       enddo
       col_first=col_first+ncols
    enddo
    kb_sent_a2av=kb_sent_a2av+sum(send_counts)*DATA_kb_size
    kb_recv_a2av=kb_recv_a2av+sum(recv_counts)*DATA_kb_size
  end subroutine vector_transpose_MPI
  !
  subroutine local_transpose(mat,nrow,ncol)
    integer                         :: nrow,ncol
#ifdef _CMPLX
    complex(8),dimension(Nrow,Ncol) :: mat
#else
    real(8),dimension(Nrow,Ncol)    :: mat
#endif
    mat = transpose(reshape(mat,[Ncol,Nrow]))
  end subroutine local_transpose
  !=========================================================








  !! Scatter V into the arrays Vloc on each thread: sum_threads(size(Vloc)) must be equal to size(v)
  subroutine scatter_vector_MPI_v1(MpiComm,v,vloc)
    integer                          :: MpiComm
#ifdef _CMPLX
    complex(8),dimension(:)          :: v    !size[N]
    complex(8),dimension(:)          :: vloc !size[Nloc]
#else
    real(8),dimension(:)             :: v    !size[N]
    real(8),dimension(:)             :: vloc !size[Nloc]
#endif
    integer                          :: i,k,irank,Nloc,N
    integer                          :: v_start,v_end,vloc_start,vloc_end
    integer,dimension(:),allocatable :: pCounts,pOffset
    integer                          :: MpiSize,MpiIerr
    logical                          :: MpiMaster
    !
#ifdef _DEBUG
    if(MpiMaster.AND.verbose>4)write(Logfile,*)"DEBUG: d_scatter_vector_MPI: scatter v into vloc"
#endif
    !
    if( MpiComm == MPI_UNDEFINED .OR. MpiComm == Mpi_Comm_Null )return
    ! stop "scatter_vector_MPI error: MpiComm == MPI_UNDEFINED"
    !
    MpiSize   = get_size_MPI(MpiComm)
    MpiMaster = get_master_MPI(MpiComm)
    !
    Nloc = size(Vloc)
    N = 0
    call AllReduce_MPI(MpiComm,Nloc,N)
    if(MpiMaster.AND.N /= size(V)) stop "scatter_vector_MPI error: size(V) != Mpi_Allreduce(Nloc)"
    !
    allocate(pCounts(0:MpiSize-1)) ; pCounts=0
    allocate(pOffset(0:MpiSize-1)) ; pOffset=0
    !
    Vloc=0d0
    do k=1,size(sb_sector)
       !
       !Get Counts;
       pCounts=0
       pOffset=0
       call MPI_AllGather(mpiDl(k),1,MPI_INTEGER,pCounts,1,MPI_INTEGER,MpiComm,MpiIerr)
       kb_recv_sctr = kb_recv_sctr + sum(pCounts)*DATA_kb_size
       !
       !Get Offset:
       pOffset(0)=0
       do i=1,MpiSize-1
          pOffset(i) = pOffset(i-1) + pCounts(i-1)
       enddo
       !
       if(MpiMaster)then
          v_start = 1 + Offset(k)
          v_end = Drs(k)*Dls(k)+OffSet(k)
       else
          v_start = 1
          v_end = 1
       endif
       !
       vloc_start = 1 + mpiOffset(k)
       vloc_end   = mpiDl(k)+mpiOffSet(k)
       !
       t0=t_start()
#ifdef _CMPLX
       call MPI_Scatterv(V(v_start:v_end),pCounts,pOffset,MPI_DOUBLE_COMPLEX,&
            Vloc(vloc_start:vloc_end),mpiDl(k),MPI_DOUBLE_COMPLEX,0,MpiComm,MpiIerr)
#else
       call MPI_Scatterv(V(v_start:v_end),pCounts,pOffset,MPI_DOUBLE_PRECISION,&
            Vloc(vloc_start:vloc_end),mpiDl(k),MPI_DOUBLE_PRECISION,0,MpiComm,MpiIerr)
#endif
       t_sctr=t_sctr+t_stop()
    enddo
    !
    ! call Sum_MPI(MpiComm,kb_recv_sctr)
    ! call Max_MPI(MpiCOmm,t_sctr)
    kb_sent_sctr=kb_recv_sctr
    !
    return
  end subroutine scatter_vector_MPI_v1

  subroutine scatter_vector_MPI_v2(MpiComm,v,vloc)
    integer                   :: MpiComm
#ifdef _CMPLX
    complex(8),dimension(:,:) :: v    !size[N,Neigen]
    complex(8),dimension(:,:) :: vloc !size[Nloc,Neigen]
#else
    real(8),dimension(:,:)    :: v    !size[N,Neigen]
    real(8),dimension(:,:)    :: vloc !size[Nloc,Neigen]
#endif
    integer                   :: N,Nloc,Neigen,i
    !
#ifdef _DEBUG
    if(MpiMaster.AND.verbose>4)write(Logfile,*)"DEBUG scatter_vector_MPI: scatter many v"
#endif
    N      = size(v,1)
    Nloc   = size(vloc,1)
    Neigen = size(vloc,2)
    if( size(v,2) < Neigen ) stop "scatter_vector_MPI error: size(v,2) < Neigen"
    !
    do i=1,Neigen
       call scatter_vector_MPI_v1(MpiComm,v(:,i),vloc(:,i))
    end do
    !
    return
  end subroutine scatter_vector_MPI_v2



  !! gather Vloc on each thread into the array V: sum_threads(size(Vloc)) must be equal to size(v)
  subroutine gather_vector_MPI_v1(MpiComm,vloc,v)
    integer                          :: MpiComm
#ifdef _CMPLX
    complex(8),dimension(:)          :: vloc !size[Nloc]
    complex(8),dimension(:)          :: v    !size[N]
#else
    real(8),dimension(:)             :: vloc !size[Nloc]
    real(8),dimension(:)             :: v    !size[N]
#endif
    integer                          :: i,k,irank,Nloc,N
    integer                          :: v_start,v_end,vloc_start,vloc_end
    integer,dimension(:),allocatable :: pCounts,pOffset
    integer                          :: MpiSize,MpiIerr
    logical                          :: MpiMaster
    !
#ifdef _DEBUG
    if(MpiMaster.AND.verbose>4)write(Logfile,*)"DEBUG d_gather_basis_MPI: gather  v"
#endif
    !
    if(  MpiComm == MPI_UNDEFINED .OR. MpiComm == Mpi_Comm_Null ) return
    !stop "gather_vector_MPI error: MpiComm == MPI_UNDEFINED"
    !
    MpiSize   = get_size_MPI(MpiComm)
    MpiMaster = get_master_MPI(MpiComm)
    !
    Nloc = size(Vloc)
    N = 0
    call AllReduce_MPI(MpiComm,Nloc,N)
    if(MpiMaster.AND.N /= size(V)) stop "gather_vector_MPI error: size(V) != Mpi_Allreduce(Nloc)"
    !
    allocate(pCounts(0:MpiSize-1)) ; pCounts=0
    allocate(pOffset(0:MpiSize-1)) ; pOffset=0
    !
    V = 0d0
    do k=1,size(sb_sector)
       !
       !Get Counts;
       pCounts=0
       pOffset=0
       call MPI_AllGather(mpiDl(k),1,MPI_INTEGER,pCounts,1,MPI_INTEGER,MpiComm,MpiIerr)
       kb_sent_gthr = kb_sent_gthr + sum(pCounts)*DATA_kb_size
       !
       !Get Offset:
       pOffset(0)=0
       do i=1,MpiSize-1
          pOffset(i) = pOffset(i-1) + pCounts(i-1)
       enddo
       !
       vloc_start = 1 + mpiOffset(k)
       vloc_end   = mpiDl(k)+mpiOffSet(k)
       !
       if(MpiMaster)then
          v_start = 1 + Offset(k)
          v_end = Drs(k)*Dls(k)+OffSet(k)
       else
          v_start = 1
          v_end = 1
       endif
       !
       t0=t_start()
#ifdef _CMPLX
       call MPI_Gatherv(Vloc(vloc_start:vloc_end),mpiDl(k),MPI_DOUBLE_COMPLEX,&
            V(v_start:v_end),pCounts,pOffset,MPI_DOUBLE_COMPLEX,0,MpiComm,MpiIerr)
#else
       call MPI_Gatherv(Vloc(vloc_start:vloc_end),mpiDl(k),MPI_DOUBLE_PRECISION,&
            V(v_start:v_end),pCounts,pOffset,MPI_DOUBLE_PRECISION,0,MpiComm,MpiIerr)
#endif
       t_gthr=t_gthr+t_stop()
    enddo
    !
    ! call Sum_MPI(MpiComm,kb_sent_gthr)
    ! call Max_MPI(MpiComm,t_gthr)
    kb_recv_gthr=kb_sent_gthr
    return
  end subroutine gather_vector_MPI_v1

  subroutine gather_vector_MPI_v2(MpiComm,vloc,v)
    integer                   :: MpiComm
#ifdef _CMPLX
    complex(8),dimension(:,:) :: vloc !size[Nloc,Neigen]
    complex(8),dimension(:,:) :: v    !size[N,Neigen]
#else
    real(8),dimension(:,:)    :: vloc !size[Nloc,Neigen]
    real(8),dimension(:,:)    :: v    !size[N,Neigen]
#endif
    integer                   :: N,Nloc,Neigen,i
    !
#ifdef _DEBUG
    if(MpiMaster.AND.verbose>4)write(Logfile,*)"DEBUG gather_vector_MPI: gather many v"
#endif
    N      = size(v,1)
    Nloc   = size(vloc,1)
    Neigen = size(vloc,2)
    if( size(v,2) < Neigen ) stop "gather_vector_MPI error: size(v,2) < Neigen"
    !
    do i=1,Neigen
       call gather_vector_MPI_v1(MpiComm,vloc(:,i),v(:,i))
    end do
    !
    return
  end subroutine gather_vector_MPI_v2




  !! AllGather Vloc on each thread into the array V: sum_threads(size(Vloc)) must be equal to size(v)
  subroutine allgather_vector_MPI(MpiComm,vloc,v)
    integer                          :: MpiComm
#ifdef _CMPLX
    complex(8),dimension(:)          :: vloc !size[Nloc]
    complex(8),dimension(:)          :: v    !size[N]
#else
    real(8),dimension(:)             :: vloc !size[Nloc]
    real(8),dimension(:)             :: v    !size[N]
#endif
    integer                          :: i,k,irank,Nloc,N
    integer                          :: v_start,v_end,vloc_start,vloc_end
    integer,dimension(:),allocatable :: pCounts,pOffset
    integer                          :: MpiSize,MpiIerr
    logical                          :: MpiMaster
    !
#ifdef _DEBUG
    if(MpiMaster.AND.verbose>4)write(Logfile,*)"DEBUG d_allgather_basis_MPI: allgather v"
#endif
    !
    if(  MpiComm == MPI_UNDEFINED .OR. MpiComm == Mpi_Comm_Null ) return
    ! stop "gather_vector_MPI error: MpiComm == MPI_UNDEFINED"
    !
    MpiSize   = get_size_MPI(MpiComm)
    MpiMaster = get_master_MPI(MpiComm)
    !
    Nloc = size(Vloc)
    N    = 0
    call AllReduce_MPI(MpiComm,Nloc,N)
    if(MpiMaster.AND.N /= size(V)) stop "allgather_vector_MPI error: size(V) != Mpi_Allreduce(Nloc)"
    !
    allocate(pCounts(0:MpiSize-1)) ; pCounts=0
    allocate(pOffset(0:MpiSize-1)) ; pOffset=0
    !
    V = 0d0
    do k=1,size(sb_sector)
       !
       !Get Counts;
       pCounts=0
       pOffset=0
       call MPI_AllGather(mpiDl(k),1,MPI_INTEGER,pCounts,1,MPI_INTEGER,MpiComm,MpiIerr)
       kb_recv_agthr = kb_recv_agthr + sum(pCounts)*DATA_kb_size
       !
       !Get Offset:
       pOffset(0)=0
       do i=1,MpiSize-1
          pOffset(i) = pOffset(i-1) + pCounts(i-1)
       enddo
       !
       vloc_start = 1 + mpiOffset(k)
       vloc_end   = mpiDl(k)+mpiOffSet(k)
       !
       v_start = 1 + Offset(k)
       v_end = Drs(k)*Dls(k)+OffSet(k)
       !
       t0 = t_start()
#ifdef _CMPLX
       call MPI_AllGatherv(Vloc(vloc_start:vloc_end),mpiDl(k),MPI_DOUBLE_COMPLEX,&
            V(v_start:v_end),pCounts,pOffset,MPI_DOUBLE_COMPLEX,MpiComm,MpiIerr)
#else
       call MPI_AllGatherv(Vloc(vloc_start:vloc_end),mpiDl(k),MPI_DOUBLE_PRECISION,&
            V(v_start:v_end),pCounts,pOffset,MPI_DOUBLE_PRECISION,MpiComm,MpiIerr)
#endif
       t_agthr=t_agthr+t_stop()
    enddo
    !
    return
  end subroutine allgather_vector_MPI

#endif









  !##################################################################
  !##################################################################
  !                   PROFILE AUX FUNCTIONS
  !##################################################################
  !##################################################################
  subroutine reset_profile()
    !
    t0                = 0d0
    t1                = 0d0
    t_a2av            = 0d0 !_GLOBAL
    t_sctr            = 0d0 !_GLOBAL
    t_gthr            = 0d0 !_GLOBAL
    t_agthr           = 0d0 !_GLOBAL
    t_dmrg_step       = 0d0 !_MAIN
    t_enlarge_blocks  = 0d0 !_CONNECT
    t_connect_blocks  = 0d0 !_CONNECT
    t_sb_get_states   = 0d0 !_SUPERBLOCK
    t_sb_diag         = 0d0 !_SUPERBLOCK
    t_setup_sb_sparse = 0d0 !_SUPERBLOC_SETUP
    t_setup_sb_direct = 0d0 !_SUPERBLOC_SETUP
    t_hxv_direct      = 0d0 !_SUPERBLOC_SETUP
    t_hxv_filter      = 0d0
    t_hxv_local       = 0d0
    t_hxv_mpi         = 0d0
    hxv_detail_active = .false.
    t_hxv_1LxHR       = 0d0 !_SUPERBLOC_SETUP
    t_hxv_HLx1R       = 0d0 !_SUPERBLOC_SETUP
    t_hxv_AxB         = 0d0 !_SUPERBLOC_SETUP
    t_hxv_B           = 0d0 !_SUPERBLOC_SETUP
    t_hxv_A           = 0d0 !_SUPERBLOC_SETUP
    t_rdm_get         = 0d0 !_RDM
    t_rdm_diag        = 0d0 !_RDM
    t_rdm_renorm      = 0d0 !_RDM
    kb_vecDim         = 0d0
    kb_sent_a2av      = 0d0
    kb_recv_a2av      = 0d0
    kb_sent_sctr      = 0d0
    kb_recv_sctr      = 0d0
    kb_sent_gthr      = 0d0
    kb_recv_gthr      = 0d0    
    kb_sent_agthr     = 0d0
    kb_recv_agthr     = 0d0
    kb_agthr_sb_states= 0d0
    kb_sb_setup_bcast = 0d0
    !
    if(allocated(prof_times))deallocate(prof_times)
    if(allocated(prof_names))deallocate(prof_names)
  end subroutine reset_profile





  subroutine set_profile
    integer :: unit,i,Ierr,q
#ifdef _PROFILE
#ifdef _MPI
    if(MpiStatus)then
       call Sum_MPI(MpiComm,kb_vecDim)
       kb_vecDim=kb_vecDim/MpiSize
       !
       call Max_MPI(MpiComm,t_enlarge_blocks)
       !
       call Max_MPI(MpiComm,t_sb_get_states)
       call Sum_MPI(MpiComm,kb_agthr_sb_states)
       !
       call Max_MPI(MpiComm,t_sb_diag)
       call Max_MPI(MpiComm,t_sctr)
       call Sum_MPI(MpiComm,kb_sent_sctr)
       call Sum_MPI(MpiComm,kb_recv_sctr)
       !
       call Max_MPI(MpiComm,t_setup_sb_sparse)
       call Max_MPI(MpiComm,t_hxv_sparse)
       !
       call Max_MPI(MpiComm,t_setup_sb_direct)
       call Sum_MPI(MpiComm,kb_sb_setup_bcast)
       !
       call Max_MPI(MpiComm,t_hxv_direct)
       if(hxv_detail_profile.and.direct_H_lazy)then
          call Max_MPI(MpiComm,t_hxv_filter)
          call Max_MPI(MpiComm,t_hxv_local)
          call Max_MPI(MpiComm,t_hxv_mpi)
       endif
       call Max_MPI(MpiComm,t_hxv_1LxHR)
       call Max_MPI(MpiComm,t_hxv_HLx1R)
       call Max_MPI(MpiComm,t_hxv_AxB)
       call Max_MPI(MpiComm,t_hxv_B)
       call Max_MPI(MpiComm,t_hxv_A)
       !

       call Max_MPI(MpiComm,t_a2av)
       call Sum_MPI(MpiComm,kb_sent_a2av)
       call Sum_MPI(MpiComm,kb_recv_a2av)
       !
       call Max_MPI(MpiComm,t_rdm_get)
       call Max_MPI(MpiComm,t_gthr)
       call Sum_MPI(MpiComm,kb_sent_gthr)
       call Sum_MPI(MpiComm,kb_recv_gthr)
       !
       call Max_MPI(MpiComm,t_rdm_diag)
       call Max_MPI(MpiComm,t_rdm_renorm)
       !
       call Max_MPI(MpiComm,t_dmrg_step)
    endif
#endif
    !
    call append_profile("total_length_sb",dble(left%length + right%length))
    call append_profile("reduced_sb_dim",rdcd_sb_dim)
    call append_profile("kb_vecDim_av",kb_vecDim)
    call append_profile("full_sb_dim",full_sb_dim)
    call append_profile("time_enlarge_blocks",t_enlarge_blocks) !>= t_connect_blocks
    !
    call append_profile("time_sb_get_states",t_sb_get_states)
    call append_profile("kb_agthr_sb_states",kb_agthr_sb_states)
    !
    call append_profile("time_sb_diag",t_sb_diag)
    call append_profile("kb_sent_sctr",kb_sent_sctr)
    call append_profile("kb_recv_sctr",kb_recv_sctr)
    !
    call append_profile("time_setup_sb_sparse",t_setup_sb_sparse) !>= t_connect_blocks
    call append_profile("time_hxv_sparse",t_hxv_sparse)
    !
    call append_profile("time_setup_sb_direct",t_setup_sb_direct)
    call append_profile("kb_sb_setup_bcast",kb_sb_setup_bcast)    
    !
    call append_profile("time_hxv_direct",t_hxv_direct)
    if(hxv_detail_profile.and.direct_H_lazy.and.MpiStatus)then
       call append_profile("time_hxv_filter",t_hxv_filter)
       call append_profile("time_hxv_local",t_hxv_local)
       call append_profile("time_hxv_mpi",t_hxv_mpi)
    endif
    call append_profile("time_hxv_1LxHR",t_hxv_1LxHR)
    call append_profile("time_hxv_HLx1R",t_hxv_HLx1R)
    call append_profile("time_hxv_AxB",t_hxv_AxB)
    call append_profile("time_hxv_B",t_hxv_B)
    call append_profile("time_hxv_A",t_hxv_A)
    !
    call append_profile("time_a2av",t_a2av)
    call append_profile("kb_sent_a2av",kb_sent_a2av)
    call append_profile("kb_recv_a2av",kb_recv_a2av)
    !
    call append_profile("HxV_Nop",dble(NumOp))
    !
    call append_profile("time_rdm_get",t_rdm_get)
    call append_profile("kb_sent_gthr",kb_sent_gthr)
    call append_profile("kb_recv_gthr",kb_recv_gthr)
    call append_profile("time_rdm_diag",t_rdm_diag)
    call append_profile("time_rdm_renorm",t_rdm_renorm)
    !
    call append_profile("time_dmrg_step",t_dmrg_step)
    !
    if(MpiMaster)then
       unit=fopen("full_profile_"//to_lower(DMRGtype)//"DMRG.dmrg",append=.true.)
       write(unit,*)"# STEP:",left%length
       do i=1,size(prof_times)
          write(unit,*)prof_names(i),prof_times(i)
       enddo
       write(unit,*)""
       close(unit)
    endif
#endif
    call reset_profile()
    !
  end subroutine set_profile






  subroutine append_profile(string,time)
    character(len=*) :: string
    real(8)          :: time
    if(MpiMaster)call append(prof_names,string)
    if(MpiMaster)call append(prof_times,time)
  end subroutine append_profile






  !##################################################################
  !##################################################################
  !                   AUX FUNCTIONS
  !##################################################################
  !##################################################################
  function sector_qn_dim(self,qn) result(dim)
    type(sectors_list)   :: self
    real(8),dimension(:) :: qn
    integer              :: dim
    dim = 0
    if(.not.self%has_qn(qn))return
    dim =  size(self%map(qn=qn))
  end function sector_qn_dim





  subroutine dmrg_graphic(label,link)
    integer                   :: label
    character(len=*),optional :: link
    character(len=1)          :: ilink
    integer                   :: i,N,Mleft,Mright,LMleft,LMright,index,Ltot
    character(:),allocatable  :: Ldot,Rdot
    real(8)                   :: eps=1d-6
    integer                   :: M=100
    character(len=3)         :: br,bl,tr,tl
    !
    ! turn each integer (byte) into a 1-byte character and concatenate
    bl = char(int(Z'E2')) // char(int(Z'94')) // char(int(Z'94')) !└
    br = char(int(Z'E2')) // char(int(Z'94')) // char(int(Z'98')) !┘
    tl = char(int(Z'E2')) // char(int(Z'94')) // char(int(Z'8C')) !┌
    tr = char(int(Z'E2')) // char(int(Z'94')) // char(int(Z'90')) !┐
    !
    !
    ilink='n';if(present(link))ilink=to_lower(link(1:1))
    !
    Ltot = Ldmrg
    Ldot = bold_green('=')
    Rdot = bold_red('=')
    !
    N = int(Ltot/(M+eps))+1
    !
    ! call execute_command_line("clear")
    do i=1,3
       write(LOGfile,*)""
    enddo
    Mleft  = int(left%length/(N+eps))+1
    Mright = int(right%length/(N+eps))+1
    index  = nint(mod(dble(left%length),N+eps))
    LMleft = Ltot/N-Mleft
    LMright= Ltot/N-Mright
    !
    write(LOGfile,"(A,2I4,2x)",advance="no")"left; right=",left%length+1,right%length+1
    if(PBCdmrg)then
       !
       write(LOGfile,"(*(A1))",advance="no")(" ",i=1,LMleft-1)
       select case(iLink)
       case default
          write(LOGfile,"(A3,A1)",advance="no")tl,"|"
          write(LOGfile,"(*(A))",advance="no")(trim(Ldot),i=1,Mleft)
          write(LOGfile,"(A)",advance="no")bold_green("*")//bold("|")//bold_red("*")
          write(LOGfile,"(*(A))",advance="no")(trim(Rdot),i=1,Mright)
          write(LOGfile,"(A1,A3)",advance='no')"|",tr
       case('p')
          write(LOGfile,"(A,A1,A)",advance="no")tl,"|",bold_green("*")
          write(LOGfile,"(*(A))",advance="no")(trim(Ldot),i=1,Mleft)
          write(LOGfile,"(A)",advance="no")bold("|")
          write(LOGfile,"(*(A))",advance="no")(trim(Rdot),i=1,Mright)
          write(LOGfile,"(A,A1,A)",advance="no")bold_red("*"),"|",tr
       end select
       ! write(LOGfile,"(*(A))",advance="no")(" ",i=1,LMright-1)
       if(Ltot<=M)then
          write(LOGfile,"(A1)",advance='yes')""
       else
          write(LOGfile,"(2x,I3,2x,A,1x,A)",advance='yes')index,Ldot//":"//str(N)//&
               "- ;",Rdot//":"//str(N)//"-"
       endif
       write(LOGfile,"(A,10x)",advance="no")"            "
       write(LOGfile,"(*(A1))",advance="no")(" ",i=1,LMleft-1)
       write(LOGfile,"(A)",advance="no")bl
       write(LOGfile,"(*(A))",advance="no")(".",i=1,Mleft+Mright+5)
       write(LOGfile,"(A)",advance="no")br
       ! write(LOGfile,"(*(A))",advance="no")(" ",i=1,LMright-1)
       write(LOGfile,"(A1)",advance='yes')""
       !
    else
       !
       select case(label)
       case default
          write(LOGfile,"(A1)",advance="no")"|"
          write(LOGfile,"(*(A))",advance="no")(" ",i=1,LMleft)
          write(LOGfile,"(*(A))",advance="no")(trim(Ldot),i=1,Mleft)
          write(LOGfile,"(A)",advance="no")bold_green("*")//bold("|")//bold_red("*")
          write(LOGfile,"(*(A))",advance="no")(trim(Rdot),i=1,Mright)
          write(LOGfile,"(*(A))",advance="no")(" ",i=1,LMright)
          write(LOGfile,"(A1)",advance='no')"|"
       case(1)
          write(LOGfile,"(A1)",advance="no")"|"
          write(LOGfile,"(*(A))",advance="no")(trim(Ldot),i=1,Mleft)
          write(LOGfile,"(A)",advance="no")bg_green(">")//"|"//bold_red("*")
          write(LOGfile,"(*(A))",advance="no")(trim(Rdot),i=1,Mright)
          write(LOGfile,"(A1)",advance="no")"|"
       case(2)
          write(LOGfile,"(A1)",advance="no")"|"
          write(LOGfile,"(*(A))",advance="no")(trim(Ldot),i=1,Mleft)
          write(LOGfile,"(A)",advance="no")bold_green("*")//"|"//bg_red("<")
          write(LOGfile,"(*(A))",advance="no")(trim(Rdot),i=1,Mright)
          write(LOGfile,"(A1)",advance="no")"|"
       end select
       if(Ltot<=M)then
          write(LOGfile,"(A1)",advance='yes')""
       else
          write(LOGfile,"(2x,I3,2x,A,1x,A)",advance='yes')&
               index,Ldot//"->"//str(N)//"= ;",Rdot//"->"//str(N)//"-"
       endif

    endif
    !
    call wait(250)
    !
  end subroutine dmrg_graphic







END MODULE DMRG_GLOBAL

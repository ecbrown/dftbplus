!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Standalone AIM-WFX-3.0 / PGA-WFX-2.0 wavefunction and tight-binding field exporter for DFTB+.
!! Silent unless WriteAIMWFX = Yes or DFTBPLUS_AIM_EXPORT_DIR is non-empty.
module dftbp_dftbplus_aimexport
  use iso_c_binding, only : c_char, c_double, c_int, c_int32_t, c_null_char
  use dftbp_common_accuracy, only : dp, lc
  use dftbp_common_constants, only : pi, shellNames, symbolToNumber
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_common_filesystem, only : getEnvVar, joinPaths
  use dftbp_common_hamiltoniantypes, only : hamiltonianTypes
  use dftbp_common_release, only : releaseName
  use dftbp_dftb_spin, only : qm2ud
  use dftbp_dftbplus_aimbridge, only : aim_dftbplus_direct_analyze, aim_dftbplus_direct_available
  use dftbp_dftbplus_initprogram, only : TDftbPlusMain
  use dftbp_type_commontypes, only : TOrbitals
#:if WITH_MPI
  use dftbp_extlibs_mpifx, only : mpifx_bcast, mpifx_recv, mpifx_send
#:endif
#:if WITH_SCALAPACK
  use dftbp_extlibs_scalapackfx, only : linecomm
#:endif
  implicit none (type, external)

  private
  public :: aim_dftbplus_get_export_dir
  public :: aim_dftbplus_export_enabled
  public :: aim_dftbplus_export

#:if WITH_AIM_WFX
  interface
    function aim_posix_mkdir(path, mode) bind(C, name='mkdir') result(rc)
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value, intent(in) :: mode
      integer(c_int) :: rc
    end function aim_posix_mkdir
  end interface
#:endif

#:if WITH_AIM_H5
  interface
    function aim_dftbplus_h5_export_c( &
        & h5_path, wfx_path_opt, title, keywords, model, hamiltonian_kind, dftbp_version, &
        & system_shape, n_atoms, atomic_numbers, nuclear_charges, coordinates_bohr, &
        & atom_species_1based, lattice_bohr, reciprocal_inv_bohr, cell_volume_bohr3, is_periodic, &
        & is_helical, net_charge, n_electrons, n_alpha, n_beta, multiplicity, energy_hartree, &
        & mermin_energy_hartree, electronic_energy_hartree, repulsive_energy_hartree, &
        & scc_energy_hartree, fermi_energy_hartree, is_scc, is_xtb, is_spinor, is_linresp, &
        & is_reks, is_md, n_spin, n_spin_hams, n_kpoints, n_states, kpoints_inv_bohr, &
        & kpoint_weights, occupations, energies_hartree, n_species, species_symbols_flat, &
        & species_sym_stride, species_z, species_zval, species_nshell, species_norb, m_shell, &
        & shell_ang_moms, n_orb, n_full, orb_atom_1based, orb_species_1based, orb_shell_1based, &
        & orb_l, orb_m, orb_q0, orb_qout, atom_qout, atom_qnet, atom_qspin, has_real_eig, &
        & eigvecs_re, has_cplx_eig, eigvecs_im, n_excitations, casida_energies_hartree, &
        & n_nat_occ, nat_occ) result(rc) bind(C, name='aim_dftbplus_h5_export_c')
      import :: c_char, c_double, c_int32_t
      character(kind=c_char), intent(in) :: h5_path(*), wfx_path_opt(*), title(*), keywords(*)
      character(kind=c_char), intent(in) :: model(*), hamiltonian_kind(*), dftbp_version(*)
      character(kind=c_char), intent(in) :: system_shape(*), species_symbols_flat(*)
      integer(c_int32_t), value, intent(in) :: n_atoms, is_periodic, is_helical, multiplicity
      integer(c_int32_t), value, intent(in) :: is_scc, is_xtb, is_spinor, is_linresp, is_reks
      integer(c_int32_t), value, intent(in) :: is_md, n_spin, n_spin_hams, n_kpoints, n_states
      integer(c_int32_t), value, intent(in) :: n_species, species_sym_stride, m_shell, n_orb, n_full
      integer(c_int32_t), value, intent(in) :: has_real_eig, has_cplx_eig, n_excitations, n_nat_occ
      real(c_double), value, intent(in) :: cell_volume_bohr3, net_charge, n_electrons
      real(c_double), value, intent(in) :: n_alpha, n_beta, energy_hartree, mermin_energy_hartree
      real(c_double), value, intent(in) :: electronic_energy_hartree, repulsive_energy_hartree
      real(c_double), value, intent(in) :: scc_energy_hartree, fermi_energy_hartree
      real(c_double), intent(in) :: atomic_numbers(*), nuclear_charges(*), coordinates_bohr(*)
      integer(c_int32_t), intent(in) :: atom_species_1based(*)
      real(c_double), intent(in) :: lattice_bohr(*), reciprocal_inv_bohr(*)
      real(c_double), intent(in) :: kpoints_inv_bohr(*), kpoint_weights(*)
      real(c_double), intent(in) :: occupations(*), energies_hartree(*)
      integer(c_int32_t), intent(in) :: species_z(*), species_nshell(*), species_norb(*)
      integer(c_int32_t), intent(in) :: shell_ang_moms(*)
      real(c_double), intent(in) :: species_zval(*)
      integer(c_int32_t), intent(in) :: orb_atom_1based(*), orb_species_1based(*)
      integer(c_int32_t), intent(in) :: orb_shell_1based(*), orb_l(*), orb_m(*)
      real(c_double), intent(in) :: orb_q0(*), orb_qout(*)
      real(c_double), intent(in) :: atom_qout(*), atom_qnet(*), atom_qspin(*)
      real(c_double), intent(in) :: eigvecs_re(*), eigvecs_im(*)
      real(c_double), intent(in) :: casida_energies_hartree(*), nat_occ(*)
      integer(c_int32_t) :: rc
    end function aim_dftbplus_h5_export_c
  end interface
#:endif

contains

  !> Read DFTBPLUS_AIM_EXPORT_DIR on global lead and broadcast to all ranks.
  subroutine aim_dftbplus_get_export_dir(env, exportDir, active)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Target export directory (empty if unset)
    character(len=:), allocatable, intent(out) :: exportDir

    !> Whether DFTBPLUS_AIM_EXPORT_DIR is non-empty
    logical, intent(out) :: active

    character(len=512) :: buf
    character(len=:), allocatable :: rawVal

    buf = ' '
    if (env%tGlobalLead) then
      call getEnvVar('DFTBPLUS_AIM_EXPORT_DIR', rawVal)
      if (allocated(rawVal)) then
        if (len_trim(rawVal) > 0) then
          buf = rawVal(1:min(len_trim(rawVal), len(buf)))
        end if
      end if
    end if
  #:if WITH_MPI
    call mpifx_bcast(env%mpi%globalComm, buf)
  #:endif
    exportDir = trim(adjustl(buf))
    active = (len_trim(exportDir) > 0)

  end subroutine aim_dftbplus_get_export_dir


  !> Return whether AIM export is active for the current run.
  logical function aim_dftbplus_export_enabled(env, main) result(enabled)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Main DFTB+ program state
    type(TDftbPlusMain), intent(in) :: main

    character(len=:), allocatable :: envDir
    logical :: envActive

    enabled = .false.
  #:if WITH_AIM_WFX or WITH_AIM_H5
    call aim_dftbplus_get_export_dir(env, envDir, envActive)
    enabled = main%tWriteAIMWFX .or. main%tWriteAIMH5 .or. envActive
  #:else
    if (env%tGlobalLead .and. (main%tWriteAIMWFX .or. main%tWriteAIMH5)) enabled = .false.
  #:endif

  end function aim_dftbplus_export_enabled


#:if WITH_AIM_WFX

  !> Read optional stem override DFTBPLUS_AIM_PREFIX on global lead.
  subroutine aim_dftbplus_get_prefix(env, prefix)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Sanitized file stem
    character(len=:), allocatable, intent(out) :: prefix

    character(len=256) :: buf
    character(len=:), allocatable :: rawVal
    integer :: ii, jj
    character(len=1) :: ch

    buf = 'dftbplus'
    if (env%tGlobalLead) then
      call getEnvVar('DFTBPLUS_AIM_PREFIX', rawVal)
      if (allocated(rawVal)) then
        if (len_trim(rawVal) > 0) then
          buf = ' '
          jj = 0
          do ii = 1, min(len_trim(rawVal), len(buf))
            ch = rawVal(ii:ii)
            if ((ch >= 'A' .and. ch <= 'Z') .or. (ch >= 'a' .and. ch <= 'z') .or. &
                & (ch >= '0' .and. ch <= '9') .or. ch == '.' .or. ch == '_' .or. ch == '-') then
              jj = jj + 1
              buf(jj:jj) = ch
            else
              jj = jj + 1
              buf(jj:jj) = '_'
            end if
          end do
          if (jj == 0) buf = 'dftbplus'
        end if
      end if
    end if
  #:if WITH_MPI
    call mpifx_bcast(env%mpi%globalComm, buf)
  #:endif
    prefix = trim(adjustl(buf))

  end subroutine aim_dftbplus_get_prefix


  !> Create directory and parent directories if missing.
  subroutine aim_dftbplus_mkdir_p(dirPath)

    !> Directory path
    character(len=*), intent(in) :: dirPath

    character(len=512) :: clean, sub
    integer :: ii, nn
    integer(c_int) :: rc

    clean = trim(adjustl(dirPath))
    nn = len_trim(clean)
    if (nn <= 0) return

    do ii = 2, nn
      if (clean(ii:ii) == '/') then
        sub = clean(1:ii - 1)
        if (len_trim(sub) > 0) then
          rc = aim_posix_mkdir(trim(sub) // c_null_char, 493_c_int)
        end if
      end if
    end do
    rc = aim_posix_mkdir(trim(clean) // c_null_char, 493_c_int)

  end subroutine aim_dftbplus_mkdir_p


  !> Determine human-readable DFTB+ model descriptor string.
  subroutine aim_dftbplus_model_strings(main, keywordsStr, modelStr)

    !> Main DFTB+ state
    type(TDftbPlusMain), intent(in) :: main

    !> Keywords tag content
    character(len=128), intent(out) :: keywordsStr

    !> Model tag content
    character(len=128), intent(out) :: modelStr

    character(len=32) :: baseModel

    if (main%hamiltonianType == hamiltonianTypes%xtb) then
      baseModel = 'GFN-xTB'
    else if (main%tSccCalc) then
      baseModel = 'SCC-DFTB'
    else
      baseModel = 'DFTB'
    end if

    if (allocated(main%reks)) then
      modelStr = 'REKS-' // trim(baseModel)
    else if (main%isLinResp) then
      modelStr = 'TD-' // trim(baseModel)
    else if (main%t2Component) then
      modelStr = trim(baseModel) // ' 2-Component Spinor'
    else if (main%tSpin) then
      modelStr = trim(baseModel) // ' Spin-Polarized'
    else
      modelStr = trim(baseModel)
    end if

    keywordsStr = 'TB ' // trim(baseModel)
    if (main%tPeriodic) then
      keywordsStr = trim(keywordsStr) // ' PERIODIC'
    else if (main%tHelical) then
      keywordsStr = trim(keywordsStr) // ' HELICAL'
    else
      keywordsStr = trim(keywordsStr) // ' MOLECULAR'
    end if
    if (main%isLinResp) then
      keywordsStr = trim(keywordsStr) // ' TD-DFTB'
    end if

  end subroutine aim_dftbplus_model_strings


  !> Collect real eigenvectors onto the global lead rank as eigFull(nFull, nFull, nKPoint, nSpinHams).
  subroutine collect_real_eigvecs(env, main, nFull, nSpinHams, eigFull, hasEig)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Main DFTB+ state
    type(TDftbPlusMain), intent(in) :: main

    !> Dense Hamiltonian dimension
    integer, intent(in) :: nFull

    !> Number of independent spin Hamiltonians
    integer, intent(in) :: nSpinHams

    !> Collected eigenvectors on global lead
    real(dp), allocatable, intent(out) :: eigFull(:,:,:,:)

    !> Whether eigenvectors were collected
    logical, intent(out) :: hasEig

    integer :: iKS, iK, iS
  #:if WITH_SCALAPACK
    type(linecomm) :: collector
    real(dp), allocatable :: localVec(:)
    integer :: iGroup, iEig
  #:endif

    hasEig = .false.
    if (.not. allocated(main%eigvecsReal) .or. nFull <= 0) return

  #:if WITH_SCALAPACK
    if (env%tGlobalLead) then
      allocate(eigFull(nFull, nFull, main%nKPoint, nSpinHams))
      eigFull(:,:,:,:) = 0.0_dp
    else
      allocate(eigFull(0, 0, 0, 0))
    end if
    if (size(main%eigvecsReal, dim=1) == nFull .and. size(main%eigvecsReal, dim=2) == nFull) then
      if (env%tGlobalLead) then
        do iKS = 1, main%parallelKS%nLocalKS
          iK = main%parallelKS%localKS(1, iKS)
          iS = main%parallelKS%localKS(2, iKS)
          eigFull(:,:,iK,iS) = main%eigvecsReal(:,:,iKS)
        end do
      end if
      hasEig = .true.
      return
    end if
    allocate(localVec(nFull))
    call collector%init(env%blacs%orbitalGrid, main%denseDesc%blacsOrbSqr, "c")
    if (env%mpi%tGlobalLead) then
      do iKS = 1, main%parallelKS%maxGroupKS
        do iGroup = 0, env%mpi%nGroup - 1
          if (iKS > main%parallelKS%nGroupKS(iGroup)) cycle
          iK = main%parallelKS%groupKS(1, iKS, iGroup)
          iS = main%parallelKS%groupKS(2, iKS, iGroup)
          do iEig = 1, nFull
            if (iGroup == 0) then
              call collector%getline_lead(env%blacs%orbitalGrid, iEig, &
                  & main%eigvecsReal(:,:,iKS), localVec)
            else
              call mpifx_recv(env%mpi%interGroupComm, localVec, iGroup)
            end if
            eigFull(:,iEig,iK,iS) = localVec(:)
          end do
        end do
      end do
    else
      do iKS = 1, main%parallelKS%nLocalKS
        do iEig = 1, nFull
          if (env%mpi%tGroupLead) then
            call collector%getline_lead(env%blacs%orbitalGrid, iEig, &
                & main%eigvecsReal(:,:,iKS), localVec)
            call mpifx_send(env%mpi%interGroupComm, localVec, env%mpi%interGroupComm%leadrank)
          else
            call collector%getline_follow(env%blacs%orbitalGrid, iEig, main%eigvecsReal(:,:,iKS))
          end if
        end do
      end do
    end if
    hasEig = .true.
  #:else
    if (env%tGlobalLead) then
      allocate(eigFull(nFull, nFull, main%nKPoint, nSpinHams))
      eigFull(:,:,:,:) = 0.0_dp
      do iKS = 1, main%parallelKS%nLocalKS
        iK = main%parallelKS%localKS(1, iKS)
        iS = main%parallelKS%localKS(2, iKS)
        eigFull(:,:,iK,iS) = main%eigvecsReal(:,:,iKS)
      end do
    else
      allocate(eigFull(0, 0, 0, 0))
    end if
    hasEig = .true.
  #:endif

  end subroutine collect_real_eigvecs


  !> Collect complex eigenvectors onto the global lead rank as eigFull(nFull, nFull, nKPoint, nSpinHams).
  subroutine collect_cplx_eigvecs(env, main, nFull, nSpinHams, eigFull, hasEig)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Main DFTB+ state
    type(TDftbPlusMain), intent(in) :: main

    !> Dense Hamiltonian dimension
    integer, intent(in) :: nFull

    !> Number of independent spin Hamiltonians
    integer, intent(in) :: nSpinHams

    !> Collected eigenvectors on global lead
    complex(dp), allocatable, intent(out) :: eigFull(:,:,:,:)

    !> Whether eigenvectors were collected
    logical, intent(out) :: hasEig

    integer :: iKS, iK, iS
  #:if WITH_SCALAPACK
    type(linecomm) :: collector
    complex(dp), allocatable :: localVec(:)
    integer :: iGroup, iEig
  #:endif

    hasEig = .false.
    if (.not. allocated(main%eigvecsCplx) .or. nFull <= 0) return

  #:if WITH_SCALAPACK
    if (env%tGlobalLead) then
      allocate(eigFull(nFull, nFull, main%nKPoint, nSpinHams))
      eigFull(:,:,:,:) = (0.0_dp, 0.0_dp)
    else
      allocate(eigFull(0, 0, 0, 0))
    end if
    if (size(main%eigvecsCplx, dim=1) == nFull .and. size(main%eigvecsCplx, dim=2) == nFull) then
      if (env%tGlobalLead) then
        do iKS = 1, main%parallelKS%nLocalKS
          iK = main%parallelKS%localKS(1, iKS)
          iS = main%parallelKS%localKS(2, iKS)
          eigFull(:,:,iK,iS) = main%eigvecsCplx(:,:,iKS)
        end do
      end if
      hasEig = .true.
      return
    end if
    allocate(localVec(nFull))
    call collector%init(env%blacs%orbitalGrid, main%denseDesc%blacsOrbSqr, "c")
    if (env%mpi%tGlobalLead) then
      do iKS = 1, main%parallelKS%maxGroupKS
        do iGroup = 0, env%mpi%nGroup - 1
          if (iKS > main%parallelKS%nGroupKS(iGroup)) cycle
          iK = main%parallelKS%groupKS(1, iKS, iGroup)
          iS = main%parallelKS%groupKS(2, iKS, iGroup)
          do iEig = 1, nFull
            if (iGroup == 0) then
              call collector%getline_lead(env%blacs%orbitalGrid, iEig, &
                  & main%eigvecsCplx(:,:,iKS), localVec)
            else
              call mpifx_recv(env%mpi%interGroupComm, localVec, iGroup)
            end if
            eigFull(:,iEig,iK,iS) = localVec(:)
          end do
        end do
      end do
    else
      do iKS = 1, main%parallelKS%nLocalKS
        do iEig = 1, nFull
          if (env%mpi%tGroupLead) then
            call collector%getline_lead(env%blacs%orbitalGrid, iEig, &
                & main%eigvecsCplx(:,:,iKS), localVec)
            call mpifx_send(env%mpi%interGroupComm, localVec, env%mpi%interGroupComm%leadrank)
          else
            call collector%getline_follow(env%blacs%orbitalGrid, iEig, main%eigvecsCplx(:,:,iKS))
          end if
        end do
      end do
    end if
    hasEig = .true.
  #:else
    if (env%tGlobalLead) then
      allocate(eigFull(nFull, nFull, main%nKPoint, nSpinHams))
      eigFull(:,:,:,:) = (0.0_dp, 0.0_dp)
      do iKS = 1, main%parallelKS%nLocalKS
        iK = main%parallelKS%localKS(1, iKS)
        iS = main%parallelKS%localKS(2, iKS)
        eigFull(:,:,iK,iS) = main%eigvecsCplx(:,:,iKS)
      end do
    else
      allocate(eigFull(0, 0, 0, 0))
    end if
    hasEig = .true.
  #:endif

  end subroutine collect_cplx_eigvecs


  !> Write standalone AIM-WFX-3.0 / PGA-WFX-2.0 tight-binding descriptor file on lead rank.
  subroutine aim_dftbplus_write_wfx_file(outPath, main, hasReal, eigReal, hasCplx, eigCplx)

    !> Output .aim.wfx path
    character(len=*), intent(in) :: outPath

    !> Main DFTB+ program state
    type(TDftbPlusMain), intent(in) :: main

    !> Real eigenvector array availability
    logical, intent(in) :: hasReal

    !> Real eigenvectors (nFull, nFull, nKPoint, nSpinHams)
    real(dp), intent(in) :: eigReal(:,:,:,:)

    !> Complex eigenvector array availability
    logical, intent(in) :: hasCplx

    !> Complex eigenvectors (nFull, nFull, nKPoint, nSpinHams)
    complex(dp), intent(in) :: eigCplx(:,:,:,:)

    type(TFileDescr) :: fd
    character(len=128) :: keywordsStr, modelStr, shapeStr
    integer :: nAtom, nSpecies, nOrb, nFull, nStates, nSpinHams, iFinal
    integer :: ia, iSp, iSh, iOrbSp, iOrb, ik, iS, iEig, ll, mm, mult
    integer :: atNums(main%nAtom)
    real(dp) :: zValAtom(main%nAtom), qOutAtom(main%nAtom), qSpinAtom(main%nAtom)
    real(dp) :: nElecTot, nAlpha, nBeta, eTot, eMermin, eFermi
    real(dp) :: latMat(3, 3), recMat(3, 3), kCart(3)
    real(dp), allocatable :: qUD(:,:,:)

    nAtom = main%nAtom
    nSpecies = size(main%speciesName)
    nOrb = main%orb%nOrb
    nFull = main%denseDesc%fullSize
    nStates = size(main%eigen, dim=1)
    nSpinHams = size(main%eigen, dim=3)
    iFinal = main%deltaDftb%iFinal

    call aim_dftbplus_model_strings(main, keywordsStr, modelStr)

    do ia = 1, nAtom
      iSp = main%species0(ia)
      atNums(ia) = symbolToNumber(main%speciesName(iSp))
      zValAtom(ia) = sum(main%q0(1:main%orb%nOrbSpecies(iSp), ia, 1))
      qOutAtom(ia) = sum(main%qOutput(1:main%orb%nOrbSpecies(iSp), ia, 1))
      if (main%nSpin >= 2 .and. size(main%qOutput, dim=3) >= 2) then
        qSpinAtom(ia) = sum(main%qOutput(1:main%orb%nOrbSpecies(iSp), ia, 2))
      else
        qSpinAtom(ia) = 0.0_dp
      end if
    end do

    nElecTot = sum(main%nEl)
    if (main%nSpin == 2 .and. size(main%nEl) >= 2) then
      allocate(qUD(size(main%qOutput, 1), size(main%qOutput, 2), size(main%qOutput, 3)))
      qUD = main%qOutput
      call qm2ud(qUD)
      nAlpha = sum(qUD(:, :, 1))
      nBeta = sum(qUD(:, :, 2))
      deallocate(qUD)
      mult = max(1, nint(abs(nAlpha - nBeta)) + 1)
    else if (main%nSpin == 4) then
      nAlpha = 0.5_dp * nElecTot
      nBeta = 0.5_dp * nElecTot
      mult = 1
    else
      nAlpha = 0.5_dp * nElecTot
      nBeta = 0.5_dp * nElecTot
      mult = 1
    end if

    eTot = main%dftbEnergy(iFinal)%ETotal
    eMermin = main%dftbEnergy(iFinal)%EMermin
    eFermi = 0.0_dp
    if (allocated(main%Ef)) then
      if (size(main%Ef) > 0) eFermi = main%Ef(1)
    end if

    if (main%tPeriodic) then
      shapeStr = 'bulk'
      latMat(:,:) = main%latVec(1:3, 1:3)
      recMat(:,:) = main%recVec(1:3, 1:3)
    else if (main%tHelical) then
      shapeStr = 'helical'
      latMat(:,:) = 0.0_dp
      recMat(:,:) = 0.0_dp
      if (size(main%latVec, 1) == 3 .and. size(main%latVec, 2) == 3) then
        latMat(:,:) = main%latVec(1:3, 1:3)
      end if
      if (size(main%recVec, 1) == 3 .and. size(main%recVec, 2) == 3) then
        recMat(:,:) = main%recVec(1:3, 1:3)
      end if
    else
      shapeStr = 'molecule'
      latMat(:,:) = 0.0_dp
      recMat(:,:) = 0.0_dp
    end if

    call openFile(fd, outPath, mode='w')

    write(fd%unit, '(A)') '<Title>'
    write(fd%unit, '(1X,A)') 'DFTB+ ' // trim(modelStr)
    write(fd%unit, '(A)') '</Title>'
    write(fd%unit, '(A)') '<Keywords>'
    write(fd%unit, '(1X,A)') trim(keywordsStr)
    write(fd%unit, '(A)') '</Keywords>'
    write(fd%unit, '(A,/,1X,I0,/,A)') '<Number of Nuclei>', nAtom, '</Number of Nuclei>'
    write(fd%unit, '(A,/,1X,ES24.16E3,/,A)') '<Net Charge>', main%nrChrg, '</Net Charge>'
    write(fd%unit, '(A,/,1X,ES24.16E3,/,A)') '<Number of Electrons>', nElecTot, &
        & '</Number of Electrons>'
    write(fd%unit, '(A,/,1X,ES24.16E3,/,A)') '<Number of Alpha Electrons>', nAlpha, &
        & '</Number of Alpha Electrons>'
    write(fd%unit, '(A,/,1X,ES24.16E3,/,A)') '<Number of Beta Electrons>', nBeta, &
        & '</Number of Beta Electrons>'
    write(fd%unit, '(A,/,1X,I0,/,A)') '<Electronic Spin Multiplicity>', mult, &
        & '</Electronic Spin Multiplicity>'
    write(fd%unit, '(A,/,1X,A,/,A)') '<Model>', trim(modelStr), '</Model>'

    write(fd%unit, '(A)') '<Atomic Numbers>'
    do ia = 1, nAtom
      write(fd%unit, '(1X,I0)') atNums(ia)
    end do
    write(fd%unit, '(A)') '</Atomic Numbers>'

    write(fd%unit, '(A)') '<Nuclear Charges>'
    do ia = 1, nAtom
      write(fd%unit, '(1X,ES24.16E3)') zValAtom(ia)
    end do
    write(fd%unit, '(A)') '</Nuclear Charges>'

    write(fd%unit, '(A)') '<Nuclear Cartesian Coordinates>'
    do ia = 1, nAtom
      write(fd%unit, '(3(1X,ES24.16E3))') main%coord0(1, ia), main%coord0(2, ia), main%coord0(3, ia)
    end do
    write(fd%unit, '(A)') '</Nuclear Cartesian Coordinates>'

    write(fd%unit, '(A,/,1X,ES24.16E3,/,A)') '<Energy = T + Vne + Vee + Vnn>', eTot, &
        & '</Energy = T + Vne + Vee + Vnn>'

    write(fd%unit, '(A)') '<AIM Extended WFX Version>'
    write(fd%unit, '(A,1X,A)') ' AIM-WFX-3.0  DFTB+', trim(adjustl(releaseName))
    write(fd%unit, '(A)') '</AIM Extended WFX Version>'

    write(fd%unit, '(A)') '<Periodic Lattice and Reciprocal Grid>'
    write(fd%unit, '(A,A)') ' system_shape ', trim(shapeStr)
    write(fd%unit, '(A,ES24.16E3)') ' cell_volume_bohr3 ', main%cellVol
    write(fd%unit, '(A,ES24.16E3)') ' fermi_energy_hartree ', eFermi
    write(fd%unit, '(A,ES24.16E3)') ' mermin_energy_hartree ', eMermin
    write(fd%unit, '(A)') ' <Unit Cell Lattice Vectors Bohr>'
    do ia = 1, 3
      write(fd%unit, '(3(1X,ES24.16E3))') latMat(1, ia), latMat(2, ia), latMat(3, ia)
    end do
    write(fd%unit, '(A)') ' </Unit Cell Lattice Vectors Bohr>'
    write(fd%unit, '(A)') ' <Reciprocal Lattice Vectors InvBohr>'
    do ia = 1, 3
      write(fd%unit, '(3(1X,ES24.16E3))') recMat(1, ia), recMat(2, ia), recMat(3, ia)
    end do
    write(fd%unit, '(A)') ' </Reciprocal Lattice Vectors InvBohr>'
    write(fd%unit, '(A)') ' <K Points and Weights>'
    write(fd%unit, '(1X,I0,1X,I0,1X,I0)') main%nKPoint, nStates, nSpinHams
    do ik = 1, main%nKPoint
      if (main%tPeriodic) then
        kCart(:) = matmul(recMat, main%kPoint(:, ik))
      else
        kCart(:) = main%kPoint(:, ik)
      end if
      write(fd%unit, '(1X,I0,4(1X,ES24.16E3))') ik, kCart(1), kCart(2), kCart(3), main%kWeight(ik)
    end do
    write(fd%unit, '(A)') ' </K Points and Weights>'
    if (nStates > 0) then
      write(fd%unit, '(A)') ' <Band Occupations and Energies Hartree>'
      do ik = 1, main%nKPoint
        do iS = 1, nSpinHams
          do iEig = 1, nStates
            write(fd%unit, '(3(1X,I0),2(1X,ES24.16E3))') ik, iS, iEig, &
                & main%filling(iEig, ik, iS), main%eigen(iEig, ik, iS)
          end do
        end do
      end do
      write(fd%unit, '(A)') ' </Band Occupations and Energies Hartree>'
    end if
    write(fd%unit, '(A)') '</Periodic Lattice and Reciprocal Grid>'

    write(fd%unit, '(A)') '<DFTB Tight-Binding Basis>'
    write(fd%unit, '(1X,I0,1X,I0,1X,I0,1X,I0)') nSpecies, nOrb, nFull, main%hamiltonianType
    do iSp = 1, nSpecies
      write(fd%unit, '(1X,I0,1X,A,1X,I0,1X,I0,1X,I0)') iSp, trim(adjustl(main%speciesName(iSp))), &
          & symbolToNumber(main%speciesName(iSp)), main%orb%nShell(iSp), main%orb%nOrbSpecies(iSp)
      do iSh = 1, main%orb%nShell(iSp)
        ll = main%orb%angShell(iSh, iSp)
        write(fd%unit, '(1X,I0,1X,I0,1X,A)') iSh, ll, shellNames(min(max(ll + 1, 1), 4))
      end do
    end do
    write(fd%unit, '(A)') ' <DFTB Orbital Map>'
    iOrb = 0
    do ia = 1, nAtom
      iSp = main%species0(ia)
      do iOrbSp = 1, main%orb%nOrbSpecies(iSp)
        iOrb = iOrb + 1
        iSh = main%orb%iShellOrb(iOrbSp, iSp)
        ll = main%orb%angShell(iSh, iSp)
        mm = iOrbSp - main%orb%posShell(iSh, iSp) - ll
        write(fd%unit, '(6(1X,I0),2(1X,ES24.16E3))') iOrb, ia, iSp, iSh, ll, mm, &
            & main%q0(iOrbSp, ia, 1), main%qOutput(iOrbSp, ia, 1)
      end do
    end do
    write(fd%unit, '(A)') ' </DFTB Orbital Map>'
    write(fd%unit, '(A)') '</DFTB Tight-Binding Basis>'

    write(fd%unit, '(A)') '<DFTB Mulliken Populations>'
    do ia = 1, nAtom
      write(fd%unit, '(1X,I0,3(1X,ES24.16E3))') ia, zValAtom(ia), qOutAtom(ia), &
          & zValAtom(ia) - qOutAtom(ia)
    end do
    if (main%nSpin >= 2) then
      write(fd%unit, '(A)') ' <DFTB Spin Populations>'
      do ia = 1, nAtom
        write(fd%unit, '(1X,I0,1X,ES24.16E3)') ia, qSpinAtom(ia)
      end do
      write(fd%unit, '(A)') ' </DFTB Spin Populations>'
    end if
    write(fd%unit, '(A)') '</DFTB Mulliken Populations>'

    if ((hasReal .or. hasCplx) .and. nStates > 0) then
      write(fd%unit, '(A)') '<DFTB Electronic States>'
      write(fd%unit, '(1X,I0,1X,I0,1X,I0,1X,I0,1X,L1)') main%nKPoint, nSpinHams, nStates, nFull, &
          & hasCplx
      do ik = 1, main%nKPoint
        do iS = 1, nSpinHams
          do iEig = 1, nStates
            if (main%filling(iEig, ik, iS) <= 1.0e-12_dp) cycle
            write(fd%unit, '(3(1X,I0),2(1X,ES24.16E3))') ik, iS, iEig, &
                & main%filling(iEig, ik, iS), main%eigen(iEig, ik, iS)
            if (hasReal) then
              do iOrb = 1, nFull
                write(fd%unit, '(1X,ES24.16E3)', advance='no') eigReal(iOrb, iEig, ik, iS)
                if (mod(iOrb, 5) == 0 .or. iOrb == nFull) write(fd%unit, *)
              end do
            else
              do iOrb = 1, nFull
                write(fd%unit, '(2(1X,ES24.16E3))') real(eigCplx(iOrb, iEig, ik, iS), dp), &
                    & aimag(eigCplx(iOrb, iEig, ik, iS))
              end do
            end if
          end do
        end do
      end do
      write(fd%unit, '(A)') '</DFTB Electronic States>'
    end if

    if (main%isLinResp .and. allocated(main%energiesCasida)) then
      write(fd%unit, '(A)') '<DFTB Excited States>'
      write(fd%unit, '(1X,I0)') size(main%energiesCasida)
      do iEig = 1, size(main%energiesCasida)
        write(fd%unit, '(1X,I0,1X,ES24.16E3)') iEig, main%energiesCasida(iEig)
      end do
      if (allocated(main%occNatural)) then
        write(fd%unit, '(A)') ' <DFTB Excited Natural Occupations>'
        do iEig = 1, size(main%occNatural)
          write(fd%unit, '(1X,I0,1X,ES24.16E3)') iEig, main%occNatural(iEig)
        end do
        write(fd%unit, '(A)') ' </DFTB Excited Natural Occupations>'
      end if
      write(fd%unit, '(A)') '</DFTB Excited States>'
    end if

    write(fd%unit, '(A,/,1X,I0,/,A)') '<AIM Pair Density Unavailable>', 1, &
        & '</AIM Pair Density Unavailable>'
    write(fd%unit, '(A)') '<End of WFX File>'

    call closeFile(fd)

  end subroutine aim_dftbplus_write_wfx_file

#:endif


#:if WITH_AIM_H5

  !> Write canonical 14-group AIM HDF5 (.aim.h5) file on the global lead rank.
  subroutine aim_dftbplus_write_h5_file(outPath, wfxPathOpt, main, hasReal, eigReal, hasCplx, &
      & eigCplx)

    !> Output .aim.h5 path
    character(len=*), intent(in) :: outPath

    !> Optional companion .aim.wfx path for /wfx_passthrough
    character(len=*), intent(in) :: wfxPathOpt

    !> Main DFTB+ program state
    type(TDftbPlusMain), intent(in) :: main

    !> Real eigenvector array availability
    logical, intent(in) :: hasReal

    !> Real eigenvectors (nFull, nFull, nKPoint, nSpinHams)
    real(dp), intent(in) :: eigReal(:,:,:,:)

    !> Complex eigenvector array availability
    logical, intent(in) :: hasCplx

    !> Complex eigenvectors (nFull, nFull, nKPoint, nSpinHams)
    complex(dp), intent(in) :: eigCplx(:,:,:,:)

    character(len=128) :: keywordsStr, modelStr, shapeStr, hamStr, titleStr
    integer :: nAtom, nSpecies, nOrb, nFull, nStates, nSpinHams, mShell, iFinal
    integer :: ia, iSp, iSh, iOrbSp, iOrb, ik, iS, iEig, mult, nExc, nNat, rc
    integer(c_int32_t), allocatable :: atSpec(:), spZ(:), spNShell(:), spNOrb(:), shAng(:,:)
    integer(c_int32_t), allocatable :: oAtom(:), oSpec(:), oShell(:), oL(:), oM(:)
    real(c_double), allocatable :: atZ(:), atZVal(:), spZVal(:), oQ0(:), oQOut(:)
    real(c_double), allocatable :: aQOut(:), aQNet(:), aQSpin(:), kCart(:,:)
    real(c_double), allocatable :: eigReFlat(:), eigImFlat(:), casidaArr(:), natOccArr(:)
    real(c_double), allocatable :: occFlat(:), eneFlat(:), qUD(:,:,:)
    real(c_double) :: latMat(3, 3), recMat(3, 3)
    real(c_double) :: nElecTot, nAlpha, nBeta, eTot, eMermin, eElec, eRep, eScc, eFermi
    character(len=16), allocatable :: spSyms(:)

    nAtom = main%nAtom
    nSpecies = size(main%speciesName)
    nOrb = main%orb%nOrb
    nFull = main%denseDesc%fullSize
    nStates = size(main%eigen, dim=1)
    nSpinHams = size(main%eigen, dim=3)
    mShell = max(1, main%orb%mShell)
    iFinal = main%deltaDftb%iFinal

    call aim_dftbplus_model_strings(main, keywordsStr, modelStr)
    titleStr = 'DFTB+ ' // trim(modelStr)
    if (main%hamiltonianType == hamiltonianTypes%xtb) then
      hamStr = 'xtb'
    else
      hamStr = 'dftb'
    end if
    if (main%tPeriodic) then
      shapeStr = 'bulk'
      latMat(:,:) = real(main%latVec(1:3, 1:3), c_double)
      recMat(:,:) = real(main%recVec(1:3, 1:3), c_double)
    else if (main%tHelical) then
      shapeStr = 'helical'
      latMat(:,:) = 0.0_c_double
      recMat(:,:) = 0.0_c_double
      if (size(main%latVec, 1) == 3 .and. size(main%latVec, 2) == 3) then
        latMat(:,:) = real(main%latVec(1:3, 1:3), c_double)
      end if
      if (size(main%recVec, 1) == 3 .and. size(main%recVec, 2) == 3) then
        recMat(:,:) = real(main%recVec(1:3, 1:3), c_double)
      end if
    else
      shapeStr = 'molecule'
      latMat(:,:) = 0.0_c_double
      recMat(:,:) = 0.0_c_double
    end if

    allocate(atZ(nAtom), atZVal(nAtom), atSpec(nAtom), aQOut(nAtom), aQNet(nAtom), aQSpin(nAtom))
    do ia = 1, nAtom
      iSp = main%species0(ia)
      atSpec(ia) = int(iSp, c_int32_t)
      atZ(ia) = real(symbolToNumber(main%speciesName(iSp)), c_double)
      atZVal(ia) = real(sum(main%q0(1:main%orb%nOrbSpecies(iSp), ia, 1)), c_double)
      aQOut(ia) = real(sum(main%qOutput(1:main%orb%nOrbSpecies(iSp), ia, 1)), c_double)
      aQNet(ia) = atZVal(ia) - aQOut(ia)
      if (main%nSpin >= 2 .and. size(main%qOutput, dim=3) >= 2) then
        aQSpin(ia) = real(sum(main%qOutput(1:main%orb%nOrbSpecies(iSp), ia, 2)), c_double)
      else
        aQSpin(ia) = 0.0_c_double
      end if
    end do

    allocate(spSyms(nSpecies), spZ(nSpecies), spZVal(nSpecies), spNShell(nSpecies))
    allocate(spNOrb(nSpecies), shAng(mShell, nSpecies))
    shAng(:,:) = -1_c_int32_t
    do iSp = 1, nSpecies
      spSyms(iSp) = adjustl(main%speciesName(iSp))
      spZ(iSp) = int(symbolToNumber(main%speciesName(iSp)), c_int32_t)
      spNShell(iSp) = int(main%orb%nShell(iSp), c_int32_t)
      spNOrb(iSp) = int(main%orb%nOrbSpecies(iSp), c_int32_t)
      spZVal(iSp) = 0.0_c_double
      do ia = 1, nAtom
        if (main%species0(ia) == iSp) then
          spZVal(iSp) = atZVal(ia)
          exit
        end if
      end do
      do iSh = 1, main%orb%nShell(iSp)
        shAng(iSh, iSp) = int(main%orb%angShell(iSh, iSp), c_int32_t)
      end do
    end do

    allocate(oAtom(nOrb), oSpec(nOrb), oShell(nOrb), oL(nOrb), oM(nOrb), oQ0(nOrb), oQOut(nOrb))
    iOrb = 0
    do ia = 1, nAtom
      iSp = main%species0(ia)
      do iOrbSp = 1, main%orb%nOrbSpecies(iSp)
        iOrb = iOrb + 1
        iSh = main%orb%iShellOrb(iOrbSp, iSp)
        oAtom(iOrb) = int(ia, c_int32_t)
        oSpec(iOrb) = int(iSp, c_int32_t)
        oShell(iOrb) = int(iSh, c_int32_t)
        oL(iOrb) = int(main%orb%angShell(iSh, iSp), c_int32_t)
        oM(iOrb) = int(iOrbSp - main%orb%posShell(iSh, iSp) - oL(iOrb), c_int32_t)
        oQ0(iOrb) = real(main%q0(iOrbSp, ia, 1), c_double)
        oQOut(iOrb) = real(main%qOutput(iOrbSp, ia, 1), c_double)
      end do
    end do

    nElecTot = real(sum(main%nEl), c_double)
    if (main%nSpin == 2 .and. size(main%nEl) >= 2) then
      allocate(qUD(size(main%qOutput, 1), size(main%qOutput, 2), size(main%qOutput, 3)))
      qUD = real(main%qOutput, c_double)
      call qm2ud(qUD)
      nAlpha = sum(qUD(:, :, 1))
      nBeta = sum(qUD(:, :, 2))
      deallocate(qUD)
      mult = max(1, nint(abs(nAlpha - nBeta)) + 1)
    else
      nAlpha = 0.5_c_double * nElecTot
      nBeta = 0.5_c_double * nElecTot
      mult = 1
    end if

    eTot = real(main%dftbEnergy(iFinal)%ETotal, c_double)
    eMermin = real(main%dftbEnergy(iFinal)%EMermin, c_double)
    eElec = real(main%dftbEnergy(iFinal)%Eelec, c_double)
    eRep = real(main%dftbEnergy(iFinal)%Erep, c_double)
    eScc = real(main%dftbEnergy(iFinal)%ESCC, c_double)
    eFermi = 0.0_c_double
    if (allocated(main%Ef)) then
      if (size(main%Ef) > 0) eFermi = real(main%Ef(1), c_double)
    end if

    allocate(kCart(3, max(1, main%nKPoint)))
    kCart(:,:) = 0.0_c_double
    do ik = 1, main%nKPoint
      if (main%tPeriodic) then
        kCart(:, ik) = matmul(recMat, real(main%kPoint(:, ik), c_double))
      else
        kCart(:, ik) = real(main%kPoint(:, ik), c_double)
      end if
    end do

    if (nStates > 0) then
      allocate(occFlat(nStates * main%nKPoint * nSpinHams))
      allocate(eneFlat(nStates * main%nKPoint * nSpinHams))
      iOrb = 0
      do iS = 1, nSpinHams
        do ik = 1, main%nKPoint
          do iEig = 1, nStates
            iOrb = iOrb + 1
            occFlat(iOrb) = real(main%filling(iEig, ik, iS), c_double)
            eneFlat(iOrb) = real(main%eigen(iEig, ik, iS), c_double)
          end do
        end do
      end do
    else
      allocate(occFlat(1), eneFlat(1))
      occFlat(1) = 0.0_c_double
      eneFlat(1) = 0.0_c_double
    end if

    if (hasReal .and. nFull > 0) then
      allocate(eigReFlat(nFull * nFull * main%nKPoint * nSpinHams))
      iOrb = 0
      do iS = 1, nSpinHams
        do ik = 1, main%nKPoint
          do iEig = 1, nFull
            do iOrbSp = 1, nFull
              iOrb = iOrb + 1
              eigReFlat(iOrb) = real(eigReal(iOrbSp, iEig, ik, iS), c_double)
            end do
          end do
        end do
      end do
      allocate(eigImFlat(1))
      eigImFlat(1) = 0.0_c_double
    else if (hasCplx .and. nFull > 0) then
      allocate(eigReFlat(nFull * nFull * main%nKPoint * nSpinHams))
      allocate(eigImFlat(nFull * nFull * main%nKPoint * nSpinHams))
      iOrb = 0
      do iS = 1, nSpinHams
        do ik = 1, main%nKPoint
          do iEig = 1, nFull
            do iOrbSp = 1, nFull
              iOrb = iOrb + 1
              eigReFlat(iOrb) = real(real(eigCplx(iOrbSp, iEig, ik, iS), dp), c_double)
              eigImFlat(iOrb) = real(aimag(eigCplx(iOrbSp, iEig, ik, iS)), c_double)
            end do
          end do
        end do
      end do
    else
      allocate(eigReFlat(1), eigImFlat(1))
      eigReFlat(1) = 0.0_c_double
      eigImFlat(1) = 0.0_c_double
    end if

    if (main%isLinResp .and. allocated(main%energiesCasida)) then
      nExc = size(main%energiesCasida)
      allocate(casidaArr(max(1, nExc)))
      if (nExc > 0) casidaArr(1:nExc) = real(main%energiesCasida(1:nExc), c_double)
    else
      nExc = 0
      allocate(casidaArr(1))
      casidaArr(1) = 0.0_c_double
    end if

    if (main%isLinResp .and. allocated(main%occNatural)) then
      nNat = size(main%occNatural)
      allocate(natOccArr(max(1, nNat)))
      if (nNat > 0) natOccArr(1:nNat) = real(main%occNatural(1:nNat), c_double)
    else
      nNat = 0
      allocate(natOccArr(1))
      natOccArr(1) = 0.0_c_double
    end if

    rc = aim_dftbplus_h5_export_c( &
        & trim(outPath) // c_null_char, &
        & trim(wfxPathOpt) // c_null_char, &
        & trim(titleStr) // c_null_char, &
        & trim(keywordsStr) // c_null_char, &
        & trim(modelStr) // c_null_char, &
        & trim(hamStr) // c_null_char, &
        & trim(adjustl(releaseName)) // c_null_char, &
        & trim(shapeStr) // c_null_char, &
        & int(nAtom, c_int32_t), &
        & atZ, atZVal, reshape(real(main%coord0(1:3, 1:nAtom), c_double), [3 * nAtom]), &
        & atSpec, reshape(latMat, [9]), reshape(recMat, [9]), &
        & real(main%cellVol, c_double), &
        & merge(1_c_int32_t, 0_c_int32_t, main%tPeriodic), &
        & merge(1_c_int32_t, 0_c_int32_t, main%tHelical), &
        & real(main%nrChrg, c_double), nElecTot, nAlpha, nBeta, int(mult, c_int32_t), &
        & eTot, eMermin, eElec, eRep, eScc, eFermi, &
        & merge(1_c_int32_t, 0_c_int32_t, main%tSccCalc), &
        & merge(1_c_int32_t, 0_c_int32_t, main%hamiltonianType == hamiltonianTypes%xtb), &
        & merge(1_c_int32_t, 0_c_int32_t, main%t2Component), &
        & merge(1_c_int32_t, 0_c_int32_t, main%isLinResp), &
        & merge(1_c_int32_t, 0_c_int32_t, allocated(main%reks)), &
        & merge(1_c_int32_t, 0_c_int32_t, main%geometryChanges%tMd), &
        & int(main%nSpin, c_int32_t), int(nSpinHams, c_int32_t), &
        & int(main%nKPoint, c_int32_t), int(nStates, c_int32_t), &
        & reshape(kCart(:, 1:max(1, main%nKPoint)), [3 * max(1, main%nKPoint)]), &
        & real(main%kWeight(1:max(1, main%nKPoint)), c_double), &
        & occFlat, eneFlat, &
        & int(nSpecies, c_int32_t), spSyms(1), 16_c_int32_t, &
        & spZ, spZVal, spNShell, spNOrb, int(mShell, c_int32_t), reshape(shAng, [mShell * nSpecies]), &
        & int(nOrb, c_int32_t), int(nFull, c_int32_t), &
        & oAtom, oSpec, oShell, oL, oM, oQ0, oQOut, aQOut, aQNet, aQSpin, &
        & merge(1_c_int32_t, 0_c_int32_t, hasReal), eigReFlat, &
        & merge(1_c_int32_t, 0_c_int32_t, hasCplx), eigImFlat, &
        & int(nExc, c_int32_t), casidaArr, int(nNat, c_int32_t), natOccArr)

    if (rc == 0 .and. aim_dftbplus_direct_available()) then
      block
        character(len=:), allocatable :: directEnv
        integer :: nCps, nBasins, drc
        call getEnvVar('DFTBPLUS_AIM_DIRECT', directEnv)
        if (allocated(directEnv)) then
          if (trim(adjustl(directEnv)) == '1') then
            drc = aim_dftbplus_direct_analyze(outPath, nAtom, main%coord0(1:3, 1:nAtom), &
                & real(atZ, dp), real(atZVal, dp), real(aQOut, dp), 0, nCps, nBasins)
          end if
        end if
      end block
    end if

  end subroutine aim_dftbplus_write_h5_file

#:endif


  !> Main post-run AIM export entry point called from runDftbPlus.
  subroutine aim_dftbplus_export(env, main)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Main DFTB+ program state
    type(TDftbPlusMain), intent(in) :: main

#:if WITH_AIM_WFX or WITH_AIM_H5
    character(len=:), allocatable :: envDir, prefix, envWfxPath, localWfxPath, envH5Path, localH5Path
    character(len=:), allocatable :: passWfx
    logical :: envActive, hasReal, hasCplx, wroteEnvWfx, wroteLocalWfx
    integer :: nFull, nSpinHams
    real(dp), allocatable :: eigReal(:,:,:,:)
    complex(dp), allocatable :: eigCplx(:,:,:,:)

    if (.not. aim_dftbplus_export_enabled(env, main)) return

    call aim_dftbplus_get_export_dir(env, envDir, envActive)
    call aim_dftbplus_get_prefix(env, prefix)

    nFull = main%denseDesc%fullSize
    nSpinHams = size(main%eigen, dim=3)
    call collect_real_eigvecs(env, main, nFull, nSpinHams, eigReal, hasReal)
    call collect_cplx_eigvecs(env, main, nFull, nSpinHams, eigCplx, hasCplx)

    if (env%tGlobalLead) then
      wroteEnvWfx = .false.
      wroteLocalWfx = .false.
      envWfxPath = ''
      localWfxPath = ''
      if (envActive) then
        call aim_dftbplus_mkdir_p(envDir)
      #:if WITH_AIM_WFX
        envWfxPath = joinPaths(envDir, trim(prefix) // '.aim.wfx')
        call aim_dftbplus_write_wfx_file(envWfxPath, main, hasReal, eigReal, hasCplx, eigCplx)
        wroteEnvWfx = .true.
      #:endif
      end if
      if (main%tWriteAIMWFX) then
      #:if WITH_AIM_WFX
        localWfxPath = trim(prefix) // '.aim.wfx'
        if (.not. envActive .or. trim(localWfxPath) /= trim(envWfxPath)) then
          call aim_dftbplus_write_wfx_file(localWfxPath, main, hasReal, eigReal, hasCplx, eigCplx)
        end if
        wroteLocalWfx = .true.
      #:endif
      end if
    #:if WITH_AIM_H5
      if (envActive) then
        envH5Path = joinPaths(envDir, trim(prefix) // '.aim.h5')
        if (wroteEnvWfx) then
          passWfx = envWfxPath
        else
          passWfx = ''
        end if
        call aim_dftbplus_write_h5_file(envH5Path, passWfx, main, hasReal, eigReal, hasCplx, eigCplx)
      end if
      if (main%tWriteAIMH5) then
        localH5Path = trim(prefix) // '.aim.h5'
        if (.not. envActive .or. trim(localH5Path) /= trim(envH5Path)) then
          if (wroteLocalWfx) then
            passWfx = localWfxPath
          else
            passWfx = ''
          end if
          call aim_dftbplus_write_h5_file(localH5Path, passWfx, main, hasReal, eigReal, hasCplx, &
              & eigCplx)
        end if
      end if
    #:endif
    end if
#:else
    if (env%tGlobalLead .and. (main%tWriteAIMWFX .or. main%tWriteAIMH5)) return
#:endif

  end subroutine aim_dftbplus_export

end module dftbp_dftbplus_aimexport

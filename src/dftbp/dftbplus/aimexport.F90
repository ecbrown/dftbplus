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
  use iso_c_binding, only : c_char, c_int, c_null_char
  use dftbp_common_accuracy, only : dp, lc
  use dftbp_common_constants, only : pi, shellNames, symbolToNumber
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_file, only : closeFile, openFile, TFileDescr
  use dftbp_common_filesystem, only : getEnvVar, joinPaths
  use dftbp_common_hamiltoniantypes, only : hamiltonianTypes
  use dftbp_common_release, only : releaseName
  use dftbp_dftb_spin, only : qm2ud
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
  #:if WITH_AIM_WFX
    call aim_dftbplus_get_export_dir(env, envDir, envActive)
    enabled = main%tWriteAIMWFX .or. envActive
  #:else
    if (env%tGlobalLead .and. main%tWriteAIMWFX) enabled = .false.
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


  !> Main post-run AIM export entry point called from runDftbPlus.
  subroutine aim_dftbplus_export(env, main)

    !> Computing environment
    type(TEnvironment), intent(in) :: env

    !> Main DFTB+ program state
    type(TDftbPlusMain), intent(in) :: main

#:if WITH_AIM_WFX
    character(len=:), allocatable :: envDir, prefix, envWfxPath, localWfxPath
    logical :: envActive, hasReal, hasCplx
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
      if (envActive) then
        call aim_dftbplus_mkdir_p(envDir)
        envWfxPath = joinPaths(envDir, trim(prefix) // '.aim.wfx')
        call aim_dftbplus_write_wfx_file(envWfxPath, main, hasReal, eigReal, hasCplx, eigCplx)
      end if
      if (main%tWriteAIMWFX) then
        localWfxPath = trim(prefix) // '.aim.wfx'
        if (.not. envActive .or. trim(localWfxPath) /= trim(envWfxPath)) then
          call aim_dftbplus_write_wfx_file(localWfxPath, main, hasReal, eigReal, hasCplx, eigCplx)
        end if
      end if
    end if
#:else
    if (env%tGlobalLead .and. main%tWriteAIMWFX) return
#:endif

  end subroutine aim_dftbplus_export

end module dftbp_dftbplus_aimexport

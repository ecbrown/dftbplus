!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2026  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Optional direct libaim 0.0.1 C17 bridge (active only when AIM_DIRECT=ON).
module dftbp_dftbplus_aimbridge
  use iso_c_binding, only : c_char, c_double, c_int32_t, c_null_char
  use dftbp_common_accuracy, only : dp
  implicit none (type, external)

  private
  public :: aim_dftbplus_direct_available
  public :: aim_dftbplus_direct_version
  public :: aim_dftbplus_direct_analyze

  interface
    subroutine aim_dftbplus_direct_version_c(maj, min, pat) &
        & bind(C, name='aim_dftbplus_direct_version_c')
      import :: c_int32_t
      integer(c_int32_t), intent(out) :: maj, min, pat
    end subroutine aim_dftbplus_direct_version_c

    function aim_dftbplus_direct_analyze_c( &
        & h5_path_opt, n_atoms, center_xyz, atomic_numbers, nuclear_charges, atom_qout, &
        & n_threads, n_cps_out, n_basins_out) result(rc) &
        & bind(C, name='aim_dftbplus_direct_analyze_c')
      import :: c_char, c_double, c_int32_t
      character(kind=c_char), intent(in) :: h5_path_opt(*)
      integer(c_int32_t), value, intent(in) :: n_atoms, n_threads
      real(c_double), intent(in) :: center_xyz(*), atomic_numbers(*)
      real(c_double), intent(in) :: nuclear_charges(*), atom_qout(*)
      integer(c_int32_t), intent(out) :: n_cps_out, n_basins_out
      integer(c_int32_t) :: rc
    end function aim_dftbplus_direct_analyze_c
  end interface

contains

  !> Return whether direct libaim 0.0.1 bridge was compiled into DFTB+.
  logical function aim_dftbplus_direct_available() result(avail)

  #:if AIM_DIRECT
    avail = .true.
  #:else
    avail = .false.
  #:endif

  end function aim_dftbplus_direct_available


  !> Query linked libaim semantic version (0.0.0 when AIM_DIRECT=OFF).
  subroutine aim_dftbplus_direct_version(maj, min, pat)

    !> Version components
    integer, intent(out) :: maj, min, pat

    integer(c_int32_t) :: cmaj, cmin, cpat

    call aim_dftbplus_direct_version_c(cmaj, cmin, cpat)
    maj = int(cmaj)
    min = int(cmin)
    pat = int(cpat)

  end subroutine aim_dftbplus_direct_version


  !> Run direct libaim critical-point search & flow basin integration over DFTB+ atoms.
  integer function aim_dftbplus_direct_analyze( &
      & h5PathOpt, nAtom, centerXyz, atomicNumbers, nuclearCharges, atomQOut, nThreads, nCps, &
      & nBasins) result(rc)

    !> Optional .aim.h5 path to update with topology & basins
    character(len=*), intent(in) :: h5PathOpt

    !> Number of atoms
    integer, intent(in) :: nAtom

    !> Thread count (0 = all cores)
    integer, intent(in) :: nThreads

    !> Atomic coordinates [3, nAtom] in bohr
    real(dp), intent(in) :: centerXyz(3, nAtom)

    !> Atomic numbers [nAtom]
    real(dp), intent(in) :: atomicNumbers(nAtom)

    !> Valence core charges [nAtom]
    real(dp), intent(in) :: nuclearCharges(nAtom)

    !> Converged Mulliken atomic populations [nAtom]
    real(dp), intent(in) :: atomQOut(nAtom)

    !> Output CP and basin counts
    integer, intent(out) :: nCps, nBasins

    integer(c_int32_t) :: ncC, nbC, rcC

    rcC = aim_dftbplus_direct_analyze_c( &
        & trim(h5PathOpt) // c_null_char, &
        & int(nAtom, c_int32_t), &
        & reshape(real(centerXyz, c_double), [3 * nAtom]), &
        & real(atomicNumbers, c_double), &
        & real(nuclearCharges, c_double), &
        & real(atomQOut, c_double), &
        & int(nThreads, c_int32_t), &
        & ncC, nbC)
    nCps = int(ncC)
    nBasins = int(nbC)
    rc = int(rcC)

  end function aim_dftbplus_direct_analyze

end module dftbp_dftbplus_aimbridge

set(curdir ${CMAKE_CURRENT_SOURCE_DIR})

set(sources-fpp
  ${curdir}/aim_dftbplus_bridge.F90
  ${curdir}/aimexport.F90
  ${curdir}/apicallback.F90
  ${curdir}/eigenvects.F90
  ${curdir}/elstattypes.F90
  ${curdir}/forcetypes.F90
  ${curdir}/hsdhelpers.F90
  ${curdir}/initprogram.F90
  ${curdir}/inputconversion.F90
  ${curdir}/inputdata.F90
  ${curdir}/main.F90
  ${curdir}/mainio.F90
  ${curdir}/outputfiles.F90
  ${curdir}/oldcompat.F90
  ${curdir}/parser.F90
  ${curdir}/qdepextpotgen.F90
  ${curdir}/qdepextpotproxy.F90
  ${curdir}/specieslist.F90
  ${curdir}/transportio.F90
)

if(WITH_API)
  list(APPEND sources-fpp ${curdir}/mainapi.F90)
endif()

set(sources-c
  ${curdir}/aim_dftbplus_bridge.c
  ${curdir}/aim_dftbplus_h5.c
)
set_property(SOURCE ${curdir}/aim_dftbplus_bridge.c PROPERTY C_STANDARD 17)
set_property(SOURCE ${curdir}/aim_dftbplus_h5.c PROPERTY C_STANDARD 17)

add_subdirectory(input)

set(ALL-SOURCES-FPP ${ALL-SOURCES-FPP} ${sources-fpp} PARENT_SCOPE)
set(ALL-SOURCES-C ${ALL-SOURCES-C} ${sources-c} PARENT_SCOPE)

project(isbaPseudo LANGUAGES Fortran)

set(SOURCES pseudo.ftn anal.ftn chkbnd.ftn chkgrd.ftn clnext.ftn headfoot.ftn increm.ftn initf.ftn manuel.ftn openfl.ftn quitte.ftn readfld.ftn reject.ftn sublbl.ftn writfld.ftn)
add_executable(isbaPseudo ${SOURCES})

set_source_files_properties(${SOURCES} PROPERTIES LANGUAGE Fortran)
set_target_properties(isbaPseudo PROPERTIES LINKER_LANGUAGE Fortran)

#add_dependencies(isbaPseudo ${PROJECT_NAME}_build_info)

target_compile_options(isbaPseudo PRIVATE
  $<$<COMPILE_LANGUAGE:Fortran>:-fpp>
)

string(REPLACE " -stand f08" "" CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}")
string(REPLACE "-warn all" "" CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}")

target_link_libraries(isbaPseudo PRIVATE
  rmn::rmn
  tdpack
)
if (DEFINED CMAKE_INSTALL_RPATH)
  set_target_properties(isbaPseudo PROPERTIES
     BUILD_RPATH ${CMAKE_INSTALL_RPATH}
  )
endif()

add_custom_command(
    TARGET isbaPseudo
    POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E echo "Copy 'isbaPseudo' to ${CMAKE_INSTALL_PREFIX}/midas-isbaPseudo${AddToProgName}-`${CMAKE_SOURCE_DIR}/midas.version`.Abs"
    COMMAND cp isbaPseudo ${CMAKE_INSTALL_PREFIX}/midas-isbaPseudo${AddToProgName}-`${CMAKE_SOURCE_DIR}/midas.version`.Abs
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)

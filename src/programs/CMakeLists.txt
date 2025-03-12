add_executable(energyNorm energyNorm.f90)
target_link_libraries(energyNorm PRIVATE MPI::MPI_Fortran rmn::rmn-ompi rpncomm::rpncomm vgrid::vgrid midas 
irc random ${HDF5_Libraries} hpcoperf)

add_executable(letkf letkf.f90)
target_link_libraries(letkf PRIVATE MPI::MPI_Fortran rmn::rmn-ompi rpncomm::rpncomm vgrid::vgrid midas 
${SQLITE_Libraries} ${rttov_LIBRARIES} ${HDF5_Libraries} burpmodule irc random hpcoperf)

set(PROJECT_PROGRAMS energyNorm letkf)

foreach(prog ${PROJECT_PROGRAMS})
  set_target_properties(${prog} PROPERTIES 
    POSITION_INDEPENDENT_CODE ON
    OUTPUT_NAME midas-${prog}_${AddToProgName}.Abs
    COMPILE_FLAGS "${MPI_COMPILE_FLAGS}"
    LINK_FLAGS "${MPI_LINK_FLAGS}")
endforeach()

install(TARGETS ${PROJECT_PROGRAMS} RUNTIME DESTINATION ${CMAKE_INSTALL_PREFIX})

file(WRITE ${CMAKE_BINARY_DIR}/install_programs_script.cmake "
    execute_process(
        COMMAND ${CMAKE_SOURCE_DIR}/midas.version.sh
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE TRUE_VERSION
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    foreach(prog ${PROJECT_PROGRAMS})
        set(old_name \"${CMAKE_INSTALL_PREFIX}/midas-\${prog}_${AddToProgName}.Abs\")
        set(new_name \"${CMAKE_INSTALL_PREFIX}/midas-\${prog}_${AddToProgName}-\${TRUE_VERSION}.Abs\")
        file(RENAME  \"\${old_name}\" \"\${new_name}\")
    endforeach()
")

# Install the custom script to run after the targets are installed
install(SCRIPT ${CMAKE_BINARY_DIR}/install_programs_script.cmake)

set_property(
  DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  PROPERTY ADDITIONAL_MAKE_CLEAN_FILES "${CMAKE_CURRENT_BINARY_DIR}/*.Abs")

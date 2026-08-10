#project(surfaceoa LANGUAGES Fortran)

set(PROJECT_PROGRAMS sfcsta oaprgg oafyl oachk oarej oahor oapsgg tdeep tscreen oapszz sno1gs snoage)

add_executable(sfcsta sfcsta.f90)

add_executable(oaprgg oaprgg.f90 gglalo.f90 grgg.f90 hapnm.f90 pcalc.f90 pqrint.f90 prepngg.f90
  preungg.f90 rdcdgg.f90 rrlalo.f90 prepnrg.f90 preunrg.f90 wrtlalo.f90 prehrrg.f90 blalo.f90
  rdcdb.f90 ggfiln.f90 hagg.f90 ggsym.f90 sendmsg.f90 bounds.f90 epsil2.f90 epsilo2.f90 alpnm2.f90 aslpnm2.f90
  gwaqdn.f90 smth2.f90 qdagwn.f90 ggaspn.f90 spaggn.f90 dflerms.f90 fft91a.f90 fax.f90 fftrig.f90 vpassa.f90 vpassb.f90)

add_executable(oafyl oafyl.f90 altxgrp.f90 bndadj.f90 brpused.f90
  brpsup.f90 c40toi.f90 comprs.f90 doclus.f90 dores.f90 dosup.f90 gensup.f90 ggwrot.f90 grilmin.f90 itoc40.f90
  limite.f90 linkbrp.f90 linkob.f90 nxtcov.f90 oagrid.f90 oapren.f90 pacstn.f90
  reside.f90 sesahu.f90 sfcdeco.f90 stalvl.f90 table.f90
  trial.f90 sglogg.f90 sll.f90 rsfcres.f90 facreg.f90 shuahr.f90 idextrap.f90 pacdata.f90 unpdata.f90
  sendmsg.f90 latid.f90 inthor1.f90 inthor2.f90 scint1.f90 scint2.f90 sfbsup.f90 getcoo.f90 readelm.f90
  readft.f90 readlbl.f90 writlbl.f90 nrdcov.f90 dflerms.f90 idtypoa.f90 intemod.f90 slcc.f90 sfcext.f90 afix.f90)

add_executable(oachk oachk.f90 dopass.f90 pacdata.f90 unpdata.f90 stnsch.f90 latid.f90 stngthr.f90 setmvmx.f90
  covarn.f90 anal2d.f90 readlbl.f90 writlbl.f90 nrdcov.f90 ismin.f90 covar1.f90 stp.f90 uvtran.f90 isamax.f90)

add_executable(oarej oarej.f90 dorej.f90 dsfuv.f90 msktrf.f90 rejcoa.f90 readlbl.f90 writlbl.f90 pacdata.f90 unpdata.f90
  getcoo.f90 idtypoa.f90 readelm.f90 sendmsg.f90 dflerms.f90)

add_executable(oahor oahor.f90 dohor.f90 ecrres.f90 init0.f90 intopo.f90 stnsch.f90 latid.f90 setmvmx.f90
  stngthr.f90 covarn.f90 anal2d.f90 readlbl.f90 writlbl.f90 nrdcov.f90 intemod.f90 stp.f90 ismin.f90
  covar1.f90 pacdata.f90 unpdata.f90 uvtran.f90 isamax.f90 afix.f90)

add_executable(oapsgg oapsgg.f90 cmpltar.f90 dogggg.f90 ggggn.f90 mesahu.f90 mfoew.f90 mhuaes.f90 psangg.f90
  psrsgg.f90 wxytl2.f90 readft.f90 sendmsg.f90 prefil.f90 bounds.f90 ggfiln.f90 gwaqdn.f90 smth2.f90
  qdagwn.f90 ggaspn.f90 spaggn.f90 readlbl.f90 writlbl.f90 dflerms.f90 fft91a.f90 fax.f90 fftrig.f90 vpassa.f90 vpassb.f90)

add_executable(tdeep tdeep.f90)

add_executable(tscreen tscreen.f90 qcts.f90)

add_executable(oapszz oapszz.f90 sfanzz.f90 filtres.f90 ajusrad.f90 readlbl.f90 writlbl.f90 readft.f90 bounds.f90 sendmsg.f90 dflerms.f90)

add_executable(sno1gs sno1gs.f90 melt.f90 reglalo.f90 qcsno.f90 rdintrp.f90 rdblak.f90 rdqc.f90)

add_executable(snoage snoage.f90)

string(REPLACE " -stand f18" "" CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}")
string(REPLACE "-warn all" "" CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}")

foreach(prog ${PROJECT_PROGRAMS})
  add_dependencies(${prog} ${PROJECT_NAME}_build_info)

  set_target_properties(${prog} PROPERTIES LINKER_LANGUAGE Fortran)

  target_link_libraries(${prog} PRIVATE
    rmn::rmn
    tdpack
  )

  if (DEFINED CMAKE_INSTALL_RPATH)
    set_target_properties(${prog} PROPERTIES
      BUILD_RPATH ${CMAKE_INSTALL_RPATH}
    )
  endif()

  add_custom_command(
      TARGET ${prog}
      POST_BUILD

      COMMAND ${CMAKE_COMMAND} -E echo Move '${prog}' to ${CMAKE_INSTALL_PREFIX}/midas-sfcoa.${prog}${AddToProgName}-`${CMAKE_SOURCE_DIR}/midas.version`.Abs
      COMMAND mv ${prog} ${CMAKE_INSTALL_PREFIX}/midas-sfcoa.${prog}${AddToProgName}-`${CMAKE_SOURCE_DIR}/midas.version`.Abs

      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  )
endforeach()

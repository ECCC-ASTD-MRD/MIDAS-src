##OBJECT: objbog
#
##LIBRARIES: librmn
#
##MODULES:  objbog.f  tpburp.f 
#
##CMOI_PLATFORM  op_linux
#            
##BUILD_LIB: no

SRC = objbog.f tpburp.f
EXEC = sfc.objbog

LIBRMN=rmn_015.1

objbog_linux:
	. /cnfs/ops/cmoi/afsivdv/migration/Ubuntu/compiler_rmnlib
	s.compile -src $(SRC) -o $(EXEC) -librmn $(LIBRMN)

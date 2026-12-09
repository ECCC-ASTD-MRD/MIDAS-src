
##OBJECT: libsfc32
#MY_FFLAGS=-C -g

#================================================================================================
#================================================================================================
# BEGINING OF section added by Andre Plante March 2015

default: all

ifeq ($(ORDENV_PLAT),ubuntu-14.04-amd64-64)
   COMPILE=s.compile -src
   LIBRMN=-librmn rmn_016.2
   FFLAGS="-fp-model source $(MY_FFLAGS)"
   OPT_LEVEL=
   all: ubuntu-14.04-amd64-64
endif

ifeq ($(ORDENV_PLAT),ubuntu-18.04-skylake-64)
   COMPILE=s.compile -src
   LIBRMN=-librmn rmn_19.6.0 
   FFLAGS="-fp-model source $(MY_FFLAGS)"
   OPT_LEVEL=
   all: ubuntu-18.04-skylake-64
endif


ifeq ($(ORDENV_PLAT),rhel-8-icelake-64)
   COMPILE=s.f90 -src
   LIBRMN=-lrmn
   FFLAGS=-fp-model source
   OPT_LEVEL=
   all: rhel-8-icelake-64
endif

#FFLAGS = '-fp-model source'
#(s.f90 already sets defaults for FFLAGS to '-fp-model source -static-intel')

ifeq ($(ORDENV_PLAT),rhel-9-graniterapids-64)
   COMPILE=s.f90
   LIBRMN=-Bstatic -ltdpack -lrmn -lApp  -Bdynamic
   FFLAGS=
   OPT_LEVEL=-O2
   all: rhel-9-graniterapids-64
endif

ubuntu-14.04-amd64-64:
	. ssmuse-sh -d /fs/ssm/hpco/tmp/eccc/201402/03/base  -d /fs/ssm/hpco/exp/intel-2016.1.156 ;\
	. ssmuse-sh -p /fs/ssm/hpco/exp/jdm536/code-tools/code-tools_2.0_all ;\
	. r.load.dot rpn/libs/16.2 ;\
	make libsfc64 ;\

ubuntu-18.04-skylake-64:
	. r.env.dot --arch skylake ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/code-tools/01.3 ;\
	. r.load.dot /fs/ssm/comm/eccc/all/opt/intelcomp/intelpsxe-cluster-19.0.3.199 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/libs/19.6.0 ;\
	make libsfc64 ;\

rhel-8-icelake-64:
	. r.load.dot /fs/ssm/eccc/mrd/rpn/code-tools/20240719/env/inteloneapi-2022.1.2 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/libs/20250129-alpha ;\
	make libsfc64 ;\

rhel-9-graniterapids-64:
	. r.load.dot /fs/ssm/eccc/mrd/rpn/code-tools/20250708/env/inteloneapi-2025.1.0 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/libs/20250710 ;\
	make libsfc64 ;\


# END OF section added by Andre Plante March 2015
#================================================================================================
#================================================================================================

# Original makefile from Bruce Brasnett

SOURCE_oachk= oachk.f90 dopass.f90 pacdata.f90 unpdata.f90 stnsch.f90 latid.f90 stngthr.f90 setmvmx.f90 covarn.f90 anal2d.f90 readlbl.f90 writlbl.f90 nrdcov.f90 \
ismin.f90 covar1.f90 stp.f90 uvtran.f90 isamax.f90

SOURCE_oafyl= oafyl.f90 altxgrp.f90 bndadj.f90 brpused.f90 \
brpsup.f90 c40toi.f90 comprs.f90 doclus.f90 dores.f90 dosup.f90 gensup.f90 ggwrot.f90 grilmin.f90 itoc40.f90 \
limite.f90 linkbrp.f90 linkob.f90 nxtcov.f90 oagrid.f90 oapren.f90 pacstn.f90 \
reside.f90 sesahu.f90 sfcdeco.f90 stalvl.f90 table.f90 \
trial.f90 sglogg.f90 sll.f90 rsfcres.f90 facreg.f90 shuahr.f90 idextrap.f90 pacdata.f90 unpdata.f90 \
sendmsg.f90 latid.f90 inthor1.f90 inthor2.f90 scint1.f90 scint2.f90 sfbsup.f90 getcoo.f90 readelm.f90 \
readft.f90 readlbl.f90 writlbl.f90 nrdcov.f90 dflerms.f90 idtypoa.f90 intemod.f90 slcc.f90 sfcext.f90 afix.f90

SOURCE_oahor= oahor.f90 dohor.f90 ecrres.f90 init0.f90 intopo.f90 stnsch.f90 latid.f90 setmvmx.f90 \
stngthr.f90 covarn.f90 anal2d.f90 readlbl.f90 writlbl.f90 nrdcov.f90 intemod.f90 stp.f90 ismin.f90 \
covar1.f90 pacdata.f90 unpdata.f90 uvtran.f90 isamax.f90 afix.f90

SOURCE_oaprgg= oaprgg.f90 gglalo.f90 grgg.f90 hapnm.f90 pcalc.f90 pqrint.f90 prepngg.f90 \
preungg.f90 rdcdgg.f90 rrlalo.f90 prepnrg.f90 preunrg.f90 wrtlalo.f90 prehrrg.f90 blalo.f90 \
rdcdb.f90 ggfiln.f90 hagg.f90 ggsym.f90 sendmsg.f90 bounds.f90 epsil2.f90 epsilo2.f90 alpnm2.f90 aslpnm2.f90 \
gwaqdn.f90 smth2.f90 qdagwn.f90 ggaspn.f90 spaggn.f90 dflerms.f90 fft91a.f90 fax.f90 fftrig.f90 vpassa.f90 vpassb.f90

SOURCE_oapsgg= oapsgg.f90 cmpltar.f90 dogggg.f90 ggggn.f90 mesahu.f90 mfoew.f90 mhuaes.f90 psangg.f90 \
psrsgg.f90 wxytl2.f90 readft.f90 sendmsg.f90 prefil.f90 bounds.f90 ggfiln.f90 gwaqdn.f90 smth2.f90 \
qdagwn.f90 ggaspn.f90 spaggn.f90 readlbl.f90 writlbl.f90 dflerms.f90 fft91a.f90 fax.f90 fftrig.f90 vpassa.f90 vpassb.f90

SOURCE_oarej= oarej.f90 dorej.f90 dsfuv.f90 msktrf.f90 rejcoa.f90 readlbl.f90 writlbl.f90 pacdata.f90 unpdata.f90 \
getcoo.f90 idtypoa.f90 readelm.f90 sendmsg.f90 dflerms.f90

SOURCE_sfcsta=sfcsta.f90

SOURCE_anom1g=anom1g.f90

SOURCE_oapszz = oapszz.f90 sfanzz.f90 filtres.f90 ajusrad.f90 readlbl.f90 writlbl.f90 readft.f90 bounds.f90 sendmsg.f90 dflerms.f90

SOURCE_sno1gs = sno1gs.f90 melt.f90 reglalo.f90 qcsno.f90 rdintrp.f90 rdblak.f90 rdqc.f90

SOURCE_tscreen = tscreen.f90 qcts.f90

SOURCE_snoage = snoage.f90

SOURCE_snoalb = snoalb.f90 rdglmq.f90 calcalb.f90 reglalo.f90

SOURCE_curclim = curclim.f90

SOURCE_tdeep = tdeep.f90

SOURCE_adjtopo = adjtopo.f90 mlapse.f90

SOURCE_usewind = usewind.f90

SOURCE_intbias = intbias.f90 extcoo.f90 biasadj.f90 derdate.f90
#

libsfc64: sfc.oafyl sfc.oachk sfc.oahor sfc.oaprgg sfc.oapsgg sfc.oarej sfc.sfcsta sfc.anom1g sfc.oapszz sfc.sno1gs sfc.tscreen sfc.snoage sfc.snoalb sfc.curclim sfc.tdeep sfc.adjtopo sfc.usewind sfc.intbias clean

sfc.oachk: clean
#
	$(COMPILE) $(SOURCE_oachk) -o   $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.oafyl: clean
#
	$(COMPILE) $(SOURCE_oafyl) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.oahor: clean
#
	$(COMPILE) $(SOURCE_oahor) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.oaprgg: clean
#
	$(COMPILE) $(SOURCE_oaprgg) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.oapsgg: clean
#
	$(COMPILE) $(SOURCE_oapsgg) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.oarej: clean

	$(COMPILE) $(SOURCE_oarej) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.sfcsta: clean
#
	$(COMPILE) $(SOURCE_sfcsta) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.anom1g: clean
#
	$(COMPILE) $(SOURCE_anom1g) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.oapszz: clean
#
	$(COMPILE) $(SOURCE_oapszz) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.sno1gs: clean
#
	$(COMPILE) $(SOURCE_sno1gs) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.tscreen: clean
#
	$(COMPILE) $(SOURCE_tscreen) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

sfc.snoage: clean
	$(COMPILE) $(SOURCE_snoage) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@
#

sfc.snoalb: clean
	$(COMPILE) $(SOURCE_snoalb) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

#
sfc.curclim: clean
	$(COMPILE) $(SOURCE_curclim) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

#
sfc.tdeep: clean
	$(COMPILE) $(SOURCE_tdeep) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

#
sfc.adjtopo: clean
	$(COMPILE) $(SOURCE_adjtopo) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

#
sfc.usewind: clean
	$(COMPILE) $(SOURCE_usewind) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@

#
sfc.intbias: clean
	$(COMPILE) $(SOURCE_intbias) -o $@ $(OPT_LEVEL) $(LIBRMN)  $(FFLAGS) 
	chmod 755 $@


tidy     :
	rm -f *.o

clean    : tidy
	rm -f *.f *.export *.so *.sl *.a *.mod

distclean :
	rm -f sfc.*

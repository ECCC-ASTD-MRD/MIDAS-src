#MY_FFLAGS=-g -C

exename=d.isba.pseudo

# L'ordre des decks est specifie pour que le compilateur debute par pseudo.ftn qui contient
# le module glb_param utilise par d'autres decks.

DECKS="pseudo.ftn anal.ftn chkbnd.ftn chkgrd.ftn clnext.ftn headfoot.ftn increm.ftn \
       initf.ftn manuel.ftn openfl.ftn quitte.ftn readfld.ftn reject.ftn sublbl.ftn \
       writfld.ftn"

#================================================================================================
#================================================================================================
# BEGINING OF section added by Andre Plante March 2015

default: all

ifeq ($(ORDENV_PLAT),ubuntu-14.04-amd64-64)
   FFLAGS="-fp-model source $(MY_FFLAGS)"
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
   COMPILE=s.compile -src
   LIBRMN=-librmn 
   FFLAGS="-fp-model source $(MY_FFLAGS)"
   OPT_LEVEL=
   all: rhel-8-icelake-64
endif


#FFLAGS = '-fp-model source'
#(s.f90 already sets defaults for FFLAGS to '-fp-model source -static-intel')

ifeq ($(ORDENV_PLAT),rhel-9-graniterapids-64)
   COMPILE=s.f90 
   LIBRMN=-Bstatic -ltdpack -lrmn -lApp  -Bdynamic
   FFLAGS=                  
   OPT_LEVEL=2
   all: rhel-9-graniterapids-64
endif



ubuntu-12.04-amd64-64:
	. ssmuse-sh -d hpcs/201402/02/base -d hpcs/201402/02/intel13sp1u2 -d rpn/libs/15.2 ;\
	. s.ssmuse.dot ENV/d/x/modelutils/modelutils_1.3.0-rc3 ;\
	make d.isba.pseudo ;\

ubuntu-14.04-amd64-64:
	. ssmuse-sh -d /fs/ssm/hpco/tmp/eccc/201402/03/base  -d /fs/ssm/hpco/exp/intel-2016.1.156 ;\
	. ssmuse-sh -p /fs/ssm/hpco/exp/jdm536/code-tools/code-tools_2.0_all ;\
	. r.load.dot rpn/libs/16.2 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/MIG/ENV/d/modelutils/modelutils_1.4-LTS.5 ;\
	make d.isba.pseudo ;\

ubuntu-18.04-skylake-64:
	. r.env.dot --arch skylake ;\
        . r.load.dot /fs/ssm/eccc/mrd/rpn/code-tools/01.3 ;\
        . r.load.dot /fs/ssm/comm/eccc/all/opt/intelcomp/intelpsxe-cluster-19.0.3.199 ;\
        . r.load.dot /fs/ssm/eccc/mrd/rpn/libs/19.6.0 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/MIG/ENV/d/modelutils/modelutils_1.5-u1.rc1 ;\
        make d.isba.pseudo ;\


rhel-8-icelake-64:
	. r.load.dot /fs/ssm/eccc/mrd/rpn/code-tools/ENV/cdt-1.6.2/SCIENCE/inteloneapi-2022.1.2 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/libs/20230531;\
	. r.load.dot eccc/mrd/rpn/MIG/ENV/d/x/modelutils/modelutils_1.6-u2.1-rc1;\
        make d.isba.pseudo ;\

rhel-9-graniterapids-64:
	. r.load.dot /fs/ssm/eccc/mrd/rpn/code-tools/20250708/env/inteloneapi-2025.1.0 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/libs/20250710 ;\
	. r.load.dot /fs/ssm/eccc/mrd/rpn/models/gem/5.2.5-u3 ;\
	make d.isba.pseudo ;\


# END OF section added by Andre Plante March 2015
#================================================================================================
#================================================================================================

d.isba.pseudo:
	${COMPILE} -fpp -diag-disable:1225 -O${OPT_LEVEL} $(DECKS) -o $(exename) ${LIBRMN}  $(FFLAGS)

clean:
	rm -rf .fo *.f *.f90 *.o *.mod ;\

distclean: clean
	rm -f $(exename) ;\

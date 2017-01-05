#!/bin/bash

nompi=$1
if [ "$nompi" = "NOMPI" -o "$nompi" = "nompi" ]; then
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
    echo "!!Compiling for a NON-MPI executable!!"
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
    MPILIB="rpn_commstubs rpn_comm"
    MPIKEY=""
    ABSTAG="_NOMPI"
else
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
    echo "!!Compiling for an MPI executable!!"
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
    MPILIB="rpn_comm"
    MPIKEY="-mpi"
fi

if [ "${ORDENV_PLAT}" = sles-11-haswell-64-xc40 ];then
    echo "Switching ORDENV_PLAT from '${ORDENV_PLAT}' to 'sles-11-broadwell-64-xc40'"
    . ./r.env.dot --arch sles-11-broadwell-64-xc40
    echo ORDENV_PLAT=${ORDENV_PLAT}
fi

if [ "${ORDENV_PLAT}" = ubuntu-14.04-amd64-64 ];then
    FOPTMIZ=2
elif [ "${ORDENV_PLAT}" = sles-11-amd64-64 ];then
    FOPTMIZ=4
elif [ "${ORDENV_PLAT}" = sles-11-broadwell-64-xc40 ];then
    FOPTMIZ=4
else
    echo "This platform 'ORDENV_PLAT=${ORDENV_PLAT}' is not supported.  Only 'ubuntu-14.04-amd64-64' and 'ubuntu-14.04-amd64-64' are."
    exit 1
fi

trunkdir=$PWD

# automatically set the global revision number in comct0.cdk by
# replacing the string XXXXX with the actual revision number
revnum=$(git describe --always --dirty 2>/dev/null || ssh eccc-ppp1 "cd $trunkdir; git describe --always --dirty" 2>/dev/null || echo unkown revision)
cat comct0_template.cdk |sed "s/XXXXX/${revnum}/g" > comct0.cdk
echo " "
echo "-----------------------"
echo "Revision number='$revnum'"
echo "-----------------------"
echo " "

cd ..
[ -d compiledir-enkf_pturb-${ORDENV_PLAT} ] && rm -rf compiledir-enkf_pturb-${ORDENV_PLAT}
mkdir -p compiledir-enkf_pturb-${ORDENV_PLAT}
cd compiledir-enkf_pturb-${ORDENV_PLAT}
rm -f *.o *.f *.f90 *.mod

compiledir=$PWD

varabs=oavar_${ORDENV_PLAT}${ABSTAG}

#----------------------------------------------------------------
#  Set up dependent librarys and tools. 
#---------------------------------------------------------------
## for s.compile
echo "loading hpco/tmp/eccc/201402/06/base"
. ssmuse-sh -d hpco/tmp/eccc/201402/06/base
## for the compiler
if [ "${ORDENV_PLAT}" = ubuntu-14.04-amd64-64 ];then
    echo "loading compiler main/opt/intelcomp/intelcomp-2016.1.156"
    . ssmuse-sh -d main/opt/intelcomp/intelcomp-2016.1.156
elif [ "${ORDENV_PLAT}" = sles-11-amd64-64 -o "${ORDENV_PLAT}" = sles-11-broadwell-64-xc40 ];then
    echo "loading compiler PrgEnv-intel-5.2.82"
    module load PrgEnv-intel/5.2.82
else
    echo "This platform 'ORDENV_PLAT=${ORDENV_PLAT}' is not supported.  Only 'ubuntu-14.04-amd64-64' and 'sles-11-amd64-64' are."
    exit 1
fi

## for rmn, rpncomm
echo "loading eccc/mrd/rpn/libs/16.0"
. ssmuse-sh -d eccc/mrd/rpn/libs/16.0
if [ "${ORDENV_PLAT}" = ubuntu-14.04-amd64-64 ];then
    if [ -n "${MPIKEY}" ]; then
	## for openmpi
	echo "loading main/opt/openmpi/openmpi-1.6.5/intelcomp-2016.1.156"
	. ssmuse-sh -d main/opt/openmpi/openmpi-1.6.5/intelcomp-2016.1.156
    fi
elif [ "${ORDENV_PLAT}" = sles-11-amd64-64 -o "${ORDENV_PLAT}" = sles-11-broadwell-64-xc40 ];then
    true
fi
## for 'vgrid'
echo "loading eccc/cmd/cmdn/vgrid/5.6.8/${COMP_ARCH}"
. ssmuse-sh -d eccc/cmd/cmdn/vgrid/5.6.8/${COMP_ARCH}
## for 'burplib'
echo "loading eccc/cmd/cmda/libs/16.0/${COMP_ARCH}"
. ssmuse-sh -d eccc/cmd/cmda/libs/16.0/${COMP_ARCH}
## For hpcoperf needed for TMG timings
echo "loading main/opt/perftools/perftools-2.0/${COMP_ARCH}"
. ssmuse-sh -d main/opt/perftools/perftools-2.0/${COMP_ARCH}
# For RTTOV 10v3 package...
echo "loading eccc/mrd/rpn/anl/rttov/8.7v1/${COMP_ARCH}"
#. ssmuse-sh -d eccc/mrd/rpn/anl/rttov/8.7v1/${COMP_ARCH}
. ssmuse-sh -d ~erv000/SSM/rttov/8.7v1/${COMP_ARCH}

LIBAPPL="rttov burp_module descrip $MPILIB "
LIBSYS="hpcoperf"
LIBRMN="rmn"
COMPF="-O ${FOPTMIZ} -optf =-mkl -openmp $MPIKEY "

cd ${trunkdir};          ls -1F | grep -v '/' | grep -v "*" | grep -v "@" | cpio -pl $compiledir ; cd $compiledir
cd ${trunkdir}/bgcheck;  ls -1F | grep -v '/' | grep -v "*" | cpio -pl $compiledir ; cd $compiledir
cd ${trunkdir}/shared;   ls -1F | grep -v '/' | grep -v "*" | cpio -pl $compiledir ; cd $compiledir
cd ${trunkdir}/modulopt; ls -1F | grep -v '/' | grep -v "*" | cpio -pl $compiledir ; cd $compiledir

rm -f *.ftn~ *.ftn90~

echo "STARTING COMPILATION AT:"
date

if [ "$nompi" = "NOMPI" -o "$nompi" = "nompi" ] 
then
  echo "compiling updated rpn_comm_stubs (with -mpi)"
  s.compile  $COMPF -mpi -src rpn_comm_stubs.ftn > listingstub 2>&1
  grep -a fail listingstub
  if [ $? = "0" ] ; then exit ; fi
fi
rm -f rpn_comm_stubs.ftn

echo "compiling modulopt (n1qn3)"
SRC0="dcube.ftn ddd.ftn ddds.ftn dystbl.ftn mupdts.ftn n1qn3.ftn n1qn3a.ftn nlis0.ftn"
s.compile  $COMPF -src $SRC0 > listingm 2>&1
grep -aiE 'fail|error' listingm
if [ $? = "0" ] ; then exit ; fi

echo "compiling low-level independent modules"
SRC0="mathphysconstants_mod.ftn90 earthconstants_mod.ftn90 mpi_mod.ftn90 bufr_mod.ftn90 physicsfunctions_mod.ftn90"
s.compile  $COMPF -src $SRC0 > listing0 2>&1
grep -aiE 'fail|error' listing0
if [ $? = "0" ] ; then exit ; fi

echo "compiling most of the new modules"
SRC1="controlvector_mod.ftn90 airsch_mod.ftn90 iasich_mod.ftn90 tovs_mod.ftn90 emissivities_mod.ftn90 fft_mod.ftn90"
SRC1="$SRC1 gaussgrid_mod.ftn90 globalspectraltransform_mod.ftn90 obsspacedata_mod.ftn90 random_mod.ftn90 varnamelist_mod.ftn90 verticalcoord_mod.ftn90"
SRC1="$SRC1 columndata_mod.ftn90 gridstatevector_mod.ftn90"
SRC1="$SRC1 bmatrixensemble_mod.ftn90 bmatrixhi_mod.ftn90"
SRC1="$SRC1 bmatrix_mod.ftn90 minimization_mod.ftn90"
SRC1="$SRC1 airsbgck_mod.ftn90 iasibgck_mod.ftn90 common_iasi_mod.ftn90 ozoneclim_mod.ftn90"
s.compile  $COMPF -src $SRC1 > listing1 2>&1
grep -aiE 'fail|error' listing1
if [ $? = "0" ] ; then exit ; fi

echo "compiling the old modules (cdk90)..."
SRC2="modgps00base.cdk90 modgps01ctmath.cdk90 modgps02wgs84const.cdk90 modgps03diff.cdk90 modgps04profile.cdk90 modgps06gravity.cdk90"
SRC2="$SRC2 modgps05refstruct.cdk90 modgps07geostruct.cdk90 modgps08refop.cdk90 modgps09bend.cdk90"
s.compile  $COMPF -src $SRC2 > listing2 2>&1
grep -aiE 'fail|error' listing2
if [ $? = "0" ] ; then exit ; fi

echo "compiling remaining ftn ftn90..."
filelist=""
for i in *.ftn *.ftn90
do
  xx=`echo $i | grep -v _mod.ftn` 
  filelist="$filelist $xx"
done
s.compile  $COMPF -src $filelist > listing4 2>&1
grep -aiE 'fail|error' listing4
if [ $? = "0" ] ; then exit ; fi

echo "building the executable..."
s.compile $COMPF -libappl $LIBAPPL $LIBEXTRA -libsys $LIBSYS -librmn $LIBRMN -obj *.o -o ${varabs} > listing5 2>&1

grep -aiE 'fail|error' listing?
if [ $? = "0" ] ; then exit; echo "ERROR found: STOP" ; fi

rm -f *.ftn* *.cdk* *.h

if [ ! -f "${varabs}" ]; then
    echo "The binary '${varabs}' has not been produced!"
    exit 1
fi

echo "FINISHED COMPILATION AT:"
date
echo "The program can be found here: ${PWD}/${varabs}"

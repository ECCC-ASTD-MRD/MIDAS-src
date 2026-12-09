#! /usr/bin/env python
# -*- coding: utf-8 -*-

from os import environ
import sys
from bh import bhlib
from bh.actions import package as actions

def _init(b):
   
   environ["BH_PROJECT_NAME"] = "surface-oa"
   environ["BH_PULL_SOURCE_GIT_BRANCH"] = "SURFV4.8.2"

   # Nothing to change below this line
   environ["BH_PULL_SOURCE"] = "%(BH_HERE_DIR)s" % environ
   environ["BH_PACKAGE_NAME"]  = "%(BH_PROJECT_NAME)s" % environ
   environ["BH_PACKAGE_NAMES"] = "%(BH_PROJECT_NAME)s" % environ
   environ["BH_PACKAGE_VERSION"] = ("%(BH_PULL_SOURCE_GIT_BRANCH)s" % environ) + "-" + b.mode
   environ["BH_PACKAGE_CONTROL_DIR"] = "%(BH_HERE_DIR)s" % environ
   environ["SCRIPT_NAME"] = __file__+" -m "+b.mode+" -p "+b.platform % environ
   environ["COMP"] = b.mode
   
def _make(b):
    
    b.shell("""
            set -e
            cd ${BH_PULL_SOURCE}
            REMOTE=$(git remote -v | grep fetch | awk '{print $2}')
            (
             cd ${BH_BUILD_DIR}
             sed -i "s/VERSION_NUMBER_TO_SUBSTITUTE/${BH_PULL_SOURCE_GIT_BRANCH}/" oalib.cdk90
             CONTROL_DIR=${BH_PACKAGE_CONTROL_DIR}/${BH_PROJECT_NAME}/.ssm.d
             echo CONTROL_DIR=${CONTROL_DIR}
             mkdir -p ${CONTROL_DIR}
             CONTROL_FILE=${CONTROL_DIR}/control.json
             echo '{'                                                       > ${CONTROL_FILE}
             echo '  "name": "'${BH_PROJECT_NAME}'",'                      >> ${CONTROL_FILE}
             echo '  "version": "'${BH_PULL_SOURCE_GIT_BRANCH}'",'         >> ${CONTROL_FILE}
             echo '  "platform": "'${BH_PACKAGE_PLATFORM}'",'              >> ${CONTROL_FILE}
             echo '  "maintainer": "bakr.badawy@ec.gc.ca",'               >> ${CONTROL_FILE}
             echo '  "description": "Surface OA code of Bruce Brasnett" '     >> ${CONTROL_FILE}
             echo '}'                                                      >> ${CONTROL_FILE}
             make
             make clean
            )""",environ)
   
def _install(b):
    b.shell("""
        set -e
        (
         set -e
         INSTALL_DIR=${BH_INSTALL_DIR}/bin
         mkdir -p ${INSTALL_DIR}
         cd ${INSTALL_DIR}
         for FILE in $(ls ${BH_BUILD_DIR}/sfc.*)
         do
            mv ${FILE} ${FILE##*/}_${BH_PULL_SOURCE_GIT_BRANCH}
            ln -s ${FILE##*/}_${BH_PULL_SOURCE_GIT_BRANCH} ${FILE##*/}
         done
         mkdir ${BH_INSTALL_DIR}/src
         git archive ${BH_PULL_SOURCE_GIT_BRANCH} --format=tar --remote ${BH_PULL_SOURCE} | gzip > ${BH_INSTALL_DIR}/src/${BH_PROJECT_NAME}_${BH_PULL_SOURCE_GIT_BRANCH}.tar.gz
        )""")

if __name__ == "__main__":
   dr, b = bhlib.init(sys.argv, bhlib.PackageBuilder)
   b.actions.set("init", _init)
   b.actions.set("pull", [actions.pull.git_archive])
   b.actions.set("clean", ["""(cd ${BH_BUILD_DIR}; make clean;make distclean)"""])
   b.actions.set("make", _make)
   b.actions.set("install", _install)
   b.actions.set("package", actions.package.to_ssm)

   b.supported_platforms = [
      "rhel-8-icelake-64",
      "rhel-9-graniterapids",
   ]

   b.supported_modes = [
      "inteloneapi-2022.1.2",
      "inteloneapi-2025.1.0",
   ]
   
   dr.run(b)

# Examples of usage:
#   ./bh-surface_oa.py -p ubuntu-18.04-skylake-64 -m intelpsxe-cluster-19.0.3.199
#   ./bh-surface_oa.py -p ubuntu-18.04-skylake-64 -m intelpsxe-cluster-19.0.3.199 --local
#   ./bh-surface_oa.py -p  rhel-8-icelake-64 -m inteloneapi-2022.1.2 --local
#   ./bh-surface_oa.py -p  rhel-9-graniterapids-64 -m inteloneapi-2025.1.0 --local

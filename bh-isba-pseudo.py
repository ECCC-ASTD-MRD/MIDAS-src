#! /usr/bin/env python
# -*- coding: utf-8 -*-

from os import environ
import sys
from bh import bhlib
from bh.actions import package as actions

def _init(b):
   
   environ["BH_PROJECT_NAME"] = "isba-pseudo"
   environ["BH_PULL_SOURCE_GIT_BRANCH"] = "G2.8.1"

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
             sed -i "s/VERSION_NUMBER_TO_SUBSTITUTE/${BH_PULL_SOURCE_GIT_BRANCH}/" headfoot.ftn
             CONTROL_DIR=${BH_PACKAGE_CONTROL_DIR}/${BH_PROJECT_NAME}/.ssm.d
             echo CONTROL_DIR=${CONTROL_DIR}
             mkdir -p ${CONTROL_DIR}
             CONTROL_FILE=${CONTROL_DIR}/control.json
             echo '{'                                                       > ${CONTROL_FILE}
             echo '  "name": "'${BH_PROJECT_NAME}'",'                      >> ${CONTROL_FILE}
             echo '  "version": "'${BH_PULL_SOURCE_GIT_BRANCH}'",'         >> ${CONTROL_FILE}
             echo '  "platform": "'${BH_PACKAGE_PLATFORM}'",'              >> ${CONTROL_FILE}
             echo '  "maintainer": "bakr.badawy@ec.gc.ca",'                >> ${CONTROL_FILE}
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
         cd ${BH_TOP_BUILD_DIR}
         cp d.isba.pseudo ${INSTALL_DIR}/d.isba.pseudo_${BH_PULL_SOURCE_GIT_BRANCH}
         cd ${INSTALL_DIR}
         ln -s d.isba.pseudo_${BH_PULL_SOURCE_GIT_BRANCH} d.isba.pseudo
         mkdir ${BH_INSTALL_DIR}/src
         git archive ${BH_PULL_SOURCE_GIT_BRANCH} --format=tar --remote ${BH_PULL_SOURCE} | gzip > ${BH_INSTALL_DIR}/src/${BH_PROJECT_NAME}_${BH_PULL_SOURCE_GIT_BRANCH}.tar.gz
        )""")

if __name__ == "__main__":
   dr, b = bhlib.init(sys.argv, bhlib.PackageBuilder)
   b.actions.set("init", _init)
   b.actions.set("pull", [actions.pull.git_archive])
   b.actions.set("clean", ["""(cd ${BH_BUILD_DIR}; make distclean)"""])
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

# Exemple d'appel:
#   ./bh-isba-pseudo.py -p ubuntu-12.04-amd64-64 -m intel13sp1u2
#   ./bh-isba-pseudo.py -p ubuntu-10.04-amd64-64 -m pgi9xx
#   ./bh-isba-pseudo.py -p ubuntu-14.04-amd64-64 -m intel-2016.1.156 --local
#   ./bh-isba-pseudo.py -p ubuntu-18.04-skylake-64 -m intelpsxe-cluster-19.0.3.199 --local
#   ./bh-isba-pseudo.py -p rhel-8-icelake-64 -m inteloneapi-2022.1.2 --local
#   ./bh-isba-pseudo.py -p  rhel-9-graniterapids-64 -m inteloneapi-2025.1.0 --local

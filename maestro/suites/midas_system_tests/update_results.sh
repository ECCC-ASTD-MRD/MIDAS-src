#!/bin/bash

set -eu

suite=${1:?"update_results.sh: You must provide a suite!"}

if [[ "${suite}" = "-h" || "${suite}" = "-help" || "${suite}" = "--help" ]]; then
    cat <<EOF
The tool 'update_results.sh' scans a MIDAS tests suite and for each test that fails:
  * launch the 'update' task,
  * generate a command to copy the updated results into the official repository,
  * generate a command to update the configurations to use the updated directory and
  * generate a command to launch the check only if the three previous operations are done.

At the end, three scripts will be generated:
  * 'commands_update_tests': contains the commands to copy the
  * 'commands_update_configs': contains the commands to update the configuration files to the new versions
  * 'commands_launch_check': contains the commands to launch the 'check' task after each test has been updated
EOF
    exit
fi

if [ -f commands_update_tests ]; then
    echo "update_results.sh: The file 'commands_update_tests' does exist and should not!" >&2
    exit 1
fi
if [ -f commands_update_configs ]; then
    echo "update_results.sh: The file 'commands_update_configs' does exist and should not!" >&2
    exit 1
fi
if [ -f commands_launch_check ]; then
    echo "update_results.sh: The file 'commands_launch_check' does exist and should not!" >&2
    exit 1
fi

if [ -z "${suite}" ]; then
    suite=$(dirname $(true_path $0))
fi
if [ ! -d "${suite}" ]; then
    echo "update_results.sh: The suite given '${suite}' does not exist." >&2
    exit 1
fi

typeset -r REFERENCE_MACHINE=ppp7
typeset -r REFERENCE_UPDATE_MACHINE=ppp7
typeset -r LETKF_GLB10KM_MPITOPOLOGY=11x52

## Check if the test '${unittest}' failed and launch 'update' if it did
launch_update_and_generate_update_commands () {
    typeset -r unittest=${1:?'launch_update_and_generate_update_commands: You must provide a test!'}

    typeset check_failed=1
    nodehistory -n ${unittest}/UnitTest/check -history 0 -edate ${logdate} | grep -sq 'abort ABORTED' || check_failed=0
    if [[ "${check_failed}" -eq 0 ]]; then
        echo "The test ${unittest} passed"
        return
    fi

    echo "The test ${unittest} failed so we launch the update"
    maestro -d ${logdate} -n ${unittest}/UnitTest/update -s submit -f continue -i

    echo maestro -d ${logdate} -n ${unittest}/UnitTest/check -s submit -f continue >> commands_launch_check

    typeset -r config=${suite}/config/${unittest}.cfg

    typeset -r reference_raw=$(awk -F= '/^UnitTest_reference=/ {print $2}' ${config})
    typeset -r reference=$(echo ${reference_raw} | sed "s/[$]{REFERENCE_MACHINE}/${REFERENCE_MACHINE}/"                |
                                                   sed "s/[$]{LETKF_GLB10KM_MPITOPOLOGY}/${LETKF_GLB10KM_MPITOPOLOGY}/")

    typeset -r reference_update_raw=$(awk -F= '/^UnitTest_reference_update=/ {print $2}' ${config})
    typeset -r reference_update=$(echo ${reference_update_raw} | sed "s/[$]{USER}/${USER}/"                                          |
                                                                 sed "s/[$]{REFERENCE_UPDATE_MACHINE}/${REFERENCE_UPDATE_MACHINE}/"  |
                                                                 sed "s/[$]{LETKF_GLB10KM_MPITOPOLOGY}/${LETKF_GLB10KM_MPITOPOLOGY}/")

    typeset -r reference_version=${reference##*/}
    typeset -r update_version=${reference_update_raw##*/}
    typeset -r version_number=$(echo ${update_version} | cut -d_ -f1) ## to cover the case '0010_11x52' or '0010_${LETKF_GLB10KM_MPITOPOLOGY}'
    typeset -r official_reference_updated=$(dirname ${reference})/$(echo ${update_version} | sed "s/[$]{LETKF_GLB10KM_MPITOPOLOGY}/${LETKF_GLB10KM_MPITOPOLOGY}/")
    typeset -r version_number_update=$(printf "%04d" $(echo ${version_number}+1 | bc -l))
    typeset -r updated_version=$(echo ${update_version} | sed "s/^${version_number}/${version_number_update}/")

    if [[ -d "${reference_update}" ]]; then
        echo "The directory '${reference_update}' already exists, you should remove or rename it!"
    fi
    if [[ -d "${official_reference_updated}" ]]; then
        echo "The directory '${official_reference_updated}' already exists, you should remove or rename it!"
    fi

    echo                                               >> commands_update_tests
    echo mkdir -v ${official_reference_updated}        >> commands_update_tests
    echo cd ${official_reference_updated}              >> commands_update_tests
    echo ln -svi ../${reference_version}/inputs*.ca .  >> commands_update_tests
    echo cp -vi ${reference_update}/listings.ca .      >> commands_update_tests
    echo sscp ${reference_update}/results*.ca .        >> commands_update_tests
    echo command ls -alh                               >> commands_update_tests

    typeset -r raw_reference_updated=$(dirname ${reference_raw})/${update_version}
    echo                                                                                                           >> commands_update_configs
    echo "sed -i 's|^UnitTest_reference=${reference_raw}$|UnitTest_reference=${raw_reference_updated}|' ${config}" >> commands_update_configs
    #typeset -r updated_version=$(printf "%04d" $((update_version+1)))
    echo "sed -i '\|^UnitTest_reference_update=${reference_update_raw}$|s/${update_version}$/${updated_version}/' ${config}" >> commands_update_configs
} ## End of 'function launch_update_and_generate_update_commands'

export SEQ_EXP_HOME=${suite}

runtimes_list=${TMPDIR}/runtimes_list

if [ ! -f "${runtimes_list}" ]; then
    ${suite}/extractRunTime.sh > ${runtimes_list}
fi

logdate=$(awk '/^Using the logdate / {print $NF}' ${runtimes_list}) ## Using the logdate 20261120010000

echo "#!/bin/bash"                        > commands_launch_check
echo "set -eux"                          >> commands_launch_check
echo                                     >> commands_launch_check
echo export SEQ_EXP_HOME=${SEQ_EXP_HOME} >> commands_launch_check
echo                                     >> commands_launch_check

echo "#!/bin/bash"                        > commands_update_configs
echo "set -eux"                          >> commands_update_configs
echo                                     >> commands_update_configs

echo "#!/bin/bash"                        > commands_update_tests
echo "set -eux"                          >> commands_update_tests
echo                                     >> commands_update_tests

#launch_update_and_generate_update_commands /Tests/obsSelection/BgckAtms
#launch_update_and_generate_update_commands /Tests/letkf/glb_10km

for unittest in $(awk '/^\/Tests\// {print $1}' ${runtimes_list}); do
    launch_update_and_generate_update_commands ${unittest}
done

rm ${runtimes_list}

chmod +x commands_launch_check commands_update_tests commands_update_configs

echo "The 'update' task has been launched for each failed tests."
echo "The commands to update the reference files are in 'commands_update_tests'."
echo "The commands to update the config files are in 'commands_update_configs'."
echo "The commands to relaunch the 'check' tasks are in 'commands_launch_check'."

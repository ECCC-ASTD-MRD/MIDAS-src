#!/bin/bash

set -eu

suite=${1:?"update_results.sh: You must provide a suite!"}

if [ -f commands_update_tests ]; then
    echo "update_results.sh: The file 'commands_update_tests' does exist and should not!" >&2
    exit 1
fi
if [ -f commands_update_configs ]; then
    echo "update_results.sh: The file 'commands_update_configs' does exist and should not!" >&2
    exit 1
fi

if [ -z "${suite}" ]; then
    suite=$(dirname $(true_path $0))
fi
if [ ! -d "${suite}" ]; then
    echo "update_results.sh: The suite given '${suite}' does not exist." >&2
    exit 1
fi

## Check if the test '${unittest}' failed and launch 'update' if it did
launch_update_and_generate_update_commands () {
    typeset -r unittest=${1:?'launch_update: You must provide a test!'}

    typeset check_failed=1
    nodehistory -n ${unittest}/UnitTest/check -history 0 -edate ${logdate} | grep -sq 'abort ABORTED' || check_failed=0
    if [[ "${check_failed}" -eq 0 ]]; then
        echo "The test ${unittest} passed"
        return
    fi

    echo "The test ${unittest} failed so we launch the update"
    maestro -d ${logdate} -n ${unittest}/UnitTest/update -s submit -f continue -i

    typeset -r config=${suite}/config/${unittest}.cfg

    typeset -r reference_raw=$(awk -F= '/^UnitTest_reference=/ {print $2}' ${config})
    typeset -r reference=$(echo ${reference_raw} | sed 's/${REFERENCE_MACHINE}/ppp7/')

    typeset -r reference_update_raw=$(awk -F= '/^UnitTest_reference_update=/ {print $2}' ${config})
    typeset -r reference_update=$(echo ${reference_update_raw} | sed "s/\${USER}/${USER}/" | sed 's/${REFERENCE_UPDATE_MACHINE}/ppp7/')

    typeset -r reference_version=${reference##*/}
    typeset -r update_version=${reference_update##*/}
    typeset -r official_reference_updated=$(dirname ${reference})/${update_version}
    typeset -r updated_version=$(printf "%04d" $(echo ${update_version}+1 | bc -l))

    echo                                               >> commands_update_tests
    echo mkdir -v ${official_reference_updated}        >> commands_update_tests
    echo cd ${official_reference_updated}              >> commands_update_tests
    echo ln -svi ../${reference_version}/inputs*.ca .  >> commands_update_tests
    echo cp -vi ${reference_update}/listings.ca .      >> commands_update_tests
    echo sscp ${reference_update}/results*.ca .        >> commands_update_tests
    echo command ls -alh                               >> commands_update_tests

    typeset -r raw_reference_updated=$(dirname ${reference_raw})/${update_version}
    echo                                                                                                        >> commands_update_configs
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

#launch_update_and_generate_update_commands /Tests/obsSelection/BgckAtms

for unittest in $(awk '/^\/Tests\// {print $1}' ${runtimes_list}); do
    launch_update_and_generate_update_commands ${unittest}
done

rm ${runtimes_list}

echo "The 'update' task has been launched for each failed tests."
echo "The commands to update the reference files are in 'commands_update_tests'."
echo "The commands to udpate the config files are in 'commands_update_configs'."

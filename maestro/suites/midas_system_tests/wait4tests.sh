#!/bin/bash

set -e

SEQ_MAESTRO_SHORTCUT=${SEQ_MAESTRO_SHORTCUT:-". ssmuse-sh -d eccc/cmo/isst/maestro/20250808"}
which nodehistory 1>/dev/null 2>&1 || ${SEQ_MAESTRO_SHORTCUT}

## This scrits looks in the logs of the maestro suite:
##  - exit with 1 if it finds an 'abortx?' message
##  - exit with 0 if it find the message 'endx'

suite=${1}
shift
emails=${*}

if [[ "${suite}" != /* ]]; then
    suite=~/.suites/${suite}
fi

if [ ! -d "${suite}" ]; then
    echo "The suite given '${suite}' does not exist." >&2
    exit 1
fi

echo "Waiting for suite ${suite}"
echo "To monitor the suite:"
printf "\txflow -exp ${suite}\n"

logs=$(/bin/ls -t ${suite}/logs/*_nodelog 2>/dev/null | head -1)
if [ -z "${logs}" ]; then
    echo "The suite '${suite}' does not contain any logs in '${suite}/logs'." >&2
    exit 1
fi

logdate=$(basename ${logs} _nodelog)

sendEmail() {
    [[ -z "${emails}" ]] && return

    echo "Sending a notification to '${emails}'"
    typeset -r toplevel=$(git rev-parse --show-toplevel)
    typeset -r MIDAS_version=$(cd ${toplevel}; ./midas.version)
    typeset -r suite_user=$(stat --format="%U" ${suite})

    /usr/sbin/sendmail -t <<EOF
To: ${emails}
Subject: Aborts in MIDAS test suite '${suite}'
Content-Type: text/html; charset=UTF-8

<html><body>
<pre style=\"font-family: Courier New, Courier, monospace; font-size: 16px;\">

MIDAS version: ${MIDAS_version} on ${ORDENV_PLAT}

There is at least one abort in the MIDAS tests suite '${suite}'

Open it with

    echo '${SEQ_MAESTRO_SHORTCUT}; xflow -exp ${suite}' | ssh -Y ${suite_user}@ppp8 bash --login

</pre>
</body></html>
EOF

} ## End of 'sendEmail()'

findTestsWhichAborted() {
    set -e

    local __findTestsWhichAborted_abort__=0

    __findTestsWhichAborted_known_aborts__=${__findTestsWhichAborted_known_aborts__}

    findTestsWhichAborted_node=$1
    findTestsWhichAborted_nodes="$(nodeinfo -n ${findTestsWhichAborted_node} | grep '^node\.submit=' | cut -d= -f2)"
    if [[ "${findTestsWhichAborted_nodes}" = /*/UnitTest ]]; then
        __abort__=1
        nodehistory -n ${findTestsWhichAborted_nodes} -history 0 -edate ${logdate} | grep -E '^TIMESTAMP=.* MESSAGE=abortx?' 1>/dev/null || __abort__=0
        if [ "${__abort__}" -ne 0 ]; then
            findJobWhoAborted="get $(nodeinfo -n ${findTestsWhichAborted_nodes}/get | grep '^node\.sibling=' | cut -d= -f2)"
            for __node__ in ${findJobWhoAborted}; do
                __abortn__=1
                nodehistory -n ${findTestsWhichAborted_nodes}/${__node__} -history 0 -edate ${logdate} | grep -v '^[[:space:]]*$' | tail -1 | grep -E '^TIMESTAMP=.* MESSAGE=abortx?' 1>/dev/null || __abortn__=0
                if [ "${__abortn__}" -ne 0 ]; then
                    __known_aborted_node_found__=no
                    for __known_aborted_node__ in ${__findTestsWhichAborted_known_aborts__}; do
                        if [ "${findTestsWhichAborted_nodes}/${__node__}" = "${__known_aborted_node__}" ]; then
                            __known_aborted_node_found__=yes
                            break
                        fi
                    done
                    unset __known_aborted_node__
                    if [ "${__known_aborted_node_found__}" != yes ]; then
                        echo "The test '${findTestsWhichAborted_node}' aborted"
                        printf "\tSEQ_EXP_HOME=${suite} nodelister -n ${findTestsWhichAborted_nodes}/${__node__} -type abort\n"
                        if [ -n "${__findTestsWhichAborted_known_aborts__}" ]; then
                            __findTestsWhichAborted_known_aborts__="${__findTestsWhichAborted_known_aborts__} ${findTestsWhichAborted_nodes}/${__node__}"
                        else
                            __findTestsWhichAborted_known_aborts__=${findTestsWhichAborted_nodes}/${__node__}
                        fi
                        __findTestsWhichAborted_abort__=1
                    fi
                    unset __known_aborted_node_found__
                fi
                unset __abortn__
            done
            unset __node__
        fi
        unset __abort__
    else
        for __node__ in ${findTestsWhichAborted_nodes}; do
            findTestsWhichAborted ${__node__} || return 1
        done
        unset __node__
    fi

    unset findTestsWhichAborted_node findTestsWhichAborted_nodes
    if [ "${__findTestsWhichAborted_abort__}" -ne 0 ]; then
        return 1
    else
        return 0
    fi
}

export SEQ_EXP_HOME=${suite}

emailSend=0
while true; do
    status=0
    nodehistory -n /Tests -history 0 -edate ${logdate} | grep -E '^TIMESTAMP=.* MESSAGE=endx' 1>/dev/null || status=1
    if [ "${status}" -eq 0 ]; then
        break
    fi
    abort=0
    findTestsWhichAborted /Tests || abort=1
    if [ "${abort}" -ne 0 -a "${emailSend}" -eq 0 ]; then
        sendEmail
        emailSend=1
    fi
    sleep ${WAIT4TESTS_SLEEP:-60}
done

abort=1
nodehistory -n /Tests -history 0 -edate ${logdate} | grep -v '^[[:space:]]*$' | tail -1 | grep -E '^TIMESTAMP=.* MESSAGE=abortx?' 1>/dev/null || abort=0
if [ "${abort}" -ne 0 ]; then
    echo "An abort has been found in ${logdate} in suite ${suite}"
    exit 1
fi

echo "The tests has run normally according to ${logdate}"

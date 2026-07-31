#! /bin/bash

TARGET=any
REMOVE=false
QUERY=false
WARN=true
REMOTE="origin"
PROJECT_ID=235 # MIDAS
REVERSE=false
PER_PAGE=100
VERBOSE=false
PROTECTED=true
MAX=0

##-- FUNCTIONS --
confirm() {
    # call with a prompt string or use a default
    read -r -p "  > ${1:?"Missing argument"}? [y/N] " response
    case "$response" in
        [yY][eE][sS]|[yY])
            true
            ;;
        *)
            false
            ;;
    esac
}

function rmBranch() {
  local __branch=${1:?"Mandatory branch name"}

  if $QUERY ; then
    if ! confirm "Delete ${__branch} from remote" </dev/tty ; then
      break
    fi
  fi
  git push ${REMOTE} --delete ${branch}
}

function printBranch() {
  local __branch=${1:?"Mandatory branch name"}
  local __date=${2:?"Mandatory date token"}

  if [[ "${__date}" == "null" ]]; then
    echo "  ????-??-??  ${__branch}"
  else
    echo "  $(date -d ${__date} +%Y-%m-%d)  ${__branch}"
  fi
}

function printIssue() {
  local __id=${1:?"Mandatory id"}
  local __title=${2:?"Mandatory title"}
  local __labels=${3:?"Mandatory labels"}
  local __state=${4:?"Mandatory state"}

  local __labels_out

  if ! [[ "${__labels}" =~ "[]" ]]; then
    __labels_out=${__labels}
  fi

  echo "=== Issue #${__id} (${__state}) ${__title} ${__labels_out}"
}

function protectedLabels() {
  local __labels=${1:?"Mandatory labels"}
  readarray -t label_array < <(echo "${__labels}")

  [[ "${label_array[@]}" =~ "On Hold" ]] || [[ "${label_array[@]}" =~ "Already in Release Branch" ]]
}


##-- INTERFACE --
usage() {
  echo "Parse, list and process branches on the remote Gitlab repository."
  echo "Only consider branches associated with an issue (i.e. branch name starting with an issue number) and which are neither \"On Hold\" nor \"Already in Release Branch\"."
  echo
  echo "Usage: $0 [-c | -o] [-r -q -f] [-d YYYYMMDD [-a]] [-v] [-u] [-n REMOTE] [-m MAX] [-i PROJECT_ID]"
  echo "  -c              process branches associated with closed issues"
  echo "  -o              process branches associated with open issues"
  echo "  -r              proceed with the removal (otherwise, only proceed as dryrun)"
  echo "  -q              query before every single removal"
  echo "  -f              suppress initial confirmation (USE WITH CARE)"
  echo "  -u              unprotect labels such (USE WITH CARE)"
  echo "  -d YYYYMMDD     filter branches unactive since given date"
  echo "  -a              reverse date filering criteria; looking for branch active after given date"
  echo "  -v              print issues as well"
  echo "  -n REMOTE       name for the remote repo (default: origin)"
  echo "  -m MAX          maximum number of branches processed (default: 0 = all)"
  echo "  -i PROJECT_ID   gitlab project id (default: 235 - MIDAS)"
}


## Parse command line options
__exclusive_count=0
while getopts "hcoavrqfuvd:i:n:m:" opt; do
  case ${opt} in
    c )
      TARGET=closed
      ((__exclusive_count++))
      ;;
    o )
      TARGET=opened
      ((__exclusive_count++))
      ;;
    r )
      REMOVE=true
      ;;
    q )
      QUERY=true
      ;;
    f )
      WARN=false
      ;;
    d )
      DATE="$OPTARG"
      ;;
    a )
      REVERSE=true
      ;;
    v )
      VERBOSE=true
      ;;
    u )
      PROTECTED=false
      ;;
    i )
      PROJECT_ID="$OPTARG"
      ;;
    n )
      REMOTE="$OPTARG"
      ;;
    m )
      MAX="$OPTARG"
      ;;
    h )
      usage; exit
      ;;
    * )
      usage; exit
      ;;
  esac
done

## checking inputs
if [ "${TARGET}" == "opened" ] && [ "${REMOVE}" == "true" ]; then
  echo "Cannot use -o with -r" >&2
  exit 1
fi

if [[ $__exclusive_count -gt 1 ]]; then
    echo "Error: Options -c and -o are mutually exclusive" >&2
    exit 1
fi

if [ -n "${DATE}" ]; then
  if ! [[ $DATE =~ ^[0-9]{8}$ ]]; then
    echo "invalide date format: must be YYYYMMDD" >&2
    exit 1
  fi
  if $REVERSE; then
    echo "Looking for active branches after ${DATE}"
  else
    echo "Looking for unactive branches since ${DATE}"
  fi
fi

if $WARN && ! $PROTECTED; then
  if ! confirm 'Unprotect branches "On Hold" or "Already in Release Branch"' ; then
    exit
  fi
fi

if $WARN && $REMOVE && ! $QUERY ; then
  if ! confirm "Permanently remove ALL branches associated with ${TARGET} issues" ; then
    exit
  fi
fi

##-- MAIN --
page=1
count_all=0
while true; do
  if [ "${TARGET}" == "opened" ] || [ "${TARGET}" == "closed" ]; then
    output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/issues?state=${TARGET}&per_page=${PER_PAGE}&page=$page")
  else
    output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/issues?per_page=${PER_PAGE}&page=${page}")
  fi

  if [ "${output}" == "[]" ]; then
    break
  fi

  while IFS=';' read id state title labels; do
    if [[ ${count_all} -gt ${MAX} ]] && [[ ${MAX} != 0 ]]; then
      break
    fi

    ## not processing issues with protected labels
    if ${PROTECTED}; then
      if protectedLabels "${labels}"; then
        continue
      fi
    fi

    ## searching for remote branches associated with the issue
    branches=$(git branch -r | sed "s/^ *${REMOTE}\///" | grep "^${id}-")

    declare -A branches_date_array
    count=0
    for branch in ${branches}; do
      gitlab_commit_date=$(curl -s https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches/${branch} \
                           | jq -r '.commit.committed_date')

      ## applying commit date filter
      if [[ -n "${DATE}" ]]; then
        if [[ "${gitlab_commit_date}" == "null" ]]; then
          continue
        fi
        commit_date=$(date -d ${gitlab_commit_date} +%s)
        threshold_date=$(date -d ${DATE} +%s)
        if $REVERSE; then
          if [[ ${commit_date} -le ${threshold_date} ]] ; then
            continue
          fi
        else
          if [[ ${commit_date} -ge ${threshold_date} ]] ; then
            continue
          fi
        fi
      fi # end of if -n DATE

      branches_date_array[${branch}]="${gitlab_commit_date}"
      ((count++))
      ((count_all++))
    done # end of for branch in branches

    ## Output and processing
    if [[ $count -gt 0 ]]; then
      if ${VERBOSE}; then
        printIssue "${id}" "${title}" "${labels}" "${state}"
      fi
      for branch in ${!branches_date_array[@]}; do
        printBranch "${branch}" "${branches_date_array[$branch]}"
        if $REMOVE ; then
          rmBranch ${branch}
        fi
      done # end of for branch in !branches_date_array
      unset branches_date_array
    fi # end of if count > 0
  done < <( echo ${output} | jq -r '.[] | "\(.iid);\(.state);\(.title);\(.labels)"' ) # end of while read

  ((page++))
done # end of while true

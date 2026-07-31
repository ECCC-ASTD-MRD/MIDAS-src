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

##-- FUNCTIONS --
confirm() {
    # call with a prompt string or use a default
    read -r -p "  > Permanently remove ${1:? missing argument}? [y/N] " response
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
  __branch=${1:?"Mandatory branch name"}

  if $REMOVE ; then
    if $QUERY ; then
      if ! confirm "${__branch}" </dev/tty ; then
        break
      fi
    fi
    echo git push ${REMOTE} --delete ${branch} ## DBG
  fi
}

function printBranch() {
  local __branch=${1:?"Mandatory branch name"}
  local __date=${2:?"Mandatory date token"}

  if [[ "${__date}" == "null" ]]; then
    echo "              ${__branch}"
  else
    echo "  $(date -d ${__date} +%Y-%m-%d)  ${__branch}"
  fi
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
  echo "Usage: $0 [-c | -o] [-r -q -f] [-d YYYYMMDD [-a]] [-v] [-n REMOTE] [-i PROJECT_ID]"
  echo "  -c              process branches associated with closed issues"
  echo "  -o              process branches associated with open issues"
  echo "  -r              proceed with the removal (otherwise, only proceed as dryrun)"
  echo "  -q              query before every single removal"
  echo "  -f              suppress initial confirmation (USE WITH CARE)"
  echo "  -d YYYYMMDD     filter branches unactive since given date"
  echo "  -a              reverse date filering criteria; looking for branch active after given date"
  echo "  -v              print issues as well"
  echo "  -n REMOTE       name for the remote repo (default: origin)"
  echo "  -i PROJECT_ID   gitlab project id (default: 235 - MIDAS)"
}


## Parse command line options
__exclusive_count=0
while getopts "hcoavrqfvd:i:n:" opt; do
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
    i )
      PROJECT_ID="$OPTARG"
      ;;
    n )
      REMOTE="$OPTARG"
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

if $WARN && $REMOVE && ! $QUERY ; then
  if ! confirm "ALL branched associated with ${TARGET} issues" ; then
    exit
  fi
fi

##-- MAIN --
page=1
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
    ## searching for remote branch associated with the issue
    branches=$(git branch -r | sed "s/^ *${REMOTE}\///" | grep "^${id}-")
    if [ -n "${branches}" ]; then
      if ${VERBOSE}; then
        if [[ "${labels}" =~ "[]" ]]; then
          echo "== Issue #$id ($state) $title"
        else
          echo "== Issue #$id ($state) $title ${labels}"
        fi
      fi
      count=0
      for branch in ${branches}; do
        gitlab_commit_date=$(curl -s https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches/${branch} \
                             | jq -r '.commit.committed_date')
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

        if protectedLabels ${labels}; then
          continue
        else
          printBranch "${branch}" "${gitlab_commit_date}"

          ((count++))
          rmBranch ${branch}
        fi # end of if protectedLabels
      done # end of for branch
      if [[ $count -eq 0 ]] && ${VERBOSE}; then
        echo "  No branch respecting criteria"
      fi
    fi # end of if -n branches
  done < <( echo ${output} | jq -r '.[] | "\(.iid);\(.state);\(.title);\(.labels)"' ) # end of while read

  ((page++))
done # end of while true

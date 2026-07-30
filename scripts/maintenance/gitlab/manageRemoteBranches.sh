#! /bin/bash

TARGET=any
REMOVE=false
QUERY=false
WARN=true
REMOTE="origin"
PROJECT_ID=235 # MIDAS
REVERSE=false
PER_PAGE=100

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
    git push ${REMOTE} --delete ${branch}
  fi
}

function printBranch() {
  local __branch=${1:?"Mandatory branch name"}
  local __date=${2:?"Mandatory date token"}
  local -n __labels=${3} # array reference

  if [ "${__date}" != "-" ]; then
    echo "  * ${__branch} ${__labels[@]} ($(date -d ${__date} +%Y-%m-%d))"
  else
    echo "  * ${__branch} ${__labels[@]}"
  fi
}

function protectedLabels() {
  local -n __labels=${1:?"Mandatory array reference"}

  [[ "${label_array[@]}" =~ "On Hold" ]] || [[ "${label_array[@]}" =~ "Already in Release Branch" ]]
}


##-- INTERFACE --
usage() {
  echo "Parse, list and process branches on the remote Gitlab repository."
  echo "Only consider branches associated with an issue (i.e. branch name starting with an issue number) and which are neither \"On Hold\" nor \"Already in Release Branch\"."
  echo
  echo "Usage: $0 [-c | -o] [-r -q -f] [-d YYYYMMDD [-t]] [-n REMOTE] [-i PROJECT_ID]"
  echo "  -c              process branches associated with closed issues"
  echo "  -o              process branches associated with open issues"
  echo "  -r              proceed with the removal (otherwise, only proceed as dryrun)"
  echo "  -q              query before every single removal"
  echo "  -f              suppress initial confirmation (USE WITH CARE)"
  echo "  -d YYYYMMDD     filter branches with respect to last commit date"
  echo "  -t              reverse date filering criteria"
  echo "  -n REMOTE       name for the remote repo (default: origin)"
  echo "  -i PROJECT_ID   gitlab project id (default: 235 - MIDAS)"
}


## Parse command line options
__exclusive_count=0
while getopts "hcoavrqftd:i:n:" opt; do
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
    t )
      REVERSE=true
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
    echo "Looking for unactive branches after ${DATE}"
  else
    echo "Looking for unactive branches before ${DATE}"
  fi
fi

if $WARN && $REMOVE && ! $QUERY ; then
  if ! confirm "ALL branched associated with ${TARGET} issues" ; then
    exit
  fi
fi

##-- MAIN --
if [ "${TARGET}" == "opened" ] || [ "${TARGET}" == "closed" ]; then
  page=1
  while true; do
    output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/issues?state=${TARGET}&per_page=${PER_PAGE}&page=$page")

    if [ "${output}" == "[]" ]; then
      break
    fi

    while read id state title labels; do
      ## searching for remote branch associated with the issue
      branches=$(git branch -r | sed "s/^ *${REMOTE}\///" | grep "^${id}-")
      readarray -t label_array < <(echo "${labels}")
      if [ -n "${branches}" ]; then
        if [ -n "${labels}" ]; then
          echo "$id ($state) $title ${label_array[@]}"
        else
          echo "$id ($state) $title"
        fi
        count=0
        commit_date="-"
        for branch in ${branches}; do
          if [ -n "${DATE}" ]; then
            gitlab_commit_date=$(curl -s https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches/${branch} | jq -r '.commit.committed_date')
            commit_date=$(date -d ${gitlab_commit_date} +%s)
            threshold_date=$(date -d ${DATE} +%s)
            if $REVERSE; then
              if [[ ${commit_date} -lt ${threshold_date} ]] ; then
                continue
              fi
            else
              if [[ ${commit_date} -gt ${threshold_date} ]] ; then
                continue
              fi
            fi
          fi # end of if -n DATE

          if protectedLabels "label_array"; then
            continue
          else
            printBranch ${branch} ${commit_date} "label_array"

            ((count++))
            rmBranch ${branch}
          fi
        done # end of for branch
        if [[ $count -eq 0 ]] ; then
          echo "  No branch respecting criteria"
        fi
      fi # end of if -n branches
    done < <( echo ${output} | jq -r '.[] | "\(.iid) \(.state) \(.title) \(.labels)"' ) # end of while read

    ((page++))
  done # end of while true

else # else of if TARGET

  ## TARGET == "any"
  page=1
  while true; do
    if [ -n "${DATE}" ]; then
      ## list with respect to a DATE criterion
      if $REVERSE; then
        output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches?per_page=${PER_PAGE}&page=${page}" | \
          jq -r --arg threshold "${DATE}" '.[] | select(.commit.committed_date >= $threshold) | "\(.name) \(.commit.committed_date)"')
      else
        output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches?per_page=${PER_PAGE}&page=${page}" | \
          jq -r --arg threshold "${DATE}" '.[] | select(.commit.committed_date < $threshold) | "\(.name) \(.commit.committed_date)"')
      fi
    else # else of if -n DATE
        output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches?per_page=${PER_PAGE}&page=${page}" | \
          jq -r '.[] | "\(.name) \(.commit.committed_date)"')
    fi

    if [ -z "${output}" ]; then
      break
    fi

    while IFS= read -r line; do
      branch=${line%% *}
      commit_date=${line#* }
      if [[ ${branch} =~ ^([0-9]*)-.*$ ]]; then # only issue branches
        issue_number=${BASH_REMATCH[1]}
        ## get associated issue labels
        readarray -t label_array < <(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/issues/${issue_number}" \
                                      | jq .labels)
      else
        continue
      fi
      if protectedLabels "label_array"; then
        continue
      fi

      printBranch ${branch} ${commit_date} "label_array"
      rmBranch ${branch} ${commit_date}
    done <<< "${output}"

    ((page++))
  done # end of while true

fi # end of if TARGET

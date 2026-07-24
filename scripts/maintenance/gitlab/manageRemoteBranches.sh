#! /bin/bash

TARGET=any
REMOVE=false
QUERY=false
WARN=true
REMOTE="origin"
PROJECT_ID=235 # MIDAS
REVERSE=false

##-- INTERFACE --
usage() {
  echo "Parse and process branches on the remote Gitlab repository."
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
  echo "Looking for branches active since ${DATE}"
  if ! [[ $DATE =~ ^[0-9]{8}$ ]]; then
    echo "invalide date format: must be YYYYMMDD" >&2
    exit 1
  fi
fi

if $WARN && $REMOVE && ! $QUERY ; then
  if ! confirm "ALL branched associated with ${TARGET} issues" ; then
    exit
  fi
fi

## Main
if [ "${TARGET}" == "opened" ] || [ "${TARGET}" == "closed" ]; then
  page=1
  while true; do
    output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/issues?state=${TARGET}&per_page=100&page=$page")

    if [ "${output}" == "[]" ]; then
      break
    fi

    while read id state title; do
      # searching for remote branch associated with the issue
      branches=$(git branch -r | sed "s/^ *${REMOTE}\///" | grep "^${id}-")
      if [ -n "${branches}" ]; then
        echo "$id ($state) $title"
        count=0
        for branch in ${branches}; do
          if [ -n "${DATE}" ]; then
            gitlab_commit_date=$(curl -s https://gitlab.science.gc.ca/api/v4/projects/${PROJECT_ID}/repository/branches/${branch} | jq -r '.commit.committed_date')
            commit_date=$(date -d ${gitlab_commit_date} +%s)
            threshold_date=$(date -d ${DATE} +%s)
            if $REVERSE; then
              if [[ ${commit_date} -gt ${threshold_date} ]] ; then
                continue
              fi
            else
              if [[ ${commit_date} -lt ${threshold_date} ]] ; then
                continue
              fi
            fi
          fi # end of if -n DATE

          ((count++))
          echo "  * ${branch} ($(date -d ${gitlab_commit_date} +%Y-%m-%d))"
          if $REMOVE ; then
            if $QUERY ; then
              if ! confirm "${branch}" </dev/tty ; then
                break
              fi
            fi
            git push ${REMOTE} --delete ${branch}
          fi # end of if REMOVE
        done # end of for branch
        if [[ $count -eq 0 ]] ; then
          echo "  No branch respecting criteria"
        fi
      fi # end of if -n branches
    done < <( echo ${output} | jq -r '.[] | "\(.iid) \(.state) \(.title)"' ) # end of while read

    page=$(($page + 1))
  done # end of while true
else # else of if TARGET

  if [ -z "${DATE}" ]; then
    echo "-d must be set."
    exit 1
  fi
fi # end of if TARGET

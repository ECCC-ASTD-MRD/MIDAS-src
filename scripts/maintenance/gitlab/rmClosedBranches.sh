#! /bin/sh

REMOVE=false
QUERY=false
WARN=true
REMOTE="origin"
MIDAS_ID=235
STATE=closed

##-- INTERFACE --
usage() {
  echo "Parse all closed issues on the Gitlab repo and remove related branches"
  echo
  echo "Usage: $0 [-r -q -f | -o] [-n REMOTE]"
  echo "  -r              proceed with the removal (otherwise, only proceed as dryrun)"
  echo "  -q              query before every single removal"
  echo "  -f              suppress initial confirmation (USE WITH CARE)"
  echo "  -o              list open branches (cannot be used with -r)"
  echo "  -n REMOTE       name for the remote repo (default: origin)"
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
while getopts "hvrqfon:" opt; do
  case ${opt} in
    r )
      REMOVE=true
      ;;
    q )
      QUERY=true
      ;;
    f )
      WARN=false
      ;;
    o )
      STATE=opened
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

if [ "${STATE}" == "opened" ] && [ "${REMOVE}" == "true" ]; then
  echo "Cannot use -o with -r"
  exit 1
fi
    
if $WARN && $REMOVE && ! $QUERY ; then
  if ! confirm "ALL branched associated with closed issues" ; then
    exit
  fi
fi
  
page=1
while true; do
  output=$(curl -s "https://gitlab.science.gc.ca/api/v4/projects/${MIDAS_ID}/issues?state=${STATE}&per_page=100&page=$page")

  if [ "${output}" == "[]" ]; then
    break
  fi

  while read id state title; do
    # searching for remote branch associated with the issue
    branches=$(git branch -r | sed "s/^ *${REMOTE}\///" | grep "^${id}-")
    if [ -n "${branches}" ]; then
      echo "$id ($state) $title"
      for branch in ${branches}; do
        echo "  * ${branch}"
        if $REMOVE ; then
          if $QUERY ; then 
            if ! confirm "${branch}" </dev/tty ; then
              break
            fi
          fi
          git push ${REMOTE} --delete ${branch}
        fi
      done
    fi
  done < <( echo ${output} | jq -r '.[] | "\(.iid) \(.state) \(.title)"' )

  page=$(($page + 1))
done

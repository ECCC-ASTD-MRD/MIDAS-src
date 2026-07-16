#! /bin/sh

VERBOSE=false
REMOVE=false
QUERY=false
WARN=true

##-- INTERFACE --
usage() {
  echo "Parse all closed issues on the Gitlab repo and remove related branches"
  echo
  echo "Usage: $0 [-r -q -f]"
  echo "  -r              proceed with the removal (otherwise, only proceed as dryrun)"
  echo "  -q              query before every single removal"
  echo "  -f              suppress initial confirmation (USE WITH CARE)"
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
while getopts "hvrqf" opt; do
  case ${opt} in
    r )
      REMOVE=true
      ;;
    v )
      VERBOSE=true
      ;;
    q )
      QUERY=true
      ;;
    f )
      WARN=false
      ;;
    h )
      usage; exit
      ;;
    * )
      usage; exit
      ;;
  esac
done
    
if $WARN && $REMOVE && ! $QUERY ; then
  if ! confirm "ALL branched associated with closed issues" ; then
    exit
  fi
fi
  
page=1
while true; do
  output=$( glab issue list --closed --page ${page} --per-page 100  --output json  2>&1)

  if [ "${output}" == "[]" ]; then
    break
  fi

  while read id state title; do
    # searching for branch associated with the issue
    branches=$(git branch -r | sed 's/^[^/]*\///' | grep "^${id}-")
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
          git push origin --delete ${branch}
        fi
      done
    fi
  done < <( echo ${output} | jq -r '.[] | "\(.iid) \(.state) \(.title)"' )

  page=$(($page + 1))
done

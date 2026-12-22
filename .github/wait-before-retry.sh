#!/usr/bin/env bash
# Run between a setup-r step that did not succeed and its retry, on a CI
# runner only: it ends processes and configures packages as root.
#
# The usual failure on Linux is the image's first apt mirror sending so slowly
# that the step hits its time limit. apt leaves a slow mirror only when a
# request fails, which a slow one does not, so the mirror is demoted here.
#
# The stopped step also leaves its apt-get running, since that one runs as
# root; it keeps the package locks and the retry then stops at once. Give it a
# minute to finish, end it if it has not, and repair what it left half
# installed. Files it had downloaded stay and are not fetched again. Always
# exits 0: a failure here would skip the retry.

echo "waiting 30 seconds before the retry"
sleep 30

if [ "${RUNNER_OS:-}" != "Linux" ]; then
  exit 0
fi

# The image's apt sources name this list; the retry and the later system
# requirements install both read it. The Azure mirror stays in it, last.
mirrors=/etc/apt/apt-mirrors.txt
azure='^https?://azure\.archive\.ubuntu\.com/[^[:space:]]*[[:space:]]+priority:'
if grep -Eq "$azure" "$mirrors" 2> /dev/null &&
  grep -Eq '^https?://archive\.ubuntu\.com/' "$mirrors" &&
  sudo sed -i -E "s#(${azure})[0-9]+#\19#" "$mirrors"; then
  echo "moved azure.archive.ubuntu.com to the end of $mirrors:"
  cat "$mirrors"
else
  echo "could not change the apt mirror; retrying with the same one"
fi

locks=(
  /var/lib/dpkg/lock-frontend
  /var/lib/dpkg/lock
  /var/lib/apt/lists/lock
  /var/cache/apt/archives/lock
)

# process ids holding a package lock, one per line
holders() {
  if command -v fuser > /dev/null; then
    sudo fuser "${locks[@]}" 2> /dev/null | tr -s ' ' '\n' | grep . | sort -u
  else
    pgrep -x 'apt-get|dpkg'
  fi
}

show() {
  local pid
  for pid in $1; do
    ps -o pid=,etime=,args= -p "$pid"
  done
}

waited=0
pids=$(holders)
while [ -n "$pids" ] && [ "$waited" -lt 60 ]; do
  echo "package lock still held after ${waited} seconds by:"
  show "$pids"
  sleep 10
  waited=$((waited + 10))
  pids=$(holders)
done

if [ -z "$pids" ]; then
  echo "package locks are free after ${waited} seconds"
else
  echo "package lock still held after ${waited} seconds; ending:"
  show "$pids"
  # shellcheck disable=SC2086 # one argument per process id
  sudo kill $pids
  sleep 10
  pids=$(holders)
  if [ -n "$pids" ]; then
    echo "still running; ending by force:"
    show "$pids"
    # shellcheck disable=SC2086
    sudo kill -9 $pids
    sleep 5
    pids=$(holders)
    if [ -n "$pids" ]; then
      echo "package lock still held; the retry is likely to fail:"
      show "$pids"
    fi
  fi
fi

echo "running dpkg --configure -a"
if sudo DEBIAN_FRONTEND=noninteractive timeout 180 dpkg --configure -a; then
  echo "dpkg --configure -a succeeded"
else
  echo "dpkg --configure -a failed with status $?; retrying anyway"
fi
exit 0

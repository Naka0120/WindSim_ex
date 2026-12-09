#!/bin/bash
# Archive VM cases to the host and verify them file by file (no deletion here).
# usage: archive_vm.sh <archive_name> <case> [case ...]
set -o pipefail
A=$1; shift
H=$(cd "$(dirname "$0")" && pwd)          # outputs/archive/vm_cases (this script's directory)
ROOT=$(cd "$H/../../.." && pwd)            # repository root
VM=/home/ubuntu/windhazard_cases
cd $H
echo "$(date +%T) manifest $A"
multipass exec openfoam -- bash -c "cd $VM && find $* -type f | sort | xargs -d '\n' sha256sum" > $A.sha256 || { echo "manifest failed"; exit 1; }
multipass exec openfoam -- bash -c "cd $VM && find $* -type l -printf '%p -> %l\\n' | sort" > $A.symlinks || exit 1
multipass exec openfoam -- bash -c "cd $VM && find $* -type d | sort" > $A.dirs || exit 1
echo "$(date +%T) files $(wc -l < $A.sha256) symlinks $(wc -l < $A.symlinks) dirs $(wc -l < $A.dirs)"
multipass exec openfoam -- bash -c "cd $VM && tar cf - $* | zstd -3 -T4 -q" > $A.tar.zst || { echo "tar failed"; exit 1; }
echo "$(date +%T) archive $(du -h $A.tar.zst | cut -f1)"
zstd -dc -q $A.tar.zst | "$ROOT/.venv/bin/python" -I verify_tar.py $A.sha256 $A.symlinks $A.dirs > $A.verify.json
rc=$?; cat $A.verify.json; echo "$(date +%T) verify_exit=$rc"

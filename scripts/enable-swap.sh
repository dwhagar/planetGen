#!/usr/bin/env bash
# scripts/enable-swap.sh
#
# Turns on a swap file and keeps it across reboots (PERF.181). A server with no swap has nothing between a memory
# spike and the kernel's out-of-memory killer, which ends MySQL, Redis or the web server instead of slowing down.
# Safe to run again: it does nothing when swap is already on, and says what it did.
#
# Usage (as root):
#   sudo scripts/enable-swap.sh            # an 8G file at /swapfile
#   sudo scripts/enable-swap.sh 16G        # another size (a number and K, M or G)
#   sudo scripts/enable-swap.sh 8G /mnt/disk/swapfile
#
# In order, it makes the file (fallocate, else dd), sets its mode to 600, runs mkswap and swapon, adds one line to
# /etc/fstab so it comes back after a reboot, and sets vm.swappiness to 10 (use swap only under pressure) in
# /etc/sysctl.d/99-planetgen-swap.conf.

set -euo pipefail

# The lines this script prints are log records (OPS.98): a time, a severity and a component on every one.
LOG_COMPONENT="${LOG_COMPONENT:-swap}"
export LOG_COMPONENT
# shellcheck source=scripts/logrecord.sh
source "$(dirname "${BASH_SOURCE[0]}")/logrecord.sh"

# The size and the file (the two arguments, see Usage above), and the file that keeps vm.swappiness across reboots.
SIZE="${1:-8G}"
FILE="${2:-/swapfile}"
SYSCTL_FILE="/etc/sysctl.d/99-planetgen-swap.conf"

# Swap, /etc/fstab and the kernel's settings are root's to change.
if [[ $EUID -ne 0 ]]; then
    log_error "Run this as root: sudo $0 $*"
    exit 1
fi

# A size is a number and one of K, M or G, in either case.
if ! [[ "$SIZE" =~ ^[0-9]+[KMGkmg]$ ]]; then
    log_error "The size is a number and K, M or G (for example 8G), not '$SIZE'."
    exit 1
fi

# Swap already on (a file or a partition): nothing is made. Only whether /etc/fstab brings it back after a reboot is
# checked: status 0 when it has a swap line, an error and status 1 when it has none.
if swapon --show=NAME --noheadings | grep -q .; then
    log_info "Swap is already on:"
    swapon --show | log_lines info
    if ! grep -qE '^[^#]*[[:space:]]swap[[:space:]]' /etc/fstab; then
        # Swap is on now but will not survive a reboot, and keeping it across reboots is half of what this script is for (OPS.405):
        # that is an error, and the status says so, as it does when the fstab line cannot be added below.
        log_error "There is no swap line in /etc/fstab, so the swap shown above will not come back after a reboot."
        log_error "Add one for the file or partition shown above, or turn it off (swapoff -a) and run this again."
        exit 1
    fi
    exit 0
fi

# The file's folder needs the room: the size, and a little over for the filesystem.
DIR="$(dirname "$FILE")"
mkdir -p "$DIR"
need_kb=$(numfmt --from=iec --to-unit=1024 "${SIZE^^}")
free_kb=$(df --output=avail -k "$DIR" | tail -n 1 | tr -d ' ')
if (( free_kb < need_kb + 1048576 )); then
    log_error "Not enough room in $DIR: $((free_kb / 1024)) MB free, ${SIZE} wanted plus 1 GB to spare."
    exit 1
fi

if [[ -e "$FILE" ]]; then
    log_error "$FILE already exists but is not in use as swap; leaving it alone. Name another file or remove it first."
    exit 1
fi

log_info "Making $FILE ($SIZE)..."
if ! fallocate -l "$SIZE" "$FILE" 2>/dev/null; then
    # Some filesystems (and copy-on-write ones) cannot fallocate a swap file: write it out instead.
    dd if=/dev/zero of="$FILE" bs=1M count="$(( need_kb / 1024 ))" status=none
fi
chmod 600 "$FILE"
if ! mkswap "$FILE" >/dev/null; then
    rm -f "$FILE"
    log_error "mkswap failed on $FILE (the filesystem may not allow swap files); nothing was changed."
    exit 1
fi
swapon "$FILE"

# One line in /etc/fstab, unless the file is named there already.
if ! grep -qF "$FILE" /etc/fstab; then
    if printf '%s none swap sw 0 0\n' "$FILE" >> /etc/fstab 2>/dev/null; then
        log_info "Added $FILE to /etc/fstab, so it stays on after a reboot."
    else
        # Swap is on now, but without its line it will not come back after a reboot (OPS.405): an error, with the line to add.
        log_error "Could not add $FILE to /etc/fstab, so the swap is on now but will not come back after a reboot."
        log_error "Add this line to /etc/fstab: $FILE none swap sw 0 0"
        exit 1
    fi
fi

# Swap only under pressure: set now, and at every boot from the file.
printf 'vm.swappiness=10\n' > "$SYSCTL_FILE"
sysctl -q -p "$SYSCTL_FILE" || true

log_info "Swap is on:"
swapon --show | log_lines info
free -m | log_lines info

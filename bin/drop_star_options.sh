#!/usr/bin/env bash
#
# drop_star_options.sh ARGS [OPTION...]
#
# Prints the STAR arguments ARGS without the given options and their values, so that
# options set again later on the command line replace them: STAR refuses an option given
# twice. STARSOLO_ALIGN runs it on the read layout (the protocol's star_soloTypestring, or
# the layout SEQSPEC_LAYOUT derived from a seqspec file) with the options of star_extraargs,
# so that e.g. star_extraargs = "--soloBarcodeReadLength 0" replaces the seqspec layout's own.
#
# Each dropped option is reported on stderr. Example:
#   drop_star_options.sh "--soloType CB_UMI_Simple --soloCBlen 16 --soloBarcodeReadLength 0" --soloBarcodeReadLength
#   -> --soloType CB_UMI_Simple --soloCBlen 16
#
set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: drop_star_options.sh ARGS [OPTION...]" >&2
    exit 2
fi

args="$1"
shift
drop=" $* "

kept=()
dropping=0
# Word splitting is wanted here: STAR's arguments are whitespace-separated, without quoting
# shellcheck disable=SC2086
set -f
for token in $args; do
    if [[ "$token" == --* ]]; then
        dropping=0
        if [[ "$drop" == *" $token "* ]]; then
            dropping=1
            echo "drop_star_options.sh: ${token} is replaced by star_extraargs" >&2
        fi
    fi
    if [[ $dropping -eq 0 ]]; then
        kept+=("$token")
    fi
done
set +f

echo "${kept[*]:-}"

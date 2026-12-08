#!/bin/bash
# as runner-m.sh, with segment weight optimization after sequencing (--swo 1)
MATRAD_EXTRA="--swo=1" exec "$(dirname "$0")/runner-m.sh" "$@"

#! /bin/bash

# Submit from the FEP directory, wherever this script is called from: the job script
# takes its submission directory as the place of inputfiles/ and the FEP folders.
workdir="$( cd -P "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
echo "$workdir"
cd "$workdir" || exit 1
inputfiles=$workdir/inputfiles
submitfile=$inputfiles/RUNFILE

if [ $# -eq 0 ]; then # if no arguments provided, submit the whole job array
    echo "No arguments provided - submitting full job array (all replicates)"
    sbatch $submitfile
else
    array_indices=$(echo "$@" | tr ' ' ',') # convert space-separated arguments to comma-separated
    echo "Submitting job array indexes: $array_indices"
    sbatch --array=$array_indices $submitfile
fi

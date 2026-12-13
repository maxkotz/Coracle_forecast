# Helpers of the drivers, which run on a local computer, submit the steps that read the forecast data to the HPC over ssh, and copy their outputs back to data/.
# Settings (environment variables): HPC (ssh name of the login node), HPC_REPO (this repository on the HPC), HPC_OUT (config.OUT_DIR there), SBATCH_OPTS (account, queue), PY (local Python)
#   run <command>                      local command, log in logs/; counts failures in FAILED
#   run_or_stop <command>              the same, but stops the driver on failure
#   job <name> <time> <CPUs> <job ids to wait for, or -> <script.py> [arguments]    submit a Python script on the HPC, prints the job id
#   wait_ok "<job ids>"                wait for the HPC jobs; stops the driver unless all completed
#   fetch <files in HPC_OUT> <local folder>, push_hpc <local files> <folder in HPC_REPO>
cd "$(dirname "${BASH_SOURCE[0]}")/.."
HPC=${HPC:-nord4}
HPC_REPO=${HPC_REPO:-Coracle_forecast}
HPC_OUT=${HPC_OUT:-/esarchive/Coracle/forecast_attr}
SBATCH_OPTS=${SBATCH_OPTS:--A bsc32 -q bsc_es}
PY=${PY:-python}
SPEC=v2_mixed
FAILED=0
mkdir -p logs
step(){ echo "$(date '+%a %H:%M') $*"; }
logname(){ echo "logs/$(echo "${*:2}" | tr ' /=' '___' | cut -c1-150).log"; }
run(){ step "$*"; "$@" > "$(logname "$@")" 2>&1 || { step "FAILED: $*"; FAILED=$((FAILED+1)); }; }
run_or_stop(){ step "$*"; "$@" > "$(logname "$@")" 2>&1 || { step "FAILED: $* (stopping)"; exit 1; }; }
job(){
	local dep=""; [ "$4" != "-" ] && dep="--dependency=afterok:$(echo $4 | tr ' ' ':')"
	ssh -o BatchMode=yes $HPC "env -i HOME=\$HOME bash -lc 'cd ~/$HPC_REPO && mkdir -p logs && sbatch --parsable $SBATCH_OPTS -J $1 -t $2 -c $3 $dep submission_scripts/run_py.sh ${*:5}'" | tail -1
}
wait_ok(){
	local pat out st
	pat=$(echo $1 | tr ' ' '|')
	step "waiting for HPC jobs $1"
	while true; do
		if out=$(ssh -o BatchMode=yes $HPC 'squeue -u $USER -h -o %i'); then
			echo "$out" | grep -qE "^($pat)$" || break
		fi
		sleep 60
	done
	sleep 30
	st=$(ssh -o BatchMode=yes $HPC "sacct -n -X -P -j $(echo $1 | tr ' ' ',') -o JobID,JobName,State,Elapsed")
	echo "$st"
	if echo "$st" | grep -v COMPLETED | grep -q .; then step "HPC job(s) not completed: stopping"; exit 1; fi
}
fetch(){ local to="${@: -1}"; mkdir -p "$to"; for f in "${@:1:$#-1}"; do scp -q "$HPC:$HPC_OUT/$f" "$to/" || { step "FAILED: fetch $f (stopping)"; exit 1; }; done; }
push_hpc(){ local to="${@: -1}"; ssh -o BatchMode=yes $HPC "mkdir -p $HPC_REPO/$to" && scp -q "${@:1:$#-1}" "$HPC:$HPC_REPO/$to/" || { step "FAILED: push to $to (stopping)"; exit 1; }; }

#!/bin/bash

# This script automates the search for guide RNA and PAM sequences in reference 
# and variant genomes. It processes input files, manages directories, and executes 
# various analyses to identify potential CRISPR targets.
# The script handles both reference and variant genomes, performs indexing, 
# searching, and post-analysis, and generates results in specified output formats.
#
# Args:
#   $1: Reference genome folder path.
#   $2: List of VCF files.
#   $3: Guide RNA file path.
#   $4: PAM file path.
#   $5: Annotation file path.
#   $6: Sample ID file path.
#   $7: Maximum bulge size.
#   $8: Mismatches allowed.
#   $9: Bulge DNA size.
#   ${10}: Bulge RNA size.
#   ${11}: Merge threshold.
#   ${12}: Output folder path.
#   ${13}: Starting directory path.
#   ${14}: Number of CPUs to use.
#   ${15}: Current working directory path.
#   ${16}: Gene proximity file path.
#   ${17}: "_", or (the web app) another value: send_mail.py then notifies the address
#          of the job's email.txt (no address here: this is printed to the log).
#   ${18}: Base check start (base editing window).
#   ${19}: Base check end (base editing window).
#   ${20}: Base check set (base editing bases).
#   ${21}: Sorting criteria for scoring columns.
#   ${22}: Sorting criteria (mm+bulges) columns.
#   ${23}: CI/CD test mode flag.
#   ${24}: Comma-separated VCF FILTER values to treat as passing (default "PASS,.").
#
# Returns:
#   Generates various output files including target lists, merged results, and a database.
#   Sends an email notification upon completion if an email address is provided.

# reference genome folder: its parent resolved, its own name kept. The genome's
# files, index and results are named after that name ($ref_name below, and every
# post-analysis step takes it from this path), so a genome handed over as a link --
# an assembly-search haplotype, a link named after the haplotype to its bundle
# folder "genome" -- must not be renamed to its target's name halfway through.
ref_folder="$(realpath "$(dirname "$1")")/$(basename "$1")"
vcf_list=$(realpath $2)  # vcf folders list
guide_file=$(realpath $3)  # guide 
pam_file=$(realpath $4)  # pam
annotation_file=$(realpath $5)  # annotation bed
sampleID=$(realpath $6)  # sample ids 
bMax=$7  # max number of bulges
bMax_=$((bMax+1))  # superset of current maximum bulge number
mm=$8  # mismatches
bDNA=$9  # dna bulges
bRNA=${10}  # rna bulges 
merge_t=${11}  # targets merge threshold (bp)
output_folder=$(realpath ${12})  # output folder
starting_dir=$(realpath ${13})  # root dir 
ncpus=${14}  # number of threads
current_working_directory=$(realpath ${15})  # current working directory
gene_proximity=$(realpath ${16})  # gene annotation bed
email=${17}  # "_", or notify the address of email.txt (website only; see above)

echo -e "MAIL: $email"
echo -e "CPU used: $ncpus"

# used to solve base editor check in result-integration phase
base_check_start=${18}
base_check_end=${19}
base_check_set=${20}

# sorting criteria while merging best targets
sorting_criteria_scoring=${21}
sorting_criteria=${22}

# CI/CD test mode
cicd_test=${23}

# Comma-separated VCF FILTER values to treat as passing (default "PASS,.")
vcf_filter_pass_values="${24:-PASS,.}"
# Optional user-supplied prebuilt reference-index library (complete-search
# --index-path). When set, the reference index is looked up here (e.g. a
# staged or downloaded genome_library) instead of being built under the
# working directory; a missing index is a hard error rather than a silent
# rebuild. "_" (or empty) means "not provided".
index_path="${25:-_}"
# Optional cap on total edits (mismatches + bulges) per reported alignment
# (complete-search --max-total-edits): pruned inside the search, and raw
# targets exceeding it are dropped again right after it. Unset means 4. Both
# callers always pass it: the CLI a non-negative integer (default 6; it rejects
# negatives) and the web form a positive one. "-1", passed only by a direct
# call of this script, turns the limit off.
max_total_edits="${26:-4}"  # default cap on total edits (mm+bulges); pruned in-search (#107)

# --prune-pam pass-through ($27, default "0"=off): when "1", the CRISPRitz -index
# searches filter a PAM-less index down to $pam_file at leaf-emit (skip-before-write),
# so one NNN index serves the requested PAM. OFF -> no flag added -> byte-identical
# search. Needs a CRISPRitz build that supports --prune-pam. "auto": the flag was not
# given, and complete-search took it for this search (crisprme.py _prune_on_its_own), as
# this script does below for a web search, which never passes it -- so that a search
# records the same thing whichever launched it.
prune_pam="${27:-0}"
_pruned_here=
if [ "$prune_pam" = "auto" ]; then
	prune_pam=1
	_pruned_here=1  # (the record of the indexes searched says so, below)
fi
prune_pam_flag=""
[ "$prune_pam" = "1" ] && prune_pam_flag="--prune-pam"

# Fail loudly if the installed CRISPRitz cannot prune. crispritz.py builds the
# searchTST argv explicitly from the options it recognizes, so a build without
# --prune-pam does not reject the flag -- it drops it, and the search runs
# UNPRUNED. The post-search PAM filter still enforces the requested PAM, so the
# report would come out right while the run read the whole PAM-less index: far
# slower, with an enormous intermediate, and silently not what was asked for.
# CRISPRme pins a CRISPRitz version that supports this, but the pin is
# overridable (CRISPRITZ_REF / an engine already on PATH), so check rather than
# assume. Grep the installed script instead of comparing versions: it is the
# thing that would drop the flag. (A search that turns pruning on by itself, below, does
# not where the engine cannot: it takes its index as it did before.)
_engine_prunes() {
	_cz_path=$(command -v crispritz.py 2>/dev/null)
	[ -z "$_cz_path" ] || grep -q -- "--prune-pam" "$_cz_path" 2>/dev/null
}
if [ "$prune_pam" = "1" ] && ! _engine_prunes; then
	printf "ERROR: --prune-pam was requested, but the installed CRISPRitz does not support it\n" >&2
	printf "       (%s has no --prune-pam handling, so the flag would be dropped and the\n" "$_cz_path" >&2
	printf "       search would run unpruned over the whole PAM-less index).\n" >&2
	printf "       Install a CRISPRitz build with --prune-pam, or drop the flag and use a\n" >&2
	printf "       dedicated index for this PAM.\n" >&2
	exit 1
fi

# Whether to emit the alternative-alignments (altMerge / all_results_with_alternative_alignments)
# output = the NON-best alignments per locus cluster. Inherited from crisprme.py via the env var
# CRISPRME_EMIT_ALT_ALIGNMENTS (default population-level=off, --per-sample=on; --alt-alignments /
# --no-alt-alignments override; assembly-search force-enables). When "0" the non-best (discarded)
# rows are dropped right after the merge, leaving an empty (header-only) alt result -- structurally
# identical to a reference-only search's empty alt -- so every downstream step and consumer works
# unchanged while the expensive alt annotation/sort/integration (the combinatorial blow-up on large
# searches) is skipped. Defaults to "1" if unset so a standalone invocation keeps the old behavior.
emit_alt_alignments="${CRISPRME_EMIT_ALT_ALIGNMENTS:-1}"

# log files
log="$output_folder/log.txt"
touch $log
logerror="$output_folder/log_error.txt"
start_time='Job\tStart\t'$(date)

# check if there are input variant datasets
rm -f $output_folder/queue.txt
if [ $2 == "_" ]; then
	echo -e "_" >>$output_folder/tmp_list_vcf.txt
	vcf_list=$output_folder/tmp_list_vcf.txt
else
	# The --vcf list is read from a copy in the output folder, which gets the newline
	# `while read` needs (below) and loses it at the end: the user's own file was edited in
	# place, so a run that ended early left the newline in it, and a read-only one failed
	# the write (RV4-1).
	cp "$vcf_list" "$output_folder/.vcf_list_searched.txt" \
		&& vcf_list="$output_folder/.vcf_list_searched.txt"
fi
echo >>$vcf_list
# $6 is the samplefile, read below with `while read`, which drops a last line with no
# newline: hence the one added here, to a copy in the output folder, as for the --vcf list
# (the user's own file was edited in place, and a run that ended early left the newline in
# it: RV4-1). A search with none (reference-only, or variant-aware without --samplesID) is
# handed the install's shared empty placeholder $starting_dir/vuoto.txt, which is never
# written: a newline added to it stayed there for good whenever a run ended before
# stripping it again (no hits, an error, a Ctrl-C), one more each time. It is told apart as
# that very file (-ef), not by its name, which a samples list of the user's own may share.
if [ $6 != "_" ] && [ ! "$6" -ef "$starting_dir/vuoto.txt" ]; then
	cp "$6" "$output_folder/.samplesID_list_searched.txt" \
		&& sampleID="$output_folder/.samplesID_list_searched.txt" \
		&& echo >>"$sampleID"
fi

# Genome layout guard: CRISPRme keys its chromosome list (and so all post-analysis)
# by FASTA FILE NAME, one sequence per file. A genome delivered as one multi-sequence
# file (e.g. UCSC's susScr11.fa) indexes and searches fine but then silently yields an
# EMPTY result, so refuse it up front, with the fix (see genome_layout.py), as a header
# of more than >id or CR line ends. Fast: two lines per file. Covers the web-launched
# path, which does not run the validator.
if ! python "$starting_dir/genome_layout.py" "$ref_folder" >&2; then
	printf "ERROR: reference genome folder %s is not as a search needs it (see above)\n" "$ref_folder" >&2
	exit 1
fi

# Build locks. A run that builds a shared output -- an enriched genome, a genome
# index, an INDELS index -- holds "<output>.lock" (an atomic mkdir) while it writes
# it. Every other run that needs that output waits for the lock to go, and
# _resolve_index_dir never selects an index whose lock is still there. The lock holds
# an owner record (host, PID namespace, PID, start time), so a lock left by a run
# that died -- SIGKILL, OOM kill, container stop, reboot -- does not wedge every later
# run: when the record names this host and PID namespace and that PID is gone, a
# zombie (a run that died unreaped), or another process's by now (one that started at
# another time), the next run takes the lock over and redoes the build. That very run
# is waited for, however old its record: stopped (Ctrl-Z, kill -STOP, a SLURM
# suspend), it does not refresh it (below). A run ended before its build is done --
# Ctrl-C, a SIGTERM (SLURM's scancel or time limit), a hangup -- leaves its lock and
# record the same way, for the same takeover: letting go would hand on what the lock
# guards, half-written, as finished. From another host or container the PID cannot be
# checked (PIDs and hostnames are not comparable across Docker containers; `--network
# host` even shares the hostname), so the holder also refreshes its record every
# minute, and a run there takes the lock over once the record has gone 15 minutes
# without a refresh. So does a run on this host where /proc cannot tell the run from a
# process given its PID since (hidepid, no /proc), as a reused PID answers kill -0. A
# run stopped where no other run can see it -- in another container or on another host
# (docker pause, a job suspended elsewhere) -- can thus lose its lock to a takeover
# after 15 minutes. Resumed, it goes on with its build step until that step returns,
# and only then ends with an ERROR, using and removing nothing that the lock guards
# (_lock_lost). Its build step can meanwhile write into the taker's output:
# index-genome removes and re-creates its directory as it starts, so one stopped before
# that point removes and rebuilds the taker's index in place, and for the INDELS index
# pool_index_indels.py removes and rebuilds per-chromosome directories inside it
# throughout. So a library shared across hosts or containers must never have a build
# suspended for 15 minutes or more. A lock with no record at all is never broken, however old: CRISPRme 2.8.0
# takes its locks with a bare mkdir and may still be building under one. So a run that
# ends in the moment between a free lock's mkdir and the write of its record leaves a
# lock that someone must clear: the run waits for it and says every few minutes how
# to. Every message goes to stdout -- a write to stderr fails the stage -- except the
# ERROR of a run that ends in failure.
_lock_me=$(printf 'host=%s\npidns=%s\npid=%s\nstarted=%s' "$(uname -n 2>/dev/null)" \
	"$(readlink /proc/self/ns/pid 2>/dev/null)" "$$" "$(date -u '+%Y-%m-%dT%H:%M:%SZ')")
_locks_held=()
_lock_beats=()  # the PID of each held lock's refresh loop, at its index in _locks_held
_lock_takeover=  # the ".takeover" this run has made, while it holds it (_lock_steal)
# From here to the traps, nothing runs a command substitution: see the traps.

# Set variable $1 to field $3 of owner record $2, or to "" when it has none (parameter
# expansion and printf -v; a here-string would need a writable TMPDIR, and its failure
# would land on stderr).
_lock_field() {
	local _rec=$'\n'"$2"$'\n'
	local _v=${_rec#*$'\n'"$3"=}
	if [ "$_v" = "$_rec" ]; then _v=; else _v=${_v%%$'\n'*}; fi
	printf -v "$1" '%s' "$_v"
}
_lock_field _lock_me_host "$_lock_me" host
_lock_field _lock_me_pidns "$_lock_me" pidns

# Read lock $1's owner record into _lock_rec, "" when it has none.
_lock_read() {
	_lock_rec=
	{ IFS= read -r -d '' _lock_rec <"$1/owner"; } 2>/dev/null
	_lock_rec=${_lock_rec%$'\n'}
}

# 0 when lock $1's owner record is this run's.
_lock_mine() {
	local _lock_rec
	_lock_read "$1"
	[ "$_lock_rec" = "$_lock_me" ]
}

# Set _lock_st to the state of process $1 as /proc/<pid>/stat gives it -- R, S, D...;
# T stopped, t traced, Z exited but not reaped -- _lock_pgid to its process group
# (field 5) and _lock_pstart to its start time (field 22), or all to "" where /proc
# cannot tell: no such process, one hidden from this run (hidepid), no /proc, or a
# /proc that is not this PID namespace's (it shows this shell under another PID). Read
# with the read builtin; the fields follow the last ") ", as the name before it may
# hold either.
_lock_state() {
	local _s= _i=0
	_lock_st= _lock_pgid= _lock_pstart=
	case "$1" in '' | 0 | *[!0-9]*) return 0 ;; esac
	{ IFS= read -r _s </proc/self/stat; } 2>/dev/null
	[ "${_s%% *}" = "${BASHPID:-$$}" ] || return 0
	_s=
	{ IFS= read -r -d '' _s <"/proc/$1/stat"; } 2>/dev/null
	case "$_s" in *") "*) ;; *) return 0 ;; esac
	_s=${_s##*") "}
	_lock_st=${_s%% *}
	while [ "$_i" -lt 19 ]; do
		_s=${_s#* }; _i=$((_i + 1))
		[ "$_i" != 2 ] || _lock_pgid=${_s%% *}
	done
	_lock_pstart=${_s%% *}
	return 0
}
# This run's start time goes into its record: on this host it tells this run from a
# process given its PID once it is gone (_lock_stale).
_lock_state "$$"
[ -z "$_lock_pstart" ] || _lock_me="$_lock_me"$'\n'"pstart=$_lock_pstart"

# 0 when lock $1 is stale: its owner record names this host and PID namespace and that
# PID is gone, a zombie (it died unreaped) or another process's by now (it started at
# another time than the record says), or the record has gone 15 minutes without a
# refresh (_lock_hold) -- on this host too where /proc cannot tell the run from a
# process given its PID since, or the record names no start time. That very run is
# alive however old its record: stopped (Ctrl-Z, kill -STOP), its refresh is stopped
# with it, and once resumed it refreshes only at its loop's next beat. Otherwise 1,
# with the reason in _lock_why, and _lock_live=1 when the owner is known to be alive
# (its PID here, or its refreshes), 2 when it is stopped (its process group then in
# _lock_pgid), 0 when this run cannot tell. On 0, _lock_gone says what became of the
# owner. Leaves the record read in _lock_rec, and its pid, host and start time in
# _lock_pid, _lock_host and _lock_started.
_lock_stale() {
	local _pidns _pstart _where=
	_lock_live=0
	_lock_read "$1"
	_lock_field _lock_pid "$_lock_rec" pid
	_lock_field _lock_host "$_lock_rec" host
	_lock_field _lock_started "$_lock_rec" started
	_lock_field _pidns "$_lock_rec" pidns
	_lock_field _pstart "$_lock_rec" pstart
	if [ -z "$_lock_rec" ]; then
		_lock_why="it has no owner record (an older CRISPRme writes none), so this run cannot check it"
		return 1
	fi
	_lock_why="it is held by pid $_lock_pid on $_lock_host (a run started $_lock_started)"
	if [ "$_lock_host" != "$_lock_me_host" ] || [ "$_pidns" != "$_lock_me_pidns" ]; then
		_where=", on another host or in another container"
	elif [ "$_lock_pid" != "$$" ]; then  # (this run's own PID: see below)
		_lock_state "$_lock_pid"
		# started at another time than the record says: not that run, but its PID reused
		if [ -n "$_lock_st" ] && [ -n "$_pstart" ] && [ "$_lock_pstart" != "$_pstart" ]; then
			_lock_st=X
		fi
		case "$_lock_st" in
			Z | X)
				_lock_gone="is gone"
				_lock_why="$_lock_why, which is no longer running"
				return 0 ;;
			T | t)
				_lock_live=2
				_lock_why="$_lock_why, which is stopped"
				return 1 ;;
			?*)
				if [ -n "$_pstart" ]; then  # the very run, however old its record
					_lock_live=1
					_lock_why="$_lock_why, which is still running"
					return 1
				fi ;;
		esac
	fi
	# (find through a pipe: a test, not $(...))
	if find "$1/owner" -mmin +15 2>/dev/null | grep -q .; then
		_lock_gone="has not refreshed its lock for 15 minutes"
		_lock_why="$_lock_why$_where, and not refreshed for 15 minutes"
		return 0
	fi
	if [ -n "$_where" ]; then  # where this run cannot check the PID
		_lock_live=1
		_lock_why="$_lock_why$_where, which refreshed it in the last 15 minutes; this run takes it over once it goes 15 minutes without a refresh"
		return 1
	fi
	case "$_lock_pid" in
		'' | 0 | *[!0-9]*) _lock_why="$_lock_why, which is not a PID this run can check"; return 1 ;;
	esac
	if [ "$_lock_pid" != "$$" ]; then  # our own PID in a record we did not write: a dead run's, reused
		if kill -0 "$_lock_pid" 2>/dev/null; then
			_lock_live=1
			_lock_why="$_lock_why, which is still running"
			return 1
		fi
		# kill -0 fails on a live process this run may not signal, too: only "No such
		# process" means gone. Asked through a pipe; /proc would not do, as it is absent
		# on some hosts and hides other users' processes under hidepid. Refreshed in the
		# last 15 minutes (above), such an owner is a live run.
		if ! LC_ALL=C kill -0 "$_lock_pid" 2>&1 | grep -q "No such process"; then
			_lock_live=1
			_lock_why="$_lock_why, a process this run may not signal (another user's), which refreshed it in the last 15 minutes"
			return 1
		fi
	fi
	_lock_gone="is gone"
	_lock_why="$_lock_why, which is no longer running"
	return 0
}

# Set _quoted to paths "$@" as a message gives them to be pasted into bash or zsh: each
# single-quoted, a quote in it written '\'' (as indel_window.quote writes it), each after a
# space (" '<lock>' '<output>'"). A path that holds a quote, quoted by hand, cut the command
# there (IR2A-R2-4). No command substitution: see the traps.
_quote_paths() {
	local _p _rest _head _q="'"
	_quoted=
	for _p in "$@"; do
		_rest=$_p
		_quoted+=" $_q"
		while [[ $_rest == *"$_q"* ]]; do
			_head=${_rest%%"$_q"*}
			_quoted+="$_head$_q\\$_q$_q"
			_rest=${_rest#*"$_q"}
		done
		_quoted+="$_rest$_q"
	done
}

# What to do about a lock _lock_stale found held, into _lock_tip, for a run that is to
# be $1 (e.g. "indexing <dir>") with what the lock guards $2 (" '<lock>' '<output>'...").
# Clearing it is offered only when this run cannot check the owner: a run known to be
# alive would go on writing into what another run then rebuilds. A stopped one does
# not finish until it is resumed with its build step and refresh loop, stopped with it:
# kill -CONT of its PID resumes bash alone. So a run that leads its process group is
# resumed, or ended, as a group -- ended with KILL, the one signal that ends a stopped
# run at once. One that does not is offered no signal to that group, which may hold the
# web server or a user's shell, nor a kill of bash alone, whose build step could go on
# writing later.
_lock_advice() {
	if [ "$_lock_live" = 2 ] && [ "$_lock_pgid" = "$_lock_pid" ]; then
		_lock_tip="Resume it with fg or kill -CONT -- -$_lock_pgid, or end it with kill -KILL -- -$_lock_pgid."
	elif [ "$_lock_live" = 2 ]; then
		_lock_tip="It must be resumed together with its stopped child processes, as fg does: kill -CONT $_lock_pid resumes the script alone."
	elif [ "$_lock_live" = 1 ]; then
		_lock_tip="Wait for that run to finish, or stop it."
	else
		_lock_tip="If no CRISPRme run is $1, clear the lock and what it left with: rm -rf$2"
	fi
}

# Write this run's owner record into lock $1. Through a rename, so a run reading it
# meanwhile sees no record or all of it -- never a torn PID it would find dead.
_lock_sign() {
	{ printf '%s\n' "$_lock_me" >"$1/owner.$$"; } 2>/dev/null \
		&& mv -f "$1/owner.$$" "$1/owner" 2>/dev/null
}

# In a background subshell of this run: 0 while the run is alive. kill -0 "$$" is not
# enough, as it answers for a run that died but was never reaped (a zombie: say its
# parent was killed first, and the container's PID 1 does not reap). A run that dies,
# reaped or not, hands its children to another parent at once, so ask /proc whose
# child this subshell still is -- where /proc is this PID namespace's -- and fall back
# to kill -0 elsewhere.
_lock_run_alive() {
	local _st
	if { IFS= read -r _st </proc/self/stat; } 2>/dev/null && [ "${_st%% *}" = "$BASHPID" ]; then
		_st=${_st##*") "}  # "<pid> (<name>) <state> <ppid> ..."
		_st=${_st#* }
		[ "${_st%% *}" = "$$" ]
	else
		kill -0 "$$" 2>/dev/null
	fi
}

# Count lock $1, which this run has just signed, as this run's, and keep its record
# fresh: a loop in the background touches it every minute, for runs that cannot check
# this one's PID or tell it from a zombie (_lock_stale). The loop stops as soon as this
# run is gone (killed outright, so no trap ran) or the record is no longer this run's;
# _lock_release or _lock_abandon_all stops it otherwise. It writes nothing anywhere:
# this script's stderr fails the stage. So its output goes to /dev/null before it is
# forked: a loop stopped the moment it starts can run this script's traps (bash 5.2
# does) before it reaches a redirection of its own. Stopped, it reaps its sleep, else
# handed to PID 1 -- in the web container a server that never reaps it -- even one it
# has forked but not yet noted in _s: $! then differs from _r, the last PID it dealt
# with -- the run's, inherited, or a sleep it reaped -- which it never signals, but for
# the instant between a reap and _r=, when a PID just freed names no process yet. With
# KILL: a TERM to a sleep just forked can be lost, and the wait would last the whole
# sleep.
# It is forked with TERM untrapped, so a TERM that reaches it before it sets its own
# trap ends it: caught by the run's trap, inherited, bash dropped it, and the loop went
# on refreshing a lock the run then waited on for good. A TERM to the run in that
# moment takes the default action: bash runs the EXIT trap and the run ends as if
# killed, its locks left to the next run. One that arrives just as the trap is reset
# stays pending with no trap set: bash re-sends it to itself once that command ends,
# with two warnings on stderr (run_pending_traps), and the run still ends by it.
_lock_hold() {
	_locks_held+=("$1")
	trap - TERM
	{ (
		_s= _r=$!
		trap '[ -n "$_s" ] || [ "$!" = "$_r" ] || _s=$!; [ -z "$_s" ] || { kill -KILL "$_s"; wait "$_s"; }; exit 0' TERM
		while _lock_run_alive && _lock_mine "$1"; do
			touch -c "$1/owner"
			sleep "${_lock_beat_s:-60}" &
			_s=$!
			wait "$_s"
			_s= _r=$!
		done
	) & } </dev/null >/dev/null 2>&1
	trap '_lock_on_signal TERM' TERM
	_lock_beats+=("$!")
}

# Take over lock $1 from the dead owner whose record is $2, without the lock ever
# going away: a waiter that saw it go would take the half-written output for a
# finished one. ".takeover" admits one run at a time, and the record is re-read under
# it, so two runs that both found the lock stale cannot both take it over. A takeover
# takes milliseconds, so a ".takeover" more than a minute old was left by a run that
# ended inside one: it is cleared, for a later poll to take the lock over. A run that
# ends inside its own clears it (_lock_abandon_all), named in _lock_takeover from once
# its mkdir has succeeded until just before its rmdir -- never outside that, or a run
# whose mkdir failed, or whose rmdir has removed its own, would remove another run's.
# Bash runs a trap as soon as a command it waits for returns, so a run that ends as
# that mkdir returns, or just before that rmdir, leaves it, and the next run waits up
# to a minute.
# 0 = this run now holds the lock.
_lock_steal() {
	local _rc=1 _lock_rec
	if ! mkdir "$1/.takeover" 2>/dev/null; then
		# (find through a pipe: a test, not $(...))
		find "$1/.takeover" -maxdepth 0 -mmin +1 2>/dev/null | grep -q . \
			&& rmdir "$1/.takeover" 2>/dev/null
		return 1
	fi
	_lock_takeover="$1/.takeover"
	_lock_read "$1"
	if [ "$_lock_rec" = "$2" ] && _lock_sign "$1"; then
		_lock_hold "$1"
		_rc=0
	fi
	rm -f "$1/owner.$$" 2>/dev/null
	_lock_takeover=
	rmdir "$1/.takeover" 2>/dev/null
	return $_rc
}

# 0 when output $1 is in place: it exists, and with $2 = 1, a genome index directory,
# it holds a .bin as _resolve_index_dir requires (index-genome creates the directory
# before it writes one, and a directory with none is no index).
_lock_built() {
	[ -e "$1" ] || return 1
	[ "$2" = 1 ] || return 0
	find -L "$1" -maxdepth 1 -name '*.bin' -print -quit 2>/dev/null | grep -q .
}

# Take lock $1 before "$2" (e.g. "indexing <dir>", for the messages) writes output $3;
# any further arguments are more outputs of the same build, named with $3 in the
# how-to-clear message. With -bin first, $3 is a genome index (see _lock_built).
# Returns 0 when this run took a free lock and 2 when it took over the lock of a run
# that died: either way this run does the build, and on 2 the outputs may hold that
# run's half-written work. Returns 1 when $3 is in place once the lock is free --
# another run built it meanwhile -- or when mkdir fails with no lock in the way, here
# and on a second try (the first may have come just as a holder let go): nothing can be
# created there, and the caller builds nothing. A caller that needs $3 then looks at
# what is there (_lock_built, _no_index_here).
_lock_take() {
	local _bin=0 _lock _what _out _clear _retried=
	if [ "$1" = -bin ]; then _bin=1; shift; fi
	_lock="$1" _what="$2" _out="$3"
	shift 2
	_quote_paths "$_lock" "$@"
	_clear=$_quoted
	while :; do
		if mkdir "$_lock" 2>/dev/null; then
			_lock_sign "$_lock"
			_lock_hold "$_lock"
			# Free -- but maybe only since a moment ago: the run that held it may have
			# finished $3 between the caller's look and this mkdir. A free lock means its
			# last holder is done (a dead or interrupted one never frees it, a failed one
			# removes its output first), so what is in place is final: leave it be.
			if _lock_built "$_out" "$_bin"; then
				_lock_release "$_lock"
				return 1
			fi
			return 0
		fi
		if ! [ -d "$_lock" ]; then
			_lock_built "$_out" "$_bin" && return 1
			[ -z "$_retried" ] || return 1
			_retried=1
			continue
		fi
		if ! { _lock_stale "$_lock" && _lock_steal "$_lock" "$_lock_rec"; }; then
			echo "Another run is $_what — waiting..."
			if _lock_wait "$_lock" "$_what" "$_clear" take; then
				_lock_built "$_out" "$_bin" && return 1
				# released without its output: the holder failed, or the lock was cleared
				# by hand. Searching what is not there would come back empty, so build it.
				echo "$_lock was released but $_out is not there; $_what here instead."
				continue
			fi
		fi
		echo "Stale lock $_lock: the run that held it (pid $_lock_pid on $_lock_host, started $_lock_started) $_lock_gone. Taking it over and $_what from scratch."
		return 2
	done
}

# Index $1 is not installed and this run could not build it: its library takes no lock
# (_lock_take). A 0-bulge search goes on: it scans the FASTA and opens no index. One with
# bulges would search a folder that is not there, which the engine answers on stdout
# with exit 0, so that it ended as a clean empty result, or lost the variant rows. $2 is
# what else to offer: --index-path serves the reference index alone.
_no_index_here() {
	[ "$bDNA" -eq 0 ] && [ "$bRNA" -eq 0 ] && return 0
	printf "ERROR: index '%s' is not installed, and this run cannot build it: nothing can be created in '%s' (a read-only mount, no write permission, or a full disk). Make that folder writable, or install the index there (crisprme.py download --what index if it is published, or crisprme.py build-index-only run where the library is writable)%s, then run this search again\n" \
		"${1##*/}" "${1%/*}" "$2" >&2
	exit 1
}

# Wait while lock $1 is held by a live run or by one this run cannot check, saying how
# it stands after the first poll and then every few minutes ($2 and $3 as for
# _lock_advice). 0 once the lock is gone; 2 once its owner is dead or abandoned
# (_lock_stale) -- with "take" as $4, once this run has taken it over, else with the
# lock left as it is.
_lock_wait() {
	local _next=$SECONDS
	while [ -d "$1" ]; do
		sleep "${_lock_poll_s:-5}"
		if _lock_stale "$1"; then
			[ "$4" = take ] || return 2
			_lock_steal "$1" "$_lock_rec" && return 2
		fi
		if [ "$SECONDS" -ge "$_next" ] && [ -d "$1" ]; then
			_lock_advice "$2" "$3"
			echo "Still waiting for $1: $_lock_why. $_lock_tip"
			_next=$((SECONDS + ${_lock_notice_s:-300}))
		fi
	done
	return 0
}

# 0 when this run has lost lock $1, which it took: the lock is gone, or its record now
# names another run -- one that took it over while this run was stopped, or could not
# refresh it, for 15 minutes (_lock_stale), and builds what it guards again. What this
# run built under it is then neither to be used nor removed. Says so on stderr, for a
# run that is to end in failure there and then. A lock with no record is still this
# run's: its own record failed to write.
_lock_lost() {
	local _lock_rec _p _h _s
	_lock_read "$1"
	if [ -z "$_lock_rec" ]; then
		[ -d "$1" ] && return 1
		printf "ERROR: the lock on %s was taken over or cleared while this run held it; this run uses none of what it built. Re-run once no other run is building it.\n" "${1%.lock}" >&2
		return 0
	fi
	[ "$_lock_rec" = "$_lock_me" ] && return 1
	_lock_field _p "$_lock_rec" pid
	_lock_field _h "$_lock_rec" host
	_lock_field _s "$_lock_rec" started
	printf "ERROR: the lock on %s was taken over by another run (pid %s on %s, started %s) while this run held it; that run builds it again, and this run uses none of what it built. Re-run once that run is done.\n" "${1%.lock}" "$_p" "$_h" "$_s" >&2
	return 0
}

# Release lock $1 if this run took it and still holds it, and stop and reap its
# refresh loop -- after the lock is gone, so that a loop that missed the signal still
# ends at its next look. Called only once what the lock guards is final: built, removed
# by a build that failed, or (_lock_take) found in place. A missing record is this
# run's own failed write: no run takes over a lock that has none. 1 when this run has
# lost the lock meanwhile (_lock_lost, which says so): the lock is left as it is, and
# the caller is to end the run in failure.
_lock_release() {
	local _i _beat= _kept=() _beats=() _rc=0
	for _i in "${!_locks_held[@]}"; do
		if [ "${_locks_held[$_i]}" = "$1" ]; then
			_beat=${_lock_beats[$_i]}
		else
			_kept+=("${_locks_held[$_i]}")
			_beats+=("${_lock_beats[$_i]}")
		fi
	done
	[ -n "$_beat" ] || return 0
	_locks_held=("${_kept[@]}")
	_lock_beats=("${_beats[@]}")
	if _lock_lost "$1"; then
		_rc=1
	else
		rm -rf "$1" 2>/dev/null || rm -rf "$1" 2>/dev/null
	fi
	kill "$_beat" 2>/dev/null
	wait "$_beat" 2>/dev/null
	return $_rc
}

# The run is ending while it still holds locks -- on a signal, or on an exit before
# their release -- so their builds are not done: leave each lock and its record as
# they are, for the next run to take over as a dead run's and build again, and stop
# only the refresh loops, which must not outlive the run -- and clear a ".takeover"
# this run is inside (_lock_steal), which would stop every takeover for a minute. Only
# the run itself does: a child that runs this trap -- as bash 5.2 can, right after
# forking it -- returns.
_lock_abandon_all() {
	local _b
	[ "${BASHPID:-$$}" = "$$" ] || return 0
	[ -z "$_lock_takeover" ] || rmdir "$_lock_takeover" 2>/dev/null
	_lock_takeover=
	for _b in "${_lock_beats[@]}"; do
		kill "$_b" 2>/dev/null
		wait "$_b" 2>/dev/null
	done
	_locks_held=() _lock_beats=()
}

# INT, TERM and HUP: abandon the locks held, then re-raise, so the run still ends by
# the signal -- on the process that caught it, which in a child is not the run ($$).
_lock_on_signal() {
	_lock_abandon_all
	trap - "$1"
	kill -s "$1" "${BASHPID:-$$}"
}
# This script sets no other traps. Bash runs INT, TERM and HUP once the foreground
# command returns, and EXIT at once on a fatal signal it does not trap. Each trap is
# one call, and the helpers above run no command substitution: on bash 5.2 a trap that
# fires while bash expands one can fail to parse ("trap: line 2: unexpected EOF while
# looking for matching `)'"), and the signal is lost -- the run goes on, or even
# abandons the loop it is in. So a run waiting on a lock always ends on INT, TERM or
# HUP. Elsewhere this script expands $(...) throughout, and there the trap on INT, TERM
# or HUP stays best-effort on bash 5.2; the EXIT trap still stops the refresh loops
# when the run ends, and a lock left by a run killed outright is taken over.
trap '_lock_abandon_all' EXIT
trap '_lock_on_signal INT' INT
trap '_lock_on_signal HUP' HUP
trap '_lock_on_signal TERM' TERM

# iterate over each variant dataset to compute the enriched genomes, index each
# enriched genome, search off-targets, reconstruct haplotypes (if input VCFs are
# phased), and score off-targets
_builds_checked=  # (each dataset's variant index against its Dictionaries: once, with the first)
while read vcf_f; do  
	if [ -z "$vcf_f" ]; then
		continue
	fi
	vcf_name+=$vcf_f"+"
	vcf_folder="${current_working_directory}/VCFs/${vcf_f}"
	ref_name=$(basename $1)
	#folder_of_folders=$(dirname $1)
	vcf_name=$(basename $vcf_f)
	echo "STARTING ANALYSIS FOR $vcf_name"
	# The opt-out of the SNP+indel co-occurrence, in the run's own log (its stdout is
	# log_verbose.txt): what it changes in the rows is said nowhere else in the results
	case "${CRISPRME_INDEL_SNP-1}" in
	1 | true | True | yes) ;;
	*)
		[ "$vcf_name" = "_" ] ||
			echo "NOTE: the SNP+indel co-occurrence is off (CRISPRME_INDEL_SNP=0): every SNP code of the fake-indel genome of $vcf_name reads as the reference base, so an indel row names no SNP and lists every carrier of its indel, and a SNP row keeps a carrier whose haplotype holds an indel in the target (METHODS section 4)"
		;;
	esac
	# echo $vcf_name
	guide_name=$(basename $3)
	pam_name=$(basename $4)
	annotation_name=$(basename $5)

	echo -e $start_time >$log
	# echo -e 'Job\tStart\t'$(date) > $log
	# echo -e 'Job\tStart\t'$(date) >&2

	unset real_chroms
	declare -a real_chroms
	for file_chr in "$ref_folder"/*.fa; do
		file_name="${file_chr##*/}"
		# filename=$(basename -- "$fullfile")
		# extension="${filename##*.}"
		chr="${file_name%.*}"
		# chr=$(echo -e $file_name | cut -f 1 -d'.')
		echo -e "$chr"
		real_chroms+=("$chr")
	done

	# create fake chormosomes fasta for indels
	if [ "$vcf_name" != "_" ]; then
		unset array_fake_chroms
		declare -a array_fake_chroms
		_vcf_glob=("$vcf_folder"/*.vcf.gz)
		if [ -e "${_vcf_glob[0]}" ]; then
			# raw VCFs present: derive the fake-chrom list from their filenames
			for file_chr in "$vcf_folder"/*.vcf.gz; do
				file_name=$(basename $file_chr)
				# file_name=$(basename $file_chr)
				IFS='.' read -ra ADDR <<<$file_name
				for i in "${ADDR[@]}"; do
					if [[ $i == *"chr"* ]]; then
						chr=$i
					fi
				done
				# chr=$(echo -e $file_name | cut -f 2 -d'.')
				echo -e "fake$chr"
				array_fake_chroms+=("fake$chr")
			done
		else
			# batteries-included install (no raw VCFs): derive the chrom list from the
			# per-chromosome indel logs bundled with the precomputed index
			# (Dictionaries/log_indels_<vcf>/log<chrom>.txt). Same set as the VCFs,
			# since both are produced from those VCFs at index-build time.
			# accept gzipped logs (log<chrom>.txt.gz) as well as plain; dedup so a
			# mixed dir never double-counts a chrom
			_seen_fc=" "
			for _logf in "$current_working_directory/Dictionaries/log_indels_${vcf_name}"/log*.txt "$current_working_directory/Dictionaries/log_indels_${vcf_name}"/log*.txt.gz; do
				[ -e "$_logf" ] || continue
				_c=$(basename "$_logf"); _c=${_c#log}; _c=${_c%.gz}; _c=${_c%.txt}
				case "$_c" in chr*) : ;; *) _c="chr$_c" ;; esac
				case "$_seen_fc" in *" $_c "*) continue ;; esac
				_seen_fc="$_seen_fc$_c "
				echo -e "fake$_c"
				array_fake_chroms+=("fake$_c")
			done
		fi
	fi

	# create output folder in /Results/
	if ! [ -d "$output_folder" ]; then
		mkdir "$output_folder"
	fi

	# retrieve full pam sequence (guide + pam) and the position where the pam 
	# occurs within the full sequence (guide + pam)
	fullseqpam=$(cut -f1 -d' ' "$pam_file")
	pos=$(cut -f2 -d' ' "$pam_file")
	if [ $pos -gt 0 ]; then
		true_pam=${fullseqpam:${#fullseqpam}-$pos}
	else
		true_pam=${fullseqpam:0:-$pos}
	fi

	# The side of the guide index $1 was built for, on stdout: 3 or 5. An index stores its
	# targets where the PAM file it was built from puts the PAM, and the engine reads them
	# on the side the SEARCH PAM file names, so an index built for the other side gives
	# wrong targets, or none, and no error: an all-N one, whose name says nothing of the
	# side, and a dedicated one too, which a PAM file of the other side names alike
	# (N*20+TTTV 4 and the 5' TTTV-Cas12a both build TTTV_<N>_<genome>). build-index-only
	# and this script's own builds record that file's geometry in .pam_build ("<name>
	# <seq_len> <pam_pos>", pam_pos < 0 for a 5' PAM). An index without one -- built by a
	# search before 2.8.1, by crispritz.py itself, or downloaded (the published K=8
	# archive has none) -- is taken for a 3' build, as every published one is
	# (PAMs/20bp-NNN-NO-PAM.txt), and the status is then 1. A name of CRISPRme 2.10.0 or
	# later that says the side (_index_name_parts: 20-NRR_3_hg38, NNNN-20_2_hg38) records
	# it as .pam_build does, ahead of it, as crisprme.py and the web take it
	# (index_fit.parse_index_name); an index of format 2 (CRISPRitz 2.10.0 and later)
	# records the side itself, in the header of its .bin files (_header_side), which is read
	# next. Silent on stderr, which is fatal to the stage.
	_index_side() {
		local _line= _b=${1%/} _ip_pam _ip_n _ip_rest _ip_guide _ip_side
		_index_name_parts "${_b##*/}"
		if [ -n "$_ip_side" ]; then
			echo "$_ip_side"
			return 0
		fi
		_header_side "$1" && return 0
		if [ -f "$1/.pam_build" ]; then
			{ read -r _line <"$1/.pam_build"; } 2>/dev/null
			_line=${_line%$'\r'}
			if [ "${_line##* }" -lt 0 ] 2>/dev/null; then
				echo 5
				return 0
			elif [ "${_line##* }" -gt 0 ] 2>/dev/null; then
				echo 3
				return 0
			fi
		fi
		echo 3
		return 1
	}

	# The side of the guide index $1 records in the header of its .bin files, on stdout: 3
	# or 5, of an index of format 2 (CRISPRitz 2.10.0 and later: the magic, then the
	# version, the header's length and the flags, whose bit 0 is the PAM at the 5' end);
	# nothing, and status 1, of one of format 1, which records none. A dot file is no tree
	# of the index: the AppleDouble ._<tree>.bin that macOS tar and cp leave beside each
	# file opens with no magic (PostProcess/index_fit.py is_tree). Silent on stderr.
	_header_side() {
		local _bin _f
		_bin=$(find -L "$1" -maxdepth 1 -name '[!.]*.bin' -print -quit 2>/dev/null)
		[ -n "$_bin" ] || return 1
		_f=$(od -An -t x1 -N4 "$_bin" 2>/dev/null)
		[ "${_f//[[:space:]]/}" = 435a49fe ] || return 1
		_f=$(od -An -t d4 -j12 -N4 "$_bin" 2>/dev/null)
		_f=${_f//[[:space:]]/}
		case "$_f" in '' | *[!0-9]*) return 1 ;; esac
		if [ $((_f & 1)) -eq 1 ]; then echo 5; else echo 3; fi
	}

	# The guide length index $1 was built for, on stdout: the second int32 of any tree of
	# it (len_guide_used, which buildTST has written since 2019, whoever built the index;
	# its .pam_build, which build-index-only used to rewrite over any index it found, may
	# say another), or, in index format 2 (CRISPRitz 2.10.0 and later: the magic, then the
	# version, the header's length and the flags), the header's guide_len; nothing where it
	# cannot tell, as in a format newer than this CRISPRme reads (_unreadable_bin), whose
	# second int32 is its version. Not of a dot file (_header_side), whose second int32 is
	# 512 in a macOS ._<tree>.bin. Silent on stderr.
	_index_guide_len() {
		local _bin _g
		_bin=$(find -L "$1" -maxdepth 1 -name '[!.]*.bin' -print -quit 2>/dev/null)
		[ -n "$_bin" ] || return 0
		_g=$(od -An -t x1 -N4 "$_bin" 2>/dev/null)
		if [ "${_g//[[:space:]]/}" = 435a49fe ]; then
			_g=$(od -An -t d4 -j4 -N4 "$_bin" 2>/dev/null)
			[ "${_g//[[:space:]]/}" = 2 ] || return 0
			_g=$(od -An -t d4 -j16 -N4 "$_bin" 2>/dev/null)
		else
			_g=$(od -An -t d4 -j4 -N4 "$_bin" 2>/dev/null)
		fi
		_g=${_g//[[:space:]]/}
		case "$_g" in '' | 0 | *[!0-9]*) return 0 ;; esac
		printf '%s' "$_g"
	}

	# The newest index format the installed CRISPRitz reads, and the one its buildTST
	# writes, on stdout: the INDEX_FORMAT of its crispritz.py, which CRISPRitz states from
	# 2.10.0; 1 for one that states none (up to 2.9.1, format 1 only); 2, the newest this
	# CRISPRme reads, where no crispritz.py on PATH can be read to tell. Read from the file,
	# not run (PostProcess/index_fit.py engine_index_format, the same rule). Silent on stderr.
	_engine_index_format() {
		local _exe _f
		_exe=$(command -v crispritz.py 2>/dev/null)
		if [ -z "$_exe" ] || ! [ -r "$_exe" ]; then
			echo 2
			return 0
		fi
		_f=$(sed -n 's/^INDEX_FORMAT[[:space:]]*=[[:space:]]*\([0-9][0-9]*\).*/\1/p' "$_exe" 2>/dev/null)
		_f=${_f%%$'\n'*}
		echo "${_f:-1}"
	}
	engine_index_format=$(_engine_index_format)

	# "<format><TAB><file>" on stdout for the first tree of index $1, or of a folder in it
	# (an INDELS index holds one a chromosome), in an index format this install does not
	# search: newer than the installed CRISPRitz reads (_engine_index_format), or than this
	# CRISPRme reads (formats 1 and 2); nothing where there is none. CRISPRitz 2.10.0 and
	# later open an index file with the magic "CZI" 0xFE and then the format version as an
	# int32 (index format 2: CRISPRitz's docs/INDEX_FORMAT.md); up to 2.9.1 a file opens with
	# its leaf count (format 1). PostProcess/index_fit.py unreadable_bin says the same. The
	# first tree of each folder is read: one build writes a folder whole. A dot file is none
	# (_header_side): a macOS ._<tree>.bin read first would pass for the folder's trees, of
	# format 1. Silent on stderr.
	_unreadable_bin() {
		local _bin _head _v _seen= _max
		_max=${engine_index_format:-$(_engine_index_format)}
		[ "$_max" -le 2 ] 2>/dev/null || _max=2
		while IFS= read -r -d '' _bin; do
			case "|$_seen|" in *"|${_bin%/*}|"*) continue ;; esac
			_seen="$_seen|${_bin%/*}"
			_head=$(od -An -t x1 -N4 "$_bin" 2>/dev/null)
			[ "${_head//[[:space:]]/}" = 435a49fe ] || continue
			_v=$(od -An -t d4 -j4 -N4 "$_bin" 2>/dev/null)
			_v=${_v//[[:space:]]/}
			case "$_v" in '' | *[!0-9]*) ;; *) [ "$_v" -gt "$_max" ] || continue ;; esac
			printf '%s\t%s' "${_v:-?}" "$_bin"
			return 0
		done < <(find -L "$1" -maxdepth 2 -name '[!.]*.bin' -print0 2>/dev/null | sort -z 2>/dev/null)
		return 0
	}

	# How the sites that index $1, of index format 1, lacks are searched, on stdout: the end
	# of the NOTE _check_index_format gives of it. build-index-only builds an index again in
	# format 2, into the genome_library of its --path, but keeps one it finds in place, so the
	# note says to move it out of the way first -- only where this install holds what
	# build-index-only builds it from: for a reference index, the genome folder this search
	# reads; for a variant index, the dataset's enriched genome (Genomes/<ref>+<vcf>), and for
	# its INDELS index the fake-indel genome (Genomes/<ref>+<vcf>_INDELS), in place, with the
	# dataset's VCFs (VCFs/<vcf>), which build-index-only takes too, and from which alone it
	# enriches the whole dataset again first. A download installs neither the VCFs nor those
	# genomes, and the archives published until the rebuild are of format 1: the dataset's
	# archives rebuilt in format 2 hold those sites. And only of an index in the working
	# directory's genome_library: a search takes one of the --index-path library before any
	# there -- the reference index from that library alone, and the INDELS index from beside
	# its variant index. Of an index of that library the note says to replace it with one built
	# again, or to run the search without --index-path (--prune-pam kept: since 2.10.0 it needs
	# no --index-path) where the search then builds every index it needs: the reference one from
	# the genome folder, and a variant search's from the dataset's VCFs, enriched genome and
	# fake-indel genome in place. Silent on stderr.
	_how_built_again() {
		local _g="Genomes/${ref_name}+${vcf_name}" _from= _vcfs _have= _also=
		case "${1##*/}" in
		*+*_INDELS) _from="${_g}_INDELS" ;;
		*+*) _from=$_g ;;
		esac
		_vcfs=("$vcf_folder"/*.vcf.gz)
		[ -e "${_vcfs[0]}" ] && [ -d "$current_working_directory/$_g" ] \
			&& ! [ -d "$current_working_directory/$_g/.building" ] && _have=1
		if [ -n "$_from" ] && ! { [ -n "$_have" ] && [ -d "$current_working_directory/$_from" ]; }; then
			printf "Where %s is published, its archives rebuilt in index format 2 hold them: building it again with crisprme.py build-index-only takes the dataset's " "$vcf_name"
			if ! [ -e "${_vcfs[0]}" ]; then
				printf 'VCFs (VCFs/%s), which this install does not hold.' "$vcf_name"
			elif ! [ -d "$current_working_directory/$_g" ] || [ -d "$current_working_directory/$_g/.building" ]; then
				printf 'enriched genome (%s), which this install does not hold, or else its VCFs (VCFs/%s), from which the whole dataset is enriched again first.' "$_g" "$vcf_name"
			else
				printf 'fake-indel genome (%s), which this install does not hold.' "$_from"
			fi
			return 0
		fi
		if [ "$(dirname "$1")" -ef "$current_working_directory/genome_library" ]; then
			printf 'To search them, move %s out of the way and build it again with crisprme.py build-index-only (which keeps an index it finds in place)%s.' "$1" "${_from:+, from $_from}"
			return 0
		fi
		if [ "$vcf_name" = _ ] || { [ -n "$_have" ] && [ -d "$current_working_directory/${_g}_INDELS" ]; }; then
			_also=", or run this search without --index-path"
		fi
		printf 'A search builds no index in the --index-path library: to search them, replace %s with one built again by crisprme.py build-index-only%s (which builds into the genome_library folder of its --path, and keeps an index it finds there in place)%s.' "$1" "${_from:+ from $_from}" "$_also"
	}

	# Stop, with one ERROR, before the search reads index $1 when it is in an index format
	# this install does not search (_unreadable_bin), naming its format and what reads it
	# (PostProcess/index_fit.py unreadable_format_error, the same words): this CRISPRme
	# would read a newer format's version as the guide length it was built for, and
	# CRISPRitz 2.9.1 refuses an index of format 2, and 2.9.0 aborts on one. Of an index it
	# searches that is in format 1 while the installed CRISPRitz writes format 2, say on
	# stdout that it lacks the sites at contig ends and N runs that one rebuilt holds, and
	# how they are searched (_how_built_again). Called where the search takes an index,
	# whether it found it or built it.
	_check_index_format() {
		local _f _v _bin _e _n
		_f=$(_unreadable_bin "$1")
		if [ -z "$_f" ]; then
			[ "${engine_index_format:-$(_engine_index_format)}" -ge 2 ] 2>/dev/null || return 0
			_bin=$(find -L "$1" -maxdepth 2 -name '[!.]*.bin' -print -quit 2>/dev/null)
			[ -n "$_bin" ] || return 0
			_f=$(od -An -t x1 -N4 "$_bin" 2>/dev/null)
			[ "${_f//[[:space:]]/}" != 435a49fe ] || return 0
			printf "NOTE: %s is in index format 1 (built by CRISPRitz 2.9.1 or earlier): it lacks the sites whose guide lies within a few bases of a contig end or an N run, which an index built by CRISPRitz 2.10.0 or later holds (METHODS section 9). %s\n" \
				"$(basename "$1")" "$(_how_built_again "$1")"
			return 0
		fi
		_v=${_f%%$'\t'*}
		_bin=${_f#*$'\t'}
		if ! [ "$_v" -le 2 ] 2>/dev/null; then
			printf "ERROR: %s was built by a newer CRISPRitz (%s is in index format %s): this CRISPRme reads index formats 1 and 2 (which CRISPRitz writes up to 2.9.1 and from 2.10.0), and needs a newer release to search it. Use a CRISPRme that reads index format %s, or build the index again with the CRISPRitz installed here, with %s moved out of the way first\n" \
				"$1" "${_bin#"$1"/}" "$_v" "$_v" "$1" >&2
			exit 1
		fi
		_e=$(sed -n "s/^VERSION[[:space:]]*=[[:space:]]*[\"']\([^\"']*\)[\"'].*/\1/p" "$(command -v crispritz.py)" 2>/dev/null)
		_e=${_e%%$'\n'*}
		_n=${engine_index_format:-$(_engine_index_format)}
		printf "ERROR: %s was built by a newer CRISPRitz (%s is in index format %s, which CRISPRitz 2.10.0 and later write) than the one installed here%s, which reads index format %s only. Install the CRISPRitz this CRISPRme installs with (2.10.0 or later; the Docker image, install_from_source.sh and the Bioconda package carry it), or build the index again with the CRISPRitz installed here, with %s moved out of the way first\n" \
			"$1" "${_bin#"$1"/}" "$_v" "${_e:+, CRISPRitz $_e}" "$_n" "$1" >&2
		exit 1
	}

	# 0 when index $1, of N $2, can answer this search whatever guide it was built for. The
	# engine takes the built length only to offset coordinates, and searches any guide: past
	# what the tree stores it reports wrong alignments or loses targets, with exit 0. The
	# rule, measured through the real CLI against an index dedicated to the guide (246 cells
	# of built length, N, guide length and bulges; PostProcess/index_fit.py, which the
	# pre-flight and the web use, says the same): built + N >= guide + bDNA + (bRNA > 0).
	# Inside it the results are byte-identical to a dedicated index, outside it they differ.
	# An index whose length cannot be read, or a PAM file with no spacer, fits, as before. A
	# reference search with no bulges scans the FASTA and opens no index, so any fits it; a
	# variant one reads the index of its indels, at least. An index in a format newer than
	# this CRISPRme reads holds no length it reads (_index_guide_len): it is not judged here,
	# and the search stops on it where it takes it (_check_index_format), with one ERROR.
	_index_fits_guide() {
		local _g _b=${1##*/} _guide=$(( ${#fullseqpam} - ${pos#-} ))
		[ "${#fullseqpam}" -gt 0 ] && [ "$_guide" -gt 0 ] || return 0
		if [ "${_b#*+}" = "$_b" ] && [ "${bDNA:-0}" -eq 0 ] && [ "${bRNA:-0}" -eq 0 ]; then
			return 0
		fi
		_g=$(_index_guide_len "$1")
		[ -n "$_g" ] || return 0
		[ "$((_g + $2))" -ge "$((_guide + ${bDNA:-0} + (${bRNA:-0} > 0)))" ]
	}

	# The parts of index folder name $1 (a basename), into _ip_pam, _ip_n and _ip_rest (the
	# name after <N>_: the genome, and +<dataset> for a variant index), and into _ip_guide and
	# _ip_side, for a name of CRISPRme 2.10.0 or later that carries the guide (spacer) length and
	# the side of the guide the PAM is on, in the order of the target on the strand:
	# <guide>-<PAM>_<N>_... for a 3' PAM (20-NRR_3_hg38), <PAM>-<guide>_<N>_... for a 5' one
	# (TTTV-23_3_hg38). An older name, <PAM>_<N>_..., says neither, and leaves both empty.
	# PostProcess/index_fit.py parse_index_name, the same rule. Silent on stderr.
	_index_name_parts() {
		local _t=${1%%_*}
		_ip_rest=${1#*_}; _ip_n=${_ip_rest%%_*}; _ip_rest=${_ip_rest#*_}
		_ip_pam=$_t; _ip_guide=; _ip_side=
		case "$_t" in
			[0-9]*-?*) _ip_guide=${_t%%-*}; _ip_pam=${_t#*-}; _ip_side=3 ;;
			?*-[0-9]*) _ip_pam=${_t%-*}; _ip_guide=${_t##*-}; _ip_side=5 ;;
		esac
		case "$_ip_guide$_ip_pam" in *-*) _ip_pam=$_t; _ip_guide=; _ip_side= ;; esac
		case "$_ip_guide" in *[!0-9]*) _ip_pam=$_t; _ip_guide=; _ip_side= ;; esac
		return 0
	}

	# Into variable $2, the bases IUPAC code $1 stands for as a 4-bit mask (A 1, C 2, G 4,
	# T 8; N 15), or 0 for anything else.
	_iupac_mask() {
		local _m=0
		case "$1" in
			A) _m=1 ;; C) _m=2 ;; G) _m=4 ;; T) _m=8 ;; R) _m=5 ;; Y) _m=10 ;; S) _m=6 ;;
			W) _m=9 ;; K) _m=12 ;; M) _m=3 ;; B) _m=14 ;; D) _m=13 ;; H) _m=11 ;; V) _m=7 ;;
			N) _m=15 ;;
		esac
		printf -v "$2" '%s' "$_m"
	}

	# 0 when PAM $1, of a dedicated index, holds PAM $2: the two are as long, and at each
	# position every base $2 stands for $1 stands for too (NRR holds NGG, NAG, NRG and NGA;
	# NRG holds NGG and NAG). An index of $1 then stores every site of $2, and the engine
	# prunes it to them at leaf time under --prune-pam, as it does an all-N index.
	_pam_holds() {
		local _i _x _y
		[ -n "$2" ] && [ "${#1}" -eq "${#2}" ] || return 1
		for ((_i = 0; _i < ${#1}; _i++)); do
			_iupac_mask "${1:_i:1}" _x
			_iupac_mask "${2:_i:1}" _y
			[ "$_y" -gt 0 ] && [ $((_x & _y)) -eq "$_y" ] || return 1
		done
		return 0
	}

	# 0 when PAM $1 stands for fewer sequences than PAM $2 (IUPAC codes, of one length),
	# or for as many and sorts before it: of two dedicated indexes that hold the search's
	# PAM, the narrower stores fewer sites (NRG before NRR, for NGG). A rule, not glob order.
	_pam_narrower() {
		local _i _m _a=1 _b=1
		for ((_i = 0; _i < ${#1}; _i++)); do
			_iupac_mask "${1:_i:1}" _m
			_a=$((_a * ((_m & 1) + (_m >> 1 & 1) + (_m >> 2 & 1) + (_m >> 3 & 1))))
			_iupac_mask "${2:_i:1}" _m
			_b=$((_b * ((_m & 1) + (_m >> 1 & 1) + (_m >> 2 & 1) + (_m >> 3 & 1))))
		done
		[ "$_a" -lt "$_b" ] || { [ "$_a" -eq "$_b" ] && [[ "$1" < "$2" ]]; }
	}

	# Pick which installed index serves this search.
	#   $1 library dir   $2 requested PAM   $3 name suffix (<ref> or <ref>+<vcf>)
	#   $4 requested bMax
	#   $5 optional: any non-empty value takes an all-N index whichever side it was
	#      built for, and an index whatever guide it fits (only to say why one was refused)
	# Writes the chosen directory to stdout, or nothing when none is sufficient.
	#
	# An index named <PAM>_<N>_<suffix> was built with -bMax N and so supports searches
	# up to N-1 bulges of each type: any N >= bMax serves whose guide length fits this
	# search (_index_fits_guide). Among those, in order:
	#   0. one in an index format this install searches, ahead of one it would stop on
	#      (_unreadable_bin: an index built by a newer CRISPRitz than the one installed);
	#   1. the requested PAM itself, ahead of any other -- it needs neither N-padding nor
	#      the post-search PAM filter to be right; then, under --prune-pam, a dedicated
	#      index of a PAM that holds it (_pam_holds: NRR_3 for an NGG search), whose
	#      sites are a few of a PAM-less one's; then a PAM-less one;
	#   2. an index built for this very guide length, ahead of one that fits only;
	#   3. the smallest sufficient N, so a tighter index beats a wider one;
	#   4. the narrowest PAM-less flank, so --prune-pam pads as little as possible; of two
	#      dedicated indexes of PAMs that hold the search's, the narrower (_pam_narrower).
	# Every tie is settled by a rule, because glob order is not one: it follows
	# LC_COLLATE, and NNNNNNNN_3_hg38 sorts BEFORE NNN_3_hg38 under LC_ALL=C (as inside
	# the container) but after it under en_US.UTF-8. Leaving the choice to the glob
	# makes which index answers a search depend on the environment.
	# A stand-in index must be ALL N. Globbing NNN* also matches a dedicated PAM --
	# the shipped NNNRRT (SaCas9-KKH) among them -- which cannot serve another PAM.
	# An index must also have been built for a PAM on the search PAM's side (below).
	_resolve_index_dir() {
		local _lib="$1" _pam_want="$2" _suffix="$3" _want="$4" _any_side="$5"
		local _d _b _pam _n _exact _better _side _rec _len _g _read _named
		local _ip_pam _ip_n _ip_rest _ip_guide _ip_side
		local _best="" _best_n="" _best_pam_len="" _best_exact="" _best_len="" _best_read=""
		local _best_pam="" _best_named=""
		for _d in "$_lib"/*_*_"$_suffix"; do
			[ -d "$_d" ] || continue
			case "$_d" in *_INDELS) continue ;; esac
			# A concurrent `index-genome` holds "<dir>.lock" while it writes the
			# directory one .bin at a time, so a half-written index is indistinguishable
			# from a finished one by NAME. Selecting one searches a PARTIAL index:
			# fewer off-targets, no error, exit 0. Skip it -- a lock whose builder died
			# guards a half-written index too -- and let the build path below take the
			# same lock: _lock_take waits for a live builder, and takes a dead one's over
			# and rebuilds.
			if [ -d "$_d.lock" ]; then
				continue
			fi
			# No .bin at all cannot serve a search either: a build that has not written
			# its first chromosome yet, or a leftover from one that was cleaned up.
			# Treat it as absent rather than hand crispritz an index it refuses with
			# "no .bin index files found" much further down the pipeline. -L: an index
			# may be a symlink to a shared copy, and find does not follow a symlink
			# given as its starting point, so without it every linked index looked
			# unbuilt.
			if [ -z "$(find -L "$_d" -maxdepth 1 -name '*.bin' -print -quit 2>/dev/null)" ]; then
				continue
			fi
			# (Both skips are silent on purpose: this function's STDOUT is its return
			# value, and a write to stderr is fatal to the enclosing stage.)
			_b=$(basename "$_d")
			_index_name_parts "$_b"  # <PAM>_<N>_<suffix>, or <guide>-<PAM>_... / <PAM>-<guide>_...
			_pam=$_ip_pam
			_n=$_ip_n
			case "$_n" in '' | *[!0-9]*) continue ;; esac
			# The glob also matches the index of a genome whose name merely ends in
			# _<suffix> (NRG_2_mini_hg38 for hg38): that index holds another genome.
			[ "$_ip_rest" = "$_suffix" ] || continue
			[ "$_n" -ge "$_want" ] || continue
			_named=0
			[ -z "$_ip_side" ] || _named=1
			if [ "$_pam" = "$_pam_want" ]; then
				_exact=2
			elif [ -n "${_pam//N/}" ] && [ "${prune_pam:-0}" = "1" ] \
				&& _pam_holds "$_pam" "$_pam_want"; then
				# a dedicated index of a PAM that holds this one, as long: under --prune-pam
				# the engine writes out only its sites of this PAM. Without it the search
				# would report the other PAM's sites too, so it serves only pruned.
				_exact=1
			elif [ -z "${_pam//N/}" ] && [ -n "$_pam" ] \
				&& [ "${#_pam}" -eq "${#_pam_want}" ]; then
				# all-N at EXACTLY the PAM width: built for a PAM on the same side (checked
				# below), the stored geometry is identical to a dedicated index for this
				# PAM, so it serves with or without pruning.
				_exact=0
			elif [ -z "${_pam//N/}" ] && [ -n "$_pam" ] \
				&& [ "${#_pam}" -gt "${#_pam_want}" ] \
				&& [ "${prune_pam:-0}" = "1" ] && [ "${pos:-1}" -gt 0 ]; then
				# all-N and WIDER than the PAM. Only usable while pruning is on: the
				# engine reads exactly as many stored PAM nibbles per leaf as the search
				# PAM is long, and only the --prune-pam path reconciles that width (it
				# N-pads the search PAM up to the stored flank). Selecting one for a
				# non-pruned search would hand the engine an index it must refuse --
				# and before --prune-pam existed the scan could not see these at all,
				# so a run that used to build a dedicated index would start failing.
				# Restricted to a 3' PAM ($pos > 0) because the engine refuses a
				# shorter 5' PAM off a wider flank: the emitted sequence is trimmed at
				# the end only, so a front pad lands inside the reported PAM region.
				_exact=0
			else
				continue            # a different dedicated PAM cannot stand in
			fi
			# An index serves only a PAM on the side it was built for, as its name says it
			# since 2.10.0 (the order of the target in it, 20-NNNN_2_hg38 for a 3' PAM,
			# NNNN-20_2_hg38 for a 5' one), or the header of its .bin files or its .pam_build
			# records it (_index_side). Without a record a dedicated index has no side to
			# contradict, and an all-N one is a 3' build at the published widths, 3 and 8
			# (the K=8 archive has no .pam_build), or under the search PAM's own name, as
			# 2.8.0 took it; at any other width a search before 2.8.1 may have built it from
			# a 5' PAM file, and the search builds its dedicated index instead. A dedicated
			# index of another PAM (_exact 1) serves a search of its own side only, as an
			# all-N one does: a record, or else a 3' build of 3 nt, as every published one is.
			if [ -z "$_any_side" ]; then
				_rec=0
				_side=$(_index_side "$_d") || _rec=1
				if [ "$_rec" = 0 ] || [ -z "${_pam//N/}" ] || [ "$_exact" = 1 ]; then
					if [ "${pos:-1}" -gt 0 ]; then
						[ "$_side" = 3 ] || continue
						if [ "$_rec" = 1 ] && [ "$_pam" != "$_pam_want" ]; then
							case "${#_pam}" in 3 | 8) ;; *) continue ;; esac
						fi
					else
						[ "$_side" = 5 ] || continue
					fi
				fi
			fi
			[ -n "$_any_side" ] || _index_fits_guide "$_d" "$_n" || continue
			# built for this very guide (or not known), rather than one it merely fits
			_len=1
			_g=$(_index_guide_len "$_d")
			[ -z "$_g" ] || [ "$_g" = "$(( ${#fullseqpam} - ${pos#-} ))" ] || _len=0
			# in a format this install searches, rather than one it stops on
			_read=1
			[ -z "$(_unreadable_bin "$_d")" ] || _read=0
			_better=0
			if [ -z "$_best" ]; then
				_better=1
			elif [ "$_read" -ne "$_best_read" ]; then
				[ "$_read" -lt "$_best_read" ] || _better=1
			elif [ "$_exact" -gt "$_best_exact" ]; then
				_better=1
			elif [ "$_exact" -eq "$_best_exact" ]; then
				if [ "$_len" -gt "$_best_len" ]; then
					_better=1
				elif [ "$_len" -eq "$_best_len" ]; then
					if [ "$_n" -lt "$_best_n" ]; then
						_better=1
					elif [ "$_n" -eq "$_best_n" ] && [ "${#_pam}" -lt "$_best_pam_len" ]; then
						_better=1
					elif [ "$_n" -eq "$_best_n" ] && [ "$_exact" = 1 ] \
						&& _pam_narrower "$_pam" "$_best_pam"; then
						_better=1
					elif [ "$_n" -eq "$_best_n" ] && [ "${#_pam}" -eq "$_best_pam_len" ] \
						&& [ "$_pam" = "$_best_pam" ] && [ "$_named" -gt "$_best_named" ]; then
						# the same index under both names, as after a rebuild: the newer name
						_better=1
					fi
				fi
			fi
			if [ "$_better" = 1 ]; then
				_best="$_d"; _best_n="$_n"; _best_pam_len=${#_pam}; _best_exact="$_exact"; _best_len="$_len"; _best_read="$_read"
				_best_pam=$_pam; _best_named=$_named
			fi
		done
		[ -n "$_best" ] && printf '%s\n' "$_best"
	}

	# Into variable $1, the name under which this run builds the index of PAM $2 with -bMax
	# $3 for $4 (the genome, or <genome>+<dataset>): since 2.10.0 the form that says the guide
	# length and the side of the guide the PAM is on, in the order of the target on the strand
	# (_index_name_parts: 20-NRR_3_hg38, TTTV-23_3_hg38), so that the indexes of one PAM for the
	# two sides, or for two guide lengths, live in one library, as build-index-only names them;
	# the older <PAM>_<N>_<...> for a PAM file of its PAM alone, which says no guide length.
	# PostProcess/index_fit.py index_name, the same rule.
	_build_name() {
		local _g=$(( ${#fullseqpam} - ${pos#-} ))
		if [ "$_g" -le 0 ]; then
			printf -v "$1" '%s_%s_%s' "$2" "$3" "$4"
		elif [ "${pos:-1}" -gt 0 ]; then
			printf -v "$1" '%s-%s_%s_%s' "$_g" "$2" "$3" "$4"
		else
			printf -v "$1" '%s-%s_%s_%s' "$2" "$_g" "$3" "$4"
		fi
	}

	# Run the index build "${@:2}" (index-genome, or pool_index_indels.py) of the index whose
	# build lock $1 this run holds, in a new folder of that lock, whose path goes into
	# _build_work. The engine writes genome_library/<PAM>_<N>_<name> under the folder it runs
	# in, the older name, and removes a folder of that name before it writes one: run in the
	# working directory, it took an index of that name in place -- an earlier release's, for
	# the other side of the guide or another guide length -- for its own, and removed it. In
	# the lock, the build a run that dies leaves goes with the lock, or when a run takes the
	# lock over (here), and no scan of the library sees it.
	_build_in_lock() {
		local _lock=$1
		shift
		rm -rf "$_lock"/build.*  # (a run's that died holding the lock)
		_build_work=$(mktemp -d "$_lock/build.XXXXXX") || return 1
		(cd "$_build_work" && "$@")
	}

	# Put the index _build_in_lock built in place as $1, and remove the folder it was built
	# in. A folder $1 in place is no index (_lock_take -bin found it holds no .bin) and goes
	# first. Nothing is put in place where the engine wrote nothing (an INDELS index of a
	# dataset with no indel).
	_build_into_place() {
		local _built
		for _built in "$_build_work"/genome_library/*; do
			[ -d "$_built" ] || continue
			rm -rf "$1"
			mv "$_built" "$1"
			break
		done
		rm -rf "$_build_work"
	}

	# Record on index $1, which this run has just built, the side of the guide its PAM
	# file puts the PAM, as build-index-only does: without it, _index_side takes a 5' build
	# of format 1 for a 3' one, and a dedicated index has no side a search of the other side
	# could be refused by. And what the index holds -- its index format, build PAM, side,
	# flank and guide length (PostProcess/index_fit.py write_index_meta) -- as build-index-only
	# records it: a record it cannot write is said on stdout. Silent on stderr.
	_record_index_side() {
		[ -d "$1" ] || return 0
		{ printf '%s %s %s\n' "${pam_name%.*}" "${#fullseqpam}" "$pos" >"$1/.pam_build"; } 2>/dev/null
		python "$starting_dir/index_fit.py" meta "$1" "$pam_file" 2>/dev/null
		return 0
	}

	# What index $1 is, on stdout, for the run's record of the indexes it searched
	# (.indexes_searched.txt): its name and library, the PAM it was built for and on which
	# side of the guide (_index_side: as its .pam_build or its name records it), the guide its
	# trees were built for, the bulges it holds, and how the search narrows it to this PAM
	# when it is another's. Silent on stderr.
	_index_record() {
		local _b=${1##*/} _p _n _g _gl _ip_pam _ip_n _ip_rest _ip_guide _ip_side
		_index_name_parts "$_b"
		_p=$_ip_pam; _n=$_ip_n
		_g=$(_index_guide_len "$1")
		_gl="a guide of a length it does not record"
		[ -z "$_g" ] || _gl="a $_g-nt guide"
		printf "%s (in %s): built for the PAM %s on the %s' side of %s, with up to %s bulge(s) of each type" \
			"$_b" "$(dirname "$1")" "$_p" "$(_index_side "$1")" "$_gl" "$((_n - 1))"
		if [ "$_p" != "$true_pam" ]; then
			if [ "${prune_pam:-0}" = 1 ]; then
				printf ", pruned to %s at leaf time (--prune-pam)" "$true_pam"
			else
				printf ", its targets filtered to %s after the search" "$true_pam"
			fi
		fi
	}

	# Say on stderr why index $1 cannot serve this search, when it was built for the other
	# side of the guide, and what records that side (_index_side).
	_say_other_side() {
		local _have _want=3 _why="as its .pam_build records" _n _p _g _ip_pam _ip_n _ip_rest _ip_guide _ip_side
		local _ip_pam_and_rest
		_have=$(_index_side "$1") \
			|| _why="it records no side in a .pam_build, and an index that does not is taken for a 3' build"
		_header_side "$1" >/dev/null && _why="as the header of its .bin files records"
		[ "${pos:-1}" -gt 0 ] || _want=5
		_index_name_parts "${1##*/}"
		_p=$_ip_pam
		_ip_pam_and_rest=${_ip_pam}_${_ip_n}_${_ip_rest}
		# (a name that says its side records it: _index_side)
		[ -z "$_ip_side" ] || _why="as its name says"
		if [ "$_have" = "$_want" ]; then
			# (nor, for a 3' PAM, a PAM-less one of a width but 3 and 8 that records no side)
			{ _index_side "$1" >/dev/null || [ -n "${_p//N/}" ] || [ "$_p" = "$true_pam" ]; } \
				&& return 0
			case "${#_p}" in 3 | 8) return 0 ;; esac
			printf "       %s is a PAM-less index that records no side of the guide in a .pam_build, and a search before 2.8.1 built one of that width from a 5' PAM file as well as from a 3' one, so it is not taken for a 3' PAM\n" \
				"$(basename "$1")" >&2
			# a name that says the side records it (since 2.10.0): the way to use one built
			# for a 3' PAM, which build-index-only does not record over it (RV1-6)
			_g=$(_index_guide_len "$1")
			_quote_paths "$1" "$(dirname "$1")/${_g:-<guide length>}-$_ip_pam_and_rest"
			printf "       if it was built from a 3' PAM file, name it so: mv%s, which records that%s\n" \
				"$_quoted" "${_g:+, for a guide of $_g nt}" >&2
			return 0
		fi
		if [ -z "${_p//N/}" ]; then
			printf "       %s is a PAM-less index for a PAM on the %s' side of the guide (%s), and %s puts the PAM on the %s' side, so a search of it would find nothing\n" \
				"$(basename "$1")" "$_have" "$_why" "$pam_name" "$_want" >&2
		else
			printf "       %s is an index for a PAM on the %s' side of the guide (%s), and %s puts the PAM on the %s' side, so a search of it would report sites that are not there and miss the real ones\n" \
				"$(basename "$1")" "$_have" "$_why" "$pam_name" "$_want" >&2
		fi
		_index_side "$1" >/dev/null && return 0
		# (taken for a 3' build, it is refused for a 5' PAM: a name that says the side
		# records it, as for a 3' one above)
		_g=$(_index_guide_len "$1")
		_quote_paths "$1" "$(dirname "$1")/${_ip_pam}-${_g:-<guide length>}_${_ip_n}_${_ip_rest}"
		printf "       if it was built from a 5' PAM file, name it so: mv%s, which records that%s\n" \
			"$_quoted" "${_g:+, for a guide of $_g nt}" >&2
	}

	# Say on stderr why the PAM-less indexes of library $1 for $2 whose flank is wider than
	# this 5' PAM cannot serve it, which the scan skips without a word: the engine reads a
	# 5' PAM off a flank of its own width only (_resolve_index_dir).
	_say_wider_flank() {
		[ "${pos:-1}" -gt 0 ] && return 0
		local _d _b _nn _ip_pam _ip_n _ip_rest _ip_guide _ip_side
		printf -v _nn '%*s' "${#true_pam}" ''
		for _d in "$1"/*_*_"$2"; do
			[ -d "$_d" ] || continue
			_b=${_d##*/}; _index_name_parts "$_b"
			[ "$_ip_rest" = "$2" ] && [ -n "$_ip_pam" ] && [ -z "${_ip_pam//N/}" ] \
				&& [ "${#_ip_pam}" -gt "${#true_pam}" ] || continue
			printf "       %s is a PAM-less index whose flank is %s nt, and %s is a 5' PAM of %s nt: a 5' PAM is read off a flank of its own width only, so this search needs %s or %s, built for a 5' PAM\n" \
				"$_b" "${#_ip_pam}" "$true_pam" "${#true_pam}" "${_nn// /N}_${bMax}_$2" "${true_pam}_${bMax}_$2" >&2
		done
	}

	# A search builds its index under the name _build_name gives it, which says the side of
	# the guide but for a PAM file of its PAM alone, whose index takes the older name,
	# <PAM>_<bMax>_<suffix>: index $1 in place under that name, which the scan refused, may
	# have been built for the other side, and a search of it would find wrong targets, or
	# none, and exit 0. Stop instead. A dedicated index with no record has no side to
	# contradict (an all-N one is taken for a 3' build). $2 is its _INDELS companion, for
	# a variant index.
	_refuse_other_side() {
		_lock_built "$1" 1 || return 0
		{ [ -z "${true_pam//N/}" ] || _index_side "$1" >/dev/null; } || return 0
		local _want=3 _also=
		[ "${pos:-1}" -gt 0 ] || _want=5
		[ "$(_index_side "$1")" = "$_want" ] && return 0
		[ -n "$2" ] && [ -d "$2" ] && _also=" and $(basename "$2")"
		printf "ERROR: %s is in the way: this search builds its index under that name\n" "$1" >&2
		_say_other_side "$1"
		printf "       move it%s out of %s, or run this search from another working directory\n" \
			"$_also" "$(dirname "$1")" >&2
		exit 1
	}

	# Say on stderr, with no end of line, why index $1 cannot serve this search, when it
	# stores too little for this guide (_index_fits_guide).
	_say_short_index() {
		local _n _b=${1##*/}
		_n=${_b#*_}; _n=${_n%%_*}
		_index_fits_guide "$1" "$_n" && return 0
		printf "%s was built for a %s-nt guide, and this search has a %s-nt guide with %s DNA and %s RNA bulge(s): it stores too few bases per site, so a search of it would report wrong alignments and lose off-targets" \
			"$_b" "$(_index_guide_len "$1")" "$(( ${#fullseqpam} - ${pos#-} ))" "${bDNA:-0}" "${bRNA:-0}" >&2
	}

	# A search builds its index under the name _build_name gives it, which says the guide
	# length since 2.10.0: index $1 in place under that name, which the scan refused for a
	# guide it does not fit, was built for another, whatever its name says, and stands in
	# the way of the build. Stop instead of searching it. Never removed: it is someone's,
	# and answers its own guide, under the name of that guide, which the ERROR gives when no
	# folder has it. $2 is its _INDELS companion, for a variant index.
	_refuse_short_index() {
		local _n _b=${1##*/} _also= _g _own _rename= _ip_pam _ip_n _ip_rest _ip_guide _ip_side
		_lock_built "$1" 1 || return 0
		_n=${_b#*_}; _n=${_n%%_*}
		_index_fits_guide "$1" "$_n" && return 0
		[ -n "$2" ] && [ -d "$2" ] && _also=" and $(basename "$2")"
		_index_name_parts "$_b"
		_g=$(_index_guide_len "$1")
		if [ "$(_index_side "$1")" = 5 ]; then
			_own="$(dirname "$1")/${_ip_pam}-${_g}_${_ip_n}_${_ip_rest}"
		else
			_own="$(dirname "$1")/${_g}-${_ip_pam}_${_ip_n}_${_ip_rest}"
		fi
		if ! [ -e "$_own" ]; then
			_quote_paths "$1" "$_own"
			_rename="name it for the guide it was built for (mv$_quoted"
			[ -z "$_also" ] || { _quote_paths "$2" "${_own}_INDELS"; _rename="$_rename; mv$_quoted"; }
			_rename="$_rename), "
		fi
		printf "ERROR: " >&2
		_say_short_index "$1"
		printf ". This search builds its index under that name: %smove it%s out of %s, or run this search from another working directory\n" \
			"$_rename" "$_also" "$(dirname "$1")" >&2
		exit 1
	}

	# 0 with the SNP+indel co-occurrence on, as crisprme.py and overlay_indel_snps.py read it.
	_indel_snp_on() {
		case "${CRISPRME_INDEL_SNP-1}" in 1 | true | True | yes) return 0 ;; esac
		return 1
	}

	# No installed variant index serves this search, and nothing here can build one: no
	# VCFs, no enriched genome. Stop, before anything is made, with one ERROR that says what
	# was asked, what is installed, and what to do. (add-variants would say on stdout that
	# the VCF folder is not there and exit 0, leaving 'mv: cannot stat' lines and empty
	# folders behind.) The web launches this script straight, so the check is here, as
	# well as in complete-search's pre-flight (crisprme.py _refuse_no_variant_index).
	_refuse_no_variant_index() {
		local _home="$current_working_directory/genome_library" _set="${ref_name}+${vcf_name}"
		local _lib _libs=() _d _b _p _n _g _have= _fewer= _wider= _todo= _other= _at
		# the libraries _variant_index reads: --index-path's, then the working directory's
		[ "$ref_lib" -ef "$_home" ] || _libs+=("$ref_lib")
		_libs+=("$_home")
		for _lib in "${_libs[@]}"; do
			for _d in "$_lib"/*_*_"$_set"; do
				[ -d "$_d" ] || continue
				_b=${_d##*/}; _index_name_parts "$_b"; _p=$_ip_pam; _n=$_ip_n
				case "$_n" in '' | *[!0-9]*) continue ;; esac
				[ "$_ip_rest" = "$_set" ] || continue  # another genome's (see _resolve_index_dir)
				_g=$(_index_guide_len "$_d")
				_have="$_have${_have:+, }$_b (up to $((_n - 1)) bulge(s) of each type${_g:+, built for a $_g-nt guide})"
				[ "$_p" = "$true_pam" ] && [ "$_n" -gt 1 ] && [ "$_n" -lt "$bMax" ] \
					&& _fewer="$_b holds this PAM with up to $((_n - 1)) bulge(s) of each type: search with no more. "
			done
		done
		for _lib in "${_libs[@]}"; do
			_at=$(_resolve_index_dir "$_lib" "$true_pam" "$_set" "$bMax")
			if [ -n "$_at" ]; then
				# (a download of an installed index brings what of it is missing, these too;
				# Settings downloads none that is installed)
				_todo="Its dictionaries are not installed (Dictionaries/registry_${vcf_name} or dictionaries_${vcf_name}, and log_indels_${vcf_name}): download the index again, which installs them (crisprme.py download --what index --index-name ${_at##*/}; in the web app, remove the index in Settings, then download it there). "
				break
			elif [ "${prune_pam:-0}" != 1 ]; then
				# (a search prunes by itself where the engine can: here it cannot)
				_wider=$(prune_pam=1; _resolve_index_dir "$_lib" "$true_pam" "$_set" "$bMax")
				[ -z "$_wider" ] || { _todo="${_wider##*/} serves it pruned to this PAM at leaf time (--prune-pam), which the installed CRISPRitz cannot do: install a CRISPRitz build that supports --prune-pam (CRISPRme pins one). "; break; }
			fi
		done
		# (the indexes published are of N = 3, and since 2.10.0 named for their guide length and
		# side, as a build names them: _build_name)
		_build_name _pub_v "$true_pam" "$(( bMax > 3 ? bMax : 3 ))" "$_set"
		printf "ERROR: no variant index here serves this search (genome %s, dataset %s, PAM %s, %s DNA and %s RNA bulge(s), a %s-nt guide), and none can be built: neither its VCFs (VCFs/%s) nor its enriched genome (Genomes/%s) is installed. Variant indexes installed for %s: %s. %s%sTo install one: crisprme.py download --what index --index-name %s if it is published, or crisprme.py build-index-only with the dataset's VCFs (docs/PRECOMPUTED_INDEXES.md)\n" \
			"$ref_name" "$vcf_name" "$true_pam" "$bDNA" "$bRNA" "$(( ${#fullseqpam} - ${pos#-} ))" \
			"$vcf_name" "$_set" "$vcf_name" "${_have:-none}" "$_fewer" "$_todo" \
			"$_pub_v" >&2
		for _lib in "${_libs[@]}"; do
			_other=$(_resolve_index_dir "$_lib" "$true_pam" "$_set" "$bMax" any)
			[ -z "$_other" ] || { _say_other_side "$_other"; break; }
		done
		for _lib in "${_libs[@]}"; do _say_wider_flank "$_lib" "$_set"; done
		exit 1
	}

	# Index library base: a user-supplied --index-path (prebuilt or downloaded indexes)
	# when provided, otherwise the working-directory library.
	if [ "$index_path" != "_" ] && [ -n "$index_path" ]; then
		ref_lib="$(realpath "$index_path")"
	else
		ref_lib="${current_working_directory}/genome_library"
	fi

	# The installed variant index that serves this search, on stdout (nothing when none
	# does): from the --index-path library first, then from the working directory's,
	# where a search builds its own -- each by _resolve_index_dir's rules. A variant index
	# downloaded to a shared library is searched there, with its INDELS index beside it
	# (STEP 2.3); a dataset's dictionaries, sample lists and enriched genomes are still the
	# working directory's.
	_variant_index() {
		local _i= _home="$current_working_directory/genome_library"
		[ "$ref_lib" -ef "$_home" ] \
			|| _i=$(_resolve_index_dir "$ref_lib" "$true_pam" "${ref_name}+${vcf_name}" "$bMax")
		[ -n "$_i" ] || _i=$(_resolve_index_dir "$_home" "$true_pam" "${ref_name}+${vcf_name}" "$bMax")
		[ -n "$_i" ] && printf '%s\n' "$_i"
	}

	# Count DATA rows in a CRISPRitz targets file: every line that is not the header.
	# These files carry a '#'-prefixed header and pam_filter preserves it, so a plain
	# `-s` or `wc -l` test reads an EMPTY result as one hit. That used to be
	# equivalent only because a filter bug stripped the header, and the two bugs
	# cancelled: the zero-hit short-circuit below saw a non-empty file and reported a
	# search that found nothing as a failure.
	_target_data_rows() {
		[ -f "$1" ] || { echo 0; return; }
		local _n
		_n=$(grep -cv '^#' "$1" 2>/dev/null) || _n=0
		echo "${_n:-0}"
	}

	# 0 when the enriched genome holds a FASTA of every chromosome of the reference: what
	# a 0-bulge variant search can scan. A download ships the variant index and no
	# enriched genome (docs/PRECOMPUTED_INDEXES.md), and a scan of a folder that is not
	# there, or lacks a chromosome, loses those chromosomes' variant-only targets: the
	# engine says so on stdout and exits 0. The index then answers the search instead.
	_enriched_genome_whole() {
		local _c _g="$current_working_directory/Genomes/${ref_name}+${vcf_name}"
		for _c in "${real_chroms[@]}"; do
			[ -e "$_g/$_c.enriched.fa" ] || [ -e "$_g/$_c.enriched.fasta" ] \
				|| [ -e "$_g/$_c.fa" ] || return 1
		done
		return 0
	}

	# --prune-pam on its own. An index of another PAM serves this search only pruned to its
	# PAM at leaf time (_resolve_index_dir): a PAM-less one wider than the PAM (the general
	# K=8 index), and a dedicated one of a PAM that holds it (NRR_3 for an NGG search).
	# When no installed index serves the search without pruning and one of those does, it
	# prunes, as under --prune-pam, and says so first: it stopped for want of an index, or
	# built one (hours on hg38). The variant index of each dataset, which only the
	# dataset's VCFs build, and the reference one for a search with bulges, which opens
	# it: decided once, for every dataset, as the first is searched. The web launches this
	# script with pruning off, so a web search does the same (complete-search says so on
	# its console, crisprme.py _prune_on_its_own, the same rule).
	if [ -z "$_prune_decided" ] && [ "${prune_pam:-0}" != 1 ] && _engine_prunes; then
		_pruned= _pruned_of=
		_this_vcf=$vcf_name
		while read -r _v; do
			[ -n "$_v" ] && [ "$_v" != "_" ] || continue
			vcf_name=$(basename "$_v")
			if [ -z "$(_variant_index)" ]; then
				_pruned=$(prune_pam=1; _variant_index)
				[ -z "$_pruned" ] || { _pruned_of="variant index of ${ref_name}+${vcf_name}"; break; }
			fi
		done <"$vcf_list"
		vcf_name=$_this_vcf
		if [ -z "$_pruned" ] && { [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ]; } \
			&& [ -z "$(_resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax")" ]; then
			_pruned=$(prune_pam=1; _resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax")
			_pruned_of="reference index of $ref_name"
		fi
		if [ -n "$_pruned" ]; then
			prune_pam=1
			prune_pam_flag="--prune-pam"
			_pruned_here=1  # (the record of the indexes searched says so, below)
			# (which index needs it: in a library of the PAM's own variant index and another
			# PAM's reference index, the reference one alone)
			echo "NOTE: no installed $_pruned_of serves PAM $true_pam unpruned, and ${_pruned##*/} serves it pruned to it at leaf time: searching with --prune-pam, as if it was given"
			# and, of each index it reads so whose flank is wider than the PAM, what such a
			# flank cannot index, and whether it was built before the engine kept a target
			# whose flank holds an N: what complete-search says on its console of the
			# indexes it takes for a search of its own (crisprme.py _wider_flank_notes)
			_wide=()
			{ [ "$bDNA" -eq 0 ] && [ "$bRNA" -eq 0 ]; } \
				|| _wide+=("$(_resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax")")
			while read -r _v; do
				[ -n "$_v" ] && [ "$_v" != "_" ] || continue
				vcf_name=$(basename "$_v")
				_wide+=("$(_variant_index)")
			done <"$vcf_list"
			vcf_name=$_this_vcf
			python "$starting_dir/prune_flank.py" "$true_pam" "$ref_folder" "${_wide[@]}"
		fi
	fi
	_prune_decided=1

	# The variant index each dataset of this search takes and the dataset's Dictionaries here
	# come from one build of it: an index of CRISPRme 2.8.1 beside the Dictionaries a download of
	# 2.10.0 put in place of its own (or the other way) would have its alleles read with the
	# carriers of the other build. Refused before the first dataset is searched, for every
	# dataset of the search, as complete-search refuses it before anything is written
	# (index_dictionaries.py; crisprme.py _refuse_mixed_builds); a web search comes here. Once,
	# with the first dataset, after the pruning decision, which decides the index each takes:
	# checked in its own turn, a later dataset was refused only after the searches of those
	# before it, hours on hg38 (the PP-14 review, round 2: A2-PP14-1). So too the dataset's
	# enrichment in place, where this search reads it: a search with no bulges scans its enriched
	# genome where it is whole, in place of the variant index (STEP 3), and a search builds from
	# it the variant index none serves (STEP 2.2) and the INDELS index its variant index lacks in
	# the working directory's library (STEP 2.3; each checked again in its step). Its fake-indel
	# genome tells its build, against the indel logs (index_dictionaries.enrichment_refusal): a
	# folder upgraded from 2.8.1 holds 2.8.1's enrichment of a panel beside an index of 2.10.0 and
	# its Dictionaries, which a search with no bulges scanned with them, unchecked (the PP-14
	# review, round 3: A3-PP14-1). Read whether build-index-only marked it unfinished or not: it
	# marks the fake-indel genome alone as it puts the SNP codes on one in place, a mark a search
	# whose INDELS index is there never looks at (the PP-14 fix review, round 1: ppfA1-1). A search
	# with bulges of an index whose INDELS index is there reads no enrichment.
	if [ -z "$_builds_checked" ]; then
		_this_vcf=$vcf_name
		while read -r _v; do
			[ -n "$_v" ] && [ "$_v" != "_" ] || continue
			vcf_name=$(basename "$_v")
			_vi=$(_variant_index </dev/null)
			_enr=()
			if [ "$bDNA" -eq 0 ] && [ "$bRNA" -eq 0 ] && _enriched_genome_whole; then
				_enr=(--enrichment "$ref_name" scan)
			elif [ -z "$_vi" ] || { ! [ -d "${_vi}_INDELS" ] \
				&& [ "$(dirname "$_vi")" -ef "$current_working_directory/genome_library" ]; }; then
				_enr=(--enrichment "$ref_name" build)
			fi
			_mixed=$(python "$starting_dir/index_dictionaries.py" "${_enr[@]}" --vcf "$current_working_directory/VCFs/$_v" "$_vi" "$current_working_directory" "$vcf_name" </dev/null)
			if [ $? = 3 ]; then
				printf "ERROR: %s\n" "$_mixed" >&2
				exit 1
			fi
		done <"$vcf_list"
		vcf_name=$_this_vcf
		_builds_checked=1
	fi

	# ensure that fundamental folders are available (-p: a run that started
	# together may make one between the test and the mkdir, and the "File exists"
	# a plain mkdir writes to stderr then fails this run)
	if ! [ -d "$current_working_directory/Results" ]; then
		mkdir -p "$current_working_directory/Results"
	fi
	if ! [ -d "$current_working_directory/Dictionaries" ]; then
		mkdir -p "$current_working_directory/Dictionaries"
	fi
	if ! [ -d "$current_working_directory/Genomes" ]; then
		mkdir -p "$current_working_directory/Genomes"
	fi
	if ! [ -d "$current_working_directory/genome_library/" ]; then
		mkdir -p "$current_working_directory/genome_library"
	fi
	if ! [ -d "$output_folder/crispritz_targets" ]; then
		mkdir "$output_folder/crispritz_targets"
	fi

	# START STEP 1 - Genome enrichment
	# build-index-only marks each part of a dataset that it writes in place with a
	# hidden .building until that part is whole (crisprme.py _mark_unfinished), and a
	# run stopped there leaves a part that looks whole. complete-search refuses it
	# first; a search the web launches runs this script straight, so refuse it here
	# too. (The indel genotype store is read for the SNP+indel co-occurrence only.)
	# The tiers are written only by a run given --samplesID (a build in the web
	# Settings page passes the dataset's sample list, when it has one), and a search
	# can do without them or the store. The fake-indel genome is read only to build an
	# INDELS index that is not there: its mark is refused there (STEP 2.3), not here.
	if [ "$vcf_name" != "_" ]; then
		_unfinished=("Dictionaries/registry_${vcf_name}" "Genomes/${ref_name}+${vcf_name}")
		case "${CRISPRME_INDEL_SNP-1}" in 1 | true | True | yes) _unfinished=("${_unfinished[0]}" "Dictionaries/indel_genotypes_${vcf_name}" "${_unfinished[@]:1}") ;; esac
		for _u in "${_unfinished[@]}"; do
			if [ -d "$current_working_directory/$_u/.building" ]; then
				case "$_u" in
					Dictionaries/registry_*) _do=" with ${vcf_name} and its --samplesID (or build it again in the web Settings page, which passes the dataset's sample list), or remove it and $current_working_directory/Dictionaries/genotypes_${vcf_name} to search without them," ;;
					Dictionaries/indel_genotypes_*) _do=", or remove it to search without it," ;;
					*) _do="," ;;
				esac
				printf "ERROR: %s is unfinished: a build-index-only run is writing it, or stopped before it was done. Let that run finish, or run build-index-only again to its end%s then run this search again\n" "$current_working_directory/$_u" "$_do" >&2
				exit 1
			fi
		done
		# (the variant index this dataset takes and its Dictionaries here: checked with the first
		# dataset, for every dataset of the search, above)
	fi
	# Detect a precomputed variant index shipped WITHOUT the raw VCFs (a batteries-
	# included install: `download --what index` fetches genome_library/<name> +
	# <name>_INDELS + the per-sample dictionaries, but not the multi-GB source VCFs).
	# When a genome_library index <pam>_N_<ref>+<vcf> with N>=bMax is present AND the
	# per-sample dictionaries OR the compact dictless Tier-0 registry are present, the
	# enriched genome + variant data were produced at build time and shipped, so
	# on-demand enrichment (which reads the source VCFs) is both unnecessary and
	# impossible — skip STEP 1 in that case. A dictless install ships registry_<vcf>/
	# (+ genotypes_<vcf>/) INSTEAD of the 152 GB dictionaries_<vcf>/; the SNP/INDEL
	# post-analysis derives the registry/genotype sibling paths from the dict_folder
	# stem, so dict_folder may point at a dictionaries_<vcf>/ that does not exist.
	precomputed_variant=0
	_fake_coded=  # 1 once this run has put the SNP codes on the dataset's fake-indel genome
	if [ "$vcf_name" != "_" ]; then
		# A PAM-less index of any width counts here -- see _resolve_index_dir -- and one
		# in the --index-path library as well as the working directory's (_variant_index).
		if [ -n "$(_variant_index)" ] \
			&& { [ -d "$current_working_directory/Dictionaries/dictionaries_${vcf_name}" ] \
				|| [ -d "$current_working_directory/Dictionaries/registry_${vcf_name}" ]; } \
			&& [ -d "$current_working_directory/Dictionaries/log_indels_${vcf_name}" ]; then
			precomputed_variant=1
		fi
	fi
	if [ "$vcf_name" != "_" ] && [ "$precomputed_variant" = 0 ] \
		&& ! [ -d "$current_working_directory/Genomes/${ref_name}+${vcf_name}" ] \
		&& ! [ -e "${_vcf_glob[0]}" ]; then
		_refuse_no_variant_index
	fi
	# THE VINTAGE CHECK RUNS ON EVERY PATH THAT READS THIS DATASET'S STORES, not only
	# the precomputed one. A working directory whose enrichment is already in place takes
	# neither branch below's refusal: "Variants already added" leaves _lock_rc=1, which
	# skips the block holding reenrichment_refusal, and fakecheck compares the fake-indel
	# genome against the logs without reading their vintage. A search would then build an
	# index from a 2.9.1 enrichment and read its lossy SNP dictionary -- while the docs
	# say, without qualification, that 2.10.3 refuses such a folder. It returns at once
	# when the dataset has no indel logs, so it is free on every other path.
	if [ "$vcf_name" != "_" ]; then
		_pre_libs=("$current_working_directory/genome_library")
		[ "$ref_lib" -ef "${_pre_libs[0]}" ] || _pre_libs+=("$ref_lib")
		_pre_why=$(python "$starting_dir/indel_window.py" precomputed "$current_working_directory" "$ref_name" "$vcf_name" "${_pre_libs[@]}")
		if [ $? = 3 ]; then
			printf "ERROR: %s\n" "$_pre_why" >&2
			exit 1
		fi
	fi
	if [ "$vcf_name" != "_" ] && [ "$precomputed_variant" = 1 ]; then
		# The enrichment this reads was run ELSEWHERE, so STEP 1's reenrichment check --
		# the one place an enrichment's vintage is read -- is never reached on this path:
		# the most common install (download --what index, then search) had no check at all.
		# A dataset enriched by a CRISPRitz of 2.9.1 or earlier kept only the LAST ALT of a
		# position its VCF writes on several records, which is what the published panels are
		# normalised to, so a search on it under-reports and says nothing. Refuse, naming
		# what to remove; remove NOTHING, because a shipped store may be shared between
		# working directories and its archive may be the only other copy.
		echo -e "Using precomputed variant index for ${ref_name}+${vcf_name}; skipping genome enrichment (source VCFs not required)"
		# same dictionary paths the enrichment branch exports; the downstream SNP/INDEL
		# post-analysis reads these (they were shipped alongside the precomputed index).
		dict_folder="$current_working_directory/Dictionaries/dictionaries_${vcf_name}/"
		indel_dict_folder="$current_working_directory/Dictionaries/log_indels_${vcf_name}/"
		echo -e 'Add-variants\tStart\t'$(date) >>"$log"
		echo -e 'Add-variants\tEnd\t'$(date) >>"$log"
	elif [ "$vcf_name" != "_" ]; then
		enriched_folder="$current_working_directory/Genomes/${ref_name}+${vcf_name}"
		_run_tmp=$(mktemp -d "$current_working_directory/Genomes/run_XXXXXX")
		variants_tmp="$_run_tmp/variants_genome"
		dict_folder="$current_working_directory/Dictionaries/dictionaries_${vcf_name}/"
		indel_dict_folder="$current_working_directory/Dictionaries/log_indels_${vcf_name}/"
		indels_out="$current_working_directory/Genomes/${ref_name}+${vcf_name}_INDELS"

		_lock="$enriched_folder.lock"
		_lock_rc=1  # 1 = nothing to build here
		if [ -d "$enriched_folder" ] && ! [ -d "$_lock" ]; then
			echo -e "Variants already added"
		else
			_lock_take "$_lock" "building $enriched_folder" "$enriched_folder" "$indels_out"
			_lock_rc=$?
		fi
		if [ "$_lock_rc" != 1 ]; then
			# only one process enters here; mkdir is atomic
			if [ "$_lock_rc" = 2 ]; then
				# taken over from a run that died, maybe after it had moved part of its
				# output into place below: a move into an existing directory nests the
				# new one inside it or fails, so start from none. No run reads them
				# while this lock stands: each one that needs them waits on it first.
				rm -rf "$enriched_folder" "$indels_out"
			fi
			# Not beside what an earlier enrichment of another CRISPRitz left -- the
			# dataset's tiers and indexes, here or in the --index-path library -- which this
			# and every later search would read with the new one, disagreeing with it in its
			# SNPs (2.9.1 enriched only the last ALT of a site written on several records):
			# refused, as build-index-only refuses it (indel_window.reenrichment_refusal). Nor,
			# of a sites-only dataset (its VCFs name no sample), beside the fake-indel windows
			# of its enriched-genome kit, which no enrichment of its VCFs writes.
			_enr_libs=("$current_working_directory/genome_library")
			[ "$ref_lib" -ef "${_enr_libs[0]}" ] || _enr_libs+=("$ref_lib")
			_enr_why=$(python "$starting_dir/indel_window.py" reenrichment --vcf "$vcf_folder" "$current_working_directory" "$ref_name" "$vcf_name" "${_enr_libs[@]}")
			if [ $? = 3 ]; then
				printf "ERROR: %s\n" "$_enr_why" >&2
				rm -rf "$_run_tmp"
				_lock_release "$_lock"
				exit 1
			fi
			echo -e 'Add-variants\tStart\t'$(date) >>$log
			echo -e "Adding variants"

			# enrich genome using crispritz (run from unique temp dir so crispritz's
			# fixed-name variants_genome/ output does not collide with concurrent runs)
			cd "$_run_tmp"
			crispritz.py add-variants "$vcf_folder/" "$ref_folder/" "true"
			# [indel-snp] The SNP codes go onto the fake-indel genome before any of it is in
			# place, and the phased indel genotype store is written, as build-index-only
			# does: without them the INDELS index this run builds is blind to a SNP beside an
			# indel, and every later run keeps it.
			if _indel_snp_on && ! [ -s "$logerror" ] && [ -d "$variants_tmp" ]; then
				python "$starting_dir/search_indel_snp.py" overlay "$variants_tmp" \
					"$variants_tmp/SNPs_genome/${ref_name}_enriched" "$variants_tmp/SNPs_genome"
				_fake_coded=1
				if ! [ -s "$logerror" ]; then
					python "$starting_dir/search_indel_snp.py" store "$vcf_folder" \
						"$current_working_directory/Dictionaries/indel_genotypes_${vcf_name}" \
						"$_run_tmp/indel_genotypes" "$ncpus"
				fi
			fi
			# Taken over meanwhile, the lock is another run's, and so is what it guards:
			# move nothing into place, and remove only this run's own scratch (_lock_lost).
			if _lock_lost "$_lock"; then
				rm -rf "$_run_tmp"
				exit 1
			fi
			if [ -s $logerror ]; then
				printf "ERROR: Genome enrichment failed on %s\n" "$vcf_name" >&2
				rm -rf "$_run_tmp"
				_lock_release "$_lock"
				exit 1
			fi

			# create indels folder
			mkdir -p $indels_out

			# move enriched snp genome and indels
			mv "$variants_tmp/SNPs_genome/${ref_name}_enriched/" "$enriched_folder/"
			mv $variants_tmp/fake* $indels_out

			# create dictionaries folders if needed
			mkdir -p "$dict_folder" "$indel_dict_folder"

			# move variant annotation files
			mv $variants_tmp/SNPs_genome/*.json "$dict_folder"
			mv $variants_tmp/SNPs_genome/log*.txt "$indel_dict_folder"

			# remove unique temp dir (variants_genome lives inside it)
			rm -rf "$_run_tmp"

			_lock_release "$_lock" || exit 1
			echo -e 'Add-variants\tEnd\t'$(date) >>"$log"
		else
			rm -rf "$_run_tmp"
		fi

		cd $current_working_directory
		# This search builds the index it needs from the enrichment in place (STEP 2): not
		# from one whose fake-indel genome holds other windows than the dataset's indel logs
		# record, which come from another enrichment with its dictionaries and tiers (a
		# download installs an index's, not the enrichment they come from), as build-index-
		# only refuses it (indel_window.fake_genome_refusal).
		_enr_why=$(python "$starting_dir/indel_window.py" fakecheck --vcf "$vcf_folder" "$current_working_directory" "$ref_name" "$vcf_name")
		if [ $? = 3 ]; then
			printf "ERROR: %s\n" "$_enr_why" >&2
			exit 1
		fi
	fi

	# check if anything odd happened during enrichment
	if [ -s $logerror ]; then
		printf "ERROR: Genome enrichment failed on %s\n" "$vcf_name" >&2
		exit 1
	fi
	# END STEP 1 - Genome enrichment

	if [ -d "$current_working_directory/Dictionaries/fake_chrom_$vcf_name" ]; then
		rm -r "$current_working_directory/Dictionaries/fake_chrom_$vcf_name"
	fi

	# START STEP 2 - genome indexing
	cd "$current_working_directory/"

	# START STEP 2.1 Reference genome indexing
	# (in $ref_lib: --index-path when given, else the working directory's library)
	# Reuse any installed index sufficient for the requested bulge budget (the caller
	# passes bMax as max(bDNA,bRNA)+1), PAM-less ones included -- a PAM-less index
	# serves a PAM no longer than its flank on the side it was built for (the rules
	# are _resolve_index_dir's), and the requested PAM is enforced by
	# --prune-pam at leaf time and by the post-search PAM filter. An NGG_3 index
	# therefore serves any search with max(bDNA,bRNA)<=2, which is why a
	# batteries-included index is reused instead of triggering a rebuild.
	# (exact-N, under the name of 2.10.0 that says the guide length and the side: _build_name;
	# used only for the auto-build path below)
	_build_name idx_folder1 "$true_pam" "$bMax" "$ref_name"
	idx_folder1="${ref_lib}/$idx_folder1"
	# A search with no bulges scans the genome's FASTA files (STEP 3) and opens no
	# reference index: it neither looks for one nor builds one, with --index-path or
	# without. It built <PAM>_1_<genome>, which nothing read (hours on hg38), and under
	# --index-path stopped on a library that held none.
	_no_bulges=0
	[ "$bDNA" -eq 0 ] && [ "$bRNA" -eq 0 ] && _no_bulges=1
	idx_ref=
	[ "$_no_bulges" = 1 ] || idx_ref=$(_resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax")
	# The scan skips an index whose build lock is there, and --index-path never builds
	# one -- but another run may be building in that library (the working one, as
	# usual). Wait for a lock whose owner is alive or cannot be checked, as a run that
	# builds does, and look again. A dead or abandoned owner's lock guards a partial
	# index, which the error below names. Only the lock of an index that could serve
	# this search counts, by _resolve_index_dir's rule: a sufficient budget, and the
	# requested PAM or an all-N one of its width -- or, under --prune-pam, a dedicated
	# one of a PAM that holds it, or an all-N one wider, with a 3' PAM.
	_dead_locks=()
	while [ "$_no_bulges" = 0 ] && [ -z "$idx_ref" ] && [ "$index_path" != "_" ] && [ -n "$index_path" ]; do
		_dead_locks=() _held=
		for _l in "$ref_lib"/*_*_"$ref_name".lock; do
			[ -d "$_l" ] || continue
			_b=${_l##*/}; _b=${_b%.lock}; _index_name_parts "$_b"; _p=$_ip_pam; _n=$_ip_n
			case "$_n" in '' | *[!0-9]*) continue ;; esac
			[ "$_ip_rest" = "$ref_name" ] || continue  # another genome's (see _resolve_index_dir)
			[ "$_n" -ge "$bMax" ] || continue
			if [ "$_p" != "$true_pam" ] && ! { [ -n "${_p//N/}" ] \
				&& [ "${prune_pam:-0}" = "1" ] && _pam_holds "$_p" "$true_pam"; }; then
				{ [ -n "$_p" ] && [ -z "${_p//N/}" ]; } || continue
				[ "${#_p}" -eq "${#true_pam}" ] || { [ "${#_p}" -gt "${#true_pam}" ] \
					&& [ "${prune_pam:-0}" = "1" ] && [ "${pos:-1}" -gt 0 ]; } || continue
			fi
			if _lock_stale "$_l"; then
				_quote_paths "$_l" "${_l%.lock}"
				_dead_locks+=("ERROR: ${_l%.lock} is a partial index: the run that was building it (pid $_lock_pid on $_lock_host, started $_lock_started) $_lock_gone. Clear it, and its lock, with: rm -rf$_quoted")
			else
				_held=$_l
				break
			fi
		done
		[ -n "$_held" ] || break
		echo "Another run is indexing ${_held%.lock} — waiting..."
		_quote_paths "$_held" "${_held%.lock}"
		_lock_wait "$_held" "indexing ${_held%.lock}" "$_quoted"
		idx_ref=$(_resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax")
	done

	# use the existing (sufficient) index if the scan found one
	if [ "$_no_bulges" = 1 ]; then
		echo "No reference index needed: a search with no bulges scans the genome"
		# (the step is done: the web's progress reads this line)
		echo -e 'Index-genome Reference\tEnd\t'$(date) >>"$log"
	elif [ -n "$idx_ref" ]; then
		echo "Reference index present ($(basename "$idx_ref"))"
		echo -e 'Index-genome Reference\tEnd\t'$(date) >>"$log"
	elif [ "$index_path" != "_" ] && [ -n "$index_path" ]; then
		# an index location was explicitly provided but no matching reference index
		# was found there. A downloaded variant index ships its matching reference
		# index alongside it (crisprme_hf co-fetches <pam>_<N>_<ref>), so this should
		# not happen from a normal `download`; fail loudly rather than silently
		# rebuilding (extra compute) -- point the user at the one-download fix.
		for _l in "${_dead_locks[@]}"; do printf '%s\n' "$_l" >&2; done
		printf "ERROR: no matching reference index under --index-path '%s'\n" "$ref_lib" >&2
		# (one a search would prune by itself counts, as without --prune-pam a search prunes
		# where the engine can: a wider all-N index of no recorded side was not named)
		if _engine_prunes; then
			_other=$(prune_pam=1; _resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax" any)
		else
			_other=$(_resolve_index_dir "$ref_lib" "$true_pam" "$ref_name" "$bMax" any)
		fi
		if [ -n "$_other" ]; then
			_say_other_side "$_other"
			_n=${_other##*/}; _n=${_n#*_}; _n=${_n%%_*}
			if ! _index_fits_guide "$_other" "$_n"; then
				printf "       " >&2
				_say_short_index "$_other"
				printf "\n" >&2
			fi
		fi
		_say_wider_flank "$ref_lib" "$ref_name"
		# (the indexes published are of N = 3, and since 2.10.0 named for their guide length and
		# side, as a build names them: _build_name)
		_build_name _pub "$true_pam" "$(( bMax > 3 ? bMax : 3 ))" "$ref_name"
		printf "       expected an index '%s_N_%s' with N >= %s (e.g. %s, or %s as a build names it since 2.10.0)\n" "$true_pam" "$ref_name" "$bMax" "${true_pam}_$(( bMax > 3 ? bMax : 3 ))_${ref_name}" "$(basename "$idx_folder1")" >&2
		printf "       re-run 'crisprme.py download --what index --index-name %s' if it is published (it fetches the shared reference index too), or build it with 'crisprme.py build-index-only'.\n" "$_pub" >&2
		exit 1
	else
		# no valid index found, compute it; use mkdir lock to prevent concurrent builds.
		# It is built in a folder of the lock (_build_in_lock), and put in place once whole:
		# a run that dies leaves its partial build in the lock, which the run that takes the
		# lock over clears. -bin: a directory with no .bin, which the scan skipped, is no
		# index yet, and is replaced the same way.
		_lock="${idx_folder1}.lock"
		_lock_take -bin "$_lock" "indexing $idx_folder1" "$idx_folder1"
		if [ $? != 1 ]; then
			echo -e 'Index-genome Reference\tStart\t'$(date) >>$log
			echo -e "Indexing reference genome"
			# index reference genome using crispritz
			_build_in_lock "$_lock" crispritz.py index-genome "$ref_name" "$ref_folder/" "$pam_file" -bMax $bMax -th $ncpus
			# taken over meanwhile: neither search nor remove what that run builds now
			_lock_lost "$_lock" && exit 1
			if [ -s $logerror ]; then
				printf "ERROR: reference genome indexing failed\n" >&2
				# (what is under its name is no index: one with no .bin, or the partial one of
				# a run of an earlier release that built in place, whose lock this run took over)
				[ -d "$idx_folder1" ] && rm -r "$idx_folder1"
				_lock_release "$_lock"
				exit 1
			fi
			_build_into_place "$idx_folder1"
			_record_index_side "$idx_folder1"
			_lock_release "$_lock" || exit 1
		else
			_refuse_other_side "$idx_folder1"  # in place, and not this run's build
			_refuse_short_index "$idx_folder1"
			_lock_built "$idx_folder1" 1 || _no_index_here "$idx_folder1" ", or point --index-path at a library that holds it"
		fi
		echo -e 'Index-genome Reference\tEnd\t'$(date) >>$log
		idx_ref="$idx_folder1"
	fi
	# An index that lacks a chromosome's trees (a partial copy, a build stopped between
	# chromosomes, a genome folder that gained a FASTA since) would lose that chromosome's
	# sites with exit 0: stop instead (index_coverage.py, which takes a FASTA with no site of
	# the PAM for one that has no tree). Only a search with bulges opens this index.
	if [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ]; then
		_check_index_format "$idx_ref"
		python "$starting_dir/index_coverage.py" "$idx_ref" "$pos" "$ref_folder" || exit 1
	fi
	# END STEP 2.1 Reference genome indexing

	# START STEP 2.2 Variant genome indexing
	if [ "$vcf_name" != "_" ]; then  # index alternative genomes (snps only)
		# Mirrors the reference scan: reuse any sufficient variant index, PAM-less
		# ones included, so a batteries-included NGG_3_<ref>+<vcf> index serves a
		# smaller bulge request without a rebuild.
		basedir="${current_working_directory}/genome_library"
		# (exact-budget, under the name of 2.10.0: _build_name; used only for the auto-build
		# path below)
		_build_name idx_folder1 "$true_pam" "$bMax" "${ref_name}+${vcf_name}"
		idx_folder1="${basedir}/$idx_folder1"
		idx_var=$(_variant_index)

		# use the existing (sufficient) variant index if the scan found one
		if [ -n "$idx_var" ]; then
			echo "Variant index present ($(basename "$idx_var"))"
			[ "$(dirname "$idx_var")" -ef "$basedir" ] || echo "Variant index library: $(dirname "$idx_var")"
			echo -e 'Index-genome Variant\tEnd\t'$(date) >>"$log"
		elif [ "$_no_bulges" = 1 ] && _enriched_genome_whole; then
			# ... nor a variant one, when the variant genome is here whole to scan. Its
			# INDELS index, which the indel search reads at any bulges, keeps the name
			# of the one a search builds (<name of the variant index>_INDELS), and is
			# built below from the fake-indel genome when it is not there.
			echo "No variant index needed: a search with no bulges scans the variant genome"
			echo -e 'Index-genome Variant\tEnd\t'$(date) >>"$log"
			idx_var="$idx_folder1"
		else
			# no index found, compute it; use mkdir lock to prevent concurrent builds
			# (in a folder of the lock, and put in place once whole, as for the reference)
			_lock="${idx_folder1}.lock"
			_lock_take -bin "$_lock" "indexing $idx_folder1" "$idx_folder1"
			if [ $? != 1 ]; then
				echo -e 'Index-genome Variant\tStart\t'$(date) >>$log
				echo -e "Indexing variant genome"
				# index alternative genome using crispritz
				_build_in_lock "$_lock" crispritz.py index-genome \
					"${ref_name}+${vcf_name}" \
					"$current_working_directory/Genomes/${ref_name}+${vcf_name}/" \
					"$pam_file" \
					-bMax $bMax -th $ncpus
				_lock_lost "$_lock" && exit 1  # taken over meanwhile, as for the reference
				if [ -s "$logerror" ]; then
					printf "ERROR: alternative genome indexing failed on %s\n" "$vcf_name" >&2
					[ -d "$idx_folder1" ] && rm -r "$idx_folder1"  # (no index, as for the reference)
					_lock_release "$_lock"
					exit 1
				fi
				_build_into_place "$idx_folder1"
				_record_index_side "$idx_folder1"
				_lock_release "$_lock" || exit 1
			else
				_refuse_other_side "$idx_folder1" "${idx_folder1}_INDELS"
				_refuse_short_index "$idx_folder1" "${idx_folder1}_INDELS"
				_lock_built "$idx_folder1" 1 || _no_index_here "$idx_folder1"
			fi
			echo -e 'Index-genome Variant\tEnd\t'$(date) >>"$log"
			idx_var="$idx_folder1"
		fi
		# ... nor a variant index lacking a chromosome of its dataset (the reference FASTA of
		# that name tells where it has sites), wherever the search opens it
		if [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ] || ! _enriched_genome_whole; then
			_check_index_format "$idx_var"
		fi
		if [ "${#array_fake_chroms[@]}" -gt 0 ] \
			&& { [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ] || ! _enriched_genome_whole; }; then
			python "$starting_dir/index_coverage.py" "$idx_var" "$pos" "$ref_folder" "${array_fake_chroms[@]#fake}" || exit 1
		fi

		# START STEP 2.3 - indels indexing
		# The INDELS index is the companion of the RESOLVED variant index (idx_var) and
		# carries idx_var's OWN <PAM>_<N> prefix -- which may differ from the requested
		# (true_pam, bMax): a batteries index with N > bMax, or a pamless NNN index,
		# serves the search via the flexible scan above. Deriving the INDELS name from
		# idx_var (instead of reconstructing ${true_pam}_${bMax}_..._INDELS) lets a
		# precomputed/batteries index be found without an (impossible) rebuild.
		idx_var_base=$(basename "$idx_var")
		# (its <PAM> and <N>, whichever form its name takes: _index_name_parts)
		_index_name_parts "$idx_var_base"
		idx_pam=$_ip_pam
		idx_n=$_ip_n
		indels_index_dir="$(dirname "$idx_var")/${idx_var_base}_INDELS"
		indels_out="$current_working_directory/Genomes/${ref_name}+${vcf_name}_INDELS"

		# A locked INDELS directory is still being written -- or was, by a run that died --
		# so it is not "present": like _resolve_index_dir above, wait for its lock
		# instead, and take a dead run's over and rebuild.
		if [ -d "$indels_index_dir" ] && ! [ -d "${indels_index_dir}.lock" ]; then
			echo "Indels index present ($(basename "$indels_index_dir"))"
			echo -e 'Indexing Indels\tEnd\t'$(date) >>"$log"
		elif ! [ "$(dirname "$idx_var")" -ef "$current_working_directory/genome_library" ]; then
			# a variant index of the --index-path library: a search builds nothing there
			printf "ERROR: INDELS index '%s' is not beside its variant index in '%s' (--index-path), and a search builds no index there. Install the two there together (crisprme.py download --what index --index-name %s, or crisprme.py build-index-only, run in the folder that holds that library), or run this search without --index-path\n" \
				"$(basename "$indels_index_dir")" "$(dirname "$idx_var")" "$idx_var_base" >&2
			exit 1
		elif [ -d "$indels_out" ]; then
			# source fake-chrom genome present (on-demand enrichment path) -> build it.
			# use mkdir lock to prevent concurrent builds. It is built in a folder of the lock
			# (_build_in_lock), and put in place once whole, as the reference index is: the
			# engine names it <PAM>_<N>_<genome>+<dataset>_INDELS whatever the name of the
			# variant index it goes with, which may carry the guide length and the side
			# (_index_name_parts), and in place it took the INDELS index of that older name, a
			# variant index's of the other side or another guide length, for its own.
			# Not while build-index-only puts the SNP codes on it in place, or after a run
			# stopped as it did (its mark, crisprme.py _overlay_in_place): an INDELS index
			# built from it would be blind to the SNPs on the FASTAs not coded yet, and
			# every later run would keep it.
			if [ -d "$indels_out/.building" ]; then
				printf "ERROR: %s is unfinished: a build-index-only run is writing it, or stopped before it was done. Let that run finish, or run build-index-only again to its end, then run this search again\n" "$indels_out" >&2
				exit 1
			fi
			# Nor from a fake-indel genome that the dataset's indel logs do not describe: they
			# come from two enrichments (a download installs an index's logs, dictionaries and
			# tiers beside an enrichment made here by another CRISPRitz). Checked before the
			# SNP overlay below, which places each code by the logs and would write them at the
			# wrong bases of the genome in place, then refused at pool_index_indels with the
			# genome rewritten; a search that found a variant index of the dataset in place
			# came here without STEP 1's check (indel_window.fake_genome_refusal, which names
			# what to put back or remove).
			_enr_why=$(python "$starting_dir/indel_window.py" fakecheck --vcf "$vcf_folder" "$current_working_directory" "$ref_name" "$vcf_name")
			if [ $? = 3 ]; then
				printf "ERROR: %s\n" "$_enr_why" >&2
				exit 1
			fi
			_lock="${indels_index_dir}.lock"
			_lock_take "$_lock" "indexing $indels_index_dir" "$indels_index_dir"
			if [ $? != 1 ]; then
				echo -e 'Indexing Indels\tStart\t'$(date) >>"$log"
				# [indel-snp] An enrichment this run did not make may lack the SNP codes: one a
				# search made before 2.8.1, or one that came another way. An index built from
				# it would be blind to a SNP beside an indel, and every later run would keep it.
				if _indel_snp_on && [ -z "$_fake_coded" ]; then
					python "$starting_dir/search_indel_snp.py" overlay "$indels_out" \
						"$current_working_directory/Genomes/${ref_name}+${vcf_name}" \
						"$current_working_directory/Dictionaries/log_indels_${vcf_name}"
				fi
				# A build-index-only run that began before the check of its mark above may put
				# the SNP codes on the fake-indel genome while it is indexed: it marks the genome
				# only just before the first FASTA it changes, and the index built meanwhile is
				# blind to the SNPs of the FASTAs not coded yet, kept by every later run (R2-F1).
				# So the index goes into place only if no FASTA of the genome changed since its
				# build began, and the mark is not there once it is done.
				_indels_began="$_lock/indels_began"
				: >"$_indels_began"
				if ! [ -s "$logerror" ]; then
					# (the variant index by its path: it reads the PAM file of its build there)
					_build_in_lock "$_lock" "$starting_dir/pool_index_indels.py" \
						"$indels_out/" \
						"$pam_file" \
						"$idx_pam" \
						"$ref_name" \
						"$vcf_name" \
						"$idx_n" \
						"$ncpus" \
						"$idx_var"
				fi
				_lock_lost "$_lock" && exit 1  # taken over meanwhile, as for the reference

				if [ -s "$logerror" ]; then
					printf "ERROR: indels indexing failed on %s\n" "$vcf_name" >&2
					# (a partial one under its name, of a run that died, whose lock this run took over)
					[ -d "$indels_index_dir" ] && rm -r "$indels_index_dir"
					_lock_release "$_lock"
					exit 1
				fi
				if [ -d "$indels_out/.building" ] \
					|| [ -n "$(find -L "$indels_out" -name '*.fa' -newer "$_indels_began" 2>/dev/null | head -n 1)" ]; then
					rm -rf "$_build_work"
					printf "ERROR: %s changed while this search built %s from it: a build-index-only run puts the SNP codes on it, and the index would be blind to those not on yet, so it is not kept. Let that run finish, then run this search again\n" "$indels_out" "$(basename "$indels_index_dir")" >&2
					_lock_release "$_lock"
					exit 1
				fi
				_build_into_place "$indels_index_dir"

				_lock_release "$_lock" || exit 1
				echo -e 'Indexing Indels\tEnd\t'$(date) >>"$log"
			else
				_lock_built "$indels_index_dir" 0 || _no_index_here "$indels_index_dir"
			fi
		else
			# Precomputed/batteries variant index whose INDELS companion is absent AND whose
			# source fake-chrom genome was not shipped: indels can neither be searched nor
			# (re)built. Fail clearly instead of crashing inside pool_index_indels.py.
			# With its lock there the companion is not missing but unfinished: say whose.
			_l="${indels_index_dir}.lock"
			if ! [ -d "$_l" ]; then
				printf "ERROR: INDELS index '%s' is missing and cannot be built (source genome '%s' is not installed). The precomputed index looks incomplete — re-download it: crisprme.py download --what index --index-name %s\n" "$(basename "$indels_index_dir")" "$(basename "$indels_out")" "$idx_var_base" >&2
			elif _lock_stale "$_l"; then
				_quote_paths "$_l" "$indels_index_dir"
				printf "ERROR: INDELS index '%s' is a partial build: the run that was building it (pid %s on %s, started %s) %s, and it cannot be rebuilt here (source genome '%s' is not installed). Clear it, and its lock, with rm -rf%s, then re-download it: crisprme.py download --what index --index-name %s\n" "$indels_index_dir" "$_lock_pid" "$_lock_host" "$_lock_started" "$_lock_gone" "$(basename "$indels_out")" "$_quoted" "$idx_var_base" >&2
			else
				_quote_paths "$_l" "$indels_index_dir"
				_lock_advice "indexing $indels_index_dir" "$_quoted"
				printf "ERROR: INDELS index '%s' is locked, and it cannot be built here (source genome '%s' is not installed): %s. %s\n" "$indels_index_dir" "$(basename "$indels_out")" "$_lock_why" "$_lock_tip" >&2
			fi
			exit 1
		fi
		_check_index_format "$indels_index_dir"
		# END STEP 2.3 - indels indexing
	fi

	if [ -s $logerror ]; then
		printf "ERROR: Genome indexing failed" >&2
		exit 1
	fi
	# END STEP 2 - genome indexing

	# Which index answers the search, as the indexes this run took, in .indexes_searched.txt
	# beside the run's parameters: the report's summary names them. Genome_idx in the
	# parameters says what was asked for, which another index may serve (NNNNNNNN_3 for an
	# NGG_2 that is not there), or none, for a search with no bulges. Not in the parameters
	# file itself: the web reuses an earlier job only when its .Params.txt is the one a new
	# request writes, byte for byte. The reference once, then each dataset's.
	[ -n "$_indexes_recorded" ] || : 2>/dev/null >"$output_folder/.indexes_searched.txt"
	{
		if [ -z "$_indexes_recorded" ]; then
			if [ "$_no_bulges" = 1 ]; then
				printf "Reference_index\tnone: a search with no bulges scans the genome\n"
			else
				printf "Reference_index\t%s\n" "$(_index_record "$idx_ref")"
			fi
			[ "$_pruned_here" != 1 ] || printf "Prune_pam\tauto\n"
		fi
		if [ "$vcf_name" != "_" ]; then
			# (with the variant genome here whole, a search with no bulges scans it, STEP 3,
			# and opens no variant index -- one installed of its PAM no more than another)
			if [ "$_no_bulges" = 1 ] && _enriched_genome_whole; then
				printf "Variant_index:%s\tnone: a search with no bulges scans the variant genome" "$vcf_name"
			else
				printf "Variant_index:%s\t%s" "$vcf_name" "$(_index_record "$idx_var")"
			fi
			printf "; its indels: %s\n" "$(basename "$indels_index_dir")"
		fi
	} 2>/dev/null >>"$output_folder/.indexes_searched.txt"
	_indexes_recorded=1

	# --- RAM safety guard on the search thread count ---------------------------
	# A CRISPRitz search holds ~per-thread alignment state in RAM; a pamless
	# (all-N PAM, e.g. NNN) genome-wide search is far heavier (empirically ~5GB
	# base + ~2.1GB/thread; 96 threads peaked at ~208GB) because every position is
	# a candidate. On a machine with less RAM than the requested threads imply,
	# that OOM-kills the search. Cap $ncpus to what available memory supports so a
	# user can't accidentally request more threads than they have memory for.
	# Escape hatches: CRISPRME_MAX_SEARCH_THREADS=<n> forces a ceiling;
	# CRISPRME_NO_THREAD_GUARD=1 disables the guard entirely.
	if [ "${CRISPRME_NO_THREAD_GUARD:-0}" != "1" ] && [ -r /proc/meminfo ]; then
		avail_mb=$(awk '/MemAvailable/{printf "%d", $2/1024}' /proc/meminfo)
		if ! [ "${avail_mb:-0}" -gt 0 ] 2>/dev/null; then
			# no MemAvailable field (old kernels / some containers): we can't size a
			# safe cap, so DON'T mis-cap to 1 thread -- skip the guard, run as asked.
			echo -e "Thread guard\tskipped (MemAvailable unreadable); running at requested $ncpus thread(s)" >>$log
		else
			# detect a pamless PAM: the PAM portion of the motif is all N
			pam_line=$(head -1 "$pam_file")
			pam_seq=$(echo "$pam_line" | awk '{print $1}')
			pam_pos=$(echo "$pam_line" | awk '{print $2}')
			if [ "$pam_pos" -lt 0 ]; then
				n=$((-pam_pos)); motif=${pam_seq:0:n}
			else
				motif=${pam_seq: -pam_pos}
			fi
			case "$motif" in
				*[!Nn]*) pamless=0 ;;   # has a real PAM base -> constrained search
				*)       pamless=1 ;;   # all-N PAM -> pamless (memory-heavy)
			esac
			kind="standard PAM"; [ "$pamless" -eq 1 ] && kind="pamless (memory-heavy) PAM"
			# ... but a bulge search loads and walks the index _resolve_index_dir picked,
			# not one built for the requested PAM. For a constrained PAM that can be a
			# PAM-less stand-in (NNN_3, or under --prune-pam a wider NNNNNNNN_3), which
			# holds every position, so size it as pamless. A no-bulge search scans the
			# genome FASTA for the requested PAM and never opens an index, but for a
			# variant search with no whole enriched genome to scan, which searches its index.
			if [ "$pamless" -eq 0 ]; then
				_searched=()
				if [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ]; then
					_searched=("$idx_ref")
					[ "$vcf_name" != "_" ] && _searched+=("$idx_var")
				elif [ "$vcf_name" != "_" ] && ! _enriched_genome_whole; then
					_searched=("$idx_var")
				fi
				for _idx in "${_searched[@]}"; do
					_index_name_parts "$(basename "$_idx")"; _idx_pam=$_ip_pam
					case "$_idx_pam" in
						'' | *[!Nn]*) ;;
						*) pamless=1; kind="pamless (memory-heavy) index $(basename "$_idx")" ;;
					esac
				done
			fi
			# per-thread + fixed (index-load) footprint estimates (MB)
			if [ "$pamless" -eq 1 ]; then
				per_thread_mb=2200; base_mb=12000
			else
				per_thread_mb=800;  base_mb=4000
			fi
			# ref + variant searches run in PARALLEL, each loading its own index, so
			# count the fixed footprint once per concurrent search (2x for a variant
			# search, 1x for reference-only).
			base_total=$base_mb
			[ "$vcf_name" != "_" ] && base_total=$((base_mb * 2))
			reserve_mb=4000  # headroom for the OS + downstream post-analysis
			budget_mb=$((avail_mb - reserve_mb - base_total))
			if [ "$budget_mb" -lt "$per_thread_mb" ]; then
				safe_ncpus=1
			else
				safe_ncpus=$((budget_mb / per_thread_mb))
			fi
			[ "$safe_ncpus" -lt 1 ] && safe_ncpus=1
			if [ "$safe_ncpus" -lt "$ncpus" ]; then
				echo -e "Thread guard\tCapping search threads $ncpus -> $safe_ncpus to fit available memory (~$((avail_mb/1024))GB free, $kind)" >>$log
				echo "NOTE: capping search threads $ncpus -> $safe_ncpus to fit ~$((avail_mb/1024))GB free RAM ($kind). Override with CRISPRME_MAX_SEARCH_THREADS / CRISPRME_NO_THREAD_GUARD=1."
				ncpus=$safe_ncpus
			fi
		fi
	fi
	# hard user-supplied ceiling (applies with or without the RAM guard)
	if [ -n "${CRISPRME_MAX_SEARCH_THREADS:-}" ] && [ "$CRISPRME_MAX_SEARCH_THREADS" -ge 1 ] 2>/dev/null; then
		if [ "$CRISPRME_MAX_SEARCH_THREADS" -lt "$ncpus" ]; then
			echo "NOTE: capping search threads $ncpus -> $CRISPRME_MAX_SEARCH_THREADS (CRISPRME_MAX_SEARCH_THREADS)."
			ncpus=$CRISPRME_MAX_SEARCH_THREADS
		fi
	fi

	# Use ALL requested threads per search. The searches run SEQUENTIALLY (reference
	# then variant), so at any moment only $ncpus threads run (no oversubscription on
	# an $ncpus-core host) AND the long-pole variant search gets every core. The old
	# code split $ncpus in half and ran reference + variant in parallel; but the
	# reference genome is much smaller and finishes far sooner, so for the whole
	# variant-search tail only ~half the cores were used while the rest sat idle.
	ceiling_result=$ncpus
	#if ceiling is 0, set ceiling to 1
	if [ $ceiling_result -eq 0 ]; then
		ceiling_result=1
	fi

	# START STEP 3 - off-targets search (sequential, full cores each)
	cd "$output_folder"
	echo -e 'Off-targets search\tStart\t'$(date) >>$log

	# A foreground search "fails" if it returned non-zero (handled inline with ||) or
	# wrote to the error log (stderr), or if it wrote no targets file: crispritz.py says
	# what stops it before it searches on stdout ("ERROR! ...", "ATTENTION! ...") and
	# exits 0, while a search that finds nothing writes a file with its header alone.
	# Call right after each search completes, from the folder the search wrote into.
	_search_end_or_fail() {  # $1 = human-readable search name, $2 = the name given to the search
		if [ -s $logerror ]; then
			echo "ERROR: off-targets search ${1} failed\n" >&2
			rm -f $output_folder/*.targets.txt $output_folder/*profile*  # delete partial results
			exit 1
		fi
		if ! [ -f "$output_folder/$2.targets.txt" ]; then
			printf "ERROR: off-targets search %s stopped before it searched and wrote no targets file (%s.targets.txt). The engine says why in %s\n" \
				"$1" "$2" "$output_folder/log_verbose.txt" >&2
			rm -f $output_folder/*.targets.txt $output_folder/*profile*
			exit 1
		fi
		echo -e "Off-targets search ${1}\tEnd\t"$(date) >>$log
	}

	# CRISPRitz's -index search requires the index dir to contain ONLY .bin files, but
	# crisprme writes .pam_build/.display_label provenance sidecars inside it (and a
	# downloaded/published index carries them too). Hand the search a symlink-only view
	# of just the .bin files, kept under the SAME dir basename (crispritz may parse the
	# "<pam>_<N>_<genome>" name for the bulge budget), so the sidecars can't trip the
	# "only .bin files" check, nor the AppleDouble ._<tree>.bin that macOS tar and cp leave
	# beside each file (_header_side), which the glob below leaves out: searchTST stops on
	# a folder that holds one. Echoes the original dir untouched when it is already clean.
	_bin_only_view() {  # $1 = index dir -> stdout: a dir safe to pass to crispritz -index
		local src="${1%/}"
		if [ -z "$(find "$src" -maxdepth 1 ! -type d \( ! -name '*.bin' -o -name '.*' \) -print -quit 2>/dev/null)" ]; then
			printf '%s' "$src"
			return 0
		fi
		local view="${output_folder}/.binview/$(basename "$src")"
		rm -rf "$view"
		mkdir -p "$view"
		ln -s "$src"/*.bin "$view"/ 2>/dev/null
		printf '%s' "$view"
	}
	# The views are the searches' alone: each goes as its search ends, whether it found
	# targets or failed. They stayed in the result folder of every search of an index with
	# a sidecar (a download, and since 2.8.1 every index a search builds: RV3-4, RV3-6).
	_drop_bin_views() {
		rm -rf "${output_folder}/.binview"
	}

	if ! [ -f "$output_folder/crispritz_targets/${ref_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt" ]; then
		echo -e 'Search Reference Start'  # off-targets search on reference genome
		if [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ]; then  # bulge-enabled: TST index search
			idx_ref_view="$(_bin_only_view "$idx_ref")"
			crispritz.py search "$idx_ref_view" "$pam_file" "$guide_file" "${ref_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}" -index -mm $mm -bDNA $bDNA -bRNA $bRNA -t -th $ceiling_result --max-edits $max_total_edits $prune_pam_flag \
				|| { _drop_bin_views; echo "ERROR: Off-targets search Reference failed" >&2; exit 1; }
			_drop_bin_views
		else  # no bulges: brute-force scan of the genome folder this run was given
			# ($ref_folder, not Genomes/<its name>: a genome kept elsewhere -- an
			# assembly-search haplotype -- has no folder there, and the engine then
			# reports no target and exits 0, so the search came back empty)
			crispritz.py search "$ref_folder/" "$pam_file" "$guide_file" "${ref_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}" -mm $mm -r -th $ceiling_result \
				|| { echo "ERROR: Off-targets search Reference failed" >&2; exit 1; }
		fi
		echo -e 'Search Reference completed'
		_search_end_or_fail "Reference" "${ref_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}"
	else
		echo -e "Search for reference already done"
	fi

	if [ "$vcf_name" != "_" ]; then
		if ! [ -f "$output_folder/crispritz_targets/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt" ]; then
			echo -e 'Search Variant Start'  # search off-targets on the variant-enriched genome (snps)
			# bulge-enabled, or no enriched genome to scan (_enriched_genome_whole): TST
			# index search, which serves 0 bulges too, as for the indels below
			if [ "$bDNA" -ne 0 ] || [ "$bRNA" -ne 0 ] || ! _enriched_genome_whole; then
				# 2.10.0: above 1 DNA + 1 RNA bulge, on an index that codes every allele
				# (format 2), the dense loci make this search explode: a WARNING on stdout,
				# which log_verbose.txt keeps, a web search's too (complete-search also says
				# it at once, and in .Params.txt). PostProcess/index_fit.py wide_bulge_note;
				# nothing on stderr, which is fatal to the stage.
				python "$starting_dir/index_fit.py" wide-budget "$mm" "$bDNA" "$bRNA" \
					"$max_total_edits" "$idx_var" 2>/dev/null
				idx_var_view="$(_bin_only_view "$idx_var")"
				crispritz.py search "$idx_var_view" "$pam_file" "$guide_file" "${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}" -index -mm $mm -bDNA $bDNA -bRNA $bRNA -t -th $ceiling_result -var --max-edits $max_total_edits $prune_pam_flag \
					|| { _drop_bin_views; echo "ERROR: Off-targets search Variant failed" >&2; exit 1; }
				_drop_bin_views
			else  # no bulges: brute-force scan
				crispritz.py search "$current_working_directory/Genomes/${ref_name}+${vcf_name}/" "$pam_file" "$guide_file" "${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}" -mm $mm -r -th $ceiling_result \
					|| { echo "ERROR: Off-targets search Variant failed" >&2; exit 1; }
			fi
			echo -e 'Search Variant completed'
			_search_end_or_fail "Variant" "${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}"
		else
			echo -e "Search for variant already done"
		fi

		if ! [ -f "$output_folder/crispritz_targets/indels_${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt" ]; then
			echo -e "Search INDELs Start"
			cd $starting_dir
			# TODO: REMOVE POOL SCRIPT FROM PROCESSING
			# (a refused index or an uncaught error: it has said why on stderr)
			./pool_search_indels.py "$ref_folder" "$vcf_folder" "$vcf_name" "$guide_file" "$pam_file" $idx_n $mm $bDNA $bRNA "$output_folder" $idx_pam "$current_working_directory/" "$ncpus" "$max_total_edits" "$prune_pam" "$(dirname "$indels_index_dir")" "$idx_var_base" || exit 1
			awk '($3 !~ "n") {print $0}' "$output_folder/indels_${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt" >"$output_folder/indels_${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt.tmp"
			mv "$output_folder/indels_${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt.tmp" "$output_folder/indels_${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt"
		else
			echo -e "Search INDELs already done"
		fi
		echo -e "Search INDELs completed"

	fi

	echo -e 'Off-targets search\tEnd\t'$(date) >>$log
	# move all targets into targets directory
	if [ -d "${output_folder}/crispritz_targets" ]; then
		mv $output_folder/*.targets.txt $output_folder/crispritz_targets &>/dev/null
	fi
	# PAM filter: keep only raw targets whose PAM region can satisfy the requested
	# PAM (IUPAC-aware, so variant-created PAMs survive for the creation analysis).
	# Correct for any index -- essential when a pamless (NNN) index is reused for a
	# specific PAM; a no-op for PAM-specific and direct (-r) searches.
	if [ -d "${output_folder}/crispritz_targets" ]; then
		for _tgt in "${output_folder}"/crispritz_targets/*.targets.txt; do
			[ -f "$_tgt" ] || continue
			python "$starting_dir/pam_filter.py" "$_tgt" "$pam_file"
		done
		echo -e "Applied PAM filter to raw targets" >>$log
	fi
	# optional --max-total-edits cap (issue #107): drop raw targets whose TOTAL
	# edits (column 10 = Mismatches + Bulge_Size) exceed the cap, BEFORE the
	# expensive integration/scoring/post-analysis. -1 = disabled.
	# Keep '#' lines: the merged indel targets file carries a header (restored by
	# pool_search_indels.py), and a string compare of $10 ("Total") against the cap
	# would drop it -- which makes post_analisi_indel.sh prepend a real data row to
	# every chromosome's subset instead of a header.
	if [ "$max_total_edits" != "-1" ] && [ -d "${output_folder}/crispritz_targets" ]; then
		for _tgt in "${output_folder}"/crispritz_targets/*.targets.txt; do
			[ -f "$_tgt" ] || continue
			awk -v m="$max_total_edits" '/^#/ || NF < 10 || $10 <= m' "$_tgt" >"${_tgt}.capped" \
				&& mv "${_tgt}.capped" "$_tgt"
		done
		echo -e "Applied --max-total-edits cap ($max_total_edits) to raw targets" >>$log
	fi
	# move profiles into profile folder
	if ! [ -d "$output_folder/crispritz_prof" ]; then
		mkdir $output_folder/crispritz_prof
	fi
	if [ -d "${output_folder}/crispritz_prof" ]; then
		mv $output_folder/*profile* $output_folder/crispritz_prof/ &>/dev/null
	fi
	# END STEP 3 - off-targets search

	# START STEP 4 - off-targets post-analysis
	cd "$starting_dir"
	echo -e "Start post-analysis"
	# START STEP 4.1 - off-targets post analysis snps
	if [ "$vcf_name" != "_" ]; then
		echo -e 'Post-analysis SNPs\tStart\t'$(date) >>$log
		final_res="$output_folder/final_results_$(basename ${output_folder}).bestMerge.txt"
		final_res_alt="$output_folder/final_results_$(basename ${output_folder}).altMerge.txt"
		if ! [ -f "$final_res" ]; then
			touch "$final_res"
		fi
		if ! [ -f "$final_res_alt" ]; then
			touch "$final_res_alt"
		fi
		# TODO: snp analysis in parallel
		./pool_post_analisi_snp.py $output_folder $ref_folder $vcf_name $guide_file $mm $bDNA $bRNA $annotation_file $pam_file $dict_folder $final_res $final_res_alt $ncpus
		if [ -s $logerror ]; then
			printf "ERROR: off-targets post-analysis (snps) failed on variants in %s\n" "$vcf_name" >&2
			rm -r $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt  # delete results folder
			exit 1
		fi
		# CONCATENATE REF&VAR RESULTS
		for key in "${real_chroms[@]}"; do
			echo "Concatenating $key"
			#touch file to avoid inconsistencies when files are broken or deleted
			touch "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCFD.txt"
			touch "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestmmblg.txt"
			touch "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCRISPR_BULGE.txt"
			#concatenate all files into respective final best file and remove them after computation
			tail -n +2 "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCFD.txt" >>"$final_res.bestCFD.txt"
			tail -n +2 "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestmmblg.txt" >>"$final_res.bestmmblg.txt"
			tail -n +2 "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCRISPR_BULGE.txt" >>"$final_res.bestCRISPR_BULGE.txt"
			rm "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCFD.txt"
			rm "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestmmblg.txt"
			rm "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCRISPR_BULGE.txt"
		done
		if [ -s $logerror ]; then
			printf "ERROR: off-targets post-analysis (snps) file concatenation failed on variants in %s\n" "$vcf_name" >&2
			rm -r $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt  # delete results folder
			exit 1
		fi
		echo -e 'Post-analysis SNPs\tEnd\t'$(date) >>$log
	else  # no variants -> analyze reference off-tagets
		echo -e 'Post-analysis\tStart\t'$(date) >>$log  # 
		final_res="$output_folder/final_results_$(basename ${output_folder}).bestMerge.txt"
		final_res_alt="$output_folder/final_results_$(basename ${output_folder}).altMerge.txt"
		if ! [ -f "$final_res" ]; then
			touch "$final_res"
		fi
		if ! [ -f "$final_res_alt" ]; then  # mock required to avoid crashes 
			touch "$final_res_alt"
		fi
		# Skip the reference SNP post-analysis when the search produced no targets
		# (zero hits). Otherwise pool_post_analisi_snp.py reads a reference
		# targets file that a zero-hit search never wrote; the resulting "No such
		# file" on stderr makes the [ -s $logerror ] check abort the whole run.
		# The INDELs stage already guards this way; the concatenation below uses a
		# touch-first pattern, so it safely yields an empty (but valid) result.
		ref_targets_file="$output_folder/crispritz_targets/${ref_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt"
		if [ "$(_target_data_rows "$ref_targets_file")" -gt 0 ]; then
			./pool_post_analisi_snp.py $output_folder $ref_folder "_" $guide_file $mm $bDNA $bRNA $annotation_file $pam_file "_" $final_res $final_res_alt $ncpus
			if [ -s $logerror ]; then
				printf "ERROR: off-targets post-analysis (reference) failed\n" >&2
				rm -r $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt  # delete results folder
				exit 1
			fi
		else
			echo "No reference off-targets found; producing an empty result set"
		fi
		#CONCATENATE REF&VAR RESULTS
		for key in "${real_chroms[@]}"; do
			echo "Concatenating $key"
			#touch file to avoid inconsistencies when files are broken or deleted
			touch "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCFD.txt"
			touch "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestmmblg.txt"
			touch "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCRISPR_BULGE.txt"
			#concatenate all files into respective final best file and remove them after computation
			tail -n +2 "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCFD.txt" >>"$final_res.bestCFD.txt"
			tail -n +2 "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestmmblg.txt" >>"$final_res.bestmmblg.txt"
			tail -n +2 "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCRISPR_BULGE.txt" >>"$final_res.bestCRISPR_BULGE.txt"
			rm "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCFD.txt"
			rm "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestmmblg.txt"
			rm "$output_folder/${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}_$key.bestCRISPR_BULGE.txt"
		done
		if [ -s $logerror ]; then
			printf "ERROR: off-targets post-analysis (reference) file concatenation failed\n" >&2
			rm -r $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt  # delete results folder
			exit 1
		fi
		echo -e 'Post-analysis\tEnd\t'$(date) >>$log
	fi
	# END STEP 4.1 - off-targets post analysis snps

	# START STEP 4.2 - off-targets post analysis indels
	if [ "$vcf_name" != "_" ]; then
		echo -e "SNPs analysis ended. Starting INDELs analysis"
		cd "$starting_dir"
		echo -e 'Post-analysis INDELs\tStart\t'$(date) >>$log
		#SKIP INDELS ANALYSIS IF NO RESULTS FOUND
		if [ "$(_target_data_rows "$output_folder/crispritz_targets/indels_${ref_name}+${vcf_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt")" -gt 0 ]; then
			./pool_post_analisi_indel.py $output_folder $ref_folder $vcf_folder $guide_file $mm $bDNA $bRNA $annotation_file $pam_file "$current_working_directory/Dictionaries/" $final_res $final_res_alt $ncpus "$max_total_edits"
			if [ -s $logerror ]; then
				printf "ERROR: off-targets post-analysis (indels) failed on variants in %s\n" "$vcf_name" >&2
				rm -r $output_folder/*.bestCFD*.txt $output_folder/*.bestmmblg*.txt $output_folder/*.bestCRISPR_BULGE*.txt  # delete results folder
				exit 1
			fi
			#CONCATENATE INDELS RESULTS
			for key in "${array_fake_chroms[@]}"; do
				echo "Concatenating $key"
				#MERGE BEST INDEL TARGETS
				#create file if non-existent to avoid errors in tail processing
				touch "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestCFD_INDEL.txt"
				touch "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestCRISPR_BULGE_INDEL.txt"
				touch "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestmmblg_INDEL.txt"
				tail -n +2 "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestCFD_INDEL.txt" >>"$final_res.bestCFD.txt"       #"$output_folder/${fake_chr}_${guide_name}_${mm}_${bDNA}_${bRNA}.bestCFD.txt.tmp"
				tail -n +2 "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestCRISPR_BULGE_INDEL.txt" >>"$final_res.bestCRISPR_BULGE.txt" #"$output_folder/${fake_chr}_${guide_name}_${mm}_${bDNA}_${bRNA}.bestCFD.txt.tmp"
				tail -n +2 "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestmmblg_INDEL.txt" >>"$final_res.bestmmblg.txt"
				#rm BEST INDEL TARGETS
				rm -f "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestCFD_INDEL.txt"
				rm -f "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestCRISPR_BULGE_INDEL.txt"
				rm -f "$output_folder/${key}_${pam_name}_${guide_name}_${annotation_name}_${mm}_${bDNA}_${bRNA}.bestmmblg_INDEL.txt"
			done
			if [ -s $logerror ]; then
				printf "ERROR: off-targets post-analysis (indels) file concatenation failed on variants in %s\n" "$vcf_name" >&2
				rm -r $output_folder/*.bestCFD*.txt $output_folder/*.bestmmblg*.txt $output_folder/*.bestCRISPR_BULGE*.txt  # delete results folder
				exit 1
			fi
		fi
		echo -e 'Post-analysis INDELs\tEnd\t'$(date) >>$log
	fi
	# END STEP 4.2 - off-targets post analysis indels
	# END STEP 4 - off-targets post-analysis
done <$vcf_list

echo -e "Adding header to files"
while read samples; do
	if [ -z "$samples" ]; then
		continue
	fi
	# copy samples ids file content to temporary sample ids file (skip header and
	# blank/whitespace-only lines, e.g. a trailing newline in the samplesID file --
	# otherwise the empty line flows into the per-sample summary / radar-chart steps
	# and aborts the run at the "Creating images" stage after the full search)
	grep -v '#' "${current_working_directory}/samplesIDs/$samples" | sed '/^[[:space:]]*$/d' >>"$output_folder/.sampleID.txt"
	if [ -s $logerror ]; then
		printf "ERROR: samples IDs processing failed on dataset %s\n" "$samples" >&2
		rm $output_folder/.sampleID.txt
		exit 1
	fi
done <$sampleID
touch "$output_folder/.sampleID.txt"  # if not created, create it to avoid potentil crashes in only reference searches
sed -i 1i"#SAMPLE_ID\tPOPULATION_ID\tSUPERPOPULATION_ID\tSEX" "$output_folder/.sampleID.txt"  # add header to sampleID file
sampleID=$output_folder/.sampleID.txt  # point to new sample ID file
if [ -s $logerror ]; then
	printf "ERROR: samples IDs files processing failed\n" >&2
	rm $sampleID
	exit 1
fi

# add header to primary results files 
sed -i '1i #Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref' "$final_res.bestCFD.txt"
sed -i '1i #Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref' "$final_res.bestmmblg.txt"
sed -i '1i #Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref' "$final_res.bestCRISPR_BULGE.txt"
if [  -s $logerror ]; then 
	printf "ERROR: failed adding headers to primary results files\n" >&2
	rm $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi
# add header to alternative results files
echo "header" >$final_res_alt.bestCFD.txt
echo "header" >$final_res_alt.bestmmblg.txt
echo "header" >$final_res_alt.bestCRISPR_BULGE.txt
sed -i '1 s/^.*$/#Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref/' "$final_res_alt.bestCFD.txt"
sed -i '1 s/^.*$/#Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref/' "$final_res_alt.bestmmblg.txt"
sed -i '1 s/^.*$/#Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref/' "$final_res_alt.bestCRISPR_BULGE.txt"
if [  -s $logerror ]; then 
	printf "ERROR: failed adding headers to alternative results files\n" >&2
	rm $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi

# ZERO-HIT SHORT-CIRCUIT: if the assembled best-result files contain only their
# header (the search found no off-targets for any guide, e.g. a very stringent
# guide/parameter combination), the downstream merge / annotation / scoring /
# integration steps each assume at least one data row and would fail in turn.
# Finish successfully with an empty-but-valid result instead of aborting.
if [ -z "$(tail -n +2 "$final_res.bestCFD.txt" 2>/dev/null | head -c 1)" ]; then
	# Safety net: an empty result is only genuine if the search itself found nothing.
	# If the reference search produced raw targets (after the PAM / max-edits filters
	# above) but none survived post-analysis, something upstream dropped them -- e.g. a
	# genome that is not one FASTA file per sequence -- so fail loudly instead of
	# reporting a clean, empty "success".
	raw_ref_targets="$output_folder/crispritz_targets/${ref_name}_${pam_name}_${guide_name}_${mm}_${bDNA}_${bRNA}.targets.txt"
	raw_ref_rows=$(_target_data_rows "$raw_ref_targets")
	if [ "$raw_ref_rows" -gt 0 ]; then
		printf "ERROR: the search found %s raw off-target(s) but none survived post-analysis, so the result would be silently empty. Check that the genome folder %s has one FASTA file per sequence (python PostProcess/genome_layout.py %s).\n" "$raw_ref_rows" "$ref_folder" "$ref_folder" >&2
		exit 1
	fi
	echo "No off-targets found for the provided guide(s) with the given parameters."
	echo -e "No off-targets found" >>"$log"  # marker the web status page keys on
	echo "The search completed successfully; the result set is empty."
	# leave the header-only best/alt files in place as the (empty) result
	echo -e 'Job\tEnd\t'"$(date)" >>"$log"
	exit 0
fi

# START STEP 5 - targets merge
# sort files to have chromosomes and positions in proximity -> simplify merge
echo -e 'Merging Targets\tStart\t'$(date) >>$log
# sort using guide_seq,chr,cluster_pos,score,total(mm+bul). The fields are the tab-separated
# columns: sort's default (blanks) would take a row with an empty column, as adjust_cols.py
# leaves the Samples of a sites-only dataset's row, for one with the later columns moved up
head -1 $final_res.bestCFD.txt >$final_res.tmp
tail -n +2 $final_res.bestCFD.txt | LC_ALL=C sort -t $'\t' -k16,16 -k5,5 -k7,7n -k21,21rg -k11,11n -T $output_folder >>$final_res.tmp && mv $final_res.tmp $final_res.bestCFD.txt
#sort using guide_seq,chr,cluster_pos,score,total(mm+bul)
head -1 $final_res.bestCRISPR_BULGE.txt >$final_res.tmp
tail -n +2 $final_res.bestCRISPR_BULGE.txt | LC_ALL=C sort -t $'\t' -k16,16 -k5,5 -k7,7n -k21,21rg -k11,11n -T $output_folder >>$final_res.tmp && mv $final_res.tmp $final_res.bestCRISPR_BULGE.txt
#sort using guide_seq,chr,cluster_pos,total(mm+bul)
head -1 $final_res.bestmmblg.txt >$final_res.tmp
tail -n +2 $final_res.bestmmblg.txt | LC_ALL=C sort -t $'\t' -k16,16 -k5,5 -k7,7n -k11,11n -T $output_folder >>$final_res.tmp && mv $final_res.tmp $final_res.bestmmblg.txt
if [ -s $logerror ]; then 
	printf "ERROR: results file preprocessing failed for targets merge step\n" >&2
	rm $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi
# merge contiguous targets (proximity threshold defined by merge_t)
# CFD score
./merge_close_targets_cfd.sh $final_res.bestCFD.txt $final_res.bestCFD.txt.trimmed $merge_t 'score' $sorting_criteria_scoring $sorting_criteria &
# MM+BUL counts
./merge_close_targets_cfd.sh $final_res.bestmmblg.txt $final_res.bestmmblg.txt.trimmed $merge_t 'total' $sorting_criteria_scoring $sorting_criteria &
# CRISPR-Bulge score
./merge_close_targets_cfd.sh $final_res.bestCRISPR_BULGE.txt $final_res.bestCRISPR_BULGE.txt.trimmed $merge_t 'score' $sorting_criteria_scoring $sorting_criteria &
wait
if [ -s $logerror ]; then
	printf "ERROR: merging contiguous targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt* $output_folder/*.bestmmblg.txt* $output_folder/*.bestCRISPR_BULGE.txt* $output_folder/*.bestMerge.txt* $output_folder/*.altMerge.txt*
	exit 1
fi
# rename primary and alternative results files
mv $final_res.bestCFD.txt.trimmed $final_res.bestCFD.txt
mv $final_res.bestmmblg.txt.trimmed $final_res.bestmmblg.txt
mv $final_res.bestCRISPR_BULGE.txt.trimmed $final_res.bestCRISPR_BULGE.txt
if [ "$emit_alt_alignments" = "1" ]; then
	# keep the non-best (discarded) alignments as the alternative-alignments result
	mv $final_res.bestCFD.txt.trimmed.discarded_samples $final_res_alt.bestCFD.txt
	mv $final_res.bestmmblg.txt.trimmed.discarded_samples $final_res_alt.bestmmblg.txt
	mv $final_res.bestCRISPR_BULGE.txt.trimmed.discarded_samples $final_res_alt.bestCRISPR_BULGE.txt
else
	# population-level analysis: DROP the non-best alignments (avoids the combinatorial altMerge
	# annotation/sort/integration blow-up). The header-only $final_res_alt.best* stubs created
	# earlier remain, so the rest of the pipeline produces a valid EMPTY alt result -- exactly
	# like a reference-only search -- and every downstream step and consumer works unchanged.
	echo "Alternative alignments suppressed (population-level analysis); dropping non-best rows"
	rm -f $final_res.bestCFD.txt.trimmed.discarded_samples \
	      $final_res.bestmmblg.txt.trimmed.discarded_samples \
	      $final_res.bestCRISPR_BULGE.txt.trimmed.discarded_samples
fi
echo -e 'Merging Targets\tEnd\t'$(date) >>$log
# END STEP 5 - targets merge

# START STEP 6 - targets annotation
echo -e 'Annotating results\tStart\t'$(date) >>$log
# Pre-build the tabix index ONCE, serially, before the parallel annotators below.
# Each parallel annotation.py would otherwise try to build the SAME .tbi at the same
# time; flock-based serialization is unreliable on VM-backed bind mounts (Docker
# Desktop virtiofs/9p on macOS & Windows), so the concurrent builds race, corrupt the
# index read, and htslib writes C-level stderr that trips the [ -s $logerror ] gate
# below even when the Python retry recovers. Building it once up front means the
# parallel workers only READ an already-complete index (its stderr is swallowed here
# because load_annotation_bed retries internally and leaves a valid index or fails loud).
# SKIP the empty-annotation placeholder (vuoto.txt): it is not a real BED, and indexing it
# bgzips the placeholder in place -> consumes it (breaking the later gene-annotation
# `cp vuoto.txt`) and fails on a read-only install. load_annotation_bed now no-ops on it too,
# but a reference-only search passes vuoto.txt here, so we avoid even the pre-build spawn.
# Isolated (-I), with this folder's modules put on the path by name: "python -c" puts the
# working directory first on sys.path (2.10.0, the review of lane S, round 4).
if [ "$(basename "$annotation_file")" != "vuoto.txt" ]; then
	python -I -c "import sys; sys.path.insert(0, sys.argv[1]); import annotation; annotation.load_annotation_bed(sys.argv[2])" "$starting_dir" "$annotation_file" >/dev/null 2>&1 || true
fi
# annotate primary targets
python annotation.py $final_res.bestCFD.txt $annotation_file $final_res.bestCFD.txt.annotated &
python annotation.py $final_res.bestmmblg.txt $annotation_file $final_res.bestmmblg.txt.annotated &
python annotation.py $final_res.bestCRISPR_BULGE.txt $annotation_file $final_res.bestCRISPR_BULGE.txt.annotated &
wait
mv $final_res.bestCFD.txt.annotated $final_res.bestCFD.txt
mv $final_res.bestmmblg.txt.annotated $final_res.bestmmblg.txt
mv $final_res.bestCRISPR_BULGE.txt.annotated $final_res.bestCRISPR_BULGE.txt
if [ -s $logerror ]; then
	printf "ERROR: primary targets annotation failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt* $output_folder/*.bestmmblg.txt* $output_folder/*.bestCRISPR_BULGE.txt* $output_folder/*.bestMerge.txt* $output_folder/*.altMerge.txt*
	exit 1
fi
# annotate alternative targets
python annotation.py $final_res_alt.bestCFD.txt $annotation_file $final_res_alt.bestCFD.txt.annotated &
python annotation.py $final_res_alt.bestmmblg.txt $annotation_file $final_res_alt.bestmmblg.txt.annotated &
python annotation.py $final_res_alt.bestCRISPR_BULGE.txt $annotation_file $final_res_alt.bestCRISPR_BULGE.txt.annotated &
wait
mv $final_res_alt.bestCFD.txt.annotated $final_res_alt.bestCFD.txt
mv $final_res_alt.bestmmblg.txt.annotated $final_res_alt.bestmmblg.txt
mv $final_res_alt.bestCRISPR_BULGE.txt.annotated $final_res_alt.bestCRISPR_BULGE.txt
if [ -s $logerror ]; then
	printf "ERROR: alternative targets annotation failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt* $output_folder/*.bestmmblg.txt* $output_folder/*.bestCRISPR_BULGE.txt* $output_folder/*.bestMerge.txt* $output_folder/*.altMerge.txt*
	exit 1
fi
# compute risk scores for primary targets
./add_risk_score.py $final_res.bestCFD.txt $final_res.bestCFD.txt.risk "False" &
./add_risk_score.py $final_res.bestmmblg.txt $final_res.bestmmblg.txt.risk "False" &
./add_risk_score.py $final_res.bestCRISPR_BULGE.txt $final_res.bestCRISPR_BULGE.txt.risk "False" &
wait
mv $final_res.bestCFD.txt.risk $final_res.bestCFD.txt
mv $final_res.bestmmblg.txt.risk $final_res.bestmmblg.txt
mv $final_res.bestCRISPR_BULGE.txt.risk $final_res.bestCRISPR_BULGE.txt
if [ -s $logerror ]; then
	printf "ERROR: computing risk scores on primary targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt* $output_folder/*.bestmmblg.txt* $output_folder/*.bestCRISPR_BULGE.txt* $output_folder/*.bestMerge.txt* $output_folder/*.altMerge.txt*
	exit 1
fi
# compute risk scores for alternative targets
./add_risk_score.py $final_res_alt.bestCFD.txt $final_res_alt.bestCFD.txt.risk "False" &
./add_risk_score.py $final_res_alt.bestmmblg.txt $final_res_alt.bestmmblg.txt.risk "False" &
./add_risk_score.py $final_res_alt.bestCRISPR_BULGE.txt $final_res_alt.bestCRISPR_BULGE.txt.risk "False" &
wait
mv $final_res_alt.bestCFD.txt.risk $final_res_alt.bestCFD.txt
mv $final_res_alt.bestmmblg.txt.risk $final_res_alt.bestmmblg.txt
mv $final_res_alt.bestCRISPR_BULGE.txt.risk $final_res_alt.bestCRISPR_BULGE.txt
if [ -s $logerror ]; then
	printf "ERROR: computing risk scores on alternative targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt* $output_folder/*.bestmmblg.txt* $output_folder/*.bestCRISPR_BULGE.txt* $output_folder/*.bestMerge.txt* $output_folder/*.altMerge.txt*
	exit 1
fi
# remove Ns and dots from rsID from primary targets files
./remove_n_and_dots.py $final_res.bestCFD.txt &
./remove_n_and_dots.py $final_res.bestmmblg.txt &
./remove_n_and_dots.py $final_res.bestCRISPR_BULGE.txt &
wait
if [ -s $logerror ]; then
	printf "ERROR: rsids NaN values replacement on primary targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi
# remove Ns and dots from rsID from alternative targets files
./remove_n_and_dots.py $final_res_alt.bestCFD.txt &
./remove_n_and_dots.py $final_res_alt.bestmmblg.txt &
./remove_n_and_dots.py $final_res_alt.bestCRISPR_BULGE.txt &
wait
if [ -s $logerror ]; then
	printf "ERROR: rsids NaN values replacement on alternative targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi
# join targets by columns for primary and alternative results: line N of the three lists, joined
# by a tab, is row N. paste does it on GNU coreutils and on uutils alike, byte for byte. pr -m -t -J
# did it until 2.10.0: the pr of uutils (Ubuntu 26.04's default) fuses the lists with no tab and
# pads the table with blank lines, and GNU pr turns a run of two spaces or more that crosses a tab
# stop into tabs, and takes a form feed for a new page (it holds the rest of that list back to the
# next page).
paste "$final_res.bestCFD.txt" "$final_res.bestmmblg.txt" "$final_res.bestCRISPR_BULGE.txt" >"$final_res"
if [ -s $logerror ]; then
	printf "ERROR: targets join on primary targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi
paste "$final_res_alt.bestCFD.txt" "$final_res_alt.bestmmblg.txt" "$final_res_alt.bestCRISPR_BULGE.txt" >"$final_res_alt"
if [ -s $logerror ]; then
	printf "ERROR: targets join on alternative targets failed\n" >&2
	rm -f $output_folder/*.bestCFD.txt $output_folder/*.bestmmblg.txt $output_folder/*.bestCRISPR_BULGE.txt $output_folder/*.bestMerge.txt $output_folder/*.altMerge.txt
	exit 1
fi
# update headers for primary and alternative results 
sed -i '1 s/^.*$/#Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref\tHighest_CFD_Risk_Score\tHighest_CFD_Absolute_Risk_Score\tMMBLG_#Bulge_type\tMMBLG_crRNA\tMMBLG_DNA\tMMBLG_Reference\tMMBLG_Chromosome\tMMBLG_Position\tMMBLG_Cluster_Position\tMMBLG_Direction\tMMBLG_Mismatches\tMMBLG_Bulge_Size\tMMBLG_Total\tMMBLG_PAM_gen\tMMBLG_Var_uniq\tMMBLG_Samples\tMMBLG_Annotation_Type\tMMBLG_Real_Guide\tMMBLG_rsID\tMMBLG_AF\tMMBLG_SNP\tMMBLG_#Seq_in_cluster\tMMBLG_CFD\tMMBLG_CFD_ref\tMMBLG_CFD_Risk_Score\tMMBLG_CFD_Absolute_Risk_Score\tCRISPR_BULGE_#Bulge_type\tCRISPR_BULGE_crRNA\tCRISPR_BULGE_DNA\tCRISPR_BULGE_Reference\tCRISPR_BULGE_Chromosome\tCRISPR_BULGE_Position\tCRISPR_BULGE_Cluster_Position\tCRISPR_BULGE_Direction\tCRISPR_BULGE_Mismatches\tCRISPR_BULGE_Bulge_Size\tCRISPR_BULGE_Total\tCRISPR_BULGE_PAM_gen\tCRISPR_BULGE_Var_uniq\tCRISPR_BULGE_Samples\tCRISPR_BULGE_Annotation_Type\tCRISPR_BULGE_Real_Guide\tCRISPR_BULGE_rsID\tCRISPR_BULGE_AF\tCRISPR_BULGE_SNP\tCRISPR_BULGE_#Seq_in_cluster\tCRISPR_BULGE_CFD\tCRISPR_BULGE_CFD_ref\tCRISPR_BULGE_CFD_Risk_Score\tCRISPR_BULGE_CFD_Absolute_Risk_Score/' "$final_res"
if [ -s $logerror ]; then
	printf "ERROR: header update on primary targets failed\n" >&2
	rm $final_res* $final_res_alt*
	exit 1
fi	
sed -i '1 s/^.*$/#Bulge_type\tcrRNA\tDNA\tReference\tChromosome\tPosition\tCluster_Position\tDirection\tMismatches\tBulge_Size\tTotal\tPAM_gen\tVar_uniq\tSamples\tAnnotation_Type\tReal_Guide\trsID\tAF\tSNP\t#Seq_in_cluster\tCFD\tCFD_ref\tHighest_CFD_Risk_Score\tHighest_CFD_Absolute_Risk_Score\tMMBLG_#Bulge_type\tMMBLG_crRNA\tMMBLG_DNA\tMMBLG_Reference\tMMBLG_Chromosome\tMMBLG_Position\tMMBLG_Cluster_Position\tMMBLG_Direction\tMMBLG_Mismatches\tMMBLG_Bulge_Size\tMMBLG_Total\tMMBLG_PAM_gen\tMMBLG_Var_uniq\tMMBLG_Samples\tMMBLG_Annotation_Type\tMMBLG_Real_Guide\tMMBLG_rsID\tMMBLG_AF\tMMBLG_SNP\tMMBLG_#Seq_in_cluster\tMMBLG_CFD\tMMBLG_CFD_ref\tMMBLG_CFD_Risk_Score\tMMBLG_CFD_Absolute_Risk_Score\tCRISPR_BULGE_#Bulge_type\tCRISPR_BULGE_crRNA\tCRISPR_BULGE_DNA\tCRISPR_BULGE_Reference\tCRISPR_BULGE_Chromosome\tCRISPR_BULGE_Position\tCRISPR_BULGE_Cluster_Position\tCRISPR_BULGE_Direction\tCRISPR_BULGE_Mismatches\tCRISPR_BULGE_Bulge_Size\tCRISPR_BULGE_Total\tCRISPR_BULGE_PAM_gen\tCRISPR_BULGE_Var_uniq\tCRISPR_BULGE_Samples\tCRISPR_BULGE_Annotation_Type\tCRISPR_BULGE_Real_Guide\tCRISPR_BULGE_rsID\tCRISPR_BULGE_AF\tCRISPR_BULGE_SNP\tCRISPR_BULGE_#Seq_in_cluster\tCRISPR_BULGE_CFD\tCRISPR_BULGE_CFD_ref\tCRISPR_BULGE_CFD_Risk_Score\tCRISPR_BULGE_CFD_Absolute_Risk_Score/' "$final_res_alt"
if [ -s $logerror ]; then
	printf "ERROR: header update on alternative targets failed\n" >&2
	rm $final_res* $final_res_alt*
	exit 1
fi	
echo -e 'Annotating results\tEnd\t'$(date) >>$log
# END STEP 6 - targets annotation

# START STEP 7 - graphical reports
echo -e 'Creating images\tStart\t'$(date) >>$log
cd $output_folder
# adjust filenames and remove redundant files
echo -e "Cleaning directory"
rm -f *.CFDGraph.txt
rm -f indels.CFDGraph.txt
rm -r "crispritz_prof"
if [[ "$cicd_test" != "True" ]]; then  # if running complete-test do not rempve for validation
	rm -r "crispritz_targets" # remove targets in online version to avoid memory saturation
fi
# change primary and alt filenames
mv $final_res "${output_folder}/$(basename ${output_folder}).bestMerge.txt"
mv $final_res_alt "${output_folder}/$(basename ${output_folder}).altMerge.txt"
# create result summaries for primary and alternative results
cd $starting_dir
if [ "$vcf_name" != "_" ]; then  # variants available
	./process_summaries.py $final_res.bestCFD.txt $guide_file $sampleID $mm $bDNA $bRNA "${output_folder}" "var" "CFD"
	./process_summaries.py $final_res.bestmmblg.txt $guide_file $sampleID $mm $bDNA $bRNA "${output_folder}" "var" "fewest"
	./process_summaries.py $final_res.bestCRISPR_BULGE.txt $guide_file $sampleID $mm $bDNA $bRNA "${output_folder}" "var" "CRISPR-Bulge"
	if [ -s $logerror ]; then
		printf "ERROR: summary processing failed (variants pipeline)\n" >&2
		rm -f $final_res* $final_res_alt* $output_folder/*.altMerge.txt $output_folder/*.bestMerge.txt $output_folder/*_CFD.txt $output_folder/*_fewest.txt $output_folder/*_CRISPR-Bulge.txt $output_folder/.*_CFD.txt $output_folder/.*_fewest.txt $output_folder/.*_CRISPR-Bulge.txt
		exit 1
	fi	
else  # only reference search
	./process_summaries.py $final_res.bestCFD.txt $guide_file $sampleID $mm $bDNA $bRNA "${output_folder}" "ref" "CFD"
	./process_summaries.py $final_res.bestmmblg.txt $guide_file $sampleID $mm $bDNA $bRNA "${output_folder}" "ref" "fewest"
	./process_summaries.py $final_res.bestCRISPR_BULGE.txt $guide_file $sampleID $mm $bDNA $bRNA "${output_folder}" "ref" "CRISPR-Bulge"
	if [ -s $logerror ]; then
		printf  "ERROR: summary processing failed (reference genome pipeline)\n" >&2
		rm -f $final_res* $final_res_alt* $output_folder/*.altMerge.txt $output_folder/*.bestMerge.txt $output_folder/*_CFD.txt $output_folder/*_fewest.txt $output_folder/*_CRISPR-Bulge.txt $output_folder/.*_CFD.txt $output_folder/.*_fewest.txt $output_folder/.*_CRISPR-Bulge.txt
		exit 1
	fi
fi
if ! [ -d "$output_folder/imgs" ]; then  # create images folder
	mkdir "$output_folder/imgs"
fi
if [ "$vcf_name" != "_" ]; then  # variants available -> create population distribution plots
	cd "$output_folder/imgs"
	# Population-distribution totals loop bound: iterate 0 .. mm + SEARCH bulge
	# budget, NOT mm + bMax (the RESOLVED INDEX depth N). process_summaries.py
	# sizes each PopulationDistribution row's groups from bulge = bDNA + bRNA
	# (the actual search bulge budget), so the meaningful totals only reach
	# mm + bDNA + bRNA. When the reused index N > bDNA + bRNA (always for a
	# 0-bulge search on an N>=1 index, and for the MM6/DNA2/RNA2 default on the
	# NRG_3 index), mm + bMax overshot the file's groups; populations_distribution.py
	# then read an out-of-range total, got no rows, and crashed on max([]) -- which
	# crisprme treats as fatal ([ -s $logerror ]) and drops integrated_results.tsv.
	pop_dist_total_max=$(expr $mm + $bDNA + $bRNA)
	while IFS= read -r line || [ -n "$line" ]; do
		for total in $(seq 0 $pop_dist_total_max); do
			python $starting_dir/populations_distribution.py "${output_folder}/.$(basename ${output_folder}).PopulationDistribution_CFD.txt" $total $line "CFD"
			python $starting_dir/populations_distribution.py "${output_folder}/.$(basename ${output_folder}).PopulationDistribution_CRISPR-Bulge.txt" $total $line "CRISPR-Bulge"
			python $starting_dir/populations_distribution.py "${output_folder}/.$(basename ${output_folder}).PopulationDistribution_fewest.txt" $total $line "fewest"
			if [ -s $logerror ]; then
				printf "ERROR: population distribution plots creation failed for guide %s (mm+bulges: %d)\n" "$line" "$total" >&2
				rm -r "${output_folder}/imgs"
				exit 1
			fi
		done
	done <$guide_file
fi
cd $starting_dir
# generate radar charts
if [ "$vcf_name" != "_" ]; then
	./radar_chart_dict_generator.py $guide_file $final_res.bestCFD.txt $sampleID $annotation_file "$output_folder" $ncpus $mm $bMax "CFD"
	./radar_chart_dict_generator.py $guide_file $final_res.bestCRISPR_BULGE.txt $sampleID $annotation_file "$output_folder" $ncpus $mm $bMax "CRISPR-Bulge"
	./radar_chart_dict_generator.py $guide_file $final_res.bestmmblg.txt $sampleID $annotation_file "$output_folder" $ncpus $mm $bMax "fewest"
	if [ -s $logerror ]; then
		printf  "ERROR: summary processing failed (variants pipeline)\n" >&2
		rm -r "${output_folder}/imgs"
		rm -f $final_res* $final_res_alt* $output_folder/*.altMerge.txt $output_folder/*.bestMerge.txt $output_folder/*_CFD.txt $output_folder/*_fewest.txt $output_folder/*_CRISPR-Bulge.txt $output_folder/.*_CFD.txt $output_folder/.*_fewest.txt $output_folder/.*_CRISPR-Bulge.txt
		exit 1
	fi
else
	# write the placeholder into the WRITABLE output folder, not a relative path in
	# the (possibly read-only) install/image cwd -- the reference-only radar-chart
	# branch otherwise dies with "dummy.txt: Read-only file system" under Apptainer.
	_dummy="${output_folder}/dummy.txt"
	echo -e "dummy_file" >"$_dummy"
	./radar_chart_dict_generator.py $guide_file $final_res.bestCFD.txt "$_dummy" $annotation_file "$output_folder" $ncpus $mm $bMax "CFD"
	./radar_chart_dict_generator.py $guide_file $final_res.bestCRISPR_BULGE.txt "$_dummy" $annotation_file "$output_folder" $ncpus $mm $bMax "CRISPR-Bulge"
	./radar_chart_dict_generator.py $guide_file $final_res.bestmmblg.txt "$_dummy" $annotation_file "$output_folder" $ncpus $mm $bMax "fewest"
	rm -f "$_dummy"
	if [ -s $logerror ]; then
		printf  "ERROR: summary processing failed (reference genome pipeline)\n" >&2
		rm -r "${output_folder}/imgs"
		rm -f $final_res* $final_res_alt* $output_folder/*.altMerge.txt $output_folder/*.bestMerge.txt $output_folder/*_CFD.txt $output_folder/*_fewest.txt $output_folder/*_CRISPR-Bulge.txt $output_folder/.*_CFD.txt $output_folder/.*_fewest.txt $output_folder/.*_CRISPR-Bulge.txt
		exit 1
	fi
fi
echo -e 'Creating images\tEnd\t'$(date) >>$log
# END STEP 7 - graphical reports

# START STEP 8 - results integration
echo -e 'Integrating results\tStart\t'$(date) >>$log
echo >>$guide_file
if [ $gene_proximity != "_" ]; then
	touch "${output_folder}/dummy.txt"
	genome_version=$(echo ${ref_name} | sed 's/_ref//' | sed -e 's/\n//') #${output_folder}/Params.txt | awk '{print $2}' | sed 's/_ref//' | sed -e 's/\n//')
	bash $starting_dir/post_process.sh "${output_folder}/$(basename ${output_folder}).bestMerge.txt" "${gene_proximity}" "${output_folder}/dummy.txt" "${guide_file}" $genome_version "${output_folder}" "vuota" $starting_dir/ $base_check_start $base_check_end $base_check_set
	if [ -s $logerror ]; then
		# issue #143: a post-search integration failure must NOT delete the run's
		# completed output. Preserve the merged/annotated results; only set aside a
		# partially written integrated file so it is not mistaken for complete.
		printf  "ERROR: results integration failed on primary results. The completed search/merge output in %s is PRESERVED (issue #143); any partial integrated file was renamed to *.partial.\n" "$output_folder" >&2
		for _tsv in "$output_folder"/*.integrated_results.tsv; do [ -f "$_tsv" ] && mv -f "$_tsv" "$_tsv.partial"; done
		exit 1
	fi
	bash $starting_dir/post_process.sh "${output_folder}/$(basename ${output_folder}).altMerge.txt" "${gene_proximity}" "${output_folder}/dummy.txt" "${guide_file}" $genome_version "${output_folder}" "vuota" $starting_dir/ $base_check_start $base_check_end $base_check_set
	if [ -s $logerror ]; then
		# issue #143: a post-search integration failure must NOT delete the run's
		# completed output. Preserve the merged/annotated results; only set aside a
		# partially written integrated file so it is not mistaken for complete.
		printf  "ERROR: results integration failed on primary results. The completed search/merge output in %s is PRESERVED (issue #143); any partial integrated file was renamed to *.partial.\n" "$output_folder" >&2
		for _tsv in "$output_folder"/*.integrated_results.tsv; do [ -f "$_tsv" ] && mv -f "$_tsv" "$_tsv.partial"; done
		exit 1
	fi
	rm "${output_folder}/dummy.txt"
	python $starting_dir/CRISPRme_plots.py "${output_folder}/$(basename ${output_folder}).bestMerge.txt.integrated_results.tsv" "${output_folder}/imgs/" &>"${output_folder}/warnings.txt"
	if [ -s $logerror ]; then
		# issue #143: plots are supplementary and the integrated results are already
		# complete at this point; preserve them and drop only the incomplete imgs/.
		printf  "ERROR: score plots generation failed — results are PRESERVED (issue #143); removing only the incomplete imgs/.\n" >&2
		rm -rf "${output_folder}/imgs"
		exit 1
	fi
	rm -f "${output_folder}/warnings.txt" # delete warnings file
fi
echo -e 'Integrating results\tEnd\t'$(date) >>$log
truncate -s -1 $guide_file
truncate -s -1 $vcf_list
# (the samplefile $6 is not touched: the newline went to the copy read above)
# END STEP 8 - results integration

# START STEP 9 - database creation
echo -e 'Building database'
echo -e 'Creating database\tStart\t'$(date) >>$log
if [ -f "${output_folder}/$(basename ${output_folder}).db" ]; then
	rm -f "${output_folder}/$(basename ${output_folder}).db"
fi
python $starting_dir/db_creation.py "${output_folder}/$(basename ${output_folder}).bestMerge.txt.integrated_results.tsv" "${output_folder}/.$(basename ${output_folder})"
if [ -s $logerror ]; then
	# issue #143: database creation is the last step and the integrated results
	# are already complete; preserve them (a failed .db must not delete output).
	printf "ERROR: database creation failed — results are PRESERVED (issue #143).\n" >&2
	exit 1
fi
echo -e 'Creating database\tEnd\t'$(date) >>$log
# END STEP 9 - database creation

echo -e 'Job\tDone\t'$(date) >>$log

if [ $(wc -l <"$guide_file") -gt 1 ]; then
	mv "${output_folder}/$(basename ${output_folder}).bestMerge.txt.integrated_results.tsv" "${output_folder}/Multiple_spacers+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_integrated_results.tsv"
	mv "${output_folder}/$(basename ${output_folder}).altMerge.txt.integrated_results.tsv" "${output_folder}/Multiple_spacers+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_all_results_with_alternative_alignments.tsv"
	# zip primary and alternative results
	zip -j "${output_folder}/Multiple_spacers+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_integrated_results.zip" "${output_folder}/Multiple_spacers+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_integrated_results.tsv"
	zip -j "${output_folder}/Multiple_spacers+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_all_results_with_alternative_alignments.zip" "${output_folder}/Multiple_spacers+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_all_results_with_alternative_alignments.tsv"
else
	guide_elem=$(head -1 $guide_file)
	mv "${output_folder}/$(basename ${output_folder}).bestMerge.txt.integrated_results.tsv" "${output_folder}/${guide_elem}+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_integrated_results.tsv"
	mv "${output_folder}/$(basename ${output_folder}).altMerge.txt.integrated_results.tsv" "${output_folder}/${guide_elem}+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_all_results_with_alternative_alignments.tsv"
	# zip primary and alternative results
	zip -j "${output_folder}/${guide_elem}+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_integrated_results.zip" "${output_folder}/${guide_elem}+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_integrated_results.tsv"
	zip -j "${output_folder}/${guide_elem}+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_all_results_with_alternative_alignments.zip" "${output_folder}/${guide_elem}+${true_pam}_$(basename ${ref_folder})+${vcf_name}_${mm}+${bMax}_all_results_with_alternative_alignments.tsv"
fi
echo -e "JOB END"

# STEP 8a0 - carrier gate (BEFORE the report). A population-level row takes, per variant
# window, the alleles that match the guide best, and lists every carrier of any of them: two
# or more of them can sit on no one haplotype. haplotype_prioritizer.py reads each row's
# variants in a phased genotype store (the dataset's own, for a population-level search of a
# genotyped dataset; the phased HGDP + 1000 Genomes store for a sites-only one, only with
# --prioritize-observed, CRISPRME_PRIORITIZE_OBSERVED=on) and writes their tiers to
# *_carrier_gate.tsv, which the report ranks by. It changes no row. A failure leaves the
# completed run as it is (issue #143): the report then ranks the rows unchecked, and the
# sidecar says the gate failed (with none, the report would take the results for those of a
# release before 2.10.0, whose per-sample search could report a dense window by a greedy
# alignment).
results_tsv=$(ls "${output_folder}"/*_integrated_results.tsv 2>/dev/null | head -1)
if [ -n "${results_tsv}" ] && [ "$(head -c 1 "$vcf_list")" != "_" ]; then
	echo -e 'Carrier gate\tStart\t'$(date) >>$log
	_gate_mode="per-sample"
	if [ "${CRISPRME_FAST_MODE:-0}" = "1" ]; then
		_gate_mode="population-level"
	fi
	if python "$starting_dir/haplotype_prioritizer.py" --results "${results_tsv}" \
		--dictionaries "$current_working_directory/Dictionaries" --vcf-list "$vcf_list" \
		--mode "$_gate_mode" --prioritize-observed "${CRISPRME_PRIORITIZE_OBSERVED:-auto}" \
		--oracle "${CRISPRME_GENOTYPE_TIER:-}" --min-expected "${CRISPRME_GATE_MIN_EXPECTED:-3}" \
		--genome "$ref_folder" --pam "$pam_file" --threads "$ncpus"; then
		echo -e 'Carrier gate\tEnd\t'$(date) >>$log
	else
		rm -f "${results_tsv%_integrated_results.tsv}_carrier_gate.tsv"
		printf '{"status": "failed", "companion": null}\n' >"${output_folder}/.carrier_gate.json"
		printf "WARNING: the carrier gate failed — results are PRESERVED (issue #143); the report ranks the rows unchecked\n" >&2
		echo -e 'Carrier gate\tFAILED (non-fatal)\t'$(date) >>$log
	fi
fi
# END STEP 8a0

# STEP 8a - observed-haplotypes sidecar (additive; BEFORE the report).
# Pre-reduce the (30+ GB) alt-alignments table into *_observed_haplotypes_raw.tsv --
# only the alt-origin rows, a strict SUPERSET of what the report's observed-haplotypes
# companion keeps. generate_report (step 8b) and every later standalone generate-report
# then read a small file instead of re-scanning the whole alt table, yet produce a
# BYTE-IDENTICAL observed_haplotypes.tsv (the report re-applies its exact per-row filter
# + clustering). A small zipped copy is kept after cleanup so re-renders stay fast.
# Best-effort: a failure must NEVER fail a completed job (issue #143) -- the report then
# falls back to the full alt .tsv/.zip scan.
alt_results_tsv=$(ls "${output_folder}"/*_all_results_with_alternative_alignments.tsv 2>/dev/null | head -1)
if [ -n "${alt_results_tsv}" ]; then
	oh_sidecar="${alt_results_tsv%_all_results_with_alternative_alignments.tsv}_observed_haplotypes_raw.tsv"
	echo -e 'Building observed-haplotypes sidecar\tStart\t'$(date) >>$log
	if python "$starting_dir/make_oh_sidecar.py" "${alt_results_tsv}" "${oh_sidecar}" >>"${output_folder}/report.log" 2>&1; then
		zip -j "${oh_sidecar%.tsv}.zip" "${oh_sidecar}" >>"${output_folder}/report.log" 2>&1 || true
		echo -e 'Building observed-haplotypes sidecar\tEnd\t'$(date) >>$log
	else
		rm -f "${oh_sidecar}" "${oh_sidecar%.tsv}.zip"  # partial -> report falls back to the alt scan
		printf "WARNING: observed-haplotypes sidecar failed — report will scan the full alt file\n" >&2
		echo -e 'Building observed-haplotypes sidecar\tFAILED (non-fatal)\t'$(date) >>$log
	fi
fi
# END STEP 8a

# STEP 8a2 - per-haplotype scored companion, written beside the results BY DEFAULT.
# integrated_results keeps ONE representative per site per axis, and the
# observed-haplotypes companion covers only the report's top-1000 sites (646 of 130,034
# on a real 4/1/1 run -- every haplotype of each, since 2.10.2, but of THOSE sites).
# Neither answers "every ALT haplotype, with a score and a reason where there is none",
# so this file is produced for every run rather than left as a thing a user must know
# to run.
#
# NOT bundled in the report: 627 MB for one guide on that run, against a 4.4 MB report.
# Its scored columns are instead JOINED into the bundled observed-haplotypes companion
# (generate_report._enrich_with_scores), so the report carries the verdict without the
# bulk.
#
# Best-effort, exactly like the sidecar above: a failure must NEVER fail a completed
# job. Set CRISPRME_SKIP_HAPLOTYPE_SCORES=1 to skip it (a small machine, or a run whose
# size makes the 1.9 GB peak unwelcome).
if [ "${CRISPRME_SKIP_HAPLOTYPE_SCORES:-0}" != "1" ]; then
	hs_integrated=$(ls "${output_folder}"/*_integrated_results.tsv 2>/dev/null | head -1)
	# scripts/ ships beside PostProcess/ in every install (the same layout
	# extract_flanks.py resolves), but CHECK rather than assume: a missing file would
	# otherwise land as a bare python traceback in report.log on every run.
	hs_script="$starting_dir/../scripts/haplotype_scores.py"
	if [ -n "${hs_integrated}" ] && [ ! -f "${hs_script}" ]; then
		# TO THE RUN LOG, NOT TO STDERR. This is a note, not a failure: an image built
		# before this companion existed simply has no scripts/haplotype_scores.py, and
		# the read-only smoke test asserts the job's stderr is EMPTY -- so an
		# informational line there fails a run that did nothing wrong. stderr stays for
		# things that actually went wrong, as the sidecar step above uses it.
		printf "NOTE: %s not found - per-haplotype scored companion skipped\n" \
			"${hs_script}" >>"${output_folder}/report.log" 2>/dev/null || true
	fi
	if [ -n "${hs_integrated}" ] && [ -f "${hs_script}" ]; then
		hs_out="${hs_integrated%_integrated_results.tsv}_haplotype_scores.tsv"
		echo -e 'Building per-haplotype scored companion\tStart\t'$(date) >>$log
		if python "${hs_script}" --results "${output_folder}" \
			--out "${hs_out}" >>"${output_folder}/report.log" 2>&1; then
			echo -e 'Building per-haplotype scored companion\tEnd\t'$(date) >>$log
		else
			rm -f "${hs_out}"   # partial -> absent, never a half-written companion
			printf "WARNING: per-haplotype scored companion failed - continuing\n" >&2
			echo -e 'Building per-haplotype scored companion\tFAILED (non-fatal)\t'$(date) >>$log
		fi
	fi
fi
# END STEP 8a2

# STEP 8b - shareable self-contained report (additive; every complete-search).
# Runs AFTER the integrated_results rename/zip above so the glob finds the
# finalized <guide>+..._integrated_results.tsv (not the pre-rename bestMerge
# name). It is a supplementary artifact like imgs/, so a failure must NOT delete
# a completed run (issue #143 posture): on nonzero we warn to stderr and
# continue -- never `exit 1`. It is intentionally NOT gated on
# gene_proximity!="_" (unlike CRISPRme_plots above) so dict-less runs still get
# a report; it degrades gracefully when annotation columns are empty.
echo -e 'Building shareable report\tStart\t'$(date) >>$log
# Slim report by default; CRISPRME_REPORT_FULL=True|1 (set by `complete-search
# --report-full` or the web "full report" checkbox) also bundles the heavy data.
_report_full_flag=""
if [ "${CRISPRME_REPORT_FULL:-False}" = "True" ] || [ "${CRISPRME_REPORT_FULL:-False}" = "1" ]; then
	_report_full_flag="--report-full"
fi
if python "$starting_dir/generate_report.py" --result-dir "${output_folder}" ${_report_full_flag} >>"${output_folder}/report.log" 2>&1; then
	echo -e 'Building shareable report\tEnd\t'$(date) >>$log
else
	printf "WARNING: shareable report generation failed — results are PRESERVED (issue #143). See %s/report.log\n" "${output_folder}" >&2
	echo -e 'Building shareable report\tFAILED (non-fatal)\t'$(date) >>$log
fi
# Point the user (CLI runs) at the shareable report. Goes to stdout, so a
# command-line complete-search prints it at the end; in the web flow this stdout
# is captured to the job log (harmless).
_report_zip=$(ls "${output_folder}"/*_report.zip 2>/dev/null | head -1)
if [ -n "${_report_zip}" ]; then
	printf '\n=====================================================================\n'
	printf '  Shareable off-target assessment report:\n    %s\n' "${_report_zip}"
	printf '  Unzip it and open report.html in a web browser to view the results\n'
	printf '  (summary, graphical report, recommended validation panel, top-1000\n'
	printf '  table with annotations, and per-tier downloads).\n'
	printf '=====================================================================\n\n'
fi
# END STEP 8b

if [ "$email" != "_" ]; then
	python $starting_dir/../pages/send_mail.py $output_folder
fi

# restore an unzipped copy of the annotation files, but KEEP the .gz (-k): the
# pipeline entry + input validation require the bgzipped .bed.gz, so consuming it
# here (plain `gunzip -f` removes the .gz) broke every re-run that referenced the
# same .bed.gz ("--annotation does not exist"). Keep both. Both variables are
# realpaths, so compare the basename with the empty placeholder (as the annotation
# step does), or the placeholder is gunzipped too and gzip complains on stderr.
if [ "$(basename "$annotation_file")" != "vuoto.txt" ]; then
    gunzip -kf "$annotation_file"
fi

if [ "$(basename "$gene_proximity")" != "vuoto.txt" ]; then
	gunzip -kf "$gene_proximity"
fi

# keep log_error but no block visualization
mv $output_folder/log_error.txt $output_folder/log_error_no_check.txt
# removing single best files after use and clean merged file to save space
# keep the two targets files
rm $final_res.bestCFD.txt
rm $final_res.bestmmblg.txt
rm $final_res.bestCRISPR_BULGE.txt
rm $final_res_alt.bestCFD.txt
rm $final_res_alt.bestmmblg.txt
rm $final_res_alt.bestCRISPR_BULGE.txt

# Intermediate cleanup (CRISPRme+ 2.7.10): the raw non-best alignments working table
# (altMerge) and the per-chromosome working summaries are superseded by the finalized
# *_integrated_results.tsv + the report, so remove them by default to reclaim disk
# (tens of GB on a genome-wide run). The best-alignments table (<job>.bestMerge.txt) is
# KEPT -- the web results page reads it live for the per-position cluster drill-down.
# Set CRISPRME_KEEP_INTERMEDIATES=True (crisprme.py complete-search --keep-intermediates)
# to retain everything; the cicd_test guard keeps everything for the brute-force gate
# (complete-test / validate-benchmarks). The exact removal set / kept set are documented
# in, and exercised by, clean_intermediates.sh + test_clean_intermediates.py.
bash "${starting_dir}/clean_intermediates.sh" "${output_folder}" "${cicd_test}"

#!/bin/bash
#
# MonteGrappa test suite
#
#   tests/run_tests.sh [options] [group ...]
#
# groups (default: all the fast ones)
#   errors      wrong input must stop with a message, not crash
#   regression  fixed-seed runs compared with tests/reference (numerical tolerance,
#               so that references made on one platform hold on the others)
#   echeck      every move type on several systems with the keyword echeck: the
#               incremental energy, the backup copy and the cell list must always
#               agree with a full recalculation
#   restart     a run restarted from its checkpoint must give identical files
#               (also in the second iteration of an optimization of the potential)
#   cells       cell list on and off must give identical trajectories
#   tools       grappino and mgp2pdb
#   mpi         MPI executable run on a single rank (if it was built)
#   observables observables of aggregation on sheets of known structure
#   avbmc       aggregation-volume-bias move: input checks, echeck on periodic
#               systems, and the exact distribution of non-interacting chains
#   mpi_multi   parallel tempering with 4 ranks (only where mpirun works): run,
#               exact restart, and the replica at the lowest temperature must
#               sample the same mean energy as plain runs at that temperature
#   stempering  exact restart of simulated tempering, also with the optimization of
#               the potential (needs bin/montegrappa_st)
#   stat        (slow, not in the default) detailed balance: the BGS local move
#               must sample the same mean energy as pivot moves, and so must
#               interacting chains with and without the avbmc move, and chains
#               with and without the cbmc regrowth of their ends
#
# options
#   --asan              use bin/montegrappa_asan and fail on sanitizer reports
#   --update-reference  rewrite tests/reference with the current executable
#   --keep              keep the working directory
#
# Exit status: number of failed tests (0 = all passed).

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=$ROOT/tests/data
REF=$ROOT/tests/reference
MG=$ROOT/bin/montegrappa
GRAPPINO=$ROOT/bin/grappino
ASAN=0; UPDATE=0; KEEP=0; TGROUPS=""

for a in "$@"; do
	case $a in
		--asan) ASAN=1; MG=$ROOT/bin/montegrappa_asan; [ -x $ROOT/bin/grappino_asan ] && GRAPPINO=$ROOT/bin/grappino_asan
			export ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0} ;;		# memory still allocated at exit is not an error here
		--update-reference) UPDATE=1 ;;
		--keep) KEEP=1 ;;
		-h|--help) sed -n '2,30p' "$0"; exit 0 ;;
		*) TGROUPS="$TGROUPS $a" ;;
	esac
done
[ -z "$TGROUPS" ] && TGROUPS="errors regression echeck restart cells tools mpi observables avbmc mpi_multi stempering"

[ -x "$MG" ] || { echo "executable $MG not found: build it first"; exit 1; }

WORK=${MG_TEST_WORKDIR:-$(mktemp -d "${TMPDIR:-/tmp}/mgtests.XXXXXX")}; mkdir -p "$WORK"
NPASS=0; NFAIL=0; FAILED=""

pass() { NPASS=$((NPASS+1)); printf "  PASS  %s\n" "$1"; }
fail() { NFAIL=$((NFAIL+1)); FAILED="$FAILED\n  $1"; printf "  FAIL  %s: %s\n" "$1" "$2"; }

# write a parameter file: par <file> <lines with \n>
par() { printf "$2" > "$1"; }

# run montegrappa in a new directory: mg <dir> <pol> <pot> <par lines> ; returns its exit status
mg() {
	local d=$WORK/$1
	rm -rf "$d"; mkdir -p "$d"
	cp "$DATA/$2" "$DATA/$3" "$d/"
	[ -f "$DATA/polyala.op" ] && cp "$DATA/polyala.op" "$d/"
	par "$d/run.par" "$4"
	( cd "$d" && "$MG" "$2" "$3" run.par > stdout.log 2> stderr.log )
}

# sanitizer reports or a crash in a run directory
sanitizer_ok() {
	! grep -q -E "ERROR: AddressSanitizer|runtime error:" "$1/stderr.log"
}

# the same for a log file of a tool
sanitizer_ok_log() {
	! grep -q -E "ERROR: AddressSanitizer|runtime error:" "$1"
}

# tracked and recomputed energy at the end of a run must agree
final_ok() {
	awk '/^Final:/ { split($2,a,"="); split($3,b,"="); n++; d=a[2]-b[2]; if (d<0) d=-d;
	                 if (d > 1e-6*(1+(b[2]<0?-b[2]:b[2]))) bad=1 }
	     END { exit (n==0 || bad) }' "$1/stderr.log"
}

# numerical comparison of two text files, token by token
same_numbers() {
	awk -v atol=1e-4 -v rtol=1e-6 '
		FNR==NR { a[NR]=$0; na=NR; next }
		{ nb=FNR; if (!(FNR in a)) { bad=1; exit }
		  n1=split(a[FNR],x); n2=split($0,y); if (n1!=n2) { bad=1; exit }
		  for (i=1;i<=n1;i++) {
			if (x[i] ~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/ && y[i] ~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/) {
				d=x[i]-y[i]; if (d<0) d=-d; s=(y[i]<0?-y[i]:y[i]);
				if (d > atol + rtol*s) { bad=1; exit }
			} else if (x[i]!=y[i]) { bad=1; exit }
		  } }
		END { exit (bad || na!=nb) }' "$1" "$2"
}

######################################################################
group_errors() {
	echo "errors"
	mg err_temp polyala.pol polyala.pot "nchains 1\nnstep 10\npivot 1\n"
	if [ $? -ne 0 ] && grep -q "Temp" $WORK/err_temp/stderr.log; then pass "missing Temp"; else fail "missing Temp" "not refused"; fi

	mg err_opminim polyala.pol polyala.pot "nchains 1\nTemp 1\nnstep 10\npivot 1\nop_minim steep\n"
	if [ $? -ne 0 ] && grep -q "op_minim" $WORK/err_opminim/stderr.log; then pass "unknown op_minim"; else fail "unknown op_minim" "not refused"; fi

	mg err_nchains polyala.pol polyala.pot "nchains 2\nTemp 1\nnstep 10\npivot 1\n"
	if [ $? -ne 0 ] && grep -q "chain" $WORK/err_nchains/stderr.log && sanitizer_ok $WORK/err_nchains; then pass "wrong nchains"; else fail "wrong nchains" "not refused"; fi

	mg err_nmul polyala.pol polyala.pot "nchains 1\nTemp 1\nnstep 10\nmovebias 1\n"
	if [ $? -ne 0 ] && grep -q "nmul_local" $WORK/err_nmul/stderr.log; then pass "movebias without nmul_local"; else fail "movebias without nmul_local" "not refused"; fi

	# hydrogen bonds of atoms that are not in the polymer; hydrogen bonds in the pot file without hb
	d=$WORK/err_hbatom; rm -rf $d; mkdir -p $d; cp $DATA/polyala.pol $d/; { cat $DATA/polyala_hb.pot; printf "9999 \ta\t1\n"; } > $d/p.pot
	par $d/run.par "nchains 1\nTemp 1\nnstep 10\nhb\npivot 1\n"
	( cd $d && "$MG" polyala.pol p.pot run.par > stdout.log 2> stderr.log )
	if [ $? -ne 0 ] && grep -q "hydrogen bond of atoms 9999" $d/stderr.log && sanitizer_ok $d; then pass "hydrogen bond of a missing atom"; else fail "hydrogen bond of a missing atom" "not refused"; fi
	mg err_nohb polyala.pol polyala_hb.pot "nchains 1\nTemp 1\nnstep 10\npivot 1\n"
	if [ $? -eq 0 ] && grep -q "hb is not in the par file" $WORK/err_nohb/stderr.log && sanitizer_ok $WORK/err_nohb; then pass "hydrogen bonds without hb ignored"; else fail "hydrogen bonds without hb ignored" "see $WORK/err_nohb"; fi

	d=$WORK/err_allrep; rm -rf $d; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $DATA/fragment.op $d/
	par $d/run.par "nchains 1\nTemp 1\nnstep 10\npivot 1\nop_file fragment.op\nop_minim sample\nop_allreplicas\n"
	( cd $d && "$MG" fragment.pol fragment.pot run.par > stdout.log 2> stderr.log )
	if [ $? -ne 0 ] && grep -q "op_allreplicas needs parallel tempering" $d/stderr.log && sanitizer_ok $d; then pass "op_allreplicas without MPI"; else fail "op_allreplicas without MPI" "not refused"; fi

	local long=$(printf 'x%.0s' $(seq 1 300))
	( cd $WORK && "$MG" "$long.pol" polyala.pot run.par > /dev/null 2> long.log )
	if [ $? -ne 0 ] && grep -q "too long" $WORK/long.log; then pass "file name too long"; else fail "file name too long" "not refused"; fi

	mkdir -p $WORK/err_box; cp $DATA/three.pol $WORK/err_box/
	printf "[ global ]\nboxtype p\nboxsize 3\n\n" | cat - $DATA/homo.pot > $WORK/err_box/small.pot
	par $WORK/err_box/run.par "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1\nnstep 10\nflip 1\n"
	( cd $WORK/err_box && "$MG" three.pol small.pot run.par > /dev/null 2> stderr.log )
	if [ $? -ne 0 ] && grep -q "periodic box must be larger" $WORK/err_box/stderr.log; then pass "periodic box too small"; else fail "periodic box too small" "not refused"; fi

	# the neighbour lists (shell) missed interactions: the keyword is ignored with a warning, the energy stays exact
	mg shell_ignored polyala.pol polyala.pot "nchains 1\nTemp 2.0\nseed 1\nnstep 3000\necheck\nshell\nflip 1\nmflip 1\ncbmc 2\nnprinttrj 100000\nnprinte 100000\nnprintlog 100000\n"
	if [ $? -eq 0 ] && grep -q "no longer used" $WORK/shell_ignored/stderr.log && ! grep -q ECHECK $WORK/shell_ignored/stderr.log && sanitizer_ok $WORK/shell_ignored
	then pass "shell replaced by the cell list"; else fail "shell replaced by the cell list" "energy errors or no warning"; fi

	mkdir -p $WORK/err_ckp; cp $DATA/polyala.pot $WORK/err_ckp/
	par $WORK/err_ckp/run.par "nchains 1\nTemp 1\nnstep 10\npivot 1\n"
	( cd $WORK/err_ckp && "$MG" checkpoint polyala.pot run.par > /dev/null 2> stderr.log )
	if [ $? -ne 0 ] && grep -q "checkpoint" $WORK/err_ckp/stderr.log; then pass "missing checkpoint"; else fail "missing checkpoint" "not refused"; fi

	# wrong lines of the input files must stop the run, not be skipped or misread
	# inerr <name> <pol> <pot> <par lines> <command editing the files in the run directory> <message expected>
	inerr() {
		local d=$WORK/err_in_$(echo "$1" | tr -c 'a-zA-Z0-9\n' _)
		rm -rf $d; mkdir -p $d; cp $DATA/$2 $DATA/$3 $d/; par $d/run.par "$4"
		( cd $d && eval "$5" && "$MG" $2 $3 run.par > stdout.log 2> stderr.log )
		if [ $? -ne 0 ] && grep -q "$6" $d/stderr.log && sanitizer_ok $d; then pass "$1"; else fail "$1" "not refused"; fi
	}
	local P1="nchains 1\nTemp 1\nnstep 10\npivot 1\n"
	inerr "atom type of 5 characters" ca.pol ca.pot "${P1}nosidechain\n" "awk '\$1==3 && \$3==\"CA\" {\$3=\"CALPH\"} {print}' ca.pol > x && mv x ca.pol" "Cannot read this line"
	inerr "missing backbone atom" polyala.pol polyala.pot "$P1" "awk '!(\$1==3 && \$2==5 && \$3==\"N\")' polyala.pol > x && mv x polyala.pol" "without gaps"
	inerr "unknown chapter of the potential" polyala.pol polyala.pot "$P1" "sed 's/^\[ pairs \]/[ pair ]/' polyala.pot > x && mv x polyala.pot" "Unknown chapter"
	inerr "nstep in exponential form" polyala.pol polyala.pot "nchains 1\nTemp 1\nnstep 1e6\npivot 1\n" true "needs a non-negative integer"
	inerr "tabled dihedrals without g_dihbin" polyala.pol polyala.pot "$P1" "printf '\n[ dihedral_weight ]\n1 0.5 0.5 0\n' >> polyala.pot" "g_dihbin"

	# keywords are whole words (nstep_exchange is not nstep) and unknown ones are reported; a move cannot have frequency 0
	mg in_unknown polyala.pol polyala.pot "nchains 1\nTemp 1\nnstep 10\nnstep_exchange 100000000\npivot 1\n"
	if [ $? -eq 0 ] && grep -q 'unknown keyword "nstep_exchange"' $WORK/in_unknown/stderr.log && grep -q "^Final" $WORK/in_unknown/stderr.log
	then pass "unknown keyword reported"; else fail "unknown keyword reported" "no warning, or read as nstep"; fi
	inerr "move with frequency 0" polyala.pol polyala.pot "nchains 1\nTemp 1\nnstep 10\npivot 1\nflip 0\n" true "frequency of a move"

	# a long line with an open bracket is not a keyword (it overflowed the buffer), and keywords may be indented
	mg in_ok polyala.pol polyala.pot "  nchains 1\n\tTemp 1\n nstep 10\npivot 1\n"
	printf '\n[ comments ]\nmade_with_[%0150d\n' 0 >> $WORK/in_ok/polyala.pot
	( cd $WORK/in_ok && "$MG" polyala.pol polyala.pot run.par > stdout.log 2> stderr.log )
	if [ $? -eq 0 ] && sanitizer_ok $WORK/in_ok && grep -q "^Final" $WORK/in_ok/stderr.log; then pass "long bracket line and indented keywords"; else fail "long bracket line and indented keywords" "run failed"; fi
}

######################################################################
# name|pol|pot|parameter lines
REGRESSION_CASES="
ca|ca.pol|ca.pot|nchains 1\nTemp 1.0\nflip 1\npivot 4\nmpivot 1\nnstep 20000\n
polyala|polyala.pol|polyala.pot|nchains 1\nTemp 1.0\nflip 3\npivot 4\nmpivot 1\nsidechain 2\nnstep 20000\n
three|three.pol|homo.pot|nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nflip 1\npivot 5\nmovecom 5\nmoverot 5\ncomcluster 10\nrotcluster 10\nnstep 20000\n
two|two.pol|two_hf.pot|nchains 2\nTemp 2.0\nflip 1\npivot 5\nmovecom 5\nmoverot 5\nsidechain 3\nbackrub 5\nbacksiderub 7\nmflip 7\nlpivot 7\nmovebias 4\nnmul_local 5\nnstep 10000\n
hb|polyala.pol|polyala_hb.pot|nchains 1\nTemp 1.0\nhb\nflip 1\npivot 4\nmpivot 2\nbackrub 5\nmovebias 5\nnmul_local 5\nnstep 10000\n
optim|polyala.pol|polyala.pot|nchains 1\nTemp 1.0\nmpivot 1\npivot 4\nnrun 2\nnstep 60000\nalways_restart\nrecord_native\nop_file polyala.op\nop_minim sample\nop_itermax 200\nop_step 0.2\nop_T 1.0\nop_deltat 5000\nop_wait 10000\nop_rw 3.5\nop_r0 1.0\n
"

group_regression() {
	echo "regression"
	echo "$REGRESSION_CASES" | while IFS="|" read -r name pol pot lines; do
		[ -z "$name" ] && continue
		mg reg_$name $pol $pot "seed 11\nnprinttrj 5000\nnprinte 1000\nnprintlog 100000\n$lines"
		rc=$?
		d=$WORK/reg_$name
		outputs=$(cd $d && ls energy*.ene last*.pol newpot_*.pot 2>/dev/null)
		if [ $UPDATE = 1 ]; then
			mkdir -p $REF/$name; rm -f $REF/$name/*
			for f in $outputs; do cp $d/$f $REF/$name/; done
			echo "  reference of $name updated"
			continue
		fi
		if [ $rc -ne 0 ] || ! sanitizer_ok $d; then echo "FAIL" > $d/result; printf "  FAIL  regression %s: run failed\n" $name; continue; fi
		if ! final_ok $d; then echo "FAIL" > $d/result; printf "  FAIL  regression %s: tracked energy differs from recomputed\n" $name; continue; fi
		res=PASS
		for f in $(cd $REF/$name 2>/dev/null && ls); do
			same_numbers $REF/$name/$f $d/$f || { res="FAIL"; printf "  FAIL  regression %s: %s differs from the reference\n" $name $f; }
		done
		[ -d $REF/$name ] || { res=FAIL; printf "  FAIL  regression %s: no reference\n" $name; }
		echo $res > $d/result
		[ $res = PASS ] && printf "  PASS  regression %s\n" $name
	done
	# the loop runs in a subshell: collect its results
	for r in $WORK/reg_*/result; do
		[ -f $r ] || continue
		if [ "$(cat $r)" = PASS ]; then NPASS=$((NPASS+1)); else NFAIL=$((NFAIL+1)); FAILED="$FAILED\n  regression $(basename $(dirname $r) | sed 's/^reg_//')"; fi
	done
	[ $UPDATE = 1 ] && return
	# progress file: written by default, its last state is the end of the last run; tmginfo 0 switches it off
	if grep -q "^run  *2 of 2" $WORK/reg_optim/mginfo 2>/dev/null && grep -q "^phase  *finished" $WORK/reg_optim/mginfo
	then pass "mginfo at the end"; else fail "mginfo at the end" "$(head -5 $WORK/reg_optim/mginfo 2>&1 | tr '\n' ' ')"; fi
	# H fields belong to the type of the first sidechain atom: a model without sidechain atoms has none
	mg hf_noside ca.pol ca.pot "nchains 1\nTemp 1.0\nseed 1\nnstep 200\nflip 1\npivot 2\nnprinte 100\n"
	printf '\n[ hfields ]\n0 0.05\n1 0.1\n' >> $WORK/hf_noside/ca.pot
	( cd $WORK/hf_noside && "$MG" ca.pol ca.pot run.par > stdout.log 2> stderr.log )
	if [ $? -eq 0 ] && sanitizer_ok $WORK/hf_noside && awk '$6!=0 { bad=1 } END { exit (NR==0 || bad) }' $WORK/hf_noside/energy.ene
	then pass "no H fields without sidechain atoms"; else fail "no H fields without sidechain atoms" "$(tail -1 $WORK/hf_noside/energy.ene)"; fi
	mg mginfo_off ca.pol ca.pot "nchains 1\nTemp 1.0\npivot 1\nnstep 1000\ntmginfo 0\n"
	if [ $? -eq 0 ] && [ ! -e $WORK/mginfo_off/mginfo ]; then pass "tmginfo 0"; else fail "tmginfo 0" "mginfo written or run failed"; fi
}

######################################################################
MOVES="flip pivot mpivot sidechain lpivot mflip movecom movebias moverot comcluster rotcluster backrub backsiderub cbmc"

# system|pol|pot|header
ECHECK_SYSTEMS="
polyala|polyala.pol|polyala.pot|nchains 1\nTemp 2.0\n
angles|polyala.pol|polyala_ang.pot|nchains 1\nTemp 2.0\n
hbonds|polyala.pol|polyala_hb.pot|nchains 1\nTemp 1.0\nhb\n
three|three.pol|homo.pot|nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.5\n
two|two.pol|two_hf.pot|nchains 2\nTemp 2.0\n
three_pbc|three.pol|homo_pbc.pot|nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.5\n
two_pbc|two.pol|two_hf_pbc.pot|nchains 2\nTemp 2.0\n
"

group_echeck() {
	echo "echeck (every move type, also with the cell list forced on)"
	local sys pol pot hdr mv cells extra n bad
	for cells in -1 1; do
		echo "$ECHECK_SYSTEMS" | while IFS="|" read -r sys pol pot hdr; do
			[ -z "$sys" ] && continue
			n=0; bad=""
			for mv in $MOVES; do
				extra="flip 2\n$mv 1\n"; [ $mv = flip ] && extra="flip 1\n"
				mg ec_${sys}_$mv $pol $pot "${hdr}seed 42\nnstep 1500\ncells $cells\necheck\nnmul_local 4\nnprinttrj 100000\nnprinte 100000\nnprintlog 100000\n$extra"
				rc=$?; d=$WORK/ec_${sys}_$mv
				if [ $rc -ne 0 ] || grep -q ECHECK $d/stderr.log || ! sanitizer_ok $d; then bad="$bad $mv"; fi
			done
			if [ -z "$bad" ]; then echo PASS; else echo "FAIL $sys cells=$cells:$bad"; fi > $WORK/ec_result_${sys}_$cells
		done
	done
	# 40 chains (the limit used to be 25), whole-chain and cluster moves only
	for pot in homo.pot homo_pbc70.pot; do
		mg ec_many_$pot many.pol $pot "nchains 40\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nseed 3\nnstep 3000\necheck\nflip 1\npivot 5\nmovecom 5\nmoverot 5\ncomcluster 3\nrotcluster 3\nnprinttrj 100000\nnprinte 100000\nnprintlog 100000\n"
		if [ $? -eq 0 ] && ! grep -q ECHECK $WORK/ec_many_$pot/stderr.log && sanitizer_ok $WORK/ec_many_$pot; then echo PASS; else echo "FAIL many: cluster moves"; fi > $WORK/ec_result_many_40chains_${pot%.pot}
	done
	# a cluster that spans more than half a periodic box, with H fields: its rotation changes the images of its
	# pairs (the pairs between its chains were counted twice, and the H fields not at all: the energy drifted)
	mg ec_cluster_pbc two.pol two_hf_pbc.pot "nchains 2\nTemp 1.0\nseed 1\nnstep 5000\necheck\nsidechain 1\nflip 1\npivot 2\nmovecom 2\nmoverot 2\ncomcluster 3\nrotcluster 3\nnprinttrj 100000\nnprinte 100000\nnprintlog 100000\n"
	if [ $? -eq 0 ] && ! grep -q ECHECK $WORK/ec_cluster_pbc/stderr.log && sanitizer_ok $WORK/ec_cluster_pbc; then echo PASS; else echo "FAIL two: cluster in a periodic box"; fi > $WORK/ec_result_cluster_wide_pbc
	for r in $WORK/ec_result_*; do
		name=$(basename $r | sed 's/^ec_result_//')
		if [ "$(cat $r)" = PASS ]; then pass "echeck $name"; else fail "echeck $name" "$(cat $r | sed 's/^FAIL [^:]*://')"; fi
	done
}

######################################################################
# a run interrupted at its checkpoint and restarted must give identical files
restart_case() {
	local name=$1 pol=$2 pot=$3 lines=$4
	mg rst_$name $pol $pot "seed 5\nnstep 4000\nncheckpoint 3000\nnprinte 200\nnprintobs 200\nnprinttrj 1000\nnprintlog 100000\n$lines"
	local a=$WORK/rst_$name b=$WORK/rst_${name}_b
	rm -rf $b; cp -r $a $b
	awk '$1<3000' $a/energy.ene > $b/energy.ene
	awk '/^#/ || $1<3000' $a/obs.dat > $b/obs.dat
	local trj=traj.pdb
	if [ -f $a/traj.dcd ]; then
		# 3 frames and part of the 4th, cut by the interruption (header of 276 bytes, frames of equal size)
		trj=traj.dcd
		local size=$(wc -c < $a/traj.dcd) nset=$(od -A n -t d4 -j 8 -N 4 $a/traj.dcd | tr -d ' ')
		head -c $(( 276 + 3*(size-276)/nset + 100 )) $a/traj.dcd > $b/traj.dcd
	else
		awk '{print} /^ENDMDL/{n++; if(n==3) exit}' $a/traj.pdb > $b/traj.pdb
	fi
	rm -f $b/last.pol
	( cd $b && "$MG" checkpoint $pot run.par > stdout.log 2> stderr.log )
	local res=ok f
	for f in energy.ene $trj last.pol obs.dat; do cmp -s $a/$f $b/$f || res="$f differs"; done
	sanitizer_ok $b || res="sanitizer report"
	if [ "$res" = ok ]; then pass "restart $name"; else fail "restart $name" "$res"; fi
}

# restart from the last checkpoint of a whole run, taken in the middle of its last
# iteration: the restart cuts every output file back to it, and must write them
# again identical (also the potential optimized in the earlier iterations, the frames
# recorded for the optimization and the state of simulated tempering)
# restart_full_case <name> <executable> <pol> <pot> <other data files> <parameter lines>
restart_full_case() {
	local name=$1 exe=$2 pol=$3 pot=$4 extra=$5 lines=$6
	local a=$WORK/rstf_$name b=$WORK/rstf_${name}_b f res=ok
	rm -rf $a; mkdir -p $a
	for f in $pol $pot $extra; do cp $DATA/$f $a/; done
	par $a/run.par "$lines"
	if ! ( cd $a && "$exe" $pol $pot run.par > stdout.log 2> stderr.log ); then fail "restart $name" "run failed"; return; fi
	rm -rf $b; cp -r $a $b
	( cd $b && "$exe" checkpoint $pot run.par > stdout.log 2> stderr.log ) || res="restart failed"
	grep -q "Restart from checkpoint.dat at run $7" $b/stderr.log || res="checkpoint not in run $7"
	for f in $(cd $a && ls | grep -v -e '^checkpoint' -e '\.log$' -e '^mginfo$'); do
		cmp -s $a/$f $b/$f || res="$f differs"
	done
	sanitizer_ok $b || res="sanitizer report"
	if [ "$res" = ok ]; then pass "restart $name"; else fail "restart $name" "$res"; fi
}

group_restart() {
	echo "restart"
	restart_full_case optim "$MG" polyala.pol polyala.pot polyala.op "nchains 1\nTemp 1.0\nmpivot 1\npivot 4\nnrun 2\nnstep 60000\nalways_restart\nrecord_native\nop_file polyala.op\nop_minim sample\nop_itermax 200\nop_step 0.2\nop_T 1.0\nop_deltat 5000\nop_wait 10000\nop_rw 3.5\nop_r0 1.0\nseed 3\nncheckpoint 25000\nnprinte 1000\nnprinttrj 5000\n" "1, step 50000"
	restart_case polyala polyala.pol polyala.pot "nchains 1\nTemp 1.0\nmpivot 1\npivot 4\nsidechain 2\nflip 3\nmovebias 5\nnmul_local 5\n"
	restart_case three three.pol homo.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nflip 1\npivot 5\ncomcluster 5\nrotcluster 5\nmovecom 7\nmoverot 7\n"
	restart_case two two.pol two_hf.pot "nchains 2\nTemp 2.0\nflip 1\npivot 5\nmovecom 5\nmoverot 5\nsidechain 3\nbackrub 5\nmflip 7\nlpivot 7\nmovebias 4\nnmul_local 5\n"
	restart_case three_pbc three.pol homo_pbc.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nflip 1\npivot 5\ncomcluster 5\nrotcluster 5\nmovecom 7\nmoverot 7\n"
	restart_case two_dcd two.pol two_hf_pbc.pot "nchains 2\nTemp 2.0\nflip 1\npivot 5\nmovecom 5\nmoverot 5\nsidechain 3\nbackrub 5\ntrjformat dcd\n"
}

######################################################################
cells_case() {
	local name=$1 pol=$2 pot=$3 lines=$4 c
	for c in 0 1; do
		mg cells_${name}_$c $pol $pot "seed 3\nnprinttrj 10000\nnprinte 500\nnprintlog 100000\ncells $c\n$lines"
	done
	if cmp -s $WORK/cells_${name}_0/energy.ene $WORK/cells_${name}_1/energy.ene && cmp -s $WORK/cells_${name}_0/last.pol $WORK/cells_${name}_1/last.pol \
		&& final_ok $WORK/cells_${name}_1 && sanitizer_ok $WORK/cells_${name}_1
	then pass "cells $name"; else fail "cells $name" "trajectories differ"; fi
}

group_cells() {
	echo "cells"
	cells_case chain1100 chain1100.pol chain1100.pot "nchains 1\nnstep 5000\nTemp 1.0\nflip 1\npivot 2\nnosidechain\nnodihpot\nnoangpot\nnohfields\n"
	cells_case three three.pol homo.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nnstep 20000\nflip 1\npivot 5\ncomcluster 5\nrotcluster 5\nmovecom 7\nmoverot 7\n"
	cells_case two two.pol two_hf.pot "nchains 2\nTemp 2.0\nnstep 5000\nflip 1\npivot 5\nmovecom 5\nmoverot 5\nsidechain 3\nbackrub 5\nmflip 7\nmovebias 4\nnmul_local 5\n"
	cells_case many_pbc many.pol homo_pbc70.pot "nchains 40\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nnstep 5000\nflip 1\npivot 5\nmovecom 5\nmoverot 5\ncomcluster 3\nrotcluster 3\n"
	cells_case two_pbc two.pol two_hf_pbc.pot "nchains 2\nTemp 2.0\nnstep 5000\nflip 1\npivot 5\nmovecom 5\nmoverot 5\nsidechain 3\nbackrub 5\nmflip 7\nmovebias 4\nnmul_local 5\n"
}

######################################################################
group_tools() {
	echo "tools"
	local d=$WORK/grappino
	if [ -x $GRAPPINO ]; then
		mkdir -p $d; cp $ROOT/tutorial/tutorial_1/1YPC.pdb $ROOT/tutorial/tutorial_1/1YPC-CA.in $d/
		( cd $d && $GRAPPINO 1YPC-CA.in > g.log 2>&1 )
		if cmp -s $d/1YPC-CA.pol $DATA/ca.pol && cmp -s $d/1YPC-CA.pot $DATA/ca.pot; then pass "grappino (tutorial 1)"; else fail "grappino (tutorial 1)" "output differs from tests/data/ca.*"; fi
	else
		echo "  SKIP  grappino not built"
	fi
	if [ -x $GRAPPINO ]; then
		# use_nativedist: every native pair must be inside its own well (with k_native_r 1 rounding left most of them out),
		# so the energy of the native structure is the number of contacts
		d=$WORK/grappino_nativedist; mkdir -p $d; cp $ROOT/tutorial/tutorial_1/1YPC.pdb $d/
		printf "pdbfile 1YPC.pdb\nbackbone_atoms 1 CA\nnosidechain\natomtypes go\nimin 4\npotential go\nr_hardcore 3.0\nr_native 6\ngo-energy -1.0\nuse_nativedist\ndebug 1\npolfile m.pol\npotfile m.pot\n" > $d/g.in
		par $d/run.par "nchains 1\nnosidechain\nTemp 1\nseed 1\nnstep 1\npivot 1\nnprinte 1\n"
		( cd $d && $GRAPPINO g.in > g.log 2>&1 && "$MG" m.pol m.pot run.par > stdout.log 2> stderr.log )
		local nc=$(sed -n 's/^Found \([0-9]*\) Go contacts.*/\1/p' $d/g.log | head -1)
		if [ -n "$nc" ] && [ "$nc" -gt 0 ] && awk -v n=$nc 'NR==1 { exit ($3 != -n) }' $d/energy.ene; then pass "grappino use_nativedist"
		else fail "grappino use_nativedist" "contacts=$nc, native energy $(head -1 $d/energy.ene 2>/dev/null | cut -f3)"; fi

		# TER separates chains that have the same (or no) chain letter
		d=$WORK/grappino_ter; mkdir -p $d
		awk '/^ATOM/ && substr($0,23,4)+0<=20 { l=$0; print substr(l,1,21) " " substr(l,23) }' $ROOT/tutorial/tutorial_1/1YPC.pdb > $d/a.pdb
		( cat $d/a.pdb; echo TER; awk '{ printf "%s%8.3f%s\n", substr($0,1,30), substr($0,31,8)+60, substr($0,39) }' $d/a.pdb; echo TER; echo END ) > $d/two.pdb
		printf "pdbfile two.pdb\nbackbone_atoms 1 CA\nnosidechain\natomtypes go\nimin 4\npotential go\nr_hardcore 3.0\nr_native 6\ngo-energy -1.0\ndebug 1\npolfile m.pol\npotfile m.pot\n" > $d/g.in
		( cd $d && $GRAPPINO g.in > g.log 2>&1 )
		if grep -q "in 2 chains" $d/g.log && sanitizer_ok_log $d/g.log; then pass "grappino TER splits chains"; else fail "grappino TER splits chains" "$(grep -m1 'chains' $d/g.log)"; fi

		# sidescratch on a pdb with a truncated sidechain (MET 59 of 1YPC): the missing atoms come from the library
		# (it stopped), and the O of the pdb stays on C (it was lost)
		d=$WORK/grappino_scratch_missing; mkdir -p $d; cp $ROOT/tutorial/tutorial_1/1YPC.pdb $d/
		printf "pdbfile 1YPC.pdb\nrotamers\nrotfile $ROOT/lib/rotamers.lib\nsidescratch\natomtypes go\nbackbone_atoms 3 N CA C\nimin 3\npotential go\nr_hardcore 1.0\nr_native 3.0\ngo-energy -1\npolfile h.pol\npotfile h.pot\n" > $d/g.in
		( cd $d && $GRAPPINO g.in > g.log 2>&1 )
		if [ $? -eq 0 ] && grep -q "3 sidechain atoms missing in the pdb" $d/g.log && [ "$(grep -c ' O ' $d/h.pol)" = 64 ] && sanitizer_ok_log $d/g.log
		then pass "grappino sidescratch: missing atoms, O kept"; else fail "grappino sidescratch: missing atoms, O kept" "see $d"; fi
		# the library rotamers of this protein do not fit: the overlaps are reported, the same that montegrappa finds
		if grep -q "WARNING: 2 pairs of atoms of the structure are within their hard core" $d/g.log
		then pass "grappino reports the overlaps of the structure"; else fail "grappino reports the overlaps of the structure" "see $d/g.log"; fi

		# hydrogens of the pdb kept as atoms (TYR has 16 atoms on CA: NSIDEMAX was 15); not with the rotamer library
		d=$WORK/grappino_hydrogens; mkdir -p $d; cp $DATA/ttr_protofilament.pdb $d/
		printf "pdbfile ttr_protofilament.pdb\nhydrogens\natomtypes go_homo\nbackbone_atoms 3 N CA C\nimin 4\nr_hardcore 1.0\nr_native 3.0\npotential go\ngo-energy -0.2\npolfile ttr.pol\npotfile ttr.pot\n" > $d/g.in
		( cd $d && $GRAPPINO g.in > g.log 2>&1 )
		par $d/run.par "nchains 16\nseed 1\nnstep 300\nTemp 0.5\nflip 2\npivot 1\necheck\nnprinttrj 1000\nnprinte 100\nnprintlog 1000\n"
		( cd $d && "$MG" ttr.pol ttr.pot run.par > o.log 2> e.log )
		if [ $? -eq 0 ] && grep -q "Read 2752 atoms" $d/g.log && grep -q "^Final" $d/e.log && ! grep -q ECHECK $d/e.log
		then pass "grappino hydrogens"; else fail "grappino hydrogens" "see $d"; fi
		printf "rotamers\nrotfile $ROOT/lib/rotamers.lib\n" >> $d/g.in
		( cd $d && $GRAPPINO g.in > g2.log 2>&1 )
		if [ $? -ne 0 ] && grep -q "hydrogens cannot be used with rotamers" $d/g2.log; then pass "grappino refuses hydrogens with rotamers"; else fail "grappino refuses hydrogens with rotamers" "see $d/g2.log"; fi

		# with imin 0 the native pairs are those that the simulation evaluates (not within a residue, not bonded):
		# the energy of the native structure is minus their number
		d=$WORK/grappino_imin0; mkdir -p $d; cp $ROOT/tutorial/tutorial_3/hairpin.pdb $d/
		printf "pdbfile hairpin.pdb\natomtypes go\nbackbone_atoms 3 N CA C\nimin 0\npotential go\nr_hardcore 0.5\nr_native 3.0\ngo-energy -1\npolfile h.pol\npotfile h.pot\n" > $d/h.in
		( cd $d && $GRAPPINO h.in > g.log 2>&1 )
		par $d/run.par "nchains 1\nseed 3\nnstep 1\nTemp 1.0\nflip 1000\nnprinttrj 100000\nnprinte 1\nnprintlog 100000\n"
		( cd $d && "$MG" h.pol h.pot run.par > o.log 2> e.log )
		np=$(awk '/pairs/{f=1;next} /^\[/{f=0} f&&NF>=4' $d/h.pot | wc -l | tr -d ' ')
		if [ "$np" -gt 0 ] && grep -q "Polymer energy=-$np.000000" $d/e.log; then pass "grappino imin 0: native pairs as in the simulation"; else fail "grappino imin 0: native pairs as in the simulation" "$np pairs, $(grep -m1 'Polymer energy' $d/e.log)"; fi

		# negative residue numbers with the rotamer library (they indexed an array): same potential as with positive ones
		d=$WORK/grappino_negative; mkdir -p $d/a $d/b; cp $ROOT/tutorial/tutorial_3/hairpin.pdb $d/a/
		awk '/^ATOM/{ printf "%s%4d%s\n", substr($0,1,22), substr($0,23,4)-45, substr($0,27); next } {print}' $d/a/hairpin.pdb > $d/b/hairpin.pdb
		printf "pdbfile hairpin.pdb\nrotamers\nrotfile $ROOT/lib/rotamers.lib\npdb_rot\natomtypes $ROOT/lib/atomtypes.1.lib\nbackbone_atoms 3 N CA C\nimin 3\npotential go\nr_hardcore 1.0\nr_native 3.0\ngo-energy -1.5\npolfile h.pol\npotfile h.pot\n" > $d/a/h.in; cp $d/a/h.in $d/b/
		( cd $d/a && $GRAPPINO h.in > g.log 2>&1 ); ( cd $d/b && $GRAPPINO h.in > g.log 2>&1 )
		if [ $? -eq 0 ] && [ -s $d/b/h.pot ] && cmp -s $d/a/h.pot $d/b/h.pot && sanitizer_ok_log $d/b/g.log; then pass "grappino negative residue numbers"; else fail "grappino negative residue numbers" "see $d"; fi

		# missing residues and HETATM in a chain are reported
		d=$WORK/grappino_gaps; mkdir -p $d
		awk '/^ATOM/ && substr($0,23,4)+0==47 {next} /^ATOM/ && substr($0,23,4)+0==50 {sub(/^ATOM  /,"HETATM")} {print}' $ROOT/tutorial/tutorial_3/hairpin.pdb > $d/hairpin.pdb
		printf "pdbfile hairpin.pdb\natomtypes go\nbackbone_atoms 3 N CA C\nimin 3\npotential go\nr_hardcore 0.5\nr_native 3.0\ngo-energy -1\npolfile h.pol\npotfile h.pot\n" > $d/h.in
		( cd $d && $GRAPPINO h.in > g.log 2>&1 )
		if grep -q "WARNING: 2 breaks in the numbering" $d/g.log && grep -q "HETATM atoms (not water) are not read" $d/g.log; then pass "grappino warns of missing residues and HETATM"; else fail "grappino warns of missing residues and HETATM" "see $d/g.log"; fi
	fi
	if [ -x $ROOT/bin/mhistogram ]; then
		# the order of the files in the input must not matter (the temperatures were given to the wrong histograms
		# unless the list was sorted or reversed)
		d=$WORK/mhisto; mkdir -p $d/a $d/b; cp $ROOT/tutorial/tutorial_3/results/energy_cut[0-7].ene $d/a/; cp $d/a/*.ene $d/b/
		printf "outfile results.dat\nntemp 8\nfiles\nenergy_cut0.ene 0.4 2\nenergy_cut1.ene 0.6 2\nenergy_cut2.ene 0.8 2\nenergy_cut3.ene 1.0 2\nenergy_cut4.ene 1.2 2\nenergy_cut5.ene 1.4 2\nenergy_cut6.ene 1.6 2\nenergy_cut7.ene 1.8 2\nnohisto\ntmin 0.4\ntbin 0.014\nntbin 100\n" > $d/a/m.in
		printf "outfile results.dat\nntemp 8\nfiles\nenergy_cut3.ene 1.0 2\nenergy_cut0.ene 0.4 2\nenergy_cut6.ene 1.6 2\nenergy_cut1.ene 0.6 2\nenergy_cut7.ene 1.8 2\nenergy_cut4.ene 1.2 2\nenergy_cut2.ene 0.8 2\nenergy_cut5.ene 1.4 2\nnohisto\ntmin 0.4\ntbin 0.014\nntbin 100\n" > $d/b/m.in
		( cd $d/a && $ROOT/bin/mhistogram m.in > log 2>&1 ); ( cd $d/b && $ROOT/bin/mhistogram m.in > log 2>&1 )
		if [ -s $d/a/results.dat ] && same_numbers $d/a/results.dat $d/b/results.dat; then pass "mhistogram: order of the files"; else fail "mhistogram: order of the files" "results differ (see $d)"; fi

		# file names beginning with a digit (the name of the next file was read as the second column), no tmin
		# (the first line was at T=0, all nan), threshold on the normalized histogram (it was on the counts)
		d=$WORK/mhisto2; mkdir -p $d; for i in 0 1 2 3; do cp $ROOT/tutorial/tutorial_3/results/energy_cut$i.ene $d/${i}cut.ene; done
		printf "outfile r.dat\nntemp 4\nfiles\n0cut.ene 0.4 2\n1cut.ene 0.6 2\n2cut.ene 0.8 2\n3cut.ene 1.0 2\nnohisto\nthreshold 0.001\ntbin 0.2\nntbin 6\n" > $d/m.in
		( cd $d && $ROOT/bin/mhistogram m.in > log 2>&1 )
		if [ $? -eq 0 ] && [ "$(grep -vc '^#' $d/r.dat)" = 5 ] && ! grep -qi nan $d/r.dat && awk '!/^#/{ if ($1<=0) bad=1 } END{ exit bad }' $d/r.dat
		then pass "mhistogram: file names, default tmin, threshold"; else fail "mhistogram: file names, default tmin, threshold" "see $d"; fi
		sed 's/threshold 0.001/threshold 1000/' $d/m.in > $d/bad.in
		( cd $d && $ROOT/bin/mhistogram bad.in > bad.log 2>&1 )
		if [ $? -ne 0 ] && grep -q "threshold is a probability" $d/bad.log; then pass "mhistogram: threshold must be a probability"; else fail "mhistogram: threshold must be a probability" "see $d/bad.log"; fi

		# the built-in test with a bin other than 1 (the energies were written with ebin and the histograms made with 1):
		# the averages from the density of states are the exact ones that the test prints
		d=$WORK/mhisto_test; mkdir -p $d
		printf "ntemp 4\nebin 0.5\nfiles\nx0 8 1 2\nx1 12 1 2\nx2 18 1 2\nx3 30 1 2\ntest\noutfile out.dat\ntmin 6\ntbin 6\nntbin 5\n" > $d/m.in
		( cd $d && $ROOT/bin/mhistogram m.in > exact.dat 2> log )
		if [ $? -eq 0 ] && awk 'NR==FNR { if ($1+0>0) ex[$1+0]=$2; next } !/^#/ && (($1+0) in ex) { n++; x=$2-ex[$1+0]; if (x<0) x=-x; if (x>1e-3) bad=1 } END{ exit (bad || n!=3) }' $d/exact.dat $d/out.dat
		then pass "mhistogram: test mode with ebin"; else fail "mhistogram: test mode with ebin" "see $d"; fi
	else
		echo "  SKIP  mhistogram not built"
	fi
	if [ -x $GRAPPINO ]; then
		# Go model of identical chains: the 16 chains of the TTR(105-115) protofilament share their atom types
		d=$WORK/grappino_homo; mkdir -p $d; cp $DATA/ttr_protofilament.pdb $d/
		printf "pdbfile ttr_protofilament.pdb\nbackbone_atoms 1 CA\nnosidechain\natomtypes go_homo\nimin 4\npotential go\nr_hardcore 4.0\nr_native 7.5\ngo-energy -1.0\ndebug 1\npolfile ttr.pol\npotfile ttr.pot\n" > $d/ttr.in
		( cd $d && $GRAPPINO ttr.in > g.log 2>&1 )
		if grep -q "Found 32 Go contacts" $d/g.log && [ "$(awk '$1~/^[0-9]+$/ && NF==11 {print $4}' $d/ttr.pol | sort -u | wc -l)" -eq 11 ] && [ "$(awk '$1~/^[0-9]+$/ && NF==11' $d/ttr.pol | wc -l)" -eq 176 ]
		then pass "grappino go_homo (TTR protofilament)"; else fail "grappino go_homo (TTR protofilament)" "wrong contacts or types"; fi

		# all-atom model with rotamers of 16 chains numbered alike, then sidechain moves on it
		d=$WORK/grappino_aa; mkdir -p $d; cp $DATA/ttr_protofilament.pdb $d/
		printf "pdbfile ttr_protofilament.pdb\nrotamers\nrotfile $ROOT/lib/rotamers.lib\npdb_rot\natomtypes go_homo\nbackbone_atoms 3 N CA C\nlocked_atoms N\nimin 4\nr_hardcore 2.0\nr_native 4.5\npotential go\ngo-energy -0.2\ngo_dihedrals\ne_dih1 1.2\ne_dih3 0.4\ndebug 1\npolfile ttr.pol\npotfile ttr.pot\n" > $d/ttr.in
		( cd $d && $GRAPPINO ttr.in > g.log 2>&1 )
		par $d/run.par "nchains 16\nseed 1\nnstep 300\nTemp 0.5\nsidechain 1\nflip 2\necheck\nnprinttrj 1000\nnprinte 1000\nnprintlog 1000\n"
		( cd $d && "$MG" ttr.pol ttr.pot run.par > o.log 2> e.log )
		if [ $? -eq 0 ] && grep -q "Found 344 Go contacts" $d/g.log && ! grep -q ECHECK $d/e.log && ! grep -q "WARNING: overlap" $d/e.log
		then pass "grappino all-atom rotamers, 16 chains"; else fail "grappino all-atom rotamers, 16 chains" "see $d"; fi

		# rotamers of a protein with glycines (not in the library): with the pdb rotamer and the CB of the pdb
		# (default), with library rotamers only and the pseudo-CB (cb_pdb 0), and sidechains built from scratch;
		# montegrappa runs on all of them with consistent energies
		for kind in pdb_rot lib scratch; do
			d=$WORK/grappino_rot_$kind; mkdir -p $d; cp $ROOT/tutorial/tutorial_3/hairpin.pdb $d/
			case $kind in pdb_rot) extra="pdb_rot\n" ;; lib) extra="cb_pdb 0\n" ;; scratch) extra="sidescratch\n" ;; esac
			printf "pdbfile hairpin.pdb\nrotamers\nrotfile $ROOT/lib/rotamers.lib\n${extra}atomtypes $ROOT/lib/atomtypes.1.lib\nbackbone_atoms 3 N CA C\nimin 3\npotential go\nr_hardcore 1.0\nr_native 3.0\ngo-energy -1.5\npolfile h.pol\npotfile h.pot\n" > $d/h.in
			( cd $d && $GRAPPINO h.in > g.log 2>&1 ) && \
			par $d/run.par "nchains 1\nseed 3\nnstep 3000\nTemp 1.0\nflip 1\npivot 1\nsidechain 2\nbackrub 1\nmovebias 1\nnmul_local 5\necheck\nnprinttrj 100000\nnprinte 1000\nnprintlog 100000\n" && \
			( cd $d && "$MG" h.pol h.pot run.par > o.log 2> e.log ) && grep -q "^Final" $d/e.log && ! grep -q ECHECK $d/e.log && \
			if [ $kind = lib ]; then grep -q "pseudo-CB" $d/g.log; else ! grep -q "pseudo-CB" $d/g.log; fi
			if [ $? -eq 0 ]; then pass "grappino rotamers with glycines ($kind)"; else fail "grappino rotamers with glycines ($kind)" "see $d"; fi
		done

		# backbone hydrogen bonds (amide H built on N) with the reduced types and a pair potential from a
		# file, statistical dihedrals from tables (phi on CA but not of proline, psi on C: 21 per chain);
		# montegrappa with hb and the dihedral tables on it is consistent
		d=$WORK/grappino_hb; mkdir -p $d; cp $DATA/ttr_protofilament.pdb $DATA/pairs_small.dat $DATA/dihedrals_small.dat $d/
		printf "pdbfile ttr_protofilament.pdb\nrotamers\nrotfile $ROOT/lib/rotamers.lib\npdb_rot\natomtypes $ROOT/lib/atomtypes.reduced.lib\nbackbone_atoms 3 N CA C\nlocked_atoms N\nimin 6\nr_hardcore 1.5\npotential pairs\npairsfile pairs_small.dat\nhb_backbone\ndihfile dihedrals_small.dat\npolfile h.pol\npotfile h.pot\n" > $d/h.in
		( cd $d && $GRAPPINO h.in > g.log 2>&1 )
		par $d/run.par "nchains 16\nseed 2\nnstep 300\nTemp 0.5\nhb\nflip 2\npivot 1\nsidechain 1\nbackrub 2\necheck\nnprinttrj 1000\nnprinte 1000\nnprintlog 1000\n"
		( cd $d && "$MG" h.pol h.pot run.par > o.log 2> e.log )
		if [ $? -eq 0 ] && grep -q "Added 144 amide hydrogens" $d/g.log && grep -q "144 donors, 176 acceptors" $d/g.log && \
		   [ "$(awk '/hydrogen_bonds/{f=1;next} /^\[/{f=0} f && NF==3' $d/h.pot | wc -l)" -eq 320 ] && ! grep -q ECHECK $d/e.log && ! grep -q "WARNING: overlap" $d/e.log && \
		   grep -q "Read 13 bins of dihedral tables" $d/g.log && [ "$(awk '/dihedral_weight/{f=1;next} /^\[/{f=0} f && NF==4' $d/h.pot | wc -l)" -eq 336 ] && \
		   awk 'NR==1 && $5>1 {ok=1} END{exit !ok}' $d/energy.ene
		then pass "grappino backbone hydrogen bonds, reduced types, pairs and dihedrals from files"; else fail "grappino backbone hydrogen bonds, reduced types, pairs and dihedrals from files" "see $d"; fi

		# splice written as given; CB of a CACB model of many chains taken from its own chain;
		# only the first model of a multi-model pdb
		d=$WORK/grappino_misc; mkdir -p $d
		awk '/^ATOM/' $DATA/ttr_protofilament.pdb > $d/one.pdb
		{ echo "MODEL        1"; cat $d/one.pdb; echo "ENDMDL"; echo "MODEL        2"; cat $d/one.pdb; echo "ENDMDL"; } > $d/two_models.pdb
		printf "pdbfile two_models.pdb\nmodel CACB\nbackbone_atoms 2 CA CB\nnosidechain\natomtypes go\nimin 4\npotential go\nr_hardcore 3.0\nr_native 6.5\ngo-energy -1.0\nsplice 0.7 0.5\npolfile m.pol\npotfile m.pot\n" > $d/m.in
		( cd $d && $GRAPPINO m.in > g.log 2>&1 )
		cb_pdb=$(awk '/^ATOM/ && substr($0,13,4)==" CB " && substr($0,22,1)=="P" && substr($0,23,4)+0==2 {printf "%.3f %.3f %.3f", substr($0,31,8), substr($0,39,8), substr($0,47,8)}' $d/one.pdb)
		cb_pol=$(awk '$1~/^[0-9]+$/ && NF==11 && $3=="CB" && $6==2 && $7==15 {printf "%.3f %.3f %.3f", $8, $9, $10}' $d/m.pol)
		if grep -q "in 16 chains" $d/g.log && grep -q "^splice 0.700000 0.500000" $d/m.pot && [ -n "$cb_pdb" ] && [ "$cb_pdb" = "$cb_pol" ]
		then pass "grappino splice, CACB of many chains, multi-model pdb"; else fail "grappino splice, CACB of many chains, multi-model pdb" "see $d (CB pdb '$cb_pdb', pol '$cb_pol')"; fi

		# models with a bead at the centroid of the heavy atoms of each sidechain (BackSC, CASC): one bead for each of
		# the 176 residues, bound to its CA whatever the distance (up to 3.8 A for a tyrosine), at the centroid of the
		# pdb (the hydrogens of the pdb do not count); montegrappa is consistent on it; an unknown model is an error
		d=$WORK/grappino_sc; mkdir -p $d; cp $DATA/ttr_protofilament.pdb $d/
		printf "pdbfile ttr_protofilament.pdb\nmodel BackSC\nbackbone_atoms 3 N CA C\nlocked_atoms N\natomtypes go\nimin 8\npotential go\nr_hardcore 2.0\nr_native 6.5\ngo-energy -1.0\npolfile s.pol\npotfile s.pot\n" > $d/s.in
		sed -e 's/BackSC/CASC/' -e 's/backbone_atoms 3 N CA C/backbone_atoms 1 CA/' -e '/locked_atoms/d' -e 's/imin 8/imin 3/' -e 's/s\.po/c.po/g' $d/s.in > $d/c.in
		sed -e 's/BackSC/BackSc/' $d/s.in > $d/x.in
		( cd $d && $GRAPPINO s.in > g.log 2>&1 && $GRAPPINO c.in > gc.log 2>&1; $GRAPPINO x.in > gx.log 2>&1; $ROOT/bin/mgp2pdb -i s.pol -o s.pdb > m.log 2>&1 )
		par $d/run.par "nchains 16\nseed 2\nnstep 2000\nTemp 0.5\nflip 2\npivot 1\nmovecom 1\necheck\nnprinttrj 1000\nnprinte 1000\nnprintlog 1000\n"
		( cd $d && "$MG" s.pol s.pot run.par > o.log 2> e.log; "$MG" c.pol c.pot run.par > oc.log 2> ec.log )
		sc_pdb=$(awk '/^ATOM/ { k=substr($0,22,5); if (k0=="") k0=k; if (k!=k0) exit; a=substr($0,13,4); gsub(/ /,"",a);
			if (a=="N"||a=="CA"||a=="C"||a=="O"||a=="OXT"||a~/^[0-9]?H/) next; x+=substr($0,31,8); y+=substr($0,39,8); z+=substr($0,47,8); n++ }
			END { printf "%.2f %.2f %.2f", x/n, y/n, z/n }' $d/ttr_protofilament.pdb)
		sc_pol=$(awk '/^ATOM/ && substr($0,13,4)==" SC " {printf "%.2f %.2f %.2f", substr($0,31,8), substr($0,39,8), substr($0,47,8); exit}' $d/s.pdb)
		rmax=$(awk '/rotamers/{f=1;next} /^\[/{f=0} f && NF>5 && $(NF-4)=="SC" && $NF>m {m=$NF} END{printf "%.1f", m}' $d/s.pol)
		if [ "$(awk '/rotamers/{f=1;next} /^\[/{f=0} f && NF>5 && $(NF-4)=="SC"' $d/s.pol | wc -l)" -eq 176 ] && [ "$(awk '/rotamers/{f=1;next} /^\[/{f=0} f && NF>5 && $(NF-4)=="SC"' $d/c.pol | wc -l)" -eq 176 ] && \
		   [ -n "$sc_pdb" ] && [ "$sc_pdb" = "$sc_pol" ] && [ "$rmax" = "3.8" ] && grep -q "Unknown model" $d/gx.log && \
		   grep -q "Final" $d/e.log && grep -q "Final" $d/ec.log && ! grep -q ECHECK $d/e.log && ! grep -q ECHECK $d/ec.log
		then pass "grappino models with sidechain centroids (BackSC, CASC)"; else fail "grappino models with sidechain centroids (BackSC, CASC)" "see $d (centroid pdb '$sc_pdb', pol '$sc_pol', largest CA-SC '$rmax')"; fi
	fi
	if [ -x $ROOT/bin/mgp2pdb ]; then
		d=$WORK/mgp2pdb; mkdir -p $d
		( cd $d && $ROOT/bin/mgp2pdb -i $DATA/two.pol -o two.pdb > log 2>&1 )
		if [ "$(grep -c '^ATOM' $d/two.pdb 2>/dev/null)" = 150 ]; then pass "mgp2pdb (two chains)"; else fail "mgp2pdb (two chains)" "wrong number of atoms"; fi
	else
		echo "  SKIP  mgp2pdb not built"
	fi
	# the same run with trjformat pdb and dcd (periodic box): dcd2pdb gives back the frames of the pdb trajectory
	if [ -x $ROOT/bin/dcd2pdb ]; then
		local f
		for f in pdb dcd; do
			mg trj_$f two.pol two_hf_pbc.pot "nchains 2\nTemp 2.0\nseed 4\nnstep 3000\nflip 1\npivot 5\nmovecom 5\nsidechain 3\nnprinttrj 500\nnprinte 500\nnprintlog 100000\ntrjformat $f\n"
		done
		d=$WORK/trj_dcd
		$ROOT/bin/dcd2pdb $d/traj_top.pdb $d/traj.dcd > $d/conv.pdb 2> $d/conv.log
		maxd=$(paste <(grep '^ATOM' $WORK/trj_pdb/traj.pdb | cut -c31-54) <(grep '^ATOM' $d/conv.pdb | cut -c31-54) | \
			awk 'NF!=6 {print "mismatch"; exit} {for(k=1;k<=3;k++){x=$k-$(k+3); if(x<0)x=-x; if(x>m)m=x}} END{if(NR==0) print "mismatch"; else print m+0}')
		if [ "$(grep -c '^ENDMDL' $WORK/trj_pdb/traj.pdb)" = 7 ] && [ "$(grep -c '^MODEL' $d/conv.pdb)" = 7 ] && [ "$(grep -c '^CRYST1' $d/conv.pdb)" = 7 ] && \
		   [ "$(grep -c '^ATOM' $d/conv.pdb)" = "$(grep -c '^ATOM' $WORK/trj_pdb/traj.pdb)" ] && awk -v m="$maxd" 'BEGIN{exit !(m!="mismatch" && m<=0.0015)}' && \
		   cmp -s $WORK/trj_pdb/energy.ene $d/energy.ene && sanitizer_ok $d
		then pass "dcd trajectory = pdb trajectory (dcd2pdb)"; else fail "dcd trajectory = pdb trajectory (dcd2pdb)" "see $d (max difference $maxd)"; fi
	else
		echo "  SKIP  dcd2pdb not built"
	fi
}

######################################################################
group_mpi() {
	echo "mpi (single rank)"
	local MPI=$ROOT/bin/montegrappa_mpi
	[ $ASAN = 1 ] && { echo "  SKIP  not with --asan"; return; }
	[ -x $MPI ] || { echo "  SKIP  montegrappa_mpi not built"; return; }
	local d=$WORK/mpi; mkdir -p $d; cp $DATA/polyala.pol $DATA/polyala.pot $d/
	par $d/run.par "nchains 1\nseed 5\nnstep 4000\nncheckpoint 3000\nnprinte 200\nnprinttrj 1000\nnprintlog 100000\nmpivot 1\npivot 4\nntemp 1\ntemperatures\n1.0\n"
	( cd $d && $MPI polyala.pol polyala.pot run.par > stdout.log 2> stderr.log )
	if [ $? -ne 0 ] || ! grep -q "^Final" $d/proc_0.log; then fail "mpi run" "did not complete (is MPI usable without mpirun?)"; return; fi
	awk '/^Final:/ { split($2,a,"="); split($3,b,"="); d=a[2]-b[2]; exit (d>1e-6||d<-1e-6) }' $d/proc_0.log && pass "mpi run" || fail "mpi run" "tracked energy differs from recomputed"
	cp -r $d $d.b; awk '$1<3000' $d/energy_proc0.ene > $d.b/energy_proc0.ene; rm -f $d.b/last_proc0.pol
	( cd $d.b && $MPI checkpoint polyala.pot run.par > stdout.log 2> stderr.log )
	if cmp -s $d/energy_proc0.ene $d.b/energy_proc0.ene && cmp -s $d/last_proc0.pol $d.b/last_proc0.pol; then pass "mpi restart"; else fail "mpi restart" "files differ"; fi
}

######################################################################
# Detailed balance: on a 30-residue Go fragment at T=0.6, the BGS local move (plus a
# few pivots) must give the same mean energy as pivot moves alone, within 3 sigma.
group_stat() {
	echo "stat (detailed balance, a few minutes)"
	local setup seed
	for setup in pivot bgs; do
		for seed in 11 22 33 44; do
			case $setup in
				pivot) mv="pivot 1\nmpivot 1\n" ;;
				bgs) mv="movebias 1\nnmul_local 6\npivot 10\n" ;;
			esac
			( mg stat_${setup}_$seed fragment.pol fragment.pot "nchains 1\nseed $seed\nnstep 8000000\nTemp 0.6\n${mv}nprinttrj 100000000\nnprinte 100\nnprintlog 100000000\n" ) &
		done
	done
	wait
	for setup in pivot bgs; do
		for seed in 11 22 33 44; do
			awk '{n++; e[n]=$2} END{s=0; for(i=int(n/2)+1;i<=n;i++) s+=e[i]; print s/(n-int(n/2))}' $WORK/stat_${setup}_$seed/energy.ene
		done | awk -v s=$setup '{m+=$1; m2+=$1*$1; n++} END{mu=m/n; printf "%s %f %f\n", s, mu, sqrt((m2/n-mu*mu)/(n-1))}'
	done > $WORK/stat_summary
	cat $WORK/stat_summary | sed 's/^/        /'
	if awk 'NR==1{m1=$2;s1=$3} NR==2{m2=$2;s2=$3} END{d=m1-m2; if(d<0)d=-d; exit !(d < 3*sqrt(s1*s1+s2*s2))}' $WORK/stat_summary
	then pass "BGS vs pivot mean energy"; else fail "BGS vs pivot mean energy" "difference above 3 sigma"; fi

	# configurational-bias regrowth of the ends, added to the same moves: the Go fragment at T=1.2 and polyalanine
	# (sidechains, dihedral potential, peptide bonds that cannot rotate) must keep their mean energy
	local sys pol pot hdr ns ref
	for sys in frag ala; do
		case $sys in
			frag) pol=fragment.pol; pot=fragment.pot; hdr="nchains 1\nTemp 1.2\n"; ns=2000000; ref="pivot 1\nmpivot 1\n" ;;
			ala) pol=polyala.pol; pot=polyala.pot; hdr="nchains 1\nTemp 1.0\n"; ns=4000000; ref="pivot 1\nmpivot 1\nflip 1\n" ;;
		esac
		for setup in ref cbmc; do
			for seed in 11 22 33 44; do
				mv="$ref"; [ $setup = cbmc ] && mv="${ref}cbmc 1\nnmax_cbmc 6\n"
				( mg stat_cbmc_${sys}_${setup}_$seed $pol $pot "${hdr}seed $seed\nnstep $ns\n${mv}nprinttrj 100000000\nnprinte 100\nnprintlog 100000000\n" ) &
			done
		done
		wait
		for setup in ref cbmc; do
			for seed in 11 22 33 44; do
				awk '{n++; e[n]=$2} END{s=0; for(i=int(n/2)+1;i<=n;i++) s+=e[i]; print s/(n-int(n/2))}' $WORK/stat_cbmc_${sys}_${setup}_$seed/energy.ene
			done | awk -v s=$setup '{m+=$1; m2+=$1*$1; n++} END{mu=m/n; printf "%s %f %f\n", s, mu, sqrt((m2/n-mu*mu)/(n-1))}'
		done > $WORK/stat_cbmc_${sys}_summary
		sed 's/^/        /' $WORK/stat_cbmc_${sys}_summary
		if awk 'NR==1{m1=$2;s1=$3} NR==2{m2=$2;s2=$3} END{d=m1-m2; if(d<0)d=-d; exit !(d < 3*sqrt(s1*s1+s2*s2))}' $WORK/stat_cbmc_${sys}_summary
		then pass "cbmc mean energy ($sys)"; else fail "cbmc mean energy ($sys)" "difference above 3 sigma"; fi
	done

	# three interacting rigid chains in a periodic box: whole-chain moves with and without avbmc
	for setup in ref avb; do
		for seed in 1 2 3 4; do
			mv="movecom 1\ndx_com 8\nmoverot 1\ndtheta 3\n"; [ $setup = avb ] && mv="${mv}avbmc 1\navb_rin 8\n"
			( mg stat_avb_${setup}_$seed three.pol homo_pbc.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.5\nseed $seed\nnstep 1000000\n${mv}nprinttrj 100000000\nnprinte 100\nnprintlog 100000000\n" ) &
		done
	done
	wait
	for setup in ref avb; do
		for seed in 1 2 3 4; do
			awk '{n++; e[n]=$2} END{s=0; for(i=int(n/5)+1;i<=n;i++) s+=e[i]; print s/(n-int(n/5))}' $WORK/stat_avb_${setup}_$seed/energy.ene
		done | awk -v s=$setup '{m+=$1; m2+=$1*$1; n++} END{mu=m/n; printf "%s %f %f\n", s, mu, sqrt((m2/n-mu*mu)/(n-1))}'
	done > $WORK/stat_avb_summary
	sed 's/^/        /' $WORK/stat_avb_summary
	if awk 'NR==1{m1=$2;s1=$3} NR==2{m2=$2;s2=$3} END{d=m1-m2; if(d<0)d=-d; exit !(d < 3*sqrt(s1*s1+s2*s2))}' $WORK/stat_avb_summary
	then pass "avbmc vs whole-chain moves mean energy"; else fail "avbmc vs whole-chain moves mean energy" "difference above 3 sigma"; fi
}

######################################################################
# fraction of pairs of chains whose centres (minimum image in a box of side L)
# are closer than R, over the frames of a pdb trajectory
PAIRS_IN_AWK='
function flush(   a,b,dx,dy,dz) { for (a=0;a<nc;a++) for (b=a+1;b<nc;b++) {
	dx=x[a]/n[a]-x[b]/n[b]; dy=y[a]/n[a]-y[b]/n[b]; dz=z[a]/n[a]-z[b]/n[b];
	dx-=L*int(dx/L+(dx>0?0.5:-0.5)); dy-=L*int(dy/L+(dy>0?0.5:-0.5)); dz-=L*int(dz/L+(dz>0?0.5:-0.5));
	np++; if (dx*dx+dy*dy+dz*dz<R*R) nin++ }
	split("",x); split("",y); split("",z); split("",n); nc=0 }
/^TITLE/ { flush(); next }
/^ATOM/ { i=index("ABCDEFGHIJKLMNOPQRSTUVWXYZ",substr($0,22,1))-1; if (i+1>nc) nc=i+1;
	x[i]+=substr($0,31,8); y[i]+=substr($0,39,8); z[i]+=substr($0,47,8); n[i]++ }
END { flush(); print nin/np }'

group_avbmc() {
	echo "avbmc (aggregation-volume-bias move)"
	local sys c seed

	mg avb_err_box three.pol homo.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1\nnstep 10\navbmc 1\navb_rin 5\n"
	if [ $? -ne 0 ] && grep -q "periodic box" $WORK/avb_err_box/stderr.log; then pass "avbmc without periodic box refused"; else fail "avbmc without periodic box refused" "not refused"; fi
	mg avb_err_rin three.pol homo_pbc.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1\nnstep 10\navbmc 1\n"
	if [ $? -ne 0 ] && grep -q "avb_rin" $WORK/avb_err_rin/stderr.log; then pass "avbmc without avb_rin refused"; else fail "avbmc without avb_rin refused" "not refused"; fi

	# energy, backup copy and cell list consistent after every move
	for c in -1 1; do
		for sys in "three|three.pol|homo_pbc.pot|nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.5\n" \
		           "two|two.pol|two_hf_pbc.pot|nchains 2\nTemp 2.0\nsidechain 3\n" \
		           "many|many.pol|homo_pbc70.pot|nchains 40\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\n"; do
			IFS="|" read -r name pol pot hdr <<< "$sys"
			mg avb_ec_${name}_$c $pol $pot "${hdr}seed 7\nnstep 3000\ncells $c\necheck\navbmc 1\navb_rin 8\nflip 2\nnprinttrj 100000\nnprinte 100000\nnprintlog 100000\n"
			if [ $? -eq 0 ] && ! grep -q ECHECK $WORK/avb_ec_${name}_$c/stderr.log && sanitizer_ok $WORK/avb_ec_${name}_$c
			then pass "avbmc echeck $name cells=$c"; else fail "avbmc echeck $name cells=$c" "see $WORK/avb_ec_${name}_$c"; fi
		done
	done

	# non-interacting chains: the centres are independent and uniform in the box, so a pair
	# is in the bonded region with probability V_in/V (0.03351 for R=6, L=30); a missing
	# or wrong bias factor gives several times that (the four runs give about +-0.0004)
	[ $ASAN = 1 ] && { echo "  SKIP  distribution test not with --asan"; return; }
	for seed in 1 2 3 4; do
		( mg avb_free_$seed three.pol free_pbc.pot "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nseed $seed\nnstep 1000000\navbmc 1\navb_rin 6\navb_pin 0.3\nnprinttrj 100\nnprinte 1000000\nnprintlog 1000000\n" ) &
	done
	wait
	for seed in 1 2 3 4; do awk -v L=30 -v R=6 "$PAIRS_IN_AWK" $WORK/avb_free_$seed/traj.pdb; done | \
		awk '{m+=$1; m2+=$1*$1; n++} END{mu=m/n; printf "%f %f\n", mu, sqrt((m2/n-mu*mu)/(n-1))}' > $WORK/avb_free_summary
	sed 's/^/        pairs in the bonded region (exact 0.033510): /' $WORK/avb_free_summary
	if awk '{d=$1-0.033510; if(d<0)d=-d; exit !(d < 4*$2+0.0005)}' $WORK/avb_free_summary
	then pass "avbmc distribution of non-interacting chains"; else fail "avbmc distribution of non-interacting chains" "$(cat $WORK/avb_free_summary)"; fi
}

######################################################################
# Three sheets of 4 chains of known structure (parallel in register, antiparallel
# in register, parallel shifted by two residues): the first line of obs.dat.
group_observables() {
	echo "observables"
	local f expect
	for f in parallel antiparallel shifted; do
		mg obs_$f obs_$f.pol obs.pot "nchains 4\nseed 1\nnstep 1\nTemp 1.0\nnosidechain\nnodihpot\nnoangpot\nflip 1\ndw_flip 0.00001\nnprintobs 1\nnprinttrj 10\nnprinte 10\nnprintlog 10\n"
		case $f in
			parallel)     expect='$2==1 && $3==4 && $5==3 && $6==3 && $7==0 && $8==3 && $10*$10<0.01 && $12>0.99' ;;
			antiparallel) expect='$2==1 && $3==4 && $5==3 && $6==0 && $7==3 && $9==3 && $11*$11<0.01 && $12>0.99' ;;
			shifted)      expect='$2==1 && $3==4 && $5==3 && $6==3 && $8==0 && $10>-2.1 && $10<-1.9 && $12>0.99' ;;
		esac
		if awk "NR==2 { exit !($expect) } END { if (NR<2) exit 1 }" $WORK/obs_$f/obs.dat; then pass "observables $f sheet"; else fail "observables $f sheet" "$(sed -n 2p $WORK/obs_$f/obs.dat)"; fi
	done
}

######################################################################
# Parallel tempering on 4 ranks, 30-residue Go fragment at T = 0.6 ... 0.9
PT_PAR="nchains 1\nnprinttrj 100000000\nnprintlog 100000000\npivot 1\nmpivot 1\nntemp 4\ntemperatures\n0.6\n0.7\n0.8\n0.9\nstep_exchange 1000\n"

# mpirun with a timeout (a deadlock must fail the test, not hang it)
mpirun4() {
	timeout 900 mpirun --oversubscribe -np 4 "$@"
}

group_mpi_multi() {
	echo "mpi_multi (parallel tempering, 4 ranks)"
	local MPI=$ROOT/bin/montegrappa_mpi d seed ok
	[ $ASAN = 1 ] && { echo "  SKIP  not with --asan"; return; }
	[ -x $MPI ] || { echo "  SKIP  montegrappa_mpi not built"; return; }
	if ! command -v mpirun > /dev/null || ! timeout 60 mpirun --oversubscribe -np 2 true > /dev/null 2>&1; then echo "  SKIP  mpirun does not work here"; return; fi

	# run: all ranks complete, consistent energies, exchanges accepted
	d=$WORK/pt_run; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $d/
	par $d/run.par "${PT_PAR}seed 7\nnstep 200000\nnprinte 1000\n"
	( cd $d && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log )
	ok=1
	for r in 0 1 2 3; do
		[ -f $d/proc_$r.log ] && awk '/^Final:/ { split($2,a,"="); split($3,b,"="); x=a[2]-b[2]; f=1; exit (x>1e-6||x<-1e-6) } END { if (!f) exit 1 }' $d/proc_$r.log || ok=0
	done
	if [ $ok = 1 ]; then pass "pt run (4 ranks)"; else fail "pt run (4 ranks)" "did not complete or energies inconsistent (see $d)"; fi
	if grep -h "Exchanges with rank" $d/stderr.log | awk '{split($0,a,"= "); if (a[2]+0 <= 0) bad=1; n++} END { exit (n!=3 || bad) }'
	then pass "pt exchanges accepted"; else fail "pt exchanges accepted" "$(grep -h 'Exchanges' $d/stderr.log | tr '\n' ' ')"; fi

	# exact restart on 4 ranks
	d=$WORK/pt_rst; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $d/
	par $d/run.par "${PT_PAR}seed 5\nnstep 4000\nncheckpoint 3000\nnprinte 200\n"
	( cd $d && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log )
	rm -rf $d.b; cp -r $d $d.b
	for r in 0 1 2 3; do awk '$1<3000' $d/energy_proc$r.ene > $d.b/energy_proc$r.ene; rm -f $d.b/last_proc$r.pol; done
	for r in 0 1 2; do awk '$2<3000' $d/exchange_proc$r.dat > $d.b/exchange_proc$r.dat; done
	( cd $d.b && mpirun4 $MPI checkpoint fragment.pot run.par > stdout.log 2> stderr.log )
	ok=1
	for r in 0 1 2 3; do cmp -s $d/energy_proc$r.ene $d.b/energy_proc$r.ene && cmp -s $d/last_proc$r.pol $d.b/last_proc$r.pol || ok=0; done
	for r in 0 1 2; do cmp -s $d/exchange_proc$r.dat $d.b/exchange_proc$r.dat || ok=0; done
	if [ $ok = 1 ]; then pass "pt restart (4 ranks)"; else fail "pt restart (4 ranks)" "files differ (see $d.b)"; fi

	# checkpoints of different steps (a job killed while the ranks were writing them) are refused
	rm -rf $d.c; cp -r $d $d.c
	sed 's/^istep 3000$/istep 2000/' $d/checkpoint_proc3.dat > $d.c/checkpoint_proc3.dat
	( cd $d.c && mpirun4 $MPI checkpoint fragment.pot run.par > stdout.log 2> stderr.log )
	if [ $? -ne 0 ] && grep -q "not of the same step" $d.c/stderr.log; then pass "pt restart refuses checkpoints of different steps"
	else fail "pt restart refuses checkpoints of different steps" "not refused (see $d.c)"; fi

	# exact restart in the second of two runs of an optimization with op_allreplicas: the frames of every
	# rank and the potential optimized in the first run come from the checkpoints
	d=$WORK/pt_rst_op; rm -rf $d $d.b; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $DATA/fragment.op $d/
	par $d/run.par "nchains 1\nnprinttrj 100000000\nnprintlog 100000000\npivot 1\nmpivot 1\nntemp 4\ntemperatures\n1.5\n1.4\n1.3\n1.2\nstep_exchange 1000\nseed 7\nnrun 2\nnstep 200000\nnprinte 1000\nop_file fragment.op\nop_minim sample\nop_itermax 100\nop_T 1.5\nop_deltat 1000\nop_wait 10000\nop_allreplicas\nncheckpoint 150000\n"
	( cd $d && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log )
	cp -r $d $d.b
	( cd $d.b && mpirun4 $MPI checkpoint fragment.pot run.par > stdout.log 2> stderr.log )
	ok=1
	grep -q "at run 1, step 150000" $d.b/stderr.log || ok=0
	for f in $(cd $d && ls | grep -v -e '^checkpoint' -e '\.log$' -e '^mginfo$'); do cmp -s $d/$f $d.b/$f || ok=0; done
	if [ $ok = 1 ]; then pass "pt restart of an optimization with op_allreplicas"; else fail "pt restart of an optimization with op_allreplicas" "files differ (see $d.b)"; fi

	# two runs: the exchanges of each run in their own file
	d=$WORK/pt_nrun; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $d/
	par $d/run.par "${PT_PAR}seed 9\nnstep 20000\nnprinte 1000\nnrun 2\n"
	( cd $d && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log )
	ok=1
	for r in 0 1 2; do for k in 0 1; do awk '{ if ($2>20000 || $2<l) bad=1; l=$2; n++ } END { exit (bad || n==0) }' $d/exchange_run${k}_proc$r.dat 2>/dev/null || ok=0; done; done
	if [ $ok = 1 ]; then pass "pt exchanges in one file per run"; else fail "pt exchanges in one file per run" "see $d"; fi

	# the lowest-temperature replica samples the canonical distribution at T=0.6
	for seed in 11 22 33 44; do
		d=$WORK/pt_stat_$seed; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $d/
		par $d/run.par "${PT_PAR}seed $seed\nnstep 2000000\nnprinte 100\n"
		( cd $d && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log )
		mg pt_ref_$seed fragment.pol fragment.pot "nchains 1\nseed $seed\nnstep 2000000\nTemp 0.6\npivot 1\nmpivot 1\nnprinttrj 100000000\nnprinte 100\nnprintlog 100000000\n" &
	done
	wait
	for kind in pt ref; do
		for seed in 11 22 33 44; do
			if [ $kind = pt ]; then f=$WORK/pt_stat_$seed/energy_proc0.ene; else f=$WORK/pt_ref_$seed/energy.ene; fi
			awk '{n++; e[n]=$2} END{s=0; for(i=int(n/2)+1;i<=n;i++) s+=e[i]; print s/(n-int(n/2))}' $f
		done | awk -v k=$kind '{m+=$1; m2+=$1*$1; n++} END{mu=m/n; printf "%s %f %f\n", k, mu, sqrt((m2/n-mu*mu)/(n-1))}'
	done > $WORK/pt_summary
	sed 's/^/        /' $WORK/pt_summary
	if awk 'NR==1{m1=$2;s1=$3} NR==2{m2=$2;s2=$3} END{d=m1-m2; if(d<0)d=-d; exit !(NR==2 && d < 3*sqrt(s1*s1+s2*s2))}' $WORK/pt_summary
	then pass "pt lowest replica vs plain run"; else fail "pt lowest replica vs plain run" "difference above 3 sigma"; fi

	# op_allreplicas: the frames of all the replicas, reweighted with MBAR to the temperature of rank 0 (the
	# hottest, temperatures in decreasing order), give the averages of the frames of rank 0 alone in the same
	# trajectory (the plain -E/T weights would pull them towards the colder replicas, rms about 0.4 A)
	for seed in 3 4 5 6; do
		for k in one all; do
			d=$WORK/pt_mbar_${k}_$seed; mkdir -p $d; cp $DATA/fragment.pol $DATA/fragment.pot $DATA/fragment.op $d/
			par $d/run.par "nchains 1\nnprinttrj 100000000\nnprintlog 100000000\npivot 1\nmpivot 1\nntemp 4\ntemperatures\n1.5\n1.4\n1.3\n1.2\nstep_exchange 1000\nseed $seed\nnstep 2000000\nnprinte 100000\nop_file fragment.op\nop_minim sample\nop_itermax 0\nop_T 1.5\nop_deltat 100\nop_wait 1000000\n"
			[ $k = all ] && echo "op_allreplicas" >> $d/run.par
		done
		( cd $WORK/pt_mbar_one_$seed && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log ) &
		( cd $WORK/pt_mbar_all_$seed && mpirun4 $MPI fragment.pol fragment.pot run.par > stdout.log 2> stderr.log ) &
		wait
	done
	ok=1
	for seed in 3 4 5 6; do
		d=$WORK/pt_mbar_all_$seed
		grep -q "MBAR on 4 temperatures" $d/stderr.log && grep -q "^> 39996 frames" $d/stderr.log || ok=0
		awk '/largest \|Enew-Eold\|/ { if ($NF+0 > 1e-6) bad=1; n++ } END { exit (bad || n!=1) }' $d/stderr.log || ok=0
	done
	if [ $ok = 1 ]; then pass "op_allreplicas gathers the frames of all ranks"; else fail "op_allreplicas gathers the frames of all ranks" "see $WORK/pt_mbar_all_*"; fi
	for seed in 3 4 5 6; do
		paste $WORK/pt_mbar_one_$seed/restraints_0.dat $WORK/pt_mbar_all_$seed/restraints_0.dat | awk '{d=$6-$2; s+=d*d; n++} END{print sqrt(s/n)}'
	done > $WORK/pt_mbar_summary
	sed 's/^/        rms MBAR - rank 0 /' $WORK/pt_mbar_summary
	if awk '{s+=$1; n++} END{exit !(n==4 && s/n < 0.2)}' $WORK/pt_mbar_summary
	then pass "op_allreplicas MBAR at a sampled temperature"; else fail "op_allreplicas MBAR at a sampled temperature" "mean rms above 0.2 A"; fi
}

######################################################################
# simulated tempering (bin/montegrappa_st, built by make check where GSL is found)
group_stempering() {
	echo "stempering"
	local MGST=$ROOT/bin/montegrappa_st$([ $ASAN = 1 ] && echo _asan)
	if [ ! -x "$MGST" ]; then echo "  (skipped: $MGST not built)"; return; fi
	local st="stempering\nst_method adaptive\nst_nstep 1000\nst_nprint 1000\nst_preamble 100000\nst_emin -500\nst_emax 50\nst_ebin 0.5\nst_anneal prob\nst_lp_new -1.\nst_lpthresh 9\nst_keepall\nst_sumoldhisto 1\nst_hthresh 0.1\nst_ntemp 1\nst_temperatures\n"
	restart_full_case st "$MGST" random_polymer.pol random_polymer.pot "" "nchains 1\nnstep 3000000\nnprinttrj 200000\nnprinte 100000\nnprintlog 1000000\nflip 1\npivot 10\nseed 42\ntraj random_polymer\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nncheckpoint 2000000\nst_nsadj 200000\n${st}2.0\nst_ttarget 0.6\nst_printpdb 10000\n" "0, step 2000000"
	restart_full_case st_optim "$MGST" dna.pol dna.pot dna.op "nchains 1\nnrun 2\nTemp 1.5\nnstep 3000000\nnprinttrj 100000\nnprinte 100000\nnprintlog 1000000\nflip 1\npivot 10\nnosidechain\nnodihpot\nnoangpot\nop_minim sample\nop_file dna.op\nop_deltat 20000\nop_itermax 300\nop_step 0.1\nop_T 1.5\nseed 42\nncheckpoint 2500000\nst_nsadj 150000\n${st}5.0\nst_ttarget 1.5\nst_printpdb 20000\n" "1, step 2500000"
	if [ -s $WORK/rstf_st_optim/checkpoint_op.dat ]; then pass "stempering frames of the optimization in the checkpoint"
	else fail "stempering frames of the optimization in the checkpoint" "no frame saved"; fi

	# chains without interactions (E=0) and equal weights: every temperature must be visited equally
	# (the first and last one were visited half as much as the others)
	local d=$WORK/st_occ
	rm -rf $d; mkdir -p $d; cp $DATA/three.pol $DATA/free_pbc.pot $d/
	par $d/run.par "nchains 3\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nseed 3\nnstep 400000\nflip 1\nmovecom 5\nnprinttrj 100000000\nnprinte 100000\nnprintlog 100000000\nstempering\nst_method stempering\nst_nstep 10\nst_nprint 10\nst_emin -10\nst_emax 10\nst_ebin 0.5\nst_ntemp 4\nst_temperatures\n2.0 0\n1.5 0\n1.2 0\n1.0 0\n"
	( cd $d && "$MGST" three.pol free_pbc.pot run.par > stdout.log 2> stderr.log )
	if [ $? -eq 0 ] && sanitizer_ok $d && awk '!/^#/ { n[$2]++; t++ } END { k=0; for (x in n) { k++; if (n[x]/t < 0.22 || n[x]/t > 0.28) bad=1 } exit (k!=4 || bad) }' $d/temperatures.dat
	then pass "stempering visits equal-weight temperatures equally"
	else fail "stempering visits equal-weight temperatures equally" "$(awk '!/^#/ { n[$2]++; t++ } END { for (x in n) printf "%s:%.3f ",x,n[x]/t }' $d/temperatures.dat 2>&1)"; fi

	# st_restart writes the ladder at each adjustment (it wrote past an array and tried to read the file at the start)
	d=$WORK/st_restart
	rm -rf $d; mkdir -p $d; cp $DATA/random_polymer.pol $DATA/random_polymer.pot $d/
	par $d/run.par "nchains 1\nnstep 700000\nnprinttrj 200000\nnprinte 100000\nnprintlog 1000000\nflip 1\npivot 10\nseed 42\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nst_nsadj 200000\n${st}2.0\nst_restart 0\n"
	( cd $d && "$MGST" random_polymer.pol random_polymer.pot run.par > stdout.log 2> stderr.log )
	if [ $? -eq 0 ] && sanitizer_ok $d && [ -s $d/RESTART_ST ] && grep -q "^Final" $d/stderr.log; then pass "st_restart writes the ladder"; else fail "st_restart writes the ladder" "see $d"; fi

	# st_tstop ends the simulation closing the run (last conformation, summary) and skipping the following ones
	d=$WORK/st_stop
	rm -rf $d; mkdir -p $d; cp $DATA/random_polymer.pol $DATA/random_polymer.pot $d/
	par $d/run.par "nchains 1\nnrun 2\nnstep 3000000\nnprinttrj 200000\nnprinte 100000\nnprintlog 1000000\nflip 1\npivot 10\nseed 42\nnosidechain\nnodihpot\nnoangpot\nTemp 1.0\nst_nsadj 200000\n${st}2.0\nst_tstop 1.2\n"
	( cd $d && "$MGST" random_polymer.pol random_polymer.pot run.par > stdout.log 2> stderr.log )
	if [ $? -eq 0 ] && sanitizer_ok $d && [ -s $d/last_run0.pol ] && [ ! -e $d/energy_run1.ene ] && grep -q "^Final" $d/stderr.log && grep -q "ended the simulation in run 0" $d/stderr.log
	then pass "st_tstop closes the run"; else fail "st_tstop closes the run" "see $d"; fi
}

######################################################################
echo "MonteGrappa tests with $MG"
echo "working directory $WORK"
for g in $TGROUPS; do
	case $g in
		errors|regression|echeck|restart|cells|tools|mpi|observables|avbmc|mpi_multi|stempering|stat) group_$g ;;
		*) echo "unknown group $g"; NFAIL=$((NFAIL+1)) ;;
	esac
done

[ $KEEP = 1 ] || [ $NFAIL -gt 0 ] || rm -rf $WORK
echo
echo "passed $NPASS, failed $NFAIL"
[ $NFAIL -gt 0 ] && { printf "failed:$FAILED\n"; echo "(outputs kept in $WORK)"; }
exit $NFAIL

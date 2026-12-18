#!/bin/bash

set -ex

export ASTERXSPACE="$PWD"
export WORKSPACE="$PWD/../workspace"
export PAGESSPACE="$PWD/gh-pages"
mkdir -p "$WORKSPACE"
cd "$WORKSPACE"

cd Cactus

# Somehow /usr/local/lib is not in the search path
export LD_LIBRARY_PATH="/usr/local/lib:$LD_LIBRARY_PATH"
# OpenMPI does not like to run as root (even in a container)
export OMPI_ALLOW_RUN_AS_ROOT=1
export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

time ./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" create-run TestJob01_temp_1 --cores 1 --num-threads 2 --testsuite --select-tests=AsterX
ONEPROC_DIR="$(./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" get-output-dir TestJob01_temp_1)/TEST/sim"

time ./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" create-run TestJob01_temp_2 --cores 2 --num-threads 1 --testsuite --select-tests=AsterX
TWOPROC_DIR="$(./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" get-output-dir TestJob01_temp_2)/TEST/sim"

# Export the produced test-output dirs so the optional golden-master
# comparison step (ci.yml) can diff produced TSV against the committed
# reference at a tight tolerance. Harmless outside GitHub Actions.
if [ -n "${GITHUB_ENV:-}" ]; then
    echo "ONEPROC_DIR=${ONEPROC_DIR}" >>"${GITHUB_ENV}"
    echo "TWOPROC_DIR=${TWOPROC_DIR}" >>"${GITHUB_ENV}"
fi

# Surface the per-routine timings (AsterX_Fluxes etc.) to the CI log, so they
# are readable inline without downloading the artifact. The pars activate
# TimerReport, which dumps every flesh timer -- including routines driven inside
# the ODESolvers RHS group that Cactus::cctk_timer_output's schedule-bin view
# hides -- to AllTimersReadable.txt in each test's output dir. print_timers.py
# prints, per test, the hottest AsterX routines from the final report block,
# sorted by wall time. The full timer files (AllTimers.{txt,csv,tsv}, per-proc
# TimerReport.*.txt) are captured by the CI artifact.
# Quiet xtrace here so the trace does not dump the raw multi-column timer rows.
set +x
echo '=== AsterX per-routine timers (TimerReport, final report per test) ==='
python3 "$ASTERXSPACE/scripts/print_timers.py" "${ONEPROC_DIR}" "${TWOPROC_DIR}" || true
set -x
echo '================================================================================'

# # Parse results and generate plots
# cd "$PAGESSPACE"
# python3 "$ASTERXSPACE/scripts/store.py" "$WORKSPACE/Cactus/repos/AsterX" "$ONEPROC_DIR" "$TWOPROC_DIR"
# python3 "$ASTERXSPACE/scripts/logpage.py" "$WORKSPACE/Cactus/repos/AsterX"
# 
# # Store HTML results
# git add docs
# git add records
# git add test_nums.csv
# git commit -m "Add new test result" && git push

# Known failures. The resistive changes do not affect these nine tests: on our
# clusters, the AsterX and CarpetX commits this branch is based on give the
# same output for them, or stop with an error as this branch does. They do not
# fail CI, but each run lists them. Any other failing test fails CI, as do a
# missing summary and a summary whose failure count disagrees with the names
# listed. Remove a test from this list once it passes.
KNOWN_FAILURES="
Balsara1_shocktube_xdir_ppm
Sound_wave_AMR_SC_reflux
checkpoint-Sound_wave_AMR_SC_shockdetector
magTOV_Z4c_AMR
magTOV_Z4c_AMR_SC
magTOV_Z4c_AMR_SC_gauge_register
magTOV_Z4c_AMR_SC_reflux
magTOV_Z4c_AMR_order4
recover-Sound_wave_AMR_SC_shockdetector
"
set +x
TESTS_FAILED=False
for test_dir in "${ONEPROC_DIR}" "${TWOPROC_DIR}"; do
    log="${test_dir}/summary.log"
    nfailed=$(sed -n 's/^    Number failed            -> \([0-9][0-9]*\)$/\1/p' "${log}" 2>/dev/null || true)
    if [ -z "${nfailed}" ]; then
        echo "No test summary in ${log}"
        TESTS_FAILED=True
        continue
    fi
    # The test names listed under "Tests failed:"
    failed=$(awk '/^  Tests failed:$/ { f = 1; next }
                  f && /^    [^ ]/ { print $1; next }
                  f && NF { exit }' "${log}")
    nlisted=$(printf '%s\n' ${failed} | grep -c . || true)
    if [ "${nlisted}" != "${nfailed}" ]; then
        echo "${log}: ${nfailed} failed tests counted, ${nlisted} listed"
        TESTS_FAILED=True
    fi
    for t in ${failed}; do
        if printf '%s\n' ${KNOWN_FAILURES} | grep -qxF -- "${t}"; then
            echo "Known failure: ${t} (${log})"
        else
            echo "New failure: ${t} (${log})"
            TESTS_FAILED=True
        fi
    done
done
set -x
echo "TESTS_FAILED=${TESTS_FAILED}" >>"${GITHUB_ENV}"

# FLARE's structures (Structures/): the conductor lines, towers and transformers on ERF's
# structure coupling (erf.structures.model = conductors). Tests/CTestList.cmake includes this
# file when ERF_ENABLE_STRUCTURES is ON. The cases are in Tests/test_files/Conductors_* and their
# golds in Tests/ERFGoldFiles, beside FLARE's fire cases; the scripts in Structures/Tests.

# The normwise column groups the conductor tests compare their logs with: the near-cancelling
# along-line pull on a tower must agree within its vector, and a real change of a large component
# or of a small cross-arm displacement must not. Pure CMake, no ERF run, hence the "unit" label.
add_test(CompareDataLogs_Groups ${CMAKE_COMMAND}
    "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/test_files/CompareDataLogs_Groups"
    -P ${PROJECT_SOURCE_DIR}/Structures/Tests/CompareDataLogsGroupsSelfTest.cmake)
set_tests_properties(CompareDataLogs_Groups
    PROPERTIES
    TIMEOUT 60
    PROCESSORS 1
    LABELS "unit;conductors")

# The script that lays out what failed gold tests wrote as gold files (collect_conductor_golds.py; CI
# uploads its output): changed files only, one plotfile for all tests that share a gold, nothing from a
# run that stopped. Python only, no ERF run; a shell script stands in for fcompare.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND AND NOT WIN32)
  add_test(NAME CollectConductorGolds
           COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/Structures/Tests/tests/test_collect_conductor_golds.py")
  set_tests_properties(CollectConductorGolds PROPERTIES LABELS "unit;conductors" TIMEOUT 300 PROCESSORS 1)
  # What RunConductors.cmake checks after a run: shell scripts stand in for the simulation and fcompare.
  add_test(NAME RunConductorsSelfTest
           COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/Structures/Tests/tests/test_run_conductors.py"
                   "${CMAKE_COMMAND}")
  set_tests_properties(RunConductorsSelfTest PROPERTIES LABELS "unit;conductors" TIMEOUT 300 PROCESSORS 1)
  # every input line of the reference deck has a value and white space before its comment
  add_test(NAME ConductorsMasterDeck
           COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/Structures/Tests/tests/test_conductors_master_deck.py")
  set_tests_properties(ConductorsMasterDeck PROPERTIES LABELS "unit;conductors" TIMEOUT 300 PROCESSORS 1)
endif()

# Power-line conductors (MoorDyn-C lines): single spans, circuits, towers and transformers,
# against golds and across restarts, and start-up checks of their inputs
#=============================================================================
if(ERF_ENABLE_STRUCTURES AND ERF_ENABLE_FFT AND ERF_ENABLE_MPI AND NOT WIN32 AND ERF_PRECISION STREQUAL "DOUBLE")
  # Run a conductor deck: the log LOG of one span (mid-span position, sag, offset, swing angle,
  # tensions, the wind handed to MoorDyn at the middle node) must match its gold GOLD_LOG to
  # SIGDIGITS digits, and the plotfile the gold PLOT_GOLD_NAME: the flow's gold, shared by the stub
  # and real-library tests, when nothing goes back into the flow, the case's own when the lines'
  # drag does (drag_on_flow). The bundled stub relaxes to the quasi-static angle while the real
  # MoorDyn swings about it, so each library has its own gold logs. TOTALS names the totals file
  # whose source integral is checked; EXTRA_LOGS lists further logs (space separated), each
  # compared with the gold of its file name followed by GOLD_SUFFIX (".gold" for the stub,
  # ".moordyn.gold" for the real library). OPTIONS (space-separated key=value inputs) follow the deck
  # on the command line: a variant of the deck, such as the old forms of a model against golds of
  # their own. RunConductors.cmake compares the components of one
  # vector, a tower's loads say, normwise (Structures/Tests/ConductorLogGroups.cmake).
  function(add_test_conductors TEST_NAME TEST_FILES_DIR PLTFILE LOG GOLD_LOG SIGDIGITS PLOT_GOLD_NAME)
      cmake_parse_arguments(ATC "" "TOTALS;EXTRA_LOGS;GOLD_SUFFIX;OPTIONS" "" ${ARGN})
      setup_test()
      set(PLOT_GOLD ${ERF_TEST_GOLD_FILES_DIRECTORY}/${PLOT_GOLD_NAME})
      resolve_test_exe("" "${ERF_TEST_EXE}" TEST_EXE)
      add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
          "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
          "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
          "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
          "-DNRANKS=${NP}"
          "-DTEST_EXE=${TEST_EXE}"
          "-DCONFIG=$<CONFIG>"
          "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
          "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
          "-DFCOMPARE=${FCOMPARE_EXE}"
          "-DPLTFILE=${PLTFILE}"
          "-DPLOT_GOLD=${PLOT_GOLD}"
          "-DRTOL=${ERF_TEST_FCOMPARE_RTOL}"
          "-DATOL=${ERF_TEST_FCOMPARE_ATOL}"
          "-DLOG=${LOG}"
          "-DGOLD=${CURRENT_TEST_SOURCE_DIR}/${GOLD_LOG}"
          "-DSIGDIGITS=${SIGDIGITS}"
          "-DTOTALS=${ATC_TOTALS}"
          "-DEXTRA_LOGS=${ATC_EXTRA_LOGS}"
          "-DGOLD_DIR=${CURRENT_TEST_SOURCE_DIR}"
          "-DGOLD_SUFFIX=${ATC_GOLD_SUFFIX}"
          "-DOPTIONS=${ATC_OPTIONS}"
          -P ${PROJECT_SOURCE_DIR}/Structures/Tests/RunConductors.cmake)
      set_tests_properties(${TEST_NAME}
          PROPERTIES
          TIMEOUT 600
          PROCESSORS ${NP}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;conductors"
          ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation.log")
  endfunction()
  # A deck whose towers move, run with the coupling steps ERF chooses and with SUBSTEPS: the columns
  # COLUMNS of the log LOG must agree row by row to 3 significant digits (2 units of the last).
  function(setup_test_coupling_convergence TEST_NAME TEST_FILES_DIR LOG COLUMNS SUBSTEPS)
      setup_test()
      resolve_test_exe("" "${ERF_TEST_EXE}" TEST_EXE)
      add_test(NAME ${TEST_NAME} COMMAND ${CMAKE_COMMAND}
          "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
          "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
          "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
          "-DNRANKS=${NP}"
          "-DTEST_EXE=${TEST_EXE}"
          "-DCONFIG=$<CONFIG>"
          "-DINPUT=${CURRENT_TEST_BINARY_DIR}/${TEST_FILES_DIR}.i"
          "-DWORKING_DIRECTORY=${CURRENT_TEST_BINARY_DIR}"
          "-DLOG=${LOG}"
          "-DCOLUMNS=${COLUMNS}"
          "-DSUBSTEPS=${SUBSTEPS}"
          "-DSIGDIGITS=3"
          "-DULPS=2"
          -P ${PROJECT_SOURCE_DIR}/Structures/Tests/RunCouplingConvergence.cmake)
      set_tests_properties(${TEST_NAME}
          PROPERTIES
          TIMEOUT 600
          PROCESSORS ${NP}
          WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
          LABELS "regression;conductors"
          ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/simulation_default.log;${CURRENT_TEST_BINARY_DIR}/simulation_fine.log")
  endfunction()
  if(ERF_MOORDYN_USE_STUB)
    # a prescribed 15 m/s crosswind handed to the line at every node, against the stub
    add_test_conductors(Conductors_PrescribedWind Conductors_PrescribedWind "plt00010" "S1.dat"
                        "S1.dat.gold" 8 Conductors_PrescribedWind)
    # the wind sampled from ERF's sheared crosswind (v = 15 m/s at the ground, 45 m/s at 300 m) at
    # the line's current nodes, against the stub; and the span's ASCE 74 design check (asce74.csv)
    add_test_conductors(Conductors_FlowWind Conductors_FlowWind "plt00010" "S1.dat"
                        "S1.dat.gold" 8 Conductors_FlowWind EXTRA_LOGS "conductors/asce74.csv" GOLD_SUFFIX ".gold")
    # the lines' drag put back into the flow: the source must integrate to the force on the air
    add_test_conductors(Conductors_DragOnFlow Conductors_DragOnFlow "plt00010" "S1.dat"
                        "S1.dat.gold" 8 Conductors_DragOnFlow TOTALS "conductors/total_load.dat")
  else()
    # the same two cases against the real MoorDyn-C: the span swings about the blowout angle;
    # compared to 6 digits, since the line integration is not bit-reproducible across compilers
    add_test_conductors(Conductors_FlowWind_MoorDyn Conductors_FlowWind "plt00010" "S1.dat"
                        "S1.dat.moordyn.gold" 6 Conductors_FlowWind EXTRA_LOGS "conductors/asce74.csv" GOLD_SUFFIX ".moordyn.gold")
    add_test_conductors(Conductors_DragOnFlow_MoorDyn Conductors_DragOnFlow "plt00010" "S1.dat"
                        "S1.dat.moordyn.gold" 6 Conductors_DragOnFlow_MoorDyn TOTALS "conductors/total_load.dat")
  endif()
  # The same span on a refined level: a static level-1 box that stops below the domain's top, its
  # steps subcycled; the lines step on it, take its wind and put their drag into its flow. The
  # source must integrate to the force on the air, the span's log and the two-level plotfile match
  # their golds, and the restart parity (its checkpointing run going on past the checkpoint) carries
  # the lines and their source across the checkpoint.
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_TwoLevel Conductors_TwoLevel "plt00010" "S1.dat"
                        "S1.dat.gold" 8 Conductors_TwoLevel TOTALS "conductors/total_load.dat")
    set(_two_level_restart Conductors_TwoLevel_Restart)
  else()
    add_test_conductors(Conductors_TwoLevel_MoorDyn Conductors_TwoLevel "plt00010" "S1.dat"
                        "S1.dat.moordyn.gold" 6 Conductors_TwoLevel_MoorDyn TOTALS "conductors/total_load.dat")
    set(_two_level_restart Conductors_TwoLevel_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_two_level_restart} Conductors_TwoLevel 5 10
      DATALOG "S1.dat conductors/total_load.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(${_two_level_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # The capacities and the first-failure log on two levels (stub only: the pins are its still-air
  # and blown-out tensions). The span steps on level 1 (0.125 s, subcycled under level 0's 0.25 s),
  # so it is checked at every level-1 step and stamped with that step's end, never only at level 0's
  # (Ann's #5009 point for a model on a refined level). With rated_breaking_strength = 13892 N the
  # span's largest tension in S1.dat first passes it at t = 1.875 s, between two level-0 steps: the
  # first row of failures.dat must carry that time (a check at level 0's steps would give 2.0 s), the
  # case is required to cross off level 0's steps, and capacities.csv's peak demand must be the largest
  # tension in S1.dat. The pins sit close to the tension (13892 N is crossed at 13892.08 N after
  # 13891.97 N; 13890.45 N below, at 13890.52 N after 13890.39 N): a change of 1e-5 in the flow
  # can move a crossing, and then these capacities are set again from the new S1.dat.
  if(ERF_MOORDYN_USE_STUB)
    set(_cap_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_Capacities_TwoLevel)
    file(MAKE_DIRECTORY ${_cap_dir})
    file(GLOB _cap_files ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel/*)
    file(COPY ${_cap_files} DESTINATION ${_cap_dir})
    resolve_test_exe("" "${ERF_TEST_EXE}" _cap_exe)
    set(_cap_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
    add_test(NAME Conductors_Capacities_TwoLevel
             COMMAND sh -c "rm -rf plt0* conductors S1.dat && ${_cap_mpi} ${_cap_exe} Conductors_TwoLevel.i conductors.S1.rated_breaking_strength=13892.0 amrex.call_addr2line=0 > run.log 2>&1 && awk -v rbs=13892.0 'FNR == 1 { f++ } f == 1 && FNR > 1 { if (t1 == \"\" && $10 > rbs) t1 = $1; if ($10 > peak) peak = $10 } f == 2 && FNR == 2 { tf = $1; kind = $2; name = $3 } f == 2 && FNR > 1 { rows++ } f == 3 && FNR == 2 { split($0, c, \",\"); pd = c[6] } END { coarse = (t1 / 0.25 == int(t1 / 0.25)); printf \"first crossing in S1.dat %s s, first row of failures.dat %s s (%s %s), %d row(s); peak tension %s N, capacities.csv peak demand %s N\\n\", t1, tf, kind, name, rows, peak, pd; exit !(t1 == 1.875 && tf == t1 && !coarse && rows == 1 && kind == \"conductor\" && name == \"S1\" && pd + 0 == peak + 0) }' S1.dat conductors/failures.dat conductors/capacities.csv"
             WORKING_DIRECTORY ${_cap_dir})
    set_tests_properties(Conductors_Capacities_TwoLevel PROPERTIES LABELS "regression;conductors;multilevel" TIMEOUT 600
                         PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_cap_dir}/run.log")
    # the records across a checkpoint at step 5 (t = 1.25 s): the conductor's first exceedance at 0.5 s
    # (rated_breaking_strength 13890.45 N) before it, the dead ends' at 1.875 s (hardware_rated_load
    # 13892 N) after it; the restarted run's failures.dat must be the straight run's
    add_test_restart_parity(Conductors_Capacities_Restart Conductors_TwoLevel 5 10
        COMMON_OPTIONS "conductors.S1.rated_breaking_strength=13890.45 conductors.S1.hardware_rated_load=13892.0"
        DATALOG "conductors/failures.dat conductors/capacities.csv S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
    set_tests_properties(Conductors_Capacities_Restart PROPERTIES LABELS "regression;restart-parity;conductors;multilevel")
    # conductors.intensity_measure = wind on the same deck: the wind 10 m above the ground under the span's middle
    # and its two ends, kept beside each component's peak. The deck's crosswind is v = 15 + 0.1 z along +y, so
    # check_demand_table.py requires every point to read 15 + 0.1 h m/s at 90 degrees (2e-3, 0.05 degrees: the
    # line's drag moves the flow a little), the demand table to hold capacities.csv's peaks and first exceedances,
    # and the conductor's peak demand to be the largest tension in S1.dat. The run is 2.5 s long: with the
    # default 3 s average no run maximum may be written (a maximum is a full window's average). The second
    # variant sets the height to 40 m, away from its default, so the check shows the key is read, and the
    # averaging time to 1 s, so the maxima exist and must not be stamped before 1 s. The lines step on the
    # level-1 patch, where the points lie.
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(NOT Python3_Interpreter_FOUND)
      message(STATUS "Conductors_Intensity_TwoLevel, _Height40 and _PeakWind need Python 3 and are not registered")
    endif()
    if(Python3_Interpreter_FOUND)
      set(_im_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel)
      set(_im_caps "conductors.S1.rated_breaking_strength=13890.45 conductors.S1.hardware_rated_load=13892.0 conductors.intensity_measure=wind")
      set(_im_names Conductors_Intensity_TwoLevel Conductors_Intensity_Height40)
      set(_im_opts_0 "")
      set(_im_opts_1 "conductors.intensity_height=40 conductors.intensity_averaging_time=1")
      set(_im_check_0 "")
      set(_im_check_1 "--height 40 --averaging 1")
      foreach(_i RANGE 1)
        list(GET _im_names ${_i} _im_name)
        set(_im_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_im_name})
        file(MAKE_DIRECTORY ${_im_dir})
        file(COPY ${_im_src}/Conductors_TwoLevel.i ${_im_src}/input_sounding DESTINATION ${_im_dir})
        add_test(NAME ${_im_name}
                 COMMAND sh -c "rm -rf plt0* conductors S1.dat && ${_cap_mpi} ${_cap_exe} Conductors_TwoLevel.i ${_im_caps} ${_im_opts_${_i}} amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_im_src}/check_demand_table.py ${_im_check_${_i}}"
                 WORKING_DIRECTORY ${_im_dir})
        set_tests_properties(${_im_name} PROPERTIES LABELS "regression;conductors;multilevel" TIMEOUT 600
                             PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_im_dir}/run.log")
      endforeach()
      # The wind kept is the one of the peak's step. On Conductors_EventGust (two lines on lattice towers over
      # hills, k-equation RANS, a travelling gust) the tensions and footing loads peak at different steps before
      # the end while the wind at the points changes; check_peak_wind.py requires each kept wind to be stamped
      # with its component's peak time and to differ from the point's last value for the components peaking
      # before the end, the points to be one per span, attachment and tower, and every k to be positive.
      set(_pw_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_EventGust)
      set(_pw_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_Intensity_PeakWind)
      file(MAKE_DIRECTORY ${_pw_dir})
      file(GLOB _pw_files ${_pw_src}/*)
      file(COPY ${_pw_files} DESTINATION ${_pw_dir})
      add_test(NAME Conductors_Intensity_PeakWind
               COMMAND sh -c "rm -rf plt0* conductors && ${_cap_mpi} ${_cap_exe} Conductors_EventGust.i conductors.L1.rated_breaking_strength=1.0e5 conductors.L1.hardware_rated_load=1.0e5 conductors.L2.rated_breaking_strength=1.0e5 conductors.intensity_measure=wind amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_pw_src}/check_peak_wind.py"
               WORKING_DIRECTORY ${_pw_dir})
      set_tests_properties(Conductors_Intensity_PeakWind PROPERTIES LABELS "regression;conductors" TIMEOUT 600
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_pw_dir}/run.log")
    endif()
    # the averaging window, the run's maxima and the winds kept at the peaks across a checkpoint at step 5
    # (t = 1.25 s) with a 1 s average: the window is full and trimmed before the checkpoint and the maxima exist,
    # and the restarted run's two tables must be the straight run's
    add_test_restart_parity(Conductors_Intensity_Restart Conductors_TwoLevel 5 10
        COMMON_OPTIONS "conductors.S1.rated_breaking_strength=13890.45 conductors.S1.hardware_rated_load=13892.0 conductors.intensity_measure=wind conductors.intensity_averaging_time=1"
        DATALOG "conductors/demand_table.csv conductors/intensity.csv" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
    set_tests_properties(Conductors_Intensity_Restart PROPERTIES LABELS "regression;restart-parity;conductors;multilevel")
    # a restart with another averaging time is refused: the checkpoint's window is not this run's
    add_test_restart_abort(Conductors_Intensity_RestartWindowAbort Conductors_TwoLevel 5
        "it was written with conductors.intensity_averaging_time = 3, the run has 1"
        COMMON_OPTIONS "conductors.S1.rated_breaking_strength=13890.45 conductors.intensity_measure=wind"
        RESTART_OPTIONS "conductors.intensity_averaging_time=1")
    set_tests_properties(Conductors_Intensity_RestartWindowAbort PROPERTIES LABELS "regression;conductors;abort")
  endif()
  # The intensity measure's start-up checks: an unknown value, a height or averaging time out of range or given
  # without the measure, the measure without a capacity, and a point outside the anchor level's grids (250 m is
  # above the level-1 box's top at 200 m)
  set(_im_two ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel)
  set(_im_rbs "conductors.S1.rated_breaking_strength=1.0e6")
  add_test_abort(Conductors_Intensity_UnknownAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_measure must be none or wind, got 'gust'" "${_im_rbs} conductors.intensity_measure=gust")
  add_test_abort(Conductors_Intensity_HeightRangeAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_height must be in .0, 500." "${_im_rbs} conductors.intensity_measure=wind conductors.intensity_height=0")
  add_test_abort(Conductors_Intensity_TimeRangeAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_averaging_time must be in .0, 600." "${_im_rbs} conductors.intensity_measure=wind conductors.intensity_averaging_time=-1")
  add_test_abort(Conductors_Intensity_HeightNeedsMeasureAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_height needs conductors.intensity_measure = wind" "${_im_rbs} conductors.intensity_height=20")
  add_test_abort(Conductors_Intensity_TimeNeedsMeasureAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_averaging_time needs conductors.intensity_measure = wind" "${_im_rbs} conductors.intensity_averaging_time=1")
  add_test_abort(Conductors_Intensity_NeedsCapacityAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_measure = wind needs a capacity to check" "conductors.intensity_measure=wind")
  add_test_abort(Conductors_Intensity_NotCoveredAbort ${_im_two} Conductors_TwoLevel.i
      "conductors.intensity_measure = wind: the intensity point" "${_im_rbs} conductors.intensity_measure=wind conductors.intensity_height=250")
  # a second line named like the first's dead end would share its intensity point's name
  add_test_abort(Conductors_Intensity_NameClashAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "two intensity points are named 'S1_end_a': rename a line in conductors.lines"
      "conductors.S1.rated_breaking_strength=1.0e6 conductors.intensity_measure=wind conductors.lines=S1 S1_end_a conductors.S1_end_a.end_a=300. 600. 30. conductors.S1_end_a.end_b=600. 600. 30. conductors.S1_end_a.length=301.5 conductors.S1_end_a.diameter=0.0281 conductors.S1_end_a.mass_per_length=1.628 conductors.S1_end_a.axial_stiffness=3.0e7 conductors.S1_end_a.output_root=S2")
  set_tests_properties(Conductors_Intensity_NameClashAbort PROPERTIES LABELS "regression;conductors;abort")
  set_tests_properties(Conductors_Intensity_UnknownAbort Conductors_Intensity_HeightRangeAbort Conductors_Intensity_TimeRangeAbort
                       Conductors_Intensity_HeightNeedsMeasureAbort Conductors_Intensity_TimeNeedsMeasureAbort
                       Conductors_Intensity_NeedsCapacityAbort Conductors_Intensity_NotCoveredAbort
                       PROPERTIES LABELS "regression;conductors;abort")
  # A conductor span heated by a fire below it (conductors.thermal_model = ieee738; stub only, since the sag
  # check uses the stub's elastic parabola). FLARE's engine releases a prescribed 2e5 W/m^2 over a 40 m disc
  # under the middle of a 300 m span 30 m up, in still air at 300 K with passive coupling, so the conductor's
  # temperature follows its heat balance alone. check_fire_heating.py (README.md in the case folder)
  # recomputes from the deck's numbers, independently of the C++: the hottest node's irradiance at every step
  # from the fire cells and the node positions (1e-9), its temperature stepped with its own IEEE 738 terms
  # (1e-6 K over the logged 10 digits), the thermal strain of every row and the final sag from the stub's
  # parabola (1e-6). Three layouts of the fire and the lines on two levels, which also differ in which fire
  # step the lines see first (StructureStep::fire):
  # - one level: the first step sees no fire yet (the fire steps after the lines);
  # - the lines on a level-1 patch, the fire on level 0: the fire has stepped before the first fine step;
  # - the fire on a level-1 patch (5 m fire cells), the lines on level 0: the first step sees no fire yet.
  # The restart parity carries the temperatures, the spans' lengths and the fire across a checkpoint at 10 s.
  if(ERF_MOORDYN_USE_STUB AND ERF_ENABLE_FIRE)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
      set(_fh_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FireHeating)
      set(_fh_two "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.dt_ref_ratio=2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo_indices_crse=10 6 0 erf.box1.in_box_hi_indices_crse=19 15 11")
      set(_fh_names Conductors_FireHeating Conductors_FireHeating_LinesOnFinerLevel Conductors_FireHeating_FireOnFinerLevel)
      set(_fh_opts_0 "")
      set(_fh_opts_1 "${_fh_two} erf.fire.anchor_level=0 conductors.anchor_level=-1")
      set(_fh_opts_2 "${_fh_two} erf.fire.anchor_level=1 conductors.anchor_level=0")
      set(_fh_check_0 "--dt 0.5 --fire-lags 1 --fire-dx 10")
      set(_fh_check_1 "--dt 0.25 --fire-lags 0 --fire-dx 10")
      set(_fh_check_2 "--dt 0.5 --fire-lags 1 --fire-dx 5")
      set(_fh_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
      resolve_test_exe("" "${ERF_TEST_EXE}" _fh_exe)
      foreach(_i RANGE 2)
        list(GET _fh_names ${_i} _fh_name)
        set(_fh_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_fh_name})
        file(MAKE_DIRECTORY ${_fh_dir})
        file(COPY ${_fh_src}/Conductors_FireHeating.i ${_fh_src}/input_sounding DESTINATION ${_fh_dir})
        add_test(NAME ${_fh_name}
                 COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_FireHeating.i ${_fh_opts_${_i}} amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_fh_src}/check_fire_heating.py ${_fh_check_${_i}}"
                 WORKING_DIRECTORY ${_fh_dir})
        set_tests_properties(${_fh_name} PROPERTIES LABELS "regression;conductors;fire;multilevel" TIMEOUT 600
                             PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_fh_dir}/run.log")
      endforeach()
      add_test_restart_parity(Conductors_FireHeating_Restart Conductors_FireHeating 20 40
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/conductor_temperature.dat conductors/conductor_rating.dat S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 40)
      set_tests_properties(Conductors_FireHeating_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # The strength a span loses over a fire (conductors.thermal.strength_loss = morgan): the deck of
      # Conductors_FireHeating with ten times the heat release, so that the conductor's middle passes 250 C, and a
      # rated strength (a test value) a little above the span's tension. check_strength_loss.py recomputes the
      # aluminium's loss at the weakest node from its logged temperatures with Morgan's (1979) equivalent-time rule
      # (strength_loss_reference.py, no code shared with FLARE), and requires the failure at the step where the
      # tension first passes the heated strength, with that capacity, while the tension stays below the rated one.
      # The restart parity checkpoints at 75 s, where the aluminium has lost about 17 %, and ends at 95 s, after the
      # failure: the restarted run starts from a weakened span and must fail in the same step.
      set(_sl_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_StrengthLoss)
      set(_sl_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_StrengthLoss)
      file(MAKE_DIRECTORY ${_sl_dir})
      file(COPY ${_sl_src}/Conductors_StrengthLoss.i ${_sl_src}/input_sounding DESTINATION ${_sl_dir})
      add_test(NAME Conductors_StrengthLoss
               COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_StrengthLoss.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_sl_src}/check_strength_loss.py --dt 0.5"
               WORKING_DIRECTORY ${_sl_dir})
      set_tests_properties(Conductors_StrengthLoss PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 600
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_sl_dir}/run.log")
      add_test_restart_parity(Conductors_StrengthLoss_Restart Conductors_StrengthLoss 150 190
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/conductor_strength.dat conductors/conductor_temperature.dat conductors/failures.dat S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 190)
      set_tests_properties(Conductors_StrengthLoss_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # A covered conductor over a fire (conductors.<line>.cover_thickness), with a bare one beside it. check_wire_cover.py
      # solves the metal and the cover again at the hottest node, explicit in time, on a finer grid and without shared code,
      # and requires the fire-facing surface, the mean surface and the metal within 3, 2 and 1 K, and the cover's damage
      # at the time and nodes the surface passes the limit. The restart parity checkpoints after the first
      # nodes are damaged and ends after more are.
      set(_wc_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_WireCover)
      set(_wc_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_WireCover)
      file(MAKE_DIRECTORY ${_wc_dir})
      file(COPY ${_wc_src}/Conductors_WireCover.i ${_wc_src}/input_sounding DESTINATION ${_wc_dir})
      add_test(NAME Conductors_WireCover
               COMMAND sh -c "rm -rf conductors S1*.dat B1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_WireCover.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_wc_src}/check_wire_cover.py"
               WORKING_DIRECTORY ${_wc_dir})
      set_tests_properties(Conductors_WireCover PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 600
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_wc_dir}/run.log")
      add_test_restart_parity(Conductors_WireCover_Restart Conductors_WireCover 80 120
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/conductor_cover.dat conductors/conductor_temperature.dat S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 120)
      set_tests_properties(Conductors_WireCover_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # A lattice tower that bends as a generated frame (310 members), heated by a prescribed fire disc under it
      # (conductors.thermal.towers, EN 1993-1-2), in still air with passive coupling. check_tower_heating.py
      # recomputes every member's temperature from the frame the run wrote and the fire cells, with its own steel
      # enthalpy, and the rebuilds of the frame, and requires every member within 1e-3 K and at least one rebuild.
      # The deck sets the emissivity, the convection and the tolerance away from their defaults, so the check shows
      # each key is read. The same three layouts as Conductors_FireHeating (the tower on the refined level in the
      # second). The restart parity checkpoints at 270 s, after the frame's first rebuild (260 s), so the restarted
      # frame is a heated one.
      set(_tf_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TowerFireHeating)
      set(_tf_names Conductors_TowerFireHeating Conductors_TowerFireHeating_TowerOnFinerLevel Conductors_TowerFireHeating_FireOnFinerLevel)
      set(_tf_check_0 "--dt 2 --fire-lags 1 --fire-dx 10")
      set(_tf_check_1 "--dt 1 --fire-lags 0 --fire-dx 10")
      set(_tf_check_2 "--dt 2 --fire-lags 1 --fire-dx 5")
      foreach(_i RANGE 2)
        list(GET _tf_names ${_i} _tf_name)
        set(_tf_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_tf_name})
        file(MAKE_DIRECTORY ${_tf_dir})
        file(COPY ${_tf_src}/Conductors_TowerFireHeating.i ${_tf_src}/input_sounding DESTINATION ${_tf_dir})
        add_test(NAME ${_tf_name}
                 COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_TowerFireHeating.i ${_fh_opts_${_i}} amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_tf_src}/check_tower_heating.py ${_tf_check_${_i}}"
                 WORKING_DIRECTORY ${_tf_dir})
        set_tests_properties(${_tf_name} PROPERTIES LABELS "regression;conductors;fire;multilevel" TIMEOUT 900
                             PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_tf_dir}/run.log")
      endforeach()
      add_test_restart_parity(Conductors_TowerFireHeating_Restart Conductors_TowerFireHeating 135 150
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/tower_temperature.dat conductors/tower_S1_t1_member_temperature.dat conductors/towers.dat"
          DATALOG_SIGDIGITS 10 CHK_LEG_END 150)
      set_tests_properties(Conductors_TowerFireHeating_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # a restart without the towers' heating from a checkpoint whose frame was rebuilt hot: refused by the frame's own check
      add_test_restart_abort(Conductors_TowerFireHeating_RestartUnheatedAbort Conductors_TowerFireHeating 135
          "so the restart needs conductors.thermal.towers = true" RESTART_OPTIONS "conductors.thermal.towers=false")
      set_tests_properties(Conductors_TowerFireHeating_RestartUnheatedAbort PROPERTIES LABELS "regression;conductors;fire;abort")
      # Motivation: a tubular steel pole (conductors.<type>.structure = pole) must carry the wind and the line on one
      # foundation, be checked in bending by ASCE/SEI 48-19 and heat as a tube. Conductors_SteelPole stands a 12-sided
      # pole in a prescribed 25 m/s wind beside a prescribed fire. check_steel_pole.py recomputes the members' sections,
      # the drag, the foundation's shear, overturning moment and vertical load, the base segment's utilisation cold and
      # heated past 400 C, and the capacity record (the overturning moment is over its allowable from the first step);
      # check_tower_heating.py recomputes every member's temperature with the tube's area, perimeter and width.
      # No gold files. The restart parity checkpoints at 270 s, after the frame has been rebuilt hot.
      set(_sp_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_SteelPole)
      set(_sp_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_SteelPole)
      file(MAKE_DIRECTORY ${_sp_dir})
      file(COPY ${_sp_src}/Conductors_SteelPole.i ${_sp_src}/input_sounding DESTINATION ${_sp_dir})
      add_test(NAME Conductors_SteelPole
               COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_SteelPole.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_sp_src}/check_steel_pole.py && \"${Python3_EXECUTABLE}\" -I ${_tf_src}/check_tower_heating.py --dt 2 --fire-lags 1 --fire-dx 10 --flux 1.6e6 --min-rebuilds 5"
               WORKING_DIRECTORY ${_sp_dir})
      set_tests_properties(Conductors_SteelPole PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 900
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_sp_dir}/run.log")
      add_test_restart_parity(Conductors_SteelPole_Restart Conductors_SteelPole 135 150
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/tower_temperature.dat conductors/tower_S1_t1_member_temperature.dat conductors/towers.dat conductors/capacities.csv conductors/failures.dat"
          DATALOG_SIGDIGITS 10 CHK_LEG_END 150)
      set_tests_properties(Conductors_SteelPole_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # With conductors.tower_failure = release the pole, over its allowable overturning moment from the first step,
      # lets go of its line: one row in tower_failures.dat and in breaks.dat by the footing_overturning component, and
      # the console gives the moment in N m (check_steel_pole.py --release). 4 steps.
      add_test(NAME Conductors_SteelPole_Release
               COMMAND sh -c "rm -rf rel && mkdir rel && cd rel && cp ../Conductors_SteelPole.i ../input_sounding . && ${_fh_mpi} ${_fh_exe} Conductors_SteelPole.i amrex.call_addr2line=0 max_step=4 conductors.failure_break=true conductors.ground_contact=true conductors.tower_failure=release > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_sp_src}/check_steel_pole.py --release"
               WORKING_DIRECTORY ${_sp_dir})
      set_tests_properties(Conductors_SteelPole_Release PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 600
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_sp_dir}/rel/run.log")
      # a prestressed concrete pole heated by a fire beside it, whose lower members spall: the moments, the walls'
      # temperatures, the spalling, the loads and the utilisation against a script that shares no code with ERF
      set(_cp_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_ConcretePole)
      set(_cp_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_ConcretePole)
      file(MAKE_DIRECTORY ${_cp_dir})
      file(COPY ${_cp_src}/Conductors_ConcretePole.i ${_cp_src}/input_sounding DESTINATION ${_cp_dir})
      add_test(NAME Conductors_ConcretePole
               COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_ConcretePole.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_cp_src}/check_concrete_pole.py"
               WORKING_DIRECTORY ${_cp_dir})
      set_tests_properties(Conductors_ConcretePole PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 900
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_cp_dir}/run.log")
      add_test_restart_parity(Conductors_ConcretePole_Restart Conductors_ConcretePole 135 150
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/concrete_heat.dat conductors/tower_S1_t1_member_concrete.dat conductors/towers.dat conductors/capacities.csv"
          DATALOG_SIGDIGITS 10 CHK_LEG_END 150)
      set_tests_properties(Conductors_ConcretePole_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # a steel pole's line beside it: the steel members' air temperatures are sampled in the same call, ahead of the
      # concrete's, and the concrete pole's logs must be those of the pole alone to the last digit
      file(COPY ${_cp_src}/Conductors_ConcreteSteelPoles.i DESTINATION ${_cp_dir})
      add_test(NAME Conductors_ConcreteSteelPoles
               COMMAND sh -c "rm -rf alone both && mkdir alone both && cp Conductors_ConcretePole.i input_sounding alone && cp Conductors_ConcretePole.i Conductors_ConcreteSteelPoles.i input_sounding both && (cd alone && ${_fh_mpi} ${_fh_exe} Conductors_ConcretePole.i max_step=40 amrex.call_addr2line=0 > run.log 2>&1) && (cd both && ${_fh_mpi} ${_fh_exe} Conductors_ConcreteSteelPoles.i max_step=40 amrex.call_addr2line=0 > run.log 2>&1) && cmp alone/conductors/concrete_heat.dat both/conductors/concrete_heat.dat && cmp alone/conductors/tower_S1_t1_member_concrete.dat both/conductors/tower_S1_t1_member_concrete.dat && test -s both/conductors/tower_S2_t1_member_temperature.dat"
               WORKING_DIRECTORY ${_cp_dir})
      set_tests_properties(Conductors_ConcreteSteelPoles PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 900 PROCESSORS 2)
      # a restart without the heating from a checkpoint with a spalled member: refused
      add_test_restart_abort(Conductors_ConcretePole_RestartUnheatedAbort Conductors_ConcretePole 135
          "has spalled in the checkpoint, so the restart needs conductors.thermal.towers = true" RESTART_OPTIONS "conductors.thermal.towers=false")
      set_tests_properties(Conductors_ConcretePole_RestartUnheatedAbort PROPERTIES LABELS "regression;conductors;fire;abort")
      # nor with the wall split into another number of rings (the deck's 48 are not the default)
      add_test_restart_abort(Conductors_ConcretePole_RestartCellsAbort Conductors_ConcretePole 135
          "has concrete_cells = 48, spall_depth = 0.025000 and strand_depth = 0.030480 there" RESTART_OPTIONS "conductors.spun.concrete_cells=40")
      set_tests_properties(Conductors_ConcretePole_RestartCellsAbort PROPERTIES LABELS "regression;conductors;fire;abort")
      # nor from a checkpoint whose first member has its whole wall (48 rings) while the frame has it spalled
      add_test(NAME Conductors_ConcretePole_RestartMismatchAbort
               COMMAND sh -c "rm -rf mismatch && mkdir mismatch && cd mismatch && cp ../Conductors_ConcretePole.i ../input_sounding . && ${_fh_mpi} ${_fh_exe} Conductors_ConcretePole.i max_step=60 erf.check_int=60 amrex.call_addr2line=0 > run.log 2>&1 && f=chk00060/conductors/concrete_heat && awk 'NR==3{\$3=48}{print}' $f > edited && ! cmp -s $f edited && mv edited $f && ! ${_fh_mpi} ${_fh_exe} Conductors_ConcretePole.i max_step=61 erf.restart=chk00060 amrex.call_addr2line=0 > restart.log 2>&1 && grep -q 'has spalled in its frame but not in its wall' restart.log"
               WORKING_DIRECTORY ${_cp_dir})
      set_tests_properties(Conductors_ConcretePole_RestartMismatchAbort PROPERTIES LABELS "regression;conductors;fire;abort" TIMEOUT 600 PROCESSORS 2)
      # inputs that the run does not use are named
      add_test(NAME Conductors_ConcretePole_UnusedKeysNamed
               COMMAND sh -c "mkdir -p unused && cd unused && cp ../Conductors_ConcretePole.i ../input_sounding . && ${_fh_mpi} ${_fh_exe} Conductors_ConcretePole.i max_step=1 conductors.thermal.towers=false amrex.call_addr2line=0 > off.log 2>&1 && grep -q 'conductors.spun.spall_depth is not used: conductors.thermal.towers is false' off.log && grep -q 'conductors.spun.concrete_cells is not used' off.log && ${_fh_mpi} ${_fh_exe} Conductors_ConcretePole.i max_step=1 conductors.thermal.tower_reduction_tolerance=0.02 amrex.call_addr2line=0 > on.log 2>&1 && grep -q 'conductors.thermal.tower_reduction_tolerance is not used' on.log && ! grep -q 'spall_depth is not used' on.log"
               WORKING_DIRECTORY ${_cp_dir})
      set_tests_properties(Conductors_ConcretePole_UnusedKeysNamed PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 600 PROCESSORS 2)
      # Motivation: a wood pole (conductors.<type>.structure = wood_pole) must carry the wind and the line on one
      # foundation, be checked on its bending strength (RUS Bulletin 1724E-200) and lose section where a fire chars it.
      # Conductors_WoodPole stands the bulletin's Douglas fir 55 ft class 1 pole in a prescribed 25 m/s wind beside a
      # prescribed fire whose irradiance is over char_onset_flux on the five lowest segments only. check_wood_pole.py
      # recomputes every member's irradiance and char depth, the frame's rebuilds, the foundation's loads, the governing
      # utilisation cold and charred, and the capacity record. No gold files. The restart parity checkpoints at 270 s,
      # after the frame has been rebuilt on reduced sections.
      set(_wp_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_WoodPole)
      set(_wp_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_WoodPole)
      file(MAKE_DIRECTORY ${_wp_dir})
      file(COPY ${_wp_src}/Conductors_WoodPole.i ${_wp_src}/input_sounding DESTINATION ${_wp_dir})
      add_test(NAME Conductors_WoodPole
               COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_WoodPole.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_wp_src}/check_wood_pole.py"
               WORKING_DIRECTORY ${_wp_dir})
      set_tests_properties(Conductors_WoodPole PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 900
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_wp_dir}/run.log")
      add_test_restart_parity(Conductors_WoodPole_Restart Conductors_WoodPole 135 150
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/wood_char.dat conductors/tower_S1_t1_member_char.dat conductors/towers.dat conductors/capacities.csv"
          DATALOG_SIGDIGITS 10 CHK_LEG_END 150)
      set_tests_properties(Conductors_WoodPole_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # a restart without the charring from a checkpoint whose frame was rebuilt on charred sections: refused
      add_test_restart_abort(Conductors_WoodPole_RestartUncharredAbort Conductors_WoodPole 135
          "is charred in the checkpoint, so the restart needs conductors.thermal.towers = true" RESTART_OPTIONS "conductors.thermal.towers=false")
      set_tests_properties(Conductors_WoodPole_RestartUncharredAbort PROPERTIES LABELS "regression;conductors;fire;abort")
      # inputs that the run does not use are named: the char keys without conductors.thermal.towers, and the steel's
      # heating keys when the only towers the fire acts on are wood poles
      add_test(NAME Conductors_WoodPole_UnusedKeysNamed
               COMMAND sh -c "mkdir -p unused && cd unused && cp ../Conductors_WoodPole.i ../input_sounding . && ${_fh_mpi} ${_fh_exe} Conductors_WoodPole.i max_step=1 conductors.thermal.towers=false amrex.call_addr2line=0 > off.log 2>&1 && grep -q 'conductors.wood.char_onset_flux is not used: conductors.thermal.towers is false' off.log && grep -q 'conductors.wood.zero_strength_time is not used' off.log && ${_fh_mpi} ${_fh_exe} Conductors_WoodPole.i max_step=1 conductors.thermal.tower_emissivity=0.8 amrex.call_addr2line=0 > on.log 2>&1 && grep -q 'conductors.thermal.tower_emissivity is not used: the towers that the fire acts on are wood poles' on.log && ! grep -q 'char_onset_flux is not used' on.log"
               WORKING_DIRECTORY ${_wp_dir})
      set_tests_properties(Conductors_WoodPole_UnusedKeysNamed PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 600 PROCESSORS 2)
      # Conductors_WoodSteelPoles: the same wood pole with a second line on a tubular steel pole, so that one run chars
      # wood and heats steel. The wood pole's numbers must be those of Conductors_WoodPole; the steel pole must warm.
      set(_ws_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_WoodSteelPoles)
      set(_ws_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_WoodSteelPoles)
      file(MAKE_DIRECTORY ${_ws_dir})
      file(COPY ${_ws_src}/Conductors_WoodSteelPoles.i ${_ws_src}/input_sounding DESTINATION ${_ws_dir})
      add_test(NAME Conductors_WoodSteelPoles
               COMMAND sh -c "rm -rf conductors S1*.dat S2*.dat && ${_fh_mpi} ${_fh_exe} Conductors_WoodSteelPoles.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_wp_src}/check_wood_pole.py --steel-tower S2_t1"
               WORKING_DIRECTORY ${_ws_dir})
      set_tests_properties(Conductors_WoodSteelPoles PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 900
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_ws_dir}/run.log")
      add_test_restart_parity(Conductors_WoodSteelPoles_Restart Conductors_WoodSteelPoles 135 150
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/wood_char.dat conductors/tower_S1_t1_member_char.dat conductors/tower_temperature.dat conductors/tower_S2_t1_member_temperature.dat conductors/towers.dat conductors/capacities.csv"
          DATALOG_SIGDIGITS 10 CHK_LEG_END 150)
      set_tests_properties(Conductors_WoodSteelPoles_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # Conductors_WoodHFrame: two of the same poles 12.5 ft apart under one cross-arm, with the X-brace of the
      # bulletin's Table 13-3 (conductors.<type>.structure = wood_h_frame), in the same wind beside the same fire.
      # check_wood_h_frame.py solves the frame with its own beam model and compares each pole's foundation load, the
      # governing utilisation cold and charred (a charred brace as a column, Eq. 13-17), the cross-arm's displacement
      # on the rebuilt frame, the char depths and the capacity record. No gold files.
      set(_hf_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_WoodHFrame)
      set(_hf_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_WoodHFrame)
      file(MAKE_DIRECTORY ${_hf_dir})
      file(COPY ${_hf_src}/Conductors_WoodHFrame.i ${_hf_src}/input_sounding DESTINATION ${_hf_dir})
      add_test(NAME Conductors_WoodHFrame
               COMMAND sh -c "rm -rf conductors S1*.dat && ${_fh_mpi} ${_fh_exe} Conductors_WoodHFrame.i amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_hf_src}/check_wood_h_frame.py"
               WORKING_DIRECTORY ${_hf_dir})
      set_tests_properties(Conductors_WoodHFrame PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 900
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_hf_dir}/run.log")
      add_test_restart_parity(Conductors_WoodHFrame_Restart Conductors_WoodHFrame 135 150
          COMMON_OPTIONS "erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity"
          DATALOG "conductors/wood_char.dat conductors/tower_S1_t1_member_char.dat conductors/towers.dat conductors/capacities.csv"
          DATALOG_SIGDIGITS 10 CHK_LEG_END 150)
      set_tests_properties(Conductors_WoodHFrame_Restart PROPERTIES LABELS "regression;restart-parity;conductors;fire")
      # a steep brace whose joints lie on segment ends (2 and 8 segments up), under a shorter cross-arm: the frame is
      # generated with shared joints, and the braces' drag nodes, a quarter of the diagonal from a joint, are tied
      add_test(NAME Conductors_WoodHFrame_SteepBrace
               COMMAND sh -c "mkdir -p steep && cd steep && cp ../Conductors_WoodHFrame.i ../input_sounding . && ${_fh_mpi} ${_fh_exe} Conductors_WoodHFrame.i max_step=2 conductors.hframe.arm_length=4.2 \"conductors.hframe.x_brace=2.8956 11.5824\" amrex.call_addr2line=0 > run.log 2>&1 && grep -q '30 nodes, 32 members' run.log"
               WORKING_DIRECTORY ${_hf_dir})
      set_tests_properties(Conductors_WoodHFrame_SteepBrace PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 600 PROCESSORS 2)
      # a restart with other poles' spacing, or another brace timber: the saved motion is another frame's, refused
      add_test_restart_abort(Conductors_WoodHFrame_RestartSpacingAbort Conductors_WoodHFrame 135
          "is not the one the checkpoint was written for" RESTART_OPTIONS "conductors.hframe.pole_spacing=3.9")
      add_test_restart_abort(Conductors_WoodHFrame_RestartBraceAbort Conductors_WoodHFrame 135
          "is not the one the checkpoint was written for" RESTART_OPTIONS "\"conductors.hframe.brace_timber=0.08 0.11\"")
      # the brace's timber on its side: the same mass and joints, another stiffness
      add_test_restart_abort(Conductors_WoodHFrame_RestartTurnedBraceAbort Conductors_WoodHFrame 135
          "is not the one the checkpoint was written for" RESTART_OPTIONS "\"conductors.hframe.brace_timber=0.111125 0.085725\"")
      set_tests_properties(Conductors_WoodHFrame_RestartSpacingAbort Conductors_WoodHFrame_RestartBraceAbort Conductors_WoodHFrame_RestartTurnedBraceAbort
                           PROPERTIES LABELS "regression;conductors;fire;abort")
      # The fire-under-a-line benchmark's switch (Structures/Exec/FireUnderLine): its own decks, shortened to 80 s
      # with a 450 m line fire lit at 5 s, 50 m upwind of the line's middle span, once with erf.fire.fire_atm_feedback = 0 and
      # once with 1. check_feedback.py requires the air at the line to warm by more than 1 K with feedback on, and
      # the air at every span to move by less than 1 % of that rise with feedback off while the fire's radiation
      # reaches the line (34 K and 0.08 K here; a mutant that injects the heat whatever the multiplier fails it).
      # The benchmark's comparison of the two runs rests on this.
      set(_fu_src ${PROJECT_SOURCE_DIR}/Structures/Exec/FireUnderLine)
      set(_fu_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/FireUnderLine_Feedback)
      file(MAKE_DIRECTORY ${_fu_dir})
      set(_fu_opts "max_step=160 stop_time=80.25 erf.fire.ignition.polygon_time=5 erf.fire.ignition.polygon_file=test_line.csv erf.plot_int_1=-1 erf.check_int=-1 erf.fire.plot_int=-1 amrex.call_addr2line=0")
      set(_fu_run "rm -rf $d && mkdir $d && cd $d && cp ${_fu_src}/flow.inputs ${_fu_src}/inputs_spinup ${_fu_src}/inflow_profile ${_fu_src}/input_sounding . && echo '1150 775' > test_line.csv && echo '1150 1225' >> test_line.csv && ${_fh_mpi} ${_fh_exe} inputs_spinup ${_fu_opts} erf.fire.fire_atm_feedback=$f > run.log 2>&1 && cd ..")
      add_test(NAME FireUnderLine_Feedback
               COMMAND sh -c "d=off f=0 && ${_fu_run} && d=on f=1 && ${_fu_run} && \"${Python3_EXECUTABLE}\" -I ${_fu_src}/check_feedback.py off on"
               WORKING_DIRECTORY ${_fu_dir})
      set_tests_properties(FireUnderLine_Feedback PROPERTIES LABELS "regression;conductors;fire" TIMEOUT 1200
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_fu_dir}/off/run.log;${_fu_dir}/on/run.log")
    endif()
  endif()
  # The clear sky's sun by the date on a moving span (conductors.thermal.solar_model = clear_sky), read from a deck:
  # an east-west span at the mean solar noon of 21 June at 40 N and 1500 m. check_clear_sky.py (README.md in the
  # case folder) works out IEEE Std 738-2012's flux for that sun and elevation and bounds the last column of both
  # logs by it, and compares the rating and the first temperature with the standard's balance; at 75 E it is night
  # and every flux is 0.
  if(ERF_MOORDYN_USE_STUB)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
      set(_cs_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_ClearSky)
      set(_cs_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
      resolve_test_exe("" "${ERF_TEST_EXE}" _cs_exe)
      set(_cs_check "\"${Python3_EXECUTABLE}\" -I ${_cs_src}/check_clear_sky.py --deck Conductors_ClearSky.i")
      # Two more winds put the balance on its other branches: 0.40 m/s at 60 degrees to the span (the low-Reynolds
      # forced convection of eq 9 and every term of the wind-angle factor), and still air (natural convection, eq 7). --branch
      # asks that the named loss is the largest in every rating row
      foreach(_cs_case "Conductors_ClearSky||--sun-is up" "Conductors_ClearSkyAtNight|erf.rad_cons_lon=75|--lon 75 --sun-is down"
                       "Conductors_ClearSkyLightWind|'conductors.prescribed_velocity=0.2 0.35 0.'|--sun-is up --branch low_reynolds"
                       "Conductors_ClearSkyStillAir|'conductors.prescribed_velocity=0. 0. 0.'|--sun-is up --branch natural")
        string(REPLACE "|" ";" _cs_parts "${_cs_case}")
        list(GET _cs_parts 0 _cs_name)
        list(GET _cs_parts 1 _cs_opts)
        list(GET _cs_parts 2 _cs_args)
        set(_cs_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_cs_name})
        file(MAKE_DIRECTORY ${_cs_dir})
        file(COPY ${_cs_src}/Conductors_ClearSky.i DESTINATION ${_cs_dir})
        add_test(NAME ${_cs_name}
                 COMMAND sh -c "rm -rf conductors S1* && ${_cs_mpi} ${_cs_exe} Conductors_ClearSky.i amrex.call_addr2line=0 ${_cs_opts} > run.log 2>&1 && ${_cs_check} ${_cs_args}"
                 WORKING_DIRECTORY ${_cs_dir})
        set_tests_properties(${_cs_name} PROPERTIES LABELS "regression;conductors" TIMEOUT 600 PROCESSORS 2
                             ATTACHED_FILES_ON_FAIL "${_cs_dir}/run.log")
      endforeach()
      # The same span with the sun's flux scaled by ERF's radiation (conductors.thermal.solar_model = erf_radiation):
      # the noon of 21 December under a grey haze of the two-stream model. check_erf_radiation.py (README.md in the
      # case folder) bounds the logged flux by S0 exp(-n tau / mu0) for the layers above the span, and by the clear
      # sky's on the first step, where the model has no fluxes yet. With a thin haze the index is 1 and every row is
      # the clear sky's; a restart from step 5 takes the clear sky's flux on its first step and the haze's after it
      set(_er_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_ErfRadiation)
      set(_er_check "\"${Python3_EXECUTABLE}\" -I ${_er_src}/check_erf_radiation.py --deck Conductors_ErfRadiation.i")
      set(_er_run "${_cs_mpi} ${_cs_exe} Conductors_ErfRadiation.i amrex.call_addr2line=0")
      foreach(_er_case "Conductors_ErfRadiation|${_er_run} > run.log 2>&1 && ${_er_check}"
                       "Conductors_ErfRadiationThinHaze|${_er_run} erf.radiation.tau_per_layer=0.001 > run.log 2>&1 && ${_er_check} --tau 0.001 --mode clear"
                       "Conductors_ErfRadiationRestart|${_er_run} max_step=5 erf.check_file=chk erf.check_int=5 > run.log 2>&1 && ${_er_run} erf.restart=chk00005 erf.check_file=rst/chk > restart.log 2>&1 && ${_er_check} --clear-times 0.5 3.0")
        string(REPLACE "|" ";" _er_parts "${_er_case}")
        list(GET _er_parts 0 _er_name)
        list(GET _er_parts 1 _er_cmd)
        set(_er_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_er_name})
        file(MAKE_DIRECTORY ${_er_dir})
        file(COPY ${_er_src}/Conductors_ErfRadiation.i DESTINATION ${_er_dir})
        add_test(NAME ${_er_name} COMMAND sh -c "rm -rf conductors S1* chk0* rst && ${_er_cmd}" WORKING_DIRECTORY ${_er_dir})
        set_tests_properties(${_er_name} PROPERTIES LABELS "regression;conductors" TIMEOUT 600 PROCESSORS 2
                             ATTACHED_FILES_ON_FAIL "${_er_dir}/run.log;${_er_dir}/restart.log")
      endforeach()
    endif()
  endif()
  # The thermal model's start-up checks: an unknown model, a missing conductor property, a value out of range,
  # and a fire without the radiative fraction
  add_test_abort(Conductors_Thermal_UnknownModelAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.thermal_model must be none or ieee738, got 'cigre'" "conductors.thermal_model=cigre")
  add_test_abort(Conductors_Thermal_MissingPropertyAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.S1.heat_capacity is needed with conductors.thermal_model = ieee738"
      "conductors.thermal_model=ieee738 conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.thermal_expansion=1.9e-5")
  add_test_abort(Conductors_Thermal_RangeAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.S1.absorptivity must be in .0, 1."
      "conductors.thermal_model=ieee738 conductors.S1.absorptivity=1.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5")
  add_test_abort(Conductors_Thermal_SurroundingsRateAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.thermal.surroundings_rate must be in .0, 3600. K/h"
      "conductors.thermal_model=ieee738 conductors.thermal.surroundings_rate=-1 conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5")
  # The sun's flux: an unknown solar_model, and the clear sky by date without a start date
  add_test_abort(Conductors_Thermal_SolarModelAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.thermal.solar_model must be constant, clear_sky or erf_radiation, got 'clouds'"
      "conductors.thermal_model=ieee738 conductors.thermal.solar_model=clouds conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5")
  # erf_radiation without a radiation model that hands its fluxes over (the deck of the case, with the model taken out)
  add_test_abort(Conductors_Thermal_ErfRadiationNeedsModelAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_ErfRadiation
      Conductors_ErfRadiation.i "erf.radiation_model must be TwoStream or RRTMGP, got 'none' .needed by conductors.thermal.solar_model = erf_radiation."
      "erf.radiation_model=None")
  add_test_abort(Conductors_Thermal_ClearSkyNeedsDateAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "start_datetime must be given as .* .needed by conductors.thermal.solar_model = clear_sky."
      "conductors.thermal_model=ieee738 conductors.thermal.solar_model=clear_sky conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5")
  # the lines' elevation reaches the clear sky's flux, whose elevation factor is fitted up to 4000 m
  add_test_abort(Conductors_Thermal_ClearSkyElevationAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.thermal.elevation must be in .-500, 4000. m with conductors.thermal.solar_model = clear_sky"
      "conductors.thermal_model=ieee738 conductors.thermal.solar_model=clear_sky conductors.thermal.elevation=5000 conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5")
  # The span ratings: without the thermal model, and a limit out of range
  add_test_abort(Conductors_Rating_NeedsModelAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.S1.max_operating_temperature needs conductors.thermal_model = ieee738"
      "conductors.S1.max_operating_temperature=100")
  add_test_abort(Conductors_Rating_RangeAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.S1.max_operating_temperature must be in .0, 300."
      "conductors.thermal_model=ieee738 conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5 conductors.S1.max_operating_temperature=400")
  # The strength lost to heating: without the thermal model, an unknown model, no rated strength to lower, the two
  # keys without a default, and values out of range
  set(_sl_thermal "conductors.thermal_model=ieee738 conductors.S1.absorptivity=0.5 conductors.S1.emissivity=0.5 conductors.S1.heat_capacity=1310 conductors.S1.thermal_expansion=1.9e-5")
  set(_sl_wind ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind)
  add_test_abort(Conductors_StrengthLoss_NeedsModelAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.thermal.strength_loss = harvey needs conductors.thermal_model = ieee738" "conductors.thermal.strength_loss=harvey")
  add_test_abort(Conductors_StrengthLoss_UnknownModelAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.thermal.strength_loss must be none, morgan or harvey, got .larson." "${_sl_thermal} conductors.thermal.strength_loss=larson")
  add_test_abort(Conductors_StrengthLoss_NeedsStrengthAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.thermal.strength_loss = morgan needs a line with a rated_breaking_strength" "${_sl_thermal} conductors.thermal.strength_loss=morgan")
  add_test_abort(Conductors_StrengthLoss_NeedsStrandAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.strand_diameter is needed with conductors.thermal.strength_loss"
      "${_sl_thermal} conductors.thermal.strength_loss=morgan conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.aluminum_strength_fraction=0.5")
  add_test_abort(Conductors_StrengthLoss_NeedsShareAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.aluminum_strength_fraction is needed with conductors.thermal.strength_loss"
      "${_sl_thermal} conductors.thermal.strength_loss=harvey conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.strand_diameter=4.44e-3")
  add_test_abort(Conductors_StrengthLoss_StrandRangeAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.strand_diameter must be in .0.001, 0.006. m"
      "${_sl_thermal} conductors.thermal.strength_loss=morgan conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.strand_diameter=4.44 conductors.S1.aluminum_strength_fraction=0.5")
  add_test_abort(Conductors_StrengthLoss_ShareRangeAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.aluminum_strength_fraction must be in .0, 1."
      "${_sl_thermal} conductors.thermal.strength_loss=harvey conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.strand_diameter=4.44e-3 conductors.S1.aluminum_strength_fraction=46")
  # a share of 0 leaves a line out of the model; the only line with a rated strength left out is refused
  add_test_abort(Conductors_StrengthLoss_NothingFollowedAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.thermal.strength_loss = morgan: every line with a rated_breaking_strength has aluminum_strength_fraction = 0"
      "${_sl_thermal} conductors.thermal.strength_loss=morgan conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.aluminum_strength_fraction=0")
  add_test_abort(Conductors_StrengthLoss_RodRangeAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.strand_diameter and draw_rod_diameter must give a reduction in area"
      "${_sl_thermal} conductors.thermal.strength_loss=morgan conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.strand_diameter=4.44e-3 conductors.S1.aluminum_strength_fraction=0.5 conductors.S1.draw_rod_diameter=5.0e-3")
  add_test_abort(Conductors_StrengthLoss_AlloyAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.strand_alloy must be 1350 or 6201, got .7075."
      "${_sl_thermal} conductors.thermal.strength_loss=morgan conductors.S1.rated_breaking_strength=1.4e5 conductors.S1.strand_diameter=4.44e-3 conductors.S1.aluminum_strength_fraction=0.5 conductors.S1.strand_alloy=7075")
  # A covered conductor: without the thermal model, without its two needed keys, and values out of range
  add_test_abort(Conductors_WireCover_NeedsModelAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.cover_thickness needs conductors.thermal_model = ieee738" "conductors.S1.cover_thickness=4e-3")
  add_test_abort(Conductors_WireCover_NeedsConductivityAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.cover_conductivity is needed with cover_thickness" "${_sl_thermal} conductors.S1.cover_thickness=4e-3")
  add_test_abort(Conductors_WireCover_NeedsHeatCapacityAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.cover_heat_capacity is needed with cover_thickness"
      "${_sl_thermal} conductors.S1.cover_thickness=4e-3 conductors.S1.cover_conductivity=0.3")
  add_test_abort(Conductors_WireCover_ThicknessRangeAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.cover_thickness must be at least 1e-5 m and below half the diameter"
      "${_sl_thermal} conductors.S1.cover_thickness=4.0 conductors.S1.cover_conductivity=0.3 conductors.S1.cover_heat_capacity=2e6")
  add_test_abort(Conductors_WireCover_CellsRangeAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.cover_cells must be in .4, 200."
      "${_sl_thermal} conductors.S1.cover_thickness=4e-3 conductors.S1.cover_conductivity=0.3 conductors.S1.cover_heat_capacity=2e6 conductors.S1.cover_cells=3")
  add_test_abort(Conductors_WireCover_DamageRangeAbort ${_sl_wind} Conductors_PrescribedWind.i
      "conductors.S1.cover_damage_temperature must be in .50, 1000. C"
      "${_sl_thermal} conductors.S1.cover_thickness=4e-3 conductors.S1.cover_conductivity=0.3 conductors.S1.cover_heat_capacity=2e6 conductors.S1.cover_damage_temperature=10")
  # The towers' heating: without the conductors' thermal model, without a frame tower, with a type's steel_temperature,
  # a value out of range, and a member that reaches 1200 C (a fire 500 times the case's).
  add_test_abort(Conductors_Thermal_TowersNeedModelAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.thermal.towers = true needs conductors.thermal_model = ieee738" "conductors.thermal.towers=true")
  if(ERF_ENABLE_FIRE AND ERF_MOORDYN_USE_STUB)
    # the fire deck without its radiative_fraction line (the command line cannot remove a key)
    set(_fn_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_Thermal_FireNeedsFractionAbort)
    file(MAKE_DIRECTORY ${_fn_dir})
    file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FireHeating/input_sounding DESTINATION ${_fn_dir})
    resolve_test_exe("" "${ERF_TEST_EXE}" _fn_exe)
    add_test(NAME Conductors_Thermal_FireNeedsFractionAbort
             COMMAND sh -c "sed '/radiative_fraction/d' ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FireHeating/Conductors_FireHeating.i > nofraction.i && ${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${_fn_exe} nofraction.i max_step=1 amrex.call_addr2line=0 > run.log 2>&1 && { echo 'the run did not stop'; exit 1; }; grep -q 'conductors.thermal.radiative_fraction is needed when the run has a fire' run.log"
             WORKING_DIRECTORY ${_fn_dir})
    set_tests_properties(Conductors_Thermal_FireNeedsFractionAbort PROPERTIES LABELS "regression;conductors;fire;abort" TIMEOUT 300
                         ATTACHED_FILES_ON_FAIL "${_fn_dir}/run.log")
    set(_tf_case ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TowerFireHeating)
    add_test_abort(Conductors_Thermal_TowersNeedFrameAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FireHeating
        Conductors_FireHeating.i "conductors.thermal.towers = true needs a tower that bends as a frame" "conductors.thermal.towers=true max_step=1")
    add_test_abort(Conductors_Thermal_TowerSteelTemperatureAbort ${_tf_case} Conductors_TowerFireHeating.i
        "conductors.lattice.steel_temperature cannot be set with conductors.thermal.towers = true"
        "conductors.lattice.steel_temperature=300 max_step=1")
    add_test_abort(Conductors_Thermal_TowerRangeAbort ${_tf_case} Conductors_TowerFireHeating.i
        "conductors.thermal.tower_emissivity must be in .0, 1.." "conductors.thermal.tower_emissivity=0 max_step=1")
    add_test_abort(Conductors_Thermal_TowerMeltsAbort ${_tf_case} Conductors_TowerFireHeating.i
        "EN 1993-1-2's steel keeps no strength or stiffness at 1200 C" "erf.fire.prescribed_heat.flux=1.0e8 max_step=20")
    # a pole's inputs: each lattice-only key, a missing or too thin wall, and a pole key on a lattice type stop the run
    set(_sp_case ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_SteelPole)
    add_test_abort(Conductors_SteelPole_StructureAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.structure must be lattice, pole, concrete_pole, wood_pole or wood_h_frame, not .tube." "conductors.pole.structure=tube max_step=1")
    add_test_abort(Conductors_SteelPole_SolidityAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.solidity is not given with conductors.pole.structure = pole" "conductors.pole.solidity=0.2 max_step=1")
    add_test_abort(Conductors_SteelPole_UpliftAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.allowable_uplift is not given with conductors.pole.structure = pole" "conductors.pole.allowable_uplift=1e5 max_step=1")
    add_test_abort(Conductors_SteelPole_PanelsAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.frame_panels is not given with conductors.pole.structure = pole" "conductors.pole.frame_panels=8 max_step=1")
    add_test_abort(Conductors_SteelPole_DiagonalAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.diagonal_wind_factor is not given with conductors.pole.structure = pole" "conductors.pole.diagonal_wind_factor=false max_step=1")
    add_test_abort(Conductors_SteelPole_WallAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.pole_wall must be finite and positive" "conductors.pole.pole_wall=0 max_step=1")
    add_test_abort(Conductors_SteelPole_SegmentsAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.segments = 4 is too few for the shaft.s taper" "conductors.pole.segments=4 max_step=1")
    add_test_abort(Conductors_SteelPole_ThinWallAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.pole_wall is too thin for the shaft.s diameter" "conductors.pole.pole_wall=0.003 conductors.pole.pole_bend_radius=0 max_step=1")
    add_test_abort(Conductors_SteelPole_SidesAbort ${_sp_case} Conductors_SteelPole.i
        "must have 0 .round., 8, 12 or 16 sides" "conductors.pole.pole_sides=6 max_step=1")
    add_test_abort(Conductors_SteelPole_SixteenSidesAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.drag_coefficient is needed with conductors.pole.pole_sides = 16" "conductors.pole.pole_sides=16 max_step=1")
    add_test_abort(Conductors_SteelPole_BendRadiusAbort ${_sp_case} Conductors_SteelPole.i
        "needs an inside bend radius in .0, 4 t." "conductors.pole.pole_bend_radius=0.05 max_step=1")
    add_test_abort(Conductors_SteelPole_ArmTubeAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.arm_tube needs two values" "conductors.pole.arm_tube=0.25 max_step=1")
    add_test_abort(Conductors_SteelPole_OverturningRangeAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.allowable_overturning must be finite and >= 0" "conductors.pole.allowable_overturning=-1 max_step=1")
    add_test_abort(Conductors_SteelPole_LatticeKeyAbort ${_tf_case} Conductors_TowerFireHeating.i
        "conductors.lattice.pole_wall needs conductors.lattice.structure = pole" "conductors.lattice.pole_wall=0.01 max_step=1")
    add_test_abort(Conductors_SteelPole_LatticeOverturningAbort ${_tf_case} Conductors_TowerFireHeating.i
        "conductors.lattice.allowable_overturning needs conductors.lattice.structure = pole" "conductors.lattice.allowable_overturning=1e6 max_step=1")
    set_tests_properties(Conductors_SteelPole_StructureAbort Conductors_SteelPole_SolidityAbort Conductors_SteelPole_UpliftAbort
                         Conductors_SteelPole_PanelsAbort Conductors_SteelPole_DiagonalAbort Conductors_SteelPole_WallAbort
                         Conductors_SteelPole_SegmentsAbort
                         Conductors_SteelPole_ThinWallAbort Conductors_SteelPole_SidesAbort Conductors_SteelPole_SixteenSidesAbort
                         Conductors_SteelPole_BendRadiusAbort Conductors_SteelPole_ArmTubeAbort
                         Conductors_SteelPole_OverturningRangeAbort Conductors_SteelPole_LatticeKeyAbort
                         Conductors_SteelPole_LatticeOverturningAbort
                         PROPERTIES LABELS "regression;conductors;fire;abort")
    # a concrete pole's inputs: each of its keys out of range, a steel pole's key on it and its key on a steel pole
    set(_cp_case ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_ConcretePole)
    add_test_abort(Conductors_ConcretePole_StrengthAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.concrete_strength must be in .2e7, 1.5e8." "conductors.spun.concrete_strength=6.2e4 max_step=1")
    add_test_abort(Conductors_ConcretePole_ModulusAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.concrete_modulus must be in .1e10, 1e11." "conductors.spun.concrete_modulus=0 max_step=1")
    add_test_abort(Conductors_ConcretePole_DensityAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.concrete_density must be in .1500, 3500." "conductors.spun.concrete_density=2.4 max_step=1")
    add_test_abort(Conductors_ConcretePole_WallAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.concrete_wall must be finite, positive and under half the shaft's diameter" "conductors.spun.concrete_wall=0.2 max_step=1")
    add_test_abort(Conductors_ConcretePole_StrandCountAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.strand_count must be in .4, 200." "conductors.spun.strand_count=2 max_step=1")
    add_test_abort(Conductors_ConcretePole_StrandAreaAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.strand_area must be in .1e-6, 1e-3." "conductors.spun.strand_area=0.153 max_step=1")
    add_test_abort(Conductors_ConcretePole_StrandStrengthAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.strand_strength must be in .1e9, 2.5e9." "conductors.spun.strand_strength=1.8e6 max_step=1")
    add_test_abort(Conductors_ConcretePole_PrestressAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.strand_prestress must be positive and at most 0.8 strand_strength" "conductors.spun.strand_prestress=1.6e9 max_step=1")
    add_test_abort(Conductors_ConcretePole_StrandDepthAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.strand_depth must be positive and under the wall's thickness" "conductors.spun.strand_depth=0.07 max_step=1")
    add_test_abort(Conductors_ConcretePole_EmissivityAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.concrete_emissivity must be in .0, 1." "conductors.spun.concrete_emissivity=1.5 max_step=1")
    add_test_abort(Conductors_ConcretePole_CellsAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.concrete_cells must be in .10, 200." "conductors.spun.concrete_cells=5 max_step=1")
    add_test_abort(Conductors_ConcretePole_SpallDepthAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.spall_depth must be in .0, 0.8 times the thinnest wall." "conductors.spun.spall_depth=0.06 max_step=1")
    add_test_abort(Conductors_ConcretePole_SpallNeedsTemperatureAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.spall_temperature must be given with conductors.spun.spall_depth" "conductors.spun.spall_temperature=0 max_step=1")
    add_test_abort(Conductors_ConcretePole_SpallRangeAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.spall_temperature must be in .100, 1000." "conductors.spun.spall_temperature=50 max_step=1")
    add_test_abort(Conductors_ConcretePole_SteelPoleKeyAbort ${_cp_case} Conductors_ConcretePole.i
        "conductors.spun.pole_wall is not given with conductors.spun.structure = concrete_pole" "conductors.spun.pole_wall=0.01 max_step=1")
    add_test_abort(Conductors_ConcretePole_KeyOnSteelPoleAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.strand_count needs conductors.pole.structure = concrete_pole" "conductors.pole.strand_count=12 max_step=1")
    set_tests_properties(Conductors_ConcretePole_StrengthAbort
                         Conductors_ConcretePole_ModulusAbort
                         Conductors_ConcretePole_DensityAbort
                         Conductors_ConcretePole_WallAbort
                         Conductors_ConcretePole_StrandCountAbort
                         Conductors_ConcretePole_StrandAreaAbort
                         Conductors_ConcretePole_StrandStrengthAbort
                         Conductors_ConcretePole_PrestressAbort
                         Conductors_ConcretePole_StrandDepthAbort
                         Conductors_ConcretePole_EmissivityAbort
                         Conductors_ConcretePole_CellsAbort
                         Conductors_ConcretePole_SpallDepthAbort
                         Conductors_ConcretePole_SpallNeedsTemperatureAbort
                         Conductors_ConcretePole_SpallRangeAbort
                         Conductors_ConcretePole_SteelPoleKeyAbort
                         Conductors_ConcretePole_KeyOnSteelPoleAbort
                         PROPERTIES LABELS "regression;conductors;fire;abort")
    # a wood pole's inputs: the other structures' keys, each wood key out of range, a missing onset flux with the
    # charring on, and a wood key on a steel pole stop the run
    set(_wp_case ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_WoodPole)
    add_test_abort(Conductors_WoodPole_StructureKeyAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.yield_strength is not given with conductors.wood.structure = wood_pole" "conductors.wood.yield_strength=3e8 max_step=1")
    add_test_abort(Conductors_WoodPole_SolidityKeyAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.solidity is not given with conductors.wood.structure = wood_pole" "conductors.wood.solidity=0.2 max_step=1")
    add_test_abort(Conductors_WoodPole_StrengthAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.wood_strength must be finite and positive" "conductors.wood.wood_strength=0 max_step=1")
    add_test_abort(Conductors_WoodPole_ModulusAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.wood_modulus must be finite and positive" "conductors.wood.wood_modulus=-1 max_step=1")
    add_test_abort(Conductors_WoodPole_DensityAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.wood_density must be finite and positive" "conductors.wood.wood_density=0 max_step=1")
    add_test_abort(Conductors_WoodPole_ShearModulusAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.wood_shear_modulus must be finite and >= 0" "conductors.wood.wood_shear_modulus=-1 max_step=1")
    add_test_abort(Conductors_WoodPole_ArmStrengthAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.arm_strength must be finite and >= 0" "conductors.wood.arm_strength=-1 max_step=1")
    add_test_abort(Conductors_WoodPole_ArmTimberAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.arm_timber needs two values" "conductors.wood.arm_timber=0.1 max_step=1")
    add_test_abort(Conductors_WoodPole_SegmentsAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.segments = 2 is too few for the shaft.s taper" "conductors.wood.segments=2 max_step=1")
    add_test_abort(Conductors_WoodPole_CharRateAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.char_rate must be in .0, 3." "conductors.wood.char_rate=3.5 max_step=1")
    add_test_abort(Conductors_WoodPole_OnsetRangeAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.char_onset_flux must be in .1000, 200000." "conductors.wood.char_onset_flux=23 max_step=1")
    add_test_abort(Conductors_WoodPole_OnsetNeededAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.char_onset_flux must be given with conductors.thermal.towers = true" "conductors.wood.char_onset_flux=0 max_step=1")
    add_test_abort(Conductors_WoodPole_LayerAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.zero_strength_layer must be in .0, 0.05." "conductors.wood.zero_strength_layer=0.06 max_step=1")
    add_test_abort(Conductors_WoodPole_LayerTimeAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.zero_strength_time must be in .0, 7200." "conductors.wood.zero_strength_time=-1 max_step=1")
    add_test_abort(Conductors_WoodPole_SteelPoleKeyAbort ${_sp_case} Conductors_SteelPole.i
        "conductors.pole.char_rate needs conductors.pole.structure = wood_pole" "conductors.pole.char_rate=0.65 max_step=1")
    # an H-frame's inputs: each of its keys out of range, a brace that does not fit the poles, and its keys on a wood pole
    set(_hf_case ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_WoodHFrame)
    add_test_abort(Conductors_WoodHFrame_SpacingAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.pole_spacing must be finite and exceed base_width" "conductors.hframe.pole_spacing=0.3 max_step=1")
    add_test_abort(Conductors_WoodHFrame_ArmLengthAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.arm_length must exceed pole_spacing . top_width" "conductors.hframe.arm_length=4.0 max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceHeightsAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.x_brace's heights must be positive, the head at least 0.05 m above the foot" "\"conductors.hframe.x_brace=9.81 6.0\" max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceCountAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.x_brace needs two values" "conductors.hframe.x_brace=6.0 max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceAboveArmAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.x_brace's head .15.000000 m. must lie below the" "\"conductors.hframe.x_brace=6.0 15.0\" max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceNearJointAbort ${_hf_case} Conductors_WoodHFrame.i
        "from a segment's end: put it on the end or at least 0.05" "\"conductors.hframe.x_brace=5.80 9.81\" max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceTimberAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.brace_timber's width and depth must be finite and positive" "\"conductors.hframe.brace_timber=0.0857 0\" max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceCapacityAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.brace_capacity must be in .0, 1e7." "conductors.hframe.brace_capacity=-1 max_step=1")
    add_test_abort(Conductors_WoodHFrame_UpliftAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.allowable_uplift must be finite and >= 0" "conductors.hframe.allowable_uplift=-1 max_step=1")
    add_test_abort(Conductors_WoodHFrame_LatticeKeyAbort ${_hf_case} Conductors_WoodHFrame.i
        "conductors.hframe.leg_spacing is not given with conductors.hframe.structure = wood_h_frame" "conductors.hframe.leg_spacing=3 max_step=1")
    add_test_abort(Conductors_WoodHFrame_KeyOnPoleAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.pole_spacing needs conductors.wood.structure = wood_h_frame" "conductors.wood.pole_spacing=3.81 max_step=1")
    add_test_abort(Conductors_WoodHFrame_BraceKeyOnPoleAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.brace_capacity needs conductors.wood.structure = wood_h_frame" "conductors.wood.brace_capacity=88964 max_step=1")
    add_test_abort(Conductors_WoodHFrame_UpliftOnPoleAbort ${_wp_case} Conductors_WoodPole.i
        "conductors.wood.allowable_uplift is not given with conductors.wood.structure = wood_pole" "conductors.wood.allowable_uplift=1e4 max_step=1")
    set_tests_properties(Conductors_WoodHFrame_SpacingAbort Conductors_WoodHFrame_ArmLengthAbort Conductors_WoodHFrame_BraceHeightsAbort
                         Conductors_WoodHFrame_BraceCountAbort Conductors_WoodHFrame_BraceAboveArmAbort
                         Conductors_WoodHFrame_BraceNearJointAbort Conductors_WoodHFrame_BraceTimberAbort
                         Conductors_WoodHFrame_BraceCapacityAbort Conductors_WoodHFrame_UpliftAbort
                         Conductors_WoodHFrame_LatticeKeyAbort Conductors_WoodHFrame_KeyOnPoleAbort
                         Conductors_WoodHFrame_BraceKeyOnPoleAbort Conductors_WoodHFrame_UpliftOnPoleAbort
                         PROPERTIES LABELS "regression;conductors;fire;abort")
    set_tests_properties(Conductors_WoodPole_StructureKeyAbort
                         Conductors_WoodPole_SolidityKeyAbort
                         Conductors_WoodPole_StrengthAbort
                         Conductors_WoodPole_ModulusAbort
                         Conductors_WoodPole_DensityAbort
                         Conductors_WoodPole_ShearModulusAbort
                         Conductors_WoodPole_ArmStrengthAbort
                         Conductors_WoodPole_ArmTimberAbort
                         Conductors_WoodPole_SegmentsAbort
                         Conductors_WoodPole_CharRateAbort
                         Conductors_WoodPole_OnsetRangeAbort
                         Conductors_WoodPole_OnsetNeededAbort
                         Conductors_WoodPole_LayerAbort
                         Conductors_WoodPole_LayerTimeAbort
                         Conductors_WoodPole_SteelPoleKeyAbort
                         PROPERTIES LABELS "regression;conductors;fire;abort")
    set_tests_properties(Conductors_Thermal_TowersNeedFrameAbort Conductors_Thermal_TowerSteelTemperatureAbort
                         Conductors_Thermal_TowerRangeAbort Conductors_Thermal_TowerMeltsAbort
                         PROPERTIES LABELS "regression;conductors;fire;abort")
  endif()
  # conductors.failure_stop stops the run at the first exceedance: the still-air span's ~13.5 kN
  # against a rated_breaking_strength of 10 kN, at the end of the first step (0.5 s)
  add_test_abort(Conductors_FailureStopAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.failure_stop: the first capacity exceedance, conductor S1 at t = 0.5"
      "conductors.S1.rated_breaking_strength=1.0e4 conductors.failure_stop=true")
  add_test_abort(Conductors_FailureStopNeedsCapacityAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.failure_stop = true needs a capacity to check" "conductors.failure_stop=true")
  set_tests_properties(Conductors_FailureStopAbort Conductors_FailureStopNeedsCapacityAbort PROPERTIES LABELS "regression;conductors")
  # conductors.ground_contact: the terrain is each line's MoorDyn seafloor. On flat ground, 330 m of
  # conductor over the 300 m chord sags 58 m from ends 30 m up and rests on the ground in the
  # crosswind; on the hills of Conductors_Terrain, both lines strung at 1.5 kN instead of 20 kN sag
  # onto the hillsides. Without contact both runs stop (a node below the ground leaves the domain;
  # Conductors_GroundContactOffAbort for the flat one). The restarted runs must carry the spans' ground records and their lines across the
  # checkpoint as the straight runs do; the lines reach the ground in the first steps
  if(ERF_MOORDYN_USE_STUB)
    set(_ground_flat Conductors_GroundContact_Restart)
    set(_ground_hills Conductors_GroundContact_Terrain_Restart)
  else()
    set(_ground_flat Conductors_GroundContact_Restart_MoorDyn)
    set(_ground_hills Conductors_GroundContact_Terrain_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_ground_flat} Conductors_PrescribedWind 5 10
      COMMON_OPTIONS "conductors.ground_contact=true conductors.S1.length=330"
      DATALOG "conductors/ground_contact.csv S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  add_test_restart_parity(${_ground_hills} Conductors_Terrain 5 10
      COMMON_OPTIONS "conductors.ground_contact=true conductors.L1.stringing_tension=1500 conductors.L2.stringing_tension=1500"
      DATALOG "conductors/ground_contact.csv conductors/L1_span2.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(${_ground_flat} ${_ground_hills} PROPERTIES LABELS "regression;restart-parity;conductors")
  # ground_contact with a MoorDyn step too long for the contact (five 60 m segments, moordyn_dt = 0.01 s)
  add_test_abort(Conductors_GroundContactStepAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "conductors.S1: with ground_contact MoorDyn's internal step"
      "conductors.ground_contact=true conductors.S1.segments=5 conductors.moordyn_dt=0.01")
  # the same flat-ground span without ground_contact: a node passes below the ground and leaves the domain
  add_test_abort(Conductors_GroundContactOffAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
      Conductors_PrescribedWind.i "has left the domain" "conductors.S1.length=330")
  set_tests_properties(Conductors_GroundContactStepAbort Conductors_GroundContactOffAbort PROPERTIES LABELS "regression;conductors")
  # conductors.failure_break: a line's component over its capacity lets go of the line at the end of that step and
  # the run goes on. Conductors_TwoLevel's level span against a rated_breaking_strength of 5 kN (it pulls 13.4 kN):
  # the conductor is over it at the end of the first level-1 step, 0.125 s, with either library, and the span lets
  # go at end a (its two end tensions are a tie). check_break.py requires the one row of breaks.dat at that time
  # with S1.dat's tension there, the released end to carry next to nothing afterwards, the span to reach the ground,
  # and after 6 s the tension at the held end to be below half the capacity (the span has fallen). With the stub,
  # which places the rest state, it must be the weight of the 30 m of conductor that hang from the support, w h
  # (closed form); MoorDyn-C's span still swings then (476 N in this run; its 15 m segments would rest at 241 N,
  # the weight of the one node clear of the ground). With the stub the capacity of Conductors_Capacities_TwoLevel, 13892 N, is first passed at
  # 1.875 s, between two level-0 steps: the release must carry that time (the run ends 0.625 s later, before rest).
  if(ERF_MOORDYN_USE_STUB)
    set(_br_suffix "")
  else()
    set(_br_suffix "_MoorDyn")
  endif()
  set(_br_opts "conductors.ground_contact=true conductors.failure_break=true")
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(NOT Python3_Interpreter_FOUND)
    message(STATUS "Conductors_Break_TwoLevel${_br_suffix} needs Python 3 and is not registered")
  else()
    set(_br_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel)
    resolve_test_exe("" "${ERF_TEST_EXE}" _br_exe)
    set(_br_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
    set(_br_names Conductors_Break_TwoLevel${_br_suffix})
    set(_br_run_0 "conductors.S1.rated_breaking_strength=5000 max_step=24 stop_time=100")
    set(_br_check_0 "--time 0.125 --capacity 5000 --end a")
    if(ERF_MOORDYN_USE_STUB)
      set(_br_check_0 "${_br_check_0} --rest-rtol 1e-6")
      list(APPEND _br_names Conductors_Break_MidRun)
      set(_br_run_1 "conductors.S1.rated_breaking_strength=13892.0")
      set(_br_check_1 "--time 1.875 --capacity 13892 --end a --no-rest")
    endif()
    set(_br_i 0)
    foreach(_br_name ${_br_names})
      set(_br_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${_br_name})
      file(MAKE_DIRECTORY ${_br_dir})
      file(COPY ${_br_src}/Conductors_TwoLevel.i ${_br_src}/input_sounding DESTINATION ${_br_dir})
      add_test(NAME ${_br_name}
               COMMAND sh -c "rm -rf plt0* conductors S1.dat && ${_br_mpi} ${_br_exe} Conductors_TwoLevel.i ${_br_opts} ${_br_run_${_br_i}} amrex.call_addr2line=0 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_br_src}/check_break.py ${_br_check_${_br_i}}"
               WORKING_DIRECTORY ${_br_dir})
      set_tests_properties(${_br_name} PROPERTIES LABELS "regression;conductors;multilevel" TIMEOUT 900
                           PROCESSORS 2 ATTACHED_FILES_ON_FAIL "${_br_dir}/run.log")
      math(EXPR _br_i "${_br_i} + 1")
    endforeach()
  endif()
  # The release across a checkpoint: made before it (0.125 s; the checkpoint at step 5, 1.25 s, finds the span
  # falling) the restart must make it again before it loads the line's MoorDyn state and continue the fall; with
  # the stub also made after it (1.875 s). On the hills of Conductors_Terrain, L1's dead ends pull 20 kN on
  # hardware rated 15 kN: both let go at the end of the first step and the section hangs from its two insulator
  # strings; with MoorDyn-C the swing then overloads the hardware at tower 1, whose string lets go at 4.5 s, the
  # step the checkpoint is written at. The restarted runs' logs must be the straight runs'.
  add_test_restart_parity(Conductors_Break_Restart${_br_suffix} Conductors_TwoLevel 5 10
      COMMON_OPTIONS "${_br_opts} conductors.S1.rated_breaking_strength=5000"
      DATALOG "conductors/breaks.dat conductors/failures.dat conductors/ground_contact.csv S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  add_test_restart_parity(Conductors_Break_Terrain_Restart${_br_suffix} Conductors_Terrain 5 10
      COMMON_OPTIONS "${_br_opts} conductors.L1.hardware_rated_load=15000"
      DATALOG "conductors/breaks.dat conductors/failures.dat conductors/ground_contact.csv conductors/L1_span1.dat conductors/L1_span2.dat conductors/towers.dat conductors/transformers.dat"
      DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(Conductors_Break_Restart${_br_suffix} Conductors_Break_Terrain_Restart${_br_suffix}
                       PROPERTIES LABELS "regression;restart-parity;conductors")
  if(ERF_MOORDYN_USE_STUB)
    add_test_restart_parity(Conductors_Break_AfterRestart Conductors_TwoLevel 5 10
        COMMON_OPTIONS "${_br_opts} conductors.S1.rated_breaking_strength=13892.0"
        DATALOG "conductors/breaks.dat conductors/failures.dat S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
    set_tests_properties(Conductors_Break_AfterRestart PROPERTIES LABELS "regression;restart-parity;conductors;multilevel")
  endif()
  # conductors.tower_failure = release: a tower over a footing's or member's capacity lets go of every line on it.
  # On the hills of Conductors_Terrain the lattice towers' legs carry more than a bearing capacity of 10 kN at the
  # end of the first step: all three towers fail there and their lines' strings leave them. The restarted run's
  # tower_failures.dat, breaks.dat and tower, span and transformer logs must be the straight run's.
  add_test_restart_parity(Conductors_TowerFailure_Terrain_Restart${_br_suffix} Conductors_Terrain 5 10
      COMMON_OPTIONS "${_br_opts} conductors.tower_failure=release conductors.lattice.allowable_compression=10000"
      DATALOG "conductors/tower_failures.dat conductors/breaks.dat conductors/failures.dat conductors/ground_contact.csv conductors/L1_span2.dat conductors/towers.dat conductors/transformers.dat"
      DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(Conductors_TowerFailure_Terrain_Restart${_br_suffix} PROPERTIES LABELS "regression;restart-parity;conductors")
  # the same on towers that bend (Conductors_MovingTowers): the footings are found over their capacity after a coupling
  # step inside the step, and the towers fail at its end
  add_test_restart_parity(Conductors_TowerFailure_MovingTowers_Restart${_br_suffix} Conductors_MovingTowers 5 10
      COMMON_OPTIONS "${_br_opts} conductors.tower_failure=release conductors.lattice.allowable_compression=10000"
      DATALOG "conductors/tower_failures.dat conductors/breaks.dat conductors/failures.dat conductors/towers.dat"
      DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  # conductors.capacity_check_interval: Conductors_TwoLevel's span against a strength of 5 kN, checked every 0.05 s
  # inside the 0.125 s steps of the lines' level: the restarted run's logs must be the straight run's
  add_test_restart_parity(Conductors_CheckInterval_Restart${_br_suffix} Conductors_TwoLevel 5 10
      COMMON_OPTIONS "${_br_opts} conductors.S1.rated_breaking_strength=5000 conductors.capacity_check_interval=0.05"
      DATALOG "conductors/breaks.dat conductors/failures.dat conductors/capacities.csv S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(Conductors_TowerFailure_MovingTowers_Restart${_br_suffix} Conductors_CheckInterval_Restart${_br_suffix}
                       PROPERTIES LABELS "regression;restart-parity;conductors")
  add_test_abort(Conductors_CheckInterval_RangeAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel
      Conductors_TwoLevel.i "conductors.capacity_check_interval must be in .0, 3600. s" "conductors.capacity_check_interval=-1")
  add_test_abort(Conductors_CheckInterval_NeedsCapacityAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel
      Conductors_TwoLevel.i "conductors.capacity_check_interval needs a capacity to check" "conductors.capacity_check_interval=0.05")
  # conductors.capacity_check_start: nothing is checked before it. Conductors_TwoLevel's span against a strength of
  # 5 kN with the checks from 0.6 s: the release is at 0.625 s, the first step of the lines' level that ends after it
  # (0.125 s without the start time); the restart, from a checkpoint at 1.25 s, must reproduce the straight run
  add_test_restart_parity(Conductors_CheckStart_Restart${_br_suffix} Conductors_TwoLevel 5 10
      COMMON_OPTIONS "${_br_opts} conductors.S1.rated_breaking_strength=5000 conductors.capacity_check_start=0.6"
      DATALOG "conductors/breaks.dat conductors/failures.dat conductors/capacities.csv S1.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(Conductors_CheckStart_Restart${_br_suffix} PROPERTIES LABELS "regression;restart-parity;conductors")
  add_test_abort(Conductors_CheckStart_RangeAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel
      Conductors_TwoLevel.i "conductors.capacity_check_start must be finite and >= 0" "conductors.capacity_check_start=-1")
  add_test_abort(Conductors_CheckStart_NeedsCapacityAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel
      Conductors_TwoLevel.i "conductors.capacity_check_start needs a capacity to check" "conductors.capacity_check_start=0.6")
  set_tests_properties(Conductors_CheckInterval_RangeAbort Conductors_CheckInterval_NeedsCapacityAbort
                       Conductors_CheckStart_RangeAbort Conductors_CheckStart_NeedsCapacityAbort
                       PROPERTIES LABELS "regression;conductors;abort")
  add_test_abort(Conductors_TowerFailure_NeedsFailureBreakAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_Terrain
      Conductors_Terrain.i "conductors.tower_failure = release needs conductors.failure_break = true"
      "conductors.tower_failure=release")
  add_test_abort(Conductors_TowerFailure_UnknownAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_Terrain
      Conductors_Terrain.i "conductors.tower_failure must be none or release" "conductors.tower_failure=collapse")
  add_test_abort(Conductors_TowerFailure_NeedsTowerCapacityAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind Conductors_PrescribedWind.i
      "conductors.tower_failure = release needs a tower's capacity to check"
      "conductors.S1.rated_breaking_strength=1.0e4 conductors.failure_break=true conductors.ground_contact=true conductors.tower_failure=release")
  set_tests_properties(Conductors_TowerFailure_NeedsFailureBreakAbort Conductors_TowerFailure_UnknownAbort
                       Conductors_TowerFailure_NeedsTowerCapacityAbort PROPERTIES LABELS "regression;conductors;abort")
  # failure_break's refusals: without ground_contact, with failure_stop, and without a line's capacity
  set(_br_pw ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind)
  add_test_abort(Conductors_Break_NeedsGroundContactAbort ${_br_pw} Conductors_PrescribedWind.i
      "conductors.failure_break = true needs conductors.ground_contact = true"
      "conductors.S1.rated_breaking_strength=1.0e4 conductors.failure_break=true")
  add_test_abort(Conductors_Break_WithFailureStopAbort ${_br_pw} Conductors_PrescribedWind.i
      "conductors.failure_break and conductors.failure_stop cannot both be true"
      "conductors.S1.rated_breaking_strength=1.0e4 conductors.failure_break=true conductors.failure_stop=true conductors.ground_contact=true")
  add_test_abort(Conductors_Break_NeedsLineCapacityAbort ${_br_pw} Conductors_PrescribedWind.i
      "conductors.failure_break = true needs a line's capacity to check"
      "conductors.failure_break=true conductors.ground_contact=true")
  set_tests_properties(Conductors_Break_NeedsGroundContactAbort Conductors_Break_WithFailureStopAbort
                       Conductors_Break_NeedsLineCapacityAbort PROPERTIES LABELS "regression;conductors;abort")
  # A circuit: three phases 6 m apart hanging from insulator strings over two suspension towers,
  # and a shield wire clamped above them, across the same sheared crosswind. The middle phase's
  # middle span, its strings and their statistics, the shield wire's middle span and the
  # closest-approach statistics of the pairs P1-P2 and P2-SW and every span's ASCE 74 design check must
  # match their golds; the flow is Conductors_FlowWind's, since nothing goes back into it. Where along
  # two parallel lines they come closest is decided by millimetres, so the location is left to the
  # restart parity (one binary) and the unit tests, not to a gold.
  set(_circuit_logs "P2_insulators.dat P2_insulators_stats.csv SW_span2.dat conductors/separation_P1-P2_stats.csv conductors/separation_P2-SW_stats.csv")
  string(APPEND _circuit_logs " conductors/asce74.csv")
  set(_asce74_old_forms "conductors.asce74_wire_height=attachment conductors.asce74_inclined_spans=false")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_Circuit Conductors_Circuit "plt00010" "P2_span2.dat"
                        "P2_span2.dat.gold" 8 Conductors_FlowWind EXTRA_LOGS "${_circuit_logs}" GOLD_SUFFIX ".gold")
    # the old forms of the ASCE 74 check (the attachment height, the whole weight on an inclined chord), with
    # the current elastic catenary, against their own asce74.csv golds
    add_test_conductors(Conductors_Circuit_Legacy Conductors_Circuit "plt00010" "conductors/asce74.csv"
                        "asce74.csv.legacy.gold" 8 Conductors_FlowWind OPTIONS "${_asce74_old_forms}")
    set(_circuit_restart Conductors_Circuit_Restart)
  else()
    add_test_conductors(Conductors_Circuit_MoorDyn Conductors_Circuit "plt00010" "P2_span2.dat"
                        "P2_span2.dat.moordyn.gold" 6 Conductors_FlowWind EXTRA_LOGS "${_circuit_logs}" GOLD_SUFFIX ".moordyn.gold")
    add_test_conductors(Conductors_Circuit_Legacy_MoorDyn Conductors_Circuit "plt00010" "conductors/asce74.csv"
                        "asce74.csv.legacy.moordyn.gold" 6 Conductors_FlowWind OPTIONS "${_asce74_old_forms}")
    set(_circuit_restart Conductors_Circuit_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_circuit_restart} Conductors_Circuit 5 10
      DATALOG "P2_span2.dat P2_insulators.dat SW_span2.dat conductors/separation.dat conductors/separation_P1-P2_stats.csv P2_insulators_stats.csv"
      DATALOG_SIGDIGITS 10)
  set_tests_properties(${_circuit_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # Lines over hills, dead-ended on transformers: two sections from a hilltop transformer to two on
  # flat ground, on lattice towers, in a neutral boundary layer over terrain with the k-equation
  # RANS closure. The middle span of L1, the transformers' loads and clearances, the hilltop
  # transformer's statistics, the towers' drag and every span's gust factor and peak load from the
  # RANS k (gusts.csv) must match their golds; the flow is the run's own, since nothing goes back into it.
  set(_terrain_logs "conductors/transformers.dat conductors/transformer_T1_stats.csv conductors/towers.dat conductors/gusts.csv")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_Terrain Conductors_Terrain "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.gold" 8 Conductors_Terrain EXTRA_LOGS "${_terrain_logs}" GOLD_SUFFIX ".gold")
    set(_terrain_restart Conductors_Terrain_Restart)
  else()
    # four digits: the lines start from MoorDyn's stationary initial-condition solve, whose
    # residual (the swing at time 0, 6.514e-4 deg) differs between compilers in the fifth digit,
    # and the RANS flow they then sample differs at roundoff
    add_test_conductors(Conductors_Terrain_MoorDyn Conductors_Terrain "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.moordyn.gold" 4 Conductors_Terrain EXTRA_LOGS "${_terrain_logs}" GOLD_SUFFIX ".moordyn.gold")
    set(_terrain_restart Conductors_Terrain_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_terrain_restart} Conductors_Terrain 5 10
      DATALOG "conductors/L1_span2.dat ${_terrain_logs}"
      DATALOG_SIGDIGITS 10)
  set_tests_properties(${_terrain_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # The same lines in random gusts (gust_type = random) and in one travelling 1 - cos gust
  # (gust_type = event): every span and tower takes the RANS wind plus its gust. The middle span of
  # L1, the towers' loads and the gusts at each span's middle and each tower's top must match their
  # golds; the flow is Conductors_Terrain's, since nothing goes back into it. The restart parity
  # carries the random gusts' processes across the checkpoint; its checkpointing run goes on past the
  # checkpoint (CHK_LEG_END), so the restarted run must also drop the gust rows written after it.
  set(_gust_logs "conductors/towers.dat conductors/gust_series.dat")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_RandomGusts Conductors_RandomGusts "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.gold" 8 Conductors_Terrain EXTRA_LOGS "${_gust_logs}" GOLD_SUFFIX ".gold")
    add_test_conductors(Conductors_EventGust Conductors_EventGust "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.gold" 8 Conductors_Terrain EXTRA_LOGS "${_gust_logs}" GOLD_SUFFIX ".gold")
    set(_gust_restart Conductors_RandomGusts_Restart)
  else()
    add_test_conductors(Conductors_RandomGusts_MoorDyn Conductors_RandomGusts "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.moordyn.gold" 4 Conductors_Terrain EXTRA_LOGS "${_gust_logs}" GOLD_SUFFIX ".moordyn.gold")
    add_test_conductors(Conductors_EventGust_MoorDyn Conductors_EventGust "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.moordyn.gold" 4 Conductors_Terrain EXTRA_LOGS "${_gust_logs}" GOLD_SUFFIX ".moordyn.gold")
    set(_gust_restart Conductors_RandomGusts_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_gust_restart} Conductors_RandomGusts 5 10
      DATALOG "conductors/L1_span2.dat ${_gust_logs}"
      DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(${_gust_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # The same lines on towers that bend: each tower sways in its first mode under its members' drag
  # and its line's pull, and MoorDyn moves the cross-arms as coupled points. The towers' loads and
  # cross-arm displacements, the statistics of the hilltop line's first tower and the middle span of
  # L1 must match their golds; the flow is Conductors_Terrain's, since nothing goes back into it. The
  # restart parity carries the towers' sway and the coupling's log across the checkpoint; its
  # checkpointing run goes on past the checkpoint (CHK_LEG_END), so the restart must drop those rows.
  # The towers' old forms, for the legacy tests, which have golds of their own (.legacy).
  set(_tower_drag_old_forms "conductors.lattice.diagonal_wind_factor=false conductors.lattice.arm_outside_shaft=false")
  set(_moving_logs "conductors/towers.dat conductors/tower_L1_t1_stats.csv")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_MovingTowers Conductors_MovingTowers "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.gold" 8 Conductors_Terrain EXTRA_LOGS "${_moving_logs}" GOLD_SUFFIX ".gold")
    # the old forms of the one-mode towers (no wind-direction factor, the cross-arm's drag through the shaft at
    # its height), against their own golds of the towers' loads and sway and the span
    add_test_conductors(Conductors_MovingTowers_Legacy Conductors_MovingTowers "plt00010" "conductors/towers.dat"
                        "towers.dat.legacy.gold" 8 Conductors_Terrain
                        EXTRA_LOGS "conductors/L1_span2.dat conductors/tower_L1_t1_stats.csv" GOLD_SUFFIX ".legacy.gold"
                        OPTIONS "${_tower_drag_old_forms}")
    set(_moving_restart Conductors_MovingTowers_Restart)
  else()
    add_test_conductors(Conductors_MovingTowers_MoorDyn Conductors_MovingTowers "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.moordyn.gold" 4 Conductors_Terrain EXTRA_LOGS "${_moving_logs}" GOLD_SUFFIX ".moordyn.gold")
    add_test_conductors(Conductors_MovingTowers_Legacy_MoorDyn Conductors_MovingTowers "plt00010" "conductors/towers.dat"
                        "towers.dat.legacy.moordyn.gold" 4 Conductors_Terrain
                        EXTRA_LOGS "conductors/L1_span2.dat conductors/tower_L1_t1_stats.csv" GOLD_SUFFIX ".legacy.moordyn.gold"
                        OPTIONS "${_tower_drag_old_forms}")
    set(_moving_restart Conductors_MovingTowers_Restart_MoorDyn)
  endif()
  # coupling.dat every 2 steps: the row after the step-5 checkpoint counts steps 5 and 6 across the restart
  add_test_restart_parity(${_moving_restart} Conductors_MovingTowers 5 10
      DATALOG "conductors/L1_span2.dat conductors/towers.dat conductors/tower_L1_t1_stats.csv conductors/coupling.dat"
      DATALOG_SIGDIGITS 10 CHK_LEG_END 10 COMMON_OPTIONS "conductors.diagnostics_int=2")
  set_tests_properties(${_moving_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # The same lines on towers that bend as their frame model: every lattice tower stands on the
  # SubDyn frame of lattice_frame.dat (76 beam members on four fixed legs), its members' drag and
  # its line's pull carried onto the frame's nodes, and MoorDyn moves the cross-arms as coupled
  # points; lattice_members.dat gives the members' design data, so each is checked against its
  # strength. Case T has no joints where its diagonals cross, so its 9 m X diagonals are over the
  # bracing limit (KL/r 200), flagged, and govern on the elastic buckling branch at a utilisation
  # above 1: the gold tests the checks, not a sound design (Conductors_GeneratedTowers bolts its
  # diagonals where they cross). The towers' loads, footings (from the frame's support reactions), cross-arm
  # displacements and largest member utilisation, the statistics of L1's first tower, its members'
  # design strengths and the middle span of L1 must match their golds; the flow is
  # Conductors_Terrain's. The restart parity carries the frames' Newmark state, the members'
  # statistics and the coupling's log across the checkpoint, past which its checkpointing run goes on.
  set(_frame_logs "${_moving_logs} conductors/tower_L1_t1_members.csv")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_FrameTowers Conductors_FrameTowers "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.gold" 8 Conductors_Terrain EXTRA_LOGS "${_frame_logs}" GOLD_SUFFIX ".gold")
    set(_frame_restart Conductors_FrameTowers_Restart)
  else()
    add_test_conductors(Conductors_FrameTowers_MoorDyn Conductors_FrameTowers "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.moordyn.gold" 4 Conductors_Terrain EXTRA_LOGS "${_frame_logs}" GOLD_SUFFIX ".moordyn.gold")
    set(_frame_restart Conductors_FrameTowers_Restart_MoorDyn)
  endif()
  if(NOT ERF_MOORDYN_USE_STUB)
    # The coupling of MoorDyn's lines and the frame towers must not depend on the coupling step: the
    # tensions of L1's middle span with the coupling steps ERF chooses (76 per ERF step here) and with
    # 160 agree to 3 digits. The insulator strings' axial modes (about 45 Hz) under the frames' stiff
    # cross-arms are not resolved by either count, so this holds only while the exchange between the
    # towers and the lines neither makes nor loses energy.
    setup_test_coupling_convergence(Conductors_FrameTowers_CouplingStep_MoorDyn Conductors_FrameTowers
                                    "conductors/L1_span2.dat" "tension_a tension_b max_tension" 160)
  endif()
  set(_frame_parity_logs "conductors/L1_span2.dat conductors/towers.dat conductors/tower_L1_t1_stats.csv")
  string(APPEND _frame_parity_logs " conductors/tower_L1_t1_members_stats.csv conductors/coupling.dat")
  add_test_restart_parity(${_frame_restart} Conductors_FrameTowers 5 10
      DATALOG "${_frame_parity_logs}" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(${_frame_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # The same lines on towers that bend as a frame ERF generates from the lattice type's dimensions
  # (8 panels of angles with crossed bracing and a cross-arm truss) with the steel at 500 C, every
  # member checked against its strength (ASCE 10-15) every step. The towers' loads, footings,
  # cross-arm displacements and largest member utilisation, the statistics of L1's first tower, its
  # members' design strengths and the middle span of L1 must match their golds; the flow is
  # Conductors_Terrain's. The restart parity carries the frames' Newmark state, the members'
  # statistics and the frames' log across the checkpoint; its checkpointing run goes on past the
  # checkpoint (CHK_LEG_END), so the restarted run must also drop the rows written after it.
  set(_generated_logs "conductors/towers.dat conductors/tower_L1_t1_stats.csv conductors/tower_L1_t1_members.csv")
  set(_tower_old_forms "${_tower_drag_old_forms} conductors.lattice.angle_principal_axes=false")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_GeneratedTowers Conductors_GeneratedTowers "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.gold" 8 Conductors_Terrain EXTRA_LOGS "${_generated_logs}" GOLD_SUFFIX ".gold")
    # the old forms of the towers (no wind-direction factor, the cross-arm's drag through the shaft at its
    # height, every generated angle at MSpin 0), against their own golds of the towers' loads and sway
    add_test_conductors(Conductors_GeneratedTowers_Legacy Conductors_GeneratedTowers "plt00010" "conductors/towers.dat"
                        "towers.dat.legacy.gold" 8 Conductors_Terrain
                        EXTRA_LOGS "conductors/tower_L1_t1_stats.csv" GOLD_SUFFIX ".legacy.gold"
                        OPTIONS "${_tower_old_forms}")
    set(_generated_restart Conductors_GeneratedTowers_Restart)
  else()
    add_test_conductors(Conductors_GeneratedTowers_MoorDyn Conductors_GeneratedTowers "plt00010" "conductors/L1_span2.dat"
                        "L1_span2.dat.moordyn.gold" 4 Conductors_Terrain EXTRA_LOGS "${_generated_logs}" GOLD_SUFFIX ".moordyn.gold")
    add_test_conductors(Conductors_GeneratedTowers_Legacy_MoorDyn Conductors_GeneratedTowers "plt00010" "conductors/towers.dat"
                        "towers.dat.legacy.moordyn.gold" 4 Conductors_Terrain
                        EXTRA_LOGS "conductors/tower_L1_t1_stats.csv" GOLD_SUFFIX ".legacy.moordyn.gold"
                        OPTIONS "${_tower_old_forms}")
    set(_generated_restart Conductors_GeneratedTowers_Restart_MoorDyn)
  endif()
  set(_generated_parity_logs "conductors/L1_span2.dat conductors/towers.dat conductors/tower_L1_t1_stats.csv")
  string(APPEND _generated_parity_logs " conductors/tower_L1_t1_members_stats.csv conductors/tower_L1_t1_frame.dat")
  add_test_restart_parity(${_generated_restart} Conductors_GeneratedTowers 5 10
      DATALOG "${_generated_parity_logs}" DATALOG_SIGDIGITS 10 CHK_LEG_END 10)
  set_tests_properties(${_generated_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # A circuit over hills that are an immersed boundary on a flat mesh: three phases and a shield wire
  # hang from two shared lattice towers that bend, standing on the hills' surface read from the
  # terrain file (the mesh's bottom is flat). The towers' loads and sway, the middle phase's middle
  # span and the transformers' loads must match their golds; the flow has its own gold, shared by
  # both libraries, since nothing goes back into it. The restart parity carries the shared towers'
  # sway and every line hanging from them across the checkpoint.
  set(_ib_logs "conductors/towers.dat conductors/transformers.dat")
  if(ERF_MOORDYN_USE_STUB)
    add_test_conductors(Conductors_ImmersedHills Conductors_ImmersedHills "plt00010" "conductors/L1b_span2.dat"
                        "L1b_span2.dat.gold" 8 Conductors_ImmersedHills EXTRA_LOGS "${_ib_logs}" GOLD_SUFFIX ".gold")
    set(_ib_restart Conductors_ImmersedHills_Restart)
  else()
    # four digits: the residual of MoorDyn's initial-condition solve and the LES flow differ between
    # compilers in the fifth digit; the towers' along-line pull at time 0, a few N left of span
    # pulls of 10 to 20 kN, is held to four digits of its tower's loads (ConductorLogGroups.cmake)
    add_test_conductors(Conductors_ImmersedHills_MoorDyn Conductors_ImmersedHills "plt00010" "conductors/L1b_span2.dat"
                        "L1b_span2.dat.moordyn.gold" 4 Conductors_ImmersedHills EXTRA_LOGS "${_ib_logs}" GOLD_SUFFIX ".moordyn.gold")
    set(_ib_restart Conductors_ImmersedHills_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_ib_restart} Conductors_ImmersedHills 5 10
      DATALOG "conductors/L1b_span2.dat conductors/L1a_span2.dat conductors/L1sw_span2.dat conductors/towers.dat conductors/transformers.dat"
      DATALOG_SIGDIGITS 10)
  set_tests_properties(${_ib_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # Restart parity of the coupled case: ten steps straight, and five steps, a checkpoint and five
  # more from it. The plotfile (the flow and the lines' momentum source) and the line's logs, node
  # output, statistics and total load must come out the same; a line restarted from rest, or
  # statistics, step count or logs started over, all show. One test per library.
  if(ERF_MOORDYN_USE_STUB)
    set(_conductors_restart Conductors_Restart)
  else()
    set(_conductors_restart Conductors_Restart_MoorDyn)
  endif()
  add_test_restart_parity(${_conductors_restart} Conductors_DragOnFlow 5 10
      DATALOG "S1.dat S1_nodes.dat S1_stats.csv conductors/total_load.dat" DATALOG_SIGDIGITS 10)
  set_tests_properties(${_conductors_restart} PROPERTIES LABELS "regression;restart-parity;conductors")
  # The widths of the drag's kernel per line and per tower type: the coupled span gets a lattice tower at
  # its middle and a second span 200 m upwind, and each line and the tower type set the width the shared
  # conductors.epsilon gives in the other run (1.5 cells), while the shared one is 3 cells. The
  # plotfile (the flow and the lines' and tower's momentum source) must be the same to the bit; a line or
  # tower type whose own width were not read, or not used, would spread its drag over 3 cells.
  add_test_option_parity(Conductors_OwnWidthsParity Conductors_DragOnFlow "plt00010"
      COMMON_OPTIONS "ylo.dirichlet_file=../inflow_profile erf.input_sounding_file=../input_sounding conductors.lines=S1 S2 conductors.S1.towers=750. 500. 30. conductors.S1.length=151. 151. conductors.S1.tower_type=lattice conductors.tower_types=lattice conductors.lattice.base_width=6. conductors.lattice.top_width=1.5 conductors.lattice.solidity=0.2 conductors.lattice.arm_length=12. conductors.S2.end_a=600. 300. 30. conductors.S2.end_b=900. 300. 30. conductors.S2.length=301.5 conductors.S2.diameter=0.0281 conductors.S2.mass_per_length=1.628 conductors.S2.axial_stiffness=3.0e7 conductors.S2.output_root=S2"
      OFF_OPTIONS "conductors.epsilon=1.5"
      ON_OPTIONS  "conductors.epsilon=3.0 conductors.S1.epsilon=1.5 conductors.S2.epsilon=1.5 conductors.lattice.epsilon=1.5")
  set_tests_properties(Conductors_OwnWidthsParity PROPERTIES LABELS "regression;option-parity;conductors")
  # Start-up checks that stop a run before it starts, on the flow-sampled single span: the
  # conductor lines are listed in conductors.lines, and giving conductors.spans stops
  # the run with a message naming conductors.lines
  add_test_abort(Conductors_SpansKeyAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FlowWind
                 Conductors_FlowWind.i
                 "conductors.spans is not an input: list the conductor lines in conductors.lines"
                 "conductors.spans=S1")
  # an attachment outside the domain horizontally (x = 1600 m beyond the 1500 m domain) stops the
  # run when the line is placed on the ground, naming the line
  add_test_abort(Conductors_AttachmentOutsideAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FlowWind
                 Conductors_FlowWind.i
                 "conductors.S1.end_b at \\(1600[.0-9]*, 500[.0-9]*\\) lies outside the domain horizontally"
                 "conductors.S1.end_b=1600. 500. 30.")
  # a generated frame that cannot stand on its tower stops the run naming the tower and its cross-arm:
  # a cross-arm 40 m deep on a tower whose cross-arm is 30 m up
  add_test_abort(Conductors_GeneratedFrameAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_GeneratedTowers
                 Conductors_GeneratedTowers.i
                 "tower L1_t1 \\(cross-arm 30[.0-9]* m\\): the cross-arm's depth \\(40 m\\) must be in"
                 "conductors.lattice.arm_depth=40")
  # a line's or a tower type's own drag width: refused without drag_on_flow, as conductors.epsilon is, and
  # refused when it is not positive, naming the key
  add_test_abort(Conductors_LineWidthNeedsDragAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FlowWind
                 Conductors_FlowWind.i
                 "conductors.S1.epsilon needs conductors.drag_on_flow = true"
                 "conductors.S1.epsilon=1.5")
  add_test_abort(Conductors_TowerWidthAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_Terrain
                 Conductors_Terrain.i
                 "conductors.lattice.epsilon must be positive"
                 "conductors.drag_on_flow=true conductors.lattice.epsilon=0")
  # a member design file that cannot be read stops the run naming its key
  add_test_abort(Conductors_MemberFileAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FrameTowers
                 Conductors_FrameTowers.i
                 "conductors.lattice.member_file = missing.dat: cannot read the member design file 'missing.dat'"
                 "conductors.lattice.member_file=missing.dat")
  # gusts from the RANS k: on a run without the k-equation RANS (the laminar flow-sampled span), a gust
  # input given without a gust_type, gusts with a prescribed wind, random gusts with the drag put into
  # the flow, and an event without its time each stop the run, naming the input
  add_test_abort(Conductors_GustNeedsRANSAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FlowWind
                 Conductors_FlowWind.i
                 "conductors.gust_type = factor needs the k-equation RANS \\(erf.rans_type = kEqn\\) on the conductors' anchor level 0"
                 "conductors.gust_type=factor")
  add_test_abort(Conductors_GustKeyAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FlowWind
                 Conductors_FlowWind.i
                 "conductors.gust_peak_factor needs an conductors.gust_type"
                 "conductors.gust_peak_factor=3")
  add_test_abort(Conductors_GustPrescribedWindAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_PrescribedWind
                 Conductors_PrescribedWind.i
                 "conductors.gust_type = factor takes k from the flow, so it cannot be used with conductors.prescribed_velocity"
                 "conductors.gust_type=factor")
  add_test_abort(Conductors_GustDragOnFlowAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_Terrain
                 Conductors_Terrain.i
                 "conductors.gust_type = random adds its gust to the wind of the lines and towers only; it cannot be used"
                 "conductors.gust_type=random conductors.drag_on_flow=1")
  add_test_abort(Conductors_GustEventTimeAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_Terrain
                 Conductors_Terrain.i
                 "conductors.gust_type = event needs conductors.gust_event_time"
                 "conductors.gust_type=event conductors.gust_event_speed=20")
  # amr.max_level = 1 with nothing tagged: the lines' level does not exist at the start
  add_test_abort(Conductors_AnchorLevelMissingAbort
                 ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_TwoLevel
                 Conductors_TwoLevel.i
                 "which does not exist now .the finest level is 0."
                 "erf.box1.max_level=0")
  set_tests_properties(Conductors_SpansKeyAbort Conductors_AttachmentOutsideAbort Conductors_GeneratedFrameAbort
                       Conductors_MemberFileAbort Conductors_GustNeedsRANSAbort Conductors_GustKeyAbort
                       Conductors_GustPrescribedWindAbort Conductors_GustDragOnFlowAbort Conductors_GustEventTimeAbort
                       Conductors_AnchorLevelMissingAbort Conductors_LineWidthNeedsDragAbort Conductors_TowerWidthAbort
                       Conductors_Thermal_UnknownModelAbort Conductors_Thermal_MissingPropertyAbort
                       Conductors_Thermal_RangeAbort Conductors_Thermal_SurroundingsRateAbort
                       Conductors_Thermal_SolarModelAbort Conductors_Thermal_ClearSkyNeedsDateAbort
                       Conductors_Thermal_ErfRadiationNeedsModelAbort
                       Conductors_Thermal_ClearSkyElevationAbort
                       Conductors_Thermal_TowersNeedModelAbort
                       Conductors_Rating_NeedsModelAbort Conductors_Rating_RangeAbort
                       Conductors_StrengthLoss_NeedsModelAbort Conductors_StrengthLoss_UnknownModelAbort
                       Conductors_StrengthLoss_NeedsStrengthAbort Conductors_StrengthLoss_NeedsStrandAbort
                       Conductors_StrengthLoss_NeedsShareAbort Conductors_StrengthLoss_StrandRangeAbort
                       Conductors_StrengthLoss_ShareRangeAbort Conductors_StrengthLoss_RodRangeAbort
                       Conductors_StrengthLoss_AlloyAbort Conductors_WireCover_NeedsModelAbort
                       Conductors_WireCover_NeedsConductivityAbort Conductors_WireCover_NeedsHeatCapacityAbort
                       Conductors_WireCover_ThicknessRangeAbort Conductors_WireCover_DamageRangeAbort
                       Conductors_WireCover_CellsRangeAbort
                       PROPERTIES LABELS "regression;conductors")
endif()

#=============================================================================
# The conductor model on more than one level (erf-model/ERF#5009 review): the lines' drag must
# reach the composite flow whole. Conductors_MomentumBudget.i is a periodic box of uniform air
# with no gravity, Coriolis force or diffusion, blowing across one line at 10 m/s: nothing but
# the drag changes the air's y-momentum, so the change of the volume integral of y_velocity
# between plt00000 and plt00010 (density 1; fvolumesum integrates the composite, each place on
# its finest level) must equal the impulse the model reports, the sum over the lines' steps of
# source_y in conductors/total_load.dat times the step. With the drag on a level a finer level
# covers, averaging down removes it (Ann's #5009 point): with ERF's check switched off and level 1
# over the whole box, the lines on level 0 lost all of their drag. ERF's structure coupling now
# stops that run (Conductors::support), which Conductors_Abort_FinerLevel* check. On a flat
# compressible mesh the fine level now advances the momentum on its own x- and y-coarse/fine
# faces (erf-model/ERF#5575). With a finer patch's y-faces 100 m and 150 m from the line,
# the budget then missed by 0.6 % and 0.07 % (stub, not a test). The finer levels here have
# coarse/fine faces only normal to x or z, where the y-momentum flux has no pressure term.
#=============================================================================
if(ERF_ENABLE_STRUCTURES AND ERF_ENABLE_MPI AND ERF_ENABLE_FCOMPARE AND NOT WIN32 AND ERF_PRECISION STREQUAL "DOUBLE")
  get_filename_component(_cmb_tools "${FCOMPARE_EXE}" DIRECTORY)
  get_filename_component(_cmb_fcmp_name "${FCOMPARE_EXE}" NAME)
  string(REPLACE "fcompare" "fvolumesum" _cmb_fvs_name "${_cmb_fcmp_name}")
  set(_cmb_fvs "${_cmb_tools}/${_cmb_fvs_name}")
  resolve_test_exe("" "${ERF_TEST_EXE}" _cmb_exe)
  set(_cmb_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
  set(_cmb_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_MomentumBudget)
  set(_cmb_two "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.dt_ref_ratio=2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1")
  # the line 200 m up in a box 300 m high, so that a finer level can lie below its drag's reach
  set(_cmb_tall "geometry.prob_hi=600 400 300 amr.n_cell=24 16 12")

  # The first step's source against the drag of the line at rest in the 10 m/s wind,
  # 1/2 rho Cd D L U^2 = 1/2 1 1 6 300 100 = 9e4 N, so that a wrong drag, which moves the applied
  # and the reported source together, fails too: exactly (to 1e-6) with the stub, whose line holds
  # its quasi-static shape; with MoorDyn-C the line starts to move downwind within the step, which
  # lowers the drag relative to it (6.18e4 N measured), so between half of it and all of it.
  if(ERF_MOORDYN_USE_STUB)
    set(_cmb_first_lo 89999.91)
    set(_cmb_first_hi 90000.09)
  else()
    set(_cmb_first_lo 45000.0)
    set(_cmb_first_hi 90000.09)
  endif()

  # run Conductors_MomentumBudget.i with OPTIONS and require the y-momentum change to match the
  # reported impulse to the relative tolerance RTOL_STUB (the stub) or RTOL_MOORDYN (MoorDyn-C).
  # The stub's line holds its quasi-static shape; MoorDyn-C's swings and bobs, and the velocities
  # it sends through the coarse/fine faces carry momentum fluxes the levels do not synchronise
  # (the same limit as above, its advective part), so its two-level budgets close less tightly.
  function(add_test_conductor_budget TEST_NAME RTOL_STUB RTOL_MOORDYN OPTIONS)
    if(ERF_MOORDYN_USE_STUB)
      set(RTOL ${RTOL_STUB})
    else()
      set(RTOL ${RTOL_MOORDYN})
    endif()
    set(_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(MAKE_DIRECTORY ${_dir})
    file(COPY ${_cmb_src}/Conductors_MomentumBudget.i DESTINATION ${_dir})
    add_test(NAME ${TEST_NAME}
             COMMAND sh -c "rm -rf plt0* conductors S1* && ${_cmb_mpi} ${_cmb_exe} Conductors_MomentumBudget.i ${OPTIONS} amrex.call_addr2line=0 > run.log 2>&1 && a=$(${_cmb_fvs} -v y_velocity plt00000 | awk '/integral of y_velocity/ { print $NF }') && b=$(${_cmb_fvs} -v y_velocity plt00010 | awk '/integral of y_velocity/ { print $NF }') && test -n \"$a\" && test -n \"$b\" && awk -v a=\"$a\" -v b=\"$b\" -v tol=${RTOL} -v flo=${_cmb_first_lo} -v fhi=${_cmb_first_hi} 'NR == 2 { f = -$9 } NR > 1 { s += $9 * ($1 - tp); tp = $1; n++ } END { d = (b - a) - s; if (d < 0) d = -d; m = (s < 0) ? -s : s; printf \"first step drag %.7e N (allowed %g to %g; 1/2 rho Cd D L U^2 = 9e4), change of the y-momentum %.7e, impulse of the drag %.7e (%d steps), relative difference %.2e, tolerance %g\\n\", f, flo, fhi, b - a, s, n, d / m, tol; exit !(n >= 10 && f >= flo && f <= fhi && d <= tol * m) }' conductors/total_load.dat"
             WORKING_DIRECTORY ${_dir})
    set_tests_properties(${TEST_NAME} PROPERTIES LABELS "regression;conductors;multilevel" TIMEOUT 600 PROCESSORS 2
                         ATTACHED_FILES_ON_FAIL "${_dir}/run.log")
  endfunction()

  # one level: 5e-7 measured with the stub, 3.7e-7 with MoorDyn-C
  add_test_conductor_budget(Conductors_MomentumBudget 1.0e-5 1.0e-5 "")
  # the lines on the finest level (anchor_level -1), a slab over the whole box up to 150 m that
  # holds them: 1.3e-5 measured with the stub, the flux through the slab's top face; 1.0e-3 with
  # MoorDyn-C
  add_test_conductor_budget(Conductors_MomentumBudget_FinestLevel 1.0e-4 3.0e-3
      "${_cmb_two} ${_cmb_tall} erf.box1.in_box_lo_indices_crse=0 0 0 erf.box1.in_box_hi_indices_crse=23 15 5")
  # the lines on the finest level, a patch over the whole width in y between x = 75 and 525 m:
  # its side faces are normal to x, where the y-momentum flux has no pressure term; 1.9e-6 measured
  # with the stub, 5.3e-4 with MoorDyn-C
  add_test_conductor_budget(Conductors_MomentumBudget_FinestLevelPatch 1.0e-5 2.0e-3
      "${_cmb_two} erf.box1.in_box_lo_indices_crse=3 0 0 erf.box1.in_box_hi_indices_crse=20 15 5")
  # the lines on level 0, a finer slab below their drag's reach (0 to 50 m): 1.1e-6 measured with
  # the stub, 9.8e-5 with MoorDyn-C
  add_test_conductor_budget(Conductors_MomentumBudget_FinerLevelBelow 1.0e-5 5.0e-4
      "${_cmb_two} ${_cmb_tall} conductors.anchor_level=0 conductors.S1.end_a=150 200 200 conductors.S1.end_b=450 200 200 erf.box1.in_box_lo_indices_crse=0 0 0 erf.box1.in_box_hi_indices_crse=23 15 1")

  # the lines on level 0 and a finer level over them: the drag would be removed, so the run stops
  add_test_abort(Conductors_Abort_FinerLevelCoversLines ${_cmb_src} Conductors_MomentumBudget.i
      "structure model .conductors. couples to level 0, but level 1 covers part of its support"
      "${_cmb_two} conductors.anchor_level=0 erf.box1.in_box_lo_indices_crse=3 5 0 erf.box1.in_box_hi_indices_crse=20 10 5")
  # a finer level 100 m downwind of the line (y 300 to 325 m) that holds no node but the last
  # 12.5 m of the drag kernel's reach of 3 epsilon = 112.5 m: a support without the kernel's
  # reach, or with 2 epsilon of it, would miss it
  add_test_abort(Conductors_Abort_FinerLevelCoversDragTail ${_cmb_src} Conductors_MomentumBudget.i
      "structure model .conductors. couples to level 0, but level 1 covers part of its support"
      "${_cmb_two} conductors.anchor_level=0 erf.box1.in_box_lo_indices_crse=0 12 0 erf.box1.in_box_hi_indices_crse=23 12 5")
  # an embedded-boundary terrain: ERF hands the model no mesh heights or cell volumes there
  add_test_abort(Conductors_Abort_EBTerrain ${_cmb_src} Conductors_MomentumBudget.i
      "erf.structures.model = conductors does not support erf.terrain_type = EB"
      "erf.terrain_type=EB")
  set_tests_properties(Conductors_Abort_FinerLevelCoversLines Conductors_Abort_FinerLevelCoversDragTail
                       PROPERTIES LABELS "regression;conductors;multilevel")
  # a name with a comma: names are file stems and fields of the comma-separated tables
  add_test_abort(Conductors_Abort_CommaInName ${_cmb_src} Conductors_MomentumBudget.i
      "conductors.lines: the name .S1,S2. holds a comma"
      "conductors.lines=S1,S2")
  set_tests_properties(Conductors_Abort_EBTerrain Conductors_Abort_CommaInName PROPERTIES LABELS "regression;conductors")

  # lines without drag_on_flow on level 0 under a finer level: nothing goes into the flow, so the
  # run goes on and its flow is the flow without the model, to the last bit
  set(_cow_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/Conductors_OneWayUnderFinerLevel)
  file(MAKE_DIRECTORY ${_cow_dir})
  file(COPY ${_cmb_src}/Conductors_MomentumBudget.i DESTINATION ${_cow_dir})
  set(_cow_opts "${_cmb_two} conductors.anchor_level=0 conductors.drag_on_flow=false erf.box1.in_box_lo_indices_crse=3 5 0 erf.box1.in_box_hi_indices_crse=20 10 5 erf.plot_vars_1=density x_velocity y_velocity z_velocity amrex.call_addr2line=0")
  add_test(NAME Conductors_OneWayUnderFinerLevel
           COMMAND sh -c "rm -rf plt0* conductors S1* nomodel && ${_cmb_mpi} ${_cmb_exe} Conductors_MomentumBudget.i ${_cow_opts} > run.log 2>&1 && test -s S1.dat && mkdir nomodel && grep -v '^erf.structures.model' Conductors_MomentumBudget.i > nomodel/Conductors_MomentumBudget.i && cd nomodel && ${_cmb_mpi} ${_cmb_exe} Conductors_MomentumBudget.i ${_cow_opts} > run.log 2>&1 && cd .. && ${FCOMPARE_EXE} -r 0 --abs_tol 0 plt00010 nomodel/plt00010"
           WORKING_DIRECTORY ${_cow_dir})
  set_tests_properties(Conductors_OneWayUnderFinerLevel PROPERTIES LABELS "regression;conductors;multilevel" TIMEOUT 600 PROCESSORS 2
                       ATTACHED_FILES_ON_FAIL "${_cow_dir}/run.log;${_cow_dir}/nomodel/run.log")
  # A broken wire through ERF, against the independent force balance (Structures/Tools/broken_wire):
  # Structures/Exec/BrokenWire/run_study.py writes four sections in still air with make_case.py (equal
  # spans on 2.5 m and 4 m strings, unequal spans, a span cut at its dead end), runs each deck to the
  # release (conductors.failure_break, capacity_check_start) and its restart to 600 s, and requires the
  # towers' pulls, averaged over the last 240 s, within 0.2 % of the force balance's (they agree to
  # 0.02 %; a force balance without the half-link weight at a chain's ends is off by 1.3 %, one without
  # the hanging span's weight on its support by 9 %). MoorDyn-C
  # only: the stub has no dynamics and does not move the strings.
  if(NOT ERF_MOORDYN_USE_STUB)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
      resolve_test_exe("" "${ERF_TEST_EXE}" _bw_exe)
      add_test(NAME BrokenWire_ThroughERF
               COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/Structures/Exec/BrokenWire/run_study.py"
                       --exe "${_bw_exe}" --out "${CMAKE_CURRENT_BINARY_DIR}/test_files/BrokenWire_ThroughERF"
                       --launcher "\"${MPIEXEC_EXECUTABLE}\" ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}"
                       --study residual --check 0.2)
      set_tests_properties(BrokenWire_ThroughERF PROPERTIES LABELS "regression;conductors;failure" TIMEOUT 900 PROCESSORS 2)
    else()
      message(STATUS "BrokenWire_ThroughERF needs Python 3 and is not registered")
    endif()
  endif()
  # The single span of Ma, Bocchini and Christou 2020 (Struct. Saf. 82:101890, Section 3) in a
  # steady uniform crosswind (Structures/Exec/SingleSpanMa2020/run_check.py): Drake on 300 m at a
  # sag of 1/50, still air with conductors.prescribed_velocity of 20, 60 and 100 m/s. The end
  # tensions over the last 20 s of 120 s must lie within 0.01 % of the lumped chain at rest with
  # MoorDyn's drag and buoyancy conventions (they agree to 0.0005 %; a drag coefficient 0.5 % high is
  # off by 0.05 to 0.33 %, a weight on g = 9.80665 by 0.02 %), within 1.5 % of the elastic catenary
  # under the full drag, and the swing within 0.05 degrees of atan(f / w). MoorDyn-C only.
  if(NOT ERF_MOORDYN_USE_STUB)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
      resolve_test_exe("" "${ERF_TEST_EXE}" _ss_exe)
      string(REPLACE ";" " " _ss_pre "${MPIEXEC_PREFLAGS}")
      # the still-air decks are anelastic with an FFT pressure solve; without FFT they use MLMG
      set(_ss_fft "")
      if(NOT ERF_ENABLE_FFT)
        set(_ss_fft "--without-fft")
      endif()
      # the runs are removed after a pass and kept after a failure
      add_test(NAME SingleSpanMa2020_MeanTension
               COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/Structures/Exec/SingleSpanMa2020/run_check.py"
                       --exe "${_ss_exe}" --out "${CMAKE_CURRENT_BINARY_DIR}/test_files/SingleSpanMa2020_MeanTension"
                       --launcher "\"${MPIEXEC_EXECUTABLE}\" ${MPIEXEC_NUMPROC_FLAG} 1 ${_ss_pre}" ${_ss_fft})
      set_tests_properties(SingleSpanMa2020_MeanTension PROPERTIES LABELS "regression;conductors" TIMEOUT 600 PROCESSORS 1
                           PASS_REGULAR_EXPRESSION "SingleSpanMa2020: all checks hold"
                           FAIL_REGULAR_EXPRESSION "SingleSpanMa2020: FAIL")
    else()
      message(STATUS "SingleSpanMa2020_MeanTension needs Python 3 and is not registered")
    endif()
  endif()
  # Tower 16/4 of BPA's Moro field test (Kadaba 1988; Structures/Exec/MoroLineLoads/run_check.py):
  # three twin-Chukar phases over five suspension towers with the published geometry, still air with
  # conductors.prescribed_velocity, the loads read from the 16/4 strings' top segments. With no wind
  # the vertical load must lie within 0.1 % of the conductor between the low points of Kadaba's
  # Fig. 9 plus three quarters of the string (MoorDyn reports a string end's tension from its top
  # segment); with record N08's wind (west, east) and N05's (central) the transverse load must lie
  # within 0.5 % of the closed form, eastward or westward as Kadaba's measured loads. The run's loads
  # are printed beside the measured ones (Kadaba Table 9) for information. MoorDyn-C only.
  if(NOT ERF_MOORDYN_USE_STUB)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
      resolve_test_exe("" "${ERF_TEST_EXE}" _moro_exe)
      string(REPLACE ";" " " _moro_pre "${MPIEXEC_PREFLAGS}")
      # the still-air decks are anelastic with an FFT pressure solve; without FFT they use MLMG
      set(_moro_fft "")
      if(NOT ERF_ENABLE_FFT)
        set(_moro_fft "--without-fft")
      endif()
      # the runs are removed after a pass and kept after a failure
      add_test(NAME MoroLineLoads_Steady
               COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/Structures/Exec/MoroLineLoads/run_check.py"
                       --exe "${_moro_exe}" --out "${CMAKE_CURRENT_BINARY_DIR}/test_files/MoroLineLoads_Steady"
                       --launcher "\"${MPIEXEC_EXECUTABLE}\" ${MPIEXEC_NUMPROC_FLAG} 1 ${_moro_pre}" ${_moro_fft})
      set_tests_properties(MoroLineLoads_Steady PROPERTIES LABELS "regression;conductors" TIMEOUT 600 PROCESSORS 1
                           PASS_REGULAR_EXPRESSION "MoroLineLoads: all checks hold"
                           FAIL_REGULAR_EXPRESSION "MoroLineLoads: FAIL")
    else()
      message(STATUS "MoroLineLoads_Steady needs Python 3 and is not registered")
    endif()
  endif()
  # Damage states through the fragility tools (Structures/Exec/CascadeStripes/run_case.py): the
  # ensemble driver runs Conductors_RandomGusts at 10 and 25 m/s with two gust seeds each, one shared
  # spin-up of the flow alone per stripe and the line failures on; the towers' footings hold a
  # synthetic uplift allowable of 12 kN (the calibration's uplift is 0 at 10 m/s; at 25 m/s it peaks
  # at 36 to 44 kN on one tower and 19 to 20 kN on another). The case requires every member to restart from its stripe's checkpoint with
  # no conductor state in it (the run log says so), no failure at 10 m/s, a first failure in footing uplift with a
  # line released and 2 or more towers lost at 25 m/s, and the fit's DS1-DS4 points 0 of 2 and 2 of 2.
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    resolve_test_exe("" "${ERF_TEST_EXE}" _cs_exe)
    set(_cs_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/CascadeStripes_DamageStates)
    file(MAKE_DIRECTORY ${_cs_dir})
    string(REPLACE ";" " " _cs_pre "${MPIEXEC_PREFLAGS}")
    # the deck's terrain Poisson solve is FFT-preconditioned GMRES; without FFT the case runs it with MLMG
    set(_cs_fft "")
    if(NOT ERF_ENABLE_FFT)
      set(_cs_fft "--without-fft")
    endif()
    # the outputs (two spin-ups' checkpoints and four members) are removed after a pass and kept after a failure
    add_test(NAME CascadeStripes_DamageStates
             COMMAND sh -c "rm -rf ensemble fit && \"${Python3_EXECUTABLE}\" -I \"${PROJECT_SOURCE_DIR}/Structures/Exec/CascadeStripes/run_case.py\" --exe \"${_cs_exe}\" --out . --mpiexec \"${MPIEXEC_EXECUTABLE}\" \"--mpiexec-args=${_cs_pre}\" --ranks 1 --no-load-gate ${_cs_fft} --check && rm -rf ensemble fit plan.json fit_plan.json"
             WORKING_DIRECTORY ${_cs_dir})
    set_tests_properties(CascadeStripes_DamageStates PROPERTIES
        LABELS "regression;conductors;failure;fragility" TIMEOUT 1200 PROCESSORS 1
        PASS_REGULAR_EXPRESSION "CascadeStripes: all checks hold")
  else()
    message(STATUS "CascadeStripes_DamageStates needs Python 3 and is not registered")
  endif()
endif()

if(ERF_ENABLE_STRUCTURES)
  # The reduction of a terrain-mode load record (compare.py record), an analogue of Kadaba's
  # reduction of the field records: 0.1 s block means for his 10 samples per second, 1 s block means,
  # and peak factors (peak - mean) / RMS (his eq. 5.11), checked against the closed forms of a
  # constant load with one or two raised samples (Structures/Exec/MoroLineLoads/record_check.py).
  # Python only, with no run, so it needs neither MPI nor FCOMPARE.
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME MoroLineLoads_RecordStats
             COMMAND "${Python3_EXECUTABLE}" -I "${PROJECT_SOURCE_DIR}/Structures/Exec/MoroLineLoads/record_check.py")
    set_tests_properties(MoroLineLoads_RecordStats PROPERTIES LABELS "unit;conductors" TIMEOUT 60 PROCESSORS 1
                         PASS_REGULAR_EXPRESSION "MoroLineLoads record statistics: all checks hold"
                         FAIL_REGULAR_EXPRESSION "MoroLineLoads record statistics: FAIL")
  else()
    message(STATUS "MoroLineLoads_RecordStats needs Python 3 and is not registered")
  endif()
endif()

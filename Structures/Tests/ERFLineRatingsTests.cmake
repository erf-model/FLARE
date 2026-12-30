# The ratings along a line route (Structures/Ratings/, erf.structures.model = line_ratings). Tests/CTestList.cmake
# includes this file when ERF_ENABLE_STRUCTURES or ERF_ENABLE_LINE_RATINGS is ON; only LineRatings_ConductorModel needs
# the conductor model. There are no gold files: check_line_ratings.py recomputes every row from the deck, the route file
# and its own IEEE 738-2023 terms (Tests/test_files/LineRatings_Route/README.md).
if(ERF_ENABLE_MPI AND NOT WIN32 AND ERF_PRECISION STREQUAL "DOUBLE")
  find_package(Python3 COMPONENTS Interpreter QUIET)
  set(_lr_src ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_Route)
  set(_lr_fire ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_Fire)
  set(_lr_mpi "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}")
  set(_lr_mpi1 "${ERF_SH_MPI_LAUNCHER}${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}")
  resolve_test_exe("" "${ERF_TEST_EXE}" _lr_exe)
  set(_lr_check "\"${Python3_EXECUTABLE}\" -I ${_lr_src}/check_line_ratings.py")

  # NAME: the test; SRC: the deck's directory; COMMAND: a shell command run in a fresh copy of it; LABELS as given
  function(add_test_line_ratings NAME SRC COMMAND LABELS)
    set(_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${NAME})
    file(MAKE_DIRECTORY ${_dir})
    file(GLOB _files "${SRC}/*")
    file(COPY ${_files} DESTINATION ${_dir})
    add_test(NAME ${NAME} COMMAND sh -c "rm -rf line_ratings conductors one two plt* && ${COMMAND}" WORKING_DIRECTORY ${_dir})
    set_tests_properties(${NAME} PROPERTIES LABELS "regression;line_ratings${LABELS}" TIMEOUT 600 PROCESSORS 2
                         ATTACHED_FILES_ON_FAIL "${_dir}/run.log")
  endfunction()

  if(Python3_Interpreter_FOUND)
    set(_lr_run "${_lr_mpi} ${_lr_exe} LineRatings_Route.i amrex.call_addr2line=0")
    set(_lr_args "--deck LineRatings_Route.i --dt 0.5 --rows 4 --every 3")
    set(_lr_wind "--u 2 0.02 --v 1 0.01")
    # five spans in a sheared, oblique wind, one of them across the periodic seam
    add_test_line_ratings(LineRatings_Route ${_lr_src}
        "${_lr_run} > run.log 2>&1 && ${_lr_check} ${_lr_args} ${_lr_wind}" "")
    # map factors of 1/2 (a map projection's), which the conductor model refuses: the wind and the air at a place on the
    # mesh are the same, and so must the ratings be
    add_test_line_ratings(LineRatings_MapFactors ${_lr_src}
        "${_lr_run} erf.test_mapfactor=true > run.log 2>&1 && ${_lr_check} ${_lr_args} ${_lr_wind}" "")
    # one rank and one box against two ranks and six boxes: the same logs, byte for byte
    add_test_line_ratings(LineRatings_RanksAndBoxes ${_lr_src}
        "${_lr_run} line_ratings.diagnostics_dir=two > run.log 2>&1 && ${_lr_mpi1} ${_lr_exe} LineRatings_Route.i amrex.call_addr2line=0 amr.max_grid_size=64 line_ratings.diagnostics_dir=one > one.log 2>&1 && cmp one/line_rating.dat two/line_rating.dat && cmp one/line_limit.dat two/line_limit.dat" "")
    # over a 40 m ridge, on a terrain-following mesh and as an immersed terrain: the points stand over the ridge
    set(_lr_ridge "erf.terrain_file_name=ridge.txt erf.terrain_smoothing=0 amrex.fpe_trap_invalid=0")
    add_test_line_ratings(LineRatings_Terrain ${_lr_src}
        "${_lr_run} erf.terrain_type=StaticFittedMesh ${_lr_ridge} > run.log 2>&1 && ${_lr_check} ${_lr_args} --ridge 40 --logged-wind" "")
    add_test_line_ratings(LineRatings_ImmersedTerrain ${_lr_src}
        "${_lr_run} erf.terrain_type=ImmersedForcing ${_lr_ridge} > run.log 2>&1 && ${_lr_check} ${_lr_args} --ridge 40 --logged-wind" "")
    # the clear sky's sun by the date (line_ratings.solar_model = clear_sky): 06:00 mean solar time on 21 June at 40 N,
    # with the route's spans in four directions; an industrial atmosphere; and the same hour at 150 E, where it is night
    set(_lr_sun ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_ClearSky)
    set(_lr_srun "${_lr_mpi} ${_lr_exe} LineRatings_ClearSky.i amrex.call_addr2line=0")
    set(_lr_sargs "--deck LineRatings_ClearSky.i --dt 0.5 --rows 4 --every 3 --sun-tol 1 ${_lr_wind}")
    add_test_line_ratings(LineRatings_ClearSky ${_lr_sun}
        "${_lr_srun} > run.log 2>&1 && ${_lr_check} ${_lr_sargs} --sun-is up" "")
    add_test_line_ratings(LineRatings_ClearSkyIndustrial ${_lr_sun}
        "${_lr_srun} line_ratings.solar_atmosphere=industrial > run.log 2>&1 && ${_lr_check} ${_lr_sargs} --atmosphere industrial --sun-is up" "")
    add_test_line_ratings(LineRatings_ClearSkyAtNight ${_lr_sun}
        "${_lr_srun} erf.rad_cons_lon=150 > run.log 2>&1 && ${_lr_check} ${_lr_sargs} --lon 150 --sun-is down" "")
    # the sun's flux scaled by ERF's radiation (line_ratings.solar_model = erf_radiation) under a grey haze of the
    # two-stream model, against the same run with solar_model = clear_sky: the first rows are the same (no fluxes
    # yet), the later fluxes are the clear sky's times S0 exp(-n tau / mu0) / q and the ratings are higher; with a
    # thin haze the index is 1 and the two logs are the same file (compare_erf_radiation.py, README.md in the folder)
    set(_lr_er ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_ErfRadiation)
    set(_lr_erun "${_lr_mpi} ${_lr_exe} LineRatings_ErfRadiation.i amrex.call_addr2line=0")
    set(_lr_ecmp "\"${Python3_EXECUTABLE}\" -I ${_lr_er}/compare_erf_radiation.py --deck LineRatings_ErfRadiation.i --clear clear --scaled scaled")
    foreach(_lr_ecase "LineRatings_ErfRadiation||" "LineRatings_ErfRadiationThinHaze|erf.radiation.tau_per_layer=0.001|--mode clear")
      string(REPLACE "|" ";" _lr_eparts "${_lr_ecase}")
      list(GET _lr_eparts 0 _lr_ename)
      list(GET _lr_eparts 1 _lr_eopts)
      list(GET _lr_eparts 2 _lr_eargs)
      add_test_line_ratings(${_lr_ename} ${_lr_er}
          "rm -rf clear scaled && ${_lr_erun} ${_lr_eopts} line_ratings.diagnostics_dir=scaled > run.log 2>&1 && ${_lr_erun} ${_lr_eopts} line_ratings.solar_model=clear_sky line_ratings.diagnostics_dir=clear > clear.log 2>&1 && ${_lr_ecmp} ${_lr_eargs}" "")
    endforeach()
  endif()

  # start-up checks
  function(add_test_line_ratings_abort NAME MESSAGE OPTIONS)
    add_test_abort(${NAME} ${_lr_src} LineRatings_Route.i "${MESSAGE}" "${OPTIONS}")
    set_tests_properties(${NAME} PROPERTIES LABELS "regression;line_ratings;abort")
  endfunction()
  add_test_line_ratings_abort(LineRatings_NoRouteFileAbort "line_ratings.route_file: cannot open 'nowhere.txt'"
      "line_ratings.route_file=nowhere.txt")
  add_test_line_ratings_abort(LineRatings_BadRouteFileAbort "row 1: a support has five fields .line, wire, x, y, height above the ground., got 1"
      "line_ratings.route_file=ridge.txt")
  add_test_line_ratings_abort(LineRatings_SlackSpanAbort "line_ratings.route_file: line A, span 0 touches the ground"
      "line_ratings.drake.horizontal_tension=3000")
  add_test_line_ratings_abort(LineRatings_SolarModelAbort "line_ratings.solar_model must be constant, clear_sky or erf_radiation, got 'clouds'"
      "line_ratings.solar_model=clouds")
  # the deck sets solar_flux, which the clear sky works out itself
  add_test_line_ratings_abort(LineRatings_ClearSkyWithFluxAbort "line_ratings.solar_flux cannot be set with line_ratings.solar_model = clear_sky"
      "line_ratings.solar_model=clear_sky")
  # erf_radiation without a radiation model that hands its fluxes over
  add_test_abort(LineRatings_ErfRadiationNeedsModelAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_ErfRadiation LineRatings_ErfRadiation.i
      "erf.radiation_model must be TwoStream or RRTMGP, got 'simple'" "erf.radiation_model=Simple")
  set_tests_properties(LineRatings_ErfRadiationNeedsModelAbort PROPERTIES LABELS "regression;line_ratings;abort")
  add_test_line_ratings_abort(LineRatings_AtmosphereNeedsClearSkyAbort "line_ratings.solar_atmosphere needs line_ratings.solar_model = clear_sky"
      "line_ratings.solar_atmosphere=industrial")
  add_test_abort(LineRatings_ClearSkyLatitudeAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_ClearSky LineRatings_ClearSky.i
      "erf.rad_cons_lat must be in .-90, 90. degrees .needed by line_ratings.solar_model = clear_sky." "erf.rad_cons_lat=95")
  add_test_abort(LineRatings_ClearSkyAtmosphereAbort ${CMAKE_CURRENT_SOURCE_DIR}/test_files/LineRatings_ClearSky LineRatings_ClearSky.i
      "line_ratings.solar_atmosphere must be clear or industrial, got 'hazy'" "line_ratings.solar_atmosphere=hazy")
  set_tests_properties(LineRatings_ClearSkyLatitudeAbort LineRatings_ClearSkyAtmosphereAbort PROPERTIES LABELS "regression;line_ratings;abort")
  add_test_line_ratings_abort(LineRatings_EBAbort "line_ratings does not support erf.terrain_type = EB" "erf.terrain_type=EB")

  if(ERF_ENABLE_FIRE)
    set(_lr_frun "${_lr_mpi} ${_lr_exe} LineRatings_Fire.i amrex.call_addr2line=0")
    set(_lr_twoway "erf.fire.coupling_type=lagged erf.plot_file_1=plt erf.plot_vars_1=density theta x_velocity y_velocity z_velocity")
    if(Python3_Interpreter_FOUND)
      add_test_line_ratings(LineRatings_Fire ${_lr_fire}
          "${_lr_frun} > run.log 2>&1 && ${_lr_check} --deck LineRatings_Fire.i --dt 0.5 --rows 20 --fire-dx 10" ";fire")
      # the fire on a refined level, the ratings on the coarse one
      set(_lr_two "amr.max_level=1 amr.ref_ratio_vect=2 2 2 erf.dt_ref_ratio=2 erf.coupling_type=TwoWay erf.refinement_indicators=box1 erf.box1.max_level=1 erf.box1.in_box_lo_indices_crse=10 6 0 erf.box1.in_box_hi_indices_crse=19 15 11")
      add_test_line_ratings(LineRatings_FireOnFinerLevel ${_lr_fire}
          "${_lr_frun} ${_lr_two} erf.fire.anchor_level=1 line_ratings.anchor_level=0 > run.log 2>&1 && ${_lr_check} --deck LineRatings_Fire.i --dt 0.5 --rows 20 --fire-dx 5" ";fire;multilevel")
      # a refined level that holds only part of the route
      add_test_line_ratings(LineRatings_LevelTooSmallAbort ${_lr_fire}
          "{ ${_lr_frun} ${_lr_two} erf.fire.anchor_level=0 line_ratings.anchor_level=1 max_step=1 > run.log 2>&1 && exit 1 || grep -q 'line_ratings.anchor_level: the grids of level 1 do not cover' run.log $<SEMICOLON> }" ";fire;abort")
      if(ERF_ENABLE_STRUCTURES AND ERF_MOORDYN_USE_STUB)
        # the conductor model's own ratings (conductors.thermal_model = ieee738) in the deck it is tested with, against
        # line_ratings on the same span: compare_conductor_model.py
        add_test_line_ratings(LineRatings_ConductorModel ${CMAKE_CURRENT_SOURCE_DIR}/test_files/Conductors_FireHeating
            "${_lr_mpi} ${_lr_exe} Conductors_FireHeating.i amrex.call_addr2line=0 max_step=4 > run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_lr_src}/compare_conductor_model.py write && ${_lr_mpi} ${_lr_exe} route.i amrex.call_addr2line=0 max_step=4 >> run.log 2>&1 && \"${Python3_EXECUTABLE}\" -I ${_lr_src}/compare_conductor_model.py check" ";fire;conductors")
      endif()
    endif()
    if(ERF_ENABLE_FCOMPARE)
      # nothing goes back into the air: a plume that moves the air, with the model and without it, to the bit
      add_test_line_ratings(LineRatings_FlowUnchanged ${_lr_fire}
          "${_lr_frun} ${_lr_twoway} erf.plot_int_1=20 erf.plot_file_1=plt_on > run.log 2>&1 && sed '/erf.structures.model/d' LineRatings_Fire.i > without.i && rm -rf without && mkdir without && cd without && cp ../input_sounding . && ${_lr_mpi} ${_lr_exe} ../without.i amrex.call_addr2line=0 ${_lr_twoway} erf.plot_int_1=20 erf.plot_file_1=plt_off > run.log 2>&1 && cd .. && test -s line_ratings/line_rating.dat && test ! -e without/line_ratings && ${FCOMPARE_EXE} -r 0 --abs_tol 0 plt_on00020 without/plt_off00020" ";fire")
      # a restart off the output steps, from a checkpoint leg that ran past its checkpoint
      add_test_restart_parity(LineRatings_Restart LineRatings_Fire 10 20
          COMMON_OPTIONS "line_ratings.output_int=3 ${_lr_twoway}"
          DATALOG "line_ratings/line_rating.dat line_ratings/line_limit.dat" DATALOG_SIGDIGITS 10 CHK_LEG_END 20)
      set_tests_properties(LineRatings_Restart PROPERTIES LABELS "regression;restart-parity;line_ratings;fire")
    endif()
  endif()
endif()

target_sources(${kynema_sgf_unit_test_exe_name} PRIVATE
  # testing utilities
  abl_test_utils.cpp

  # test cases
  test_abl_init.cpp
  test_abl_src.cpp
  test_abl_stats.cpp
  test_abl_bc.cpp
  test_abl_src_timetable.cpp
  test_abl_terrain.cpp
  test_abl_forest.cpp
  test_forest_canopy.cpp
  test_abl_metmast.cpp
  test_abl_mo.cpp
  test_abl_surface_temperature.cpp
  test_surface_stability.cpp
  test_terrain_side_walls.cpp
  test_abl_wall_function.cpp
  )

if (KYNEMA_SGF_ENABLE_EB)
  target_sources(${kynema_sgf_unit_test_exe_name} PRIVATE
    test_eb_drag.cpp
    )
endif()

if (KYNEMA_SGF_ENABLE_NETCDF)
  target_sources(${kynema_sgf_unit_test_exe_name} PRIVATE
    test_abl_init_ncf.cpp
    test_abl_stats_meso_ncf.cpp
    test_abl_meso_forcing_ncf.cpp
    test_abl_stats_init_ncf.cpp
    )
endif()

add_subdirectory(actuator)

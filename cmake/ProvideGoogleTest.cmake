# Adds the pinned GoogleTest unless the project already has one. Projects that use DspAtoms can
# include this file too, so that all tests share one version.
if(NOT TARGET GTest::gtest_main)
    set(gtest_force_shared_crt ON CACHE BOOL "Use the same runtime as the project" FORCE)
    add_subdirectory("${CMAKE_CURRENT_LIST_DIR}/../deps/googletest"
        "${CMAKE_BINARY_DIR}/deps/googletest" EXCLUDE_FROM_ALL)
endif()

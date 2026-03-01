
if(NOT DEFINED CEA_CORE)
  message(FATAL_ERROR "This file must be loaded from parent CMakeLists.txt.")
endif()

include(${CMAKE_SOURCE_DIR}/tests/cmake/AddCompareFilesTest.cmake)

find_program(OMC_EXECUTABLE "omc")

if(NOT OMC_EXECUTABLE)
  message(WARNING "OMC_EXECUTABLE is not found. Skipping modelica interface tests.")
  return()
endif()


message(STATUS "OMC_EXECUTABLE = ${OMC_EXECUTABLE}")
message(STATUS "OPENMODELICAHOME = $ENV{OPENMODELICAHOME}")
message(STATUS "OPENMODELICALIBRARY = $ENV{OPENMODELICALIBRARY}")


set(JOB_NAME test-modelica-interface)

set("${JOB_NAME}_ENVIRON_LIST"
  "OPENMODELICALIBRARY=$<TARGET_FILE_DIR:${CEA_MODELICA_LIBRARY}>:$<TARGET_PROPERTY:${CEA_MODELICA_LIBRARY},SOURCE_DIR>:$ENV{OPENMODELICALIBRARY}"
  "CFLAGS=-I$<TARGET_PROPERTY:${CEA_MODELICA_LIBRARY},SOURCE_DIR>"
  "LDFLAGS=-L$<TARGET_FILE_DIR:${CEA_MODELICA_LIBRARY}> -L/opt/homebrew/lib/gcc/current"
)


add_custom_target(run-${JOB_NAME}
  COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_BINARY_DIR}/thermo.lib ./thermo.lib
  COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_BINARY_DIR}/trans.lib  ./trans.lib
  COMMAND ${OMC_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/script.mos"
)

add_test(
  NAME ${JOB_NAME}
  COMMAND "${CMAKE_COMMAND}" --build "${CMAKE_BINARY_DIR}" --config "$<CONFIG>" --target run-${JOB_NAME}
)

set_tests_properties(
  ${JOB_NAME}
  PROPERTIES
  ENVIRONMENT "${${JOB_NAME}_ENVIRON_LIST}"
  FIXTURES_SETUP ${JOB_NAME}_fixtures
)


set(ORIG_OUT "${CMAKE_SOURCE_DIR}/tests/orig/cea2.out")
add_compare_files_test(NAME diff-modelica-example-08 TEST_FILE example-08.out ORIG_FILE ${ORIG_OUT} ORIG_START 1621 ORIG_END 1800 MIN_SIZE  8004 MAX_DIFF 18)

foreach(i IN ITEMS 08)
  set_tests_properties(diff-modelica-example-${i} PROPERTIES FIXTURES_REQUIRED ${JOB_NAME}_fixtures)
endforeach()

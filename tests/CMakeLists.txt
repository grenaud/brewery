# Unit tests (custom framework in tests/framework) and command-line tests (bash + python3).

file(GLOB BREWERY_UNIT_TEST_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/unit/*.cpp)
add_executable(brewery_tests ${CMAKE_CURRENT_SOURCE_DIR}/framework/test_main.cpp ${BREWERY_UNIT_TEST_SOURCES})
target_include_directories(brewery_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/framework ${CMAKE_CURRENT_SOURCE_DIR}/unit)
target_compile_definitions(brewery_tests PRIVATE BREWERY_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")
# bwa: tests compare ports with bwa 0.7.17's own code (ksw_align, ksw_global)
target_link_libraries(brewery_tests PRIVATE brewery_core brewery_warnings bwa ZLIB::ZLIB)

# One CTest entry per unit-test source file: tests/unit/test_reads.cpp -> unit.reads.
foreach(src ${BREWERY_UNIT_TEST_SOURCES})
    get_filename_component(src_name ${src} NAME)
    get_filename_component(src_stem ${src} NAME_WE)
    string(REGEX REPLACE "^test_" "" suite ${src_stem})
    add_test(NAME unit.${suite} COMMAND brewery_tests --file ${src_name})
endforeach()

find_program(BASH_EXECUTABLE bash)
find_package(Python3 COMPONENTS Interpreter)
if(BASH_EXECUTABLE AND Python3_Interpreter_FOUND)
    set(BREWERY_SCRIPT_TEST_ARGS
        $<TARGET_FILE:brewery> ${CMAKE_CURRENT_SOURCE_DIR}/data ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/scripts/compare_sam.py)
    foreach(script e2e streams cli_errors align damage_auto threads)
        add_test(NAME cli.${script}
                 COMMAND ${BASH_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_${script}.sh
                         ${BREWERY_SCRIPT_TEST_ARGS})
        set_tests_properties(cli.${script} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 120)
    endforeach()
    set_tests_properties(cli.threads PROPERTIES TIMEOUT 600)  # about 130 short runs
    # the step benchmark's helpers (bench/steps.py)
    add_test(NAME bench.steps COMMAND ${Python3_EXECUTABLE} -I ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_steps.py)
    set_tests_properties(bench.steps PROPERTIES TIMEOUT 60)
    # the damage-rule calibration sweep's helpers (bench/calibration.py)
    add_test(NAME bench.calibration COMMAND ${Python3_EXECUTABLE} -I ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_calibration.py)
    set_tests_properties(bench.calibration PROPERTIES TIMEOUT 60)
else()
    message(WARNING "bash or python3 not found: command-line tests are not registered")
endif()

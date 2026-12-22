
find_package(Catch2 3 CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)
find_package(boost_multiprecision CONFIG REQUIRED)
find_package(unordered_dense CONFIG REQUIRED)
find_package(glaze CONFIG REQUIRED)

include(Catch)

set(SQSGEN_DEP_LIBS
        Eigen3::Eigen
        Boost::multiprecision
        glaze::glaze
        unordered_dense::unordered_dense
)

set(SQSGEN_TEST_LIBS Catch2::Catch2WithMain ${SQSGEN_DEP_LIBS})


function(sqsgen_add_test name)
  add_executable(${name} ${ARGN})
  target_include_directories(${name} PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(${name} PRIVATE ${SQSGEN_TEST_LIBS})
  target_compile_options(${name} PRIVATE -Wall -Wextra)
  catch_discover_tests(${name})
endfunction()

sqsgen_add_test(test_permutation test_permutation.cpp)

sqsgen_add_test(test_structure test_structure.cpp)
add_custom_command(TARGET test_structure POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/assets $<TARGET_FILE_DIR:test_structure>/assets)

sqsgen_add_test(test_configuration test_configuration.cpp)
add_custom_command(TARGET test_configuration POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/assets $<TARGET_FILE_DIR:test_configuration>/assets)

sqsgen_add_test(test_result_set test_result_set.cpp)
add_custom_command(TARGET test_result_set POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/assets $<TARGET_FILE_DIR:test_result_set>/assets)

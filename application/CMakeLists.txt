# ##############################################################################
# ### Declare the application source files
# ##############################################################################

# headers
set(header_path "${CMAKE_CURRENT_SOURCE_DIR}/src")
list(APPEND header_files "${header_path}/command_line_args.hpp")
list(APPEND header_files "${header_path}/application_utils.hpp")

# sources
set(source_path "${CMAKE_CURRENT_SOURCE_DIR}/src")
list(APPEND source_files "${header_path}/command_line_args.cpp"
                         "${header_path}/application_utils.cpp"
                         "${source_path}/main.cpp")

# ##############################################################################
# ### Declare the compile step
# ##############################################################################

function(mudock_configure_application_target target include_dir)
  target_include_directories("${target}" PRIVATE "${include_dir}")
  set_target_properties(
    "${target}"
    PROPERTIES CXX_STANDARD 20
               CXX_STANDARD_REQUIRED ON
               CXX_EXTENSIONS OFF
               POSITION_INDEPENDENT_CODE FALSE)
  target_compile_options("${target}" PRIVATE -fno-plt)
  target_link_options("${target}" PRIVATE -Wl,-z,now)
  if(NOT MUDOCK_ENABLE_OMP_OFFLOAD)
    target_compile_options("${target}" PRIVATE -Wno-unknown-pragmas)
  endif()
  if(MUDOCK_ENABLE_GH)
    target_link_libraries("${target}" PRIVATE hwy::hwy)
  endif()
  if(MUDOCK_ENABLE_OMP_OFFLOAD)
    target_link_libraries("${target}" PRIVATE OpenMP::OpenMP_CXX)
  endif()
  if(MUDOCK_ENABLE_OMP_OFFLOAD)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
      if(GPU_PLATFORM STREQUAL "nvidia")
        set(_mudock_omp_target "nvptx64")
      elseif(GPU_PLATFORM STREQUAL "amd")
        set(_mudock_omp_target "amdgcn-amd-amdhsa")
      else()
        message(FATAL_ERROR "Clang OpenMP offloading is unsupported for ${GPU_PLATFORM}")
      endif()
      target_compile_options("${target}" PRIVATE "-fopenmp-targets=${_mudock_omp_target}")
      target_link_options("${target}" PRIVATE "-fopenmp-targets=${_mudock_omp_target}")
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
      if(GPU_PLATFORM STREQUAL "nvidia")
        set(_mudock_omp_target "nvptx-none")
      elseif(GPU_PLATFORM STREQUAL "amd")
        set(_mudock_omp_target "amdgcn-amdhsa")
      else()
        message(FATAL_ERROR "GCC OpenMP offloading is unsupported for ${GPU_PLATFORM}")
      endif()
      target_compile_options("${target}" PRIVATE "-foffload=${_mudock_omp_target}")
      target_link_options("${target}" PRIVATE "-foffload=${_mudock_omp_target}")
    endif()
  endif()
endfunction()

function(mudock_link_application_target target)
  target_link_libraries("${target}" PRIVATE libmudock Boost::program_options)
endfunction()

# declare the application executable
add_executable_mudock("${CMAKE_PROJECT_NAME}" "${header_files}"
                      "${source_files}")
mudock_configure_application_target("${CMAKE_PROJECT_NAME}" "${header_path}")
mudock_link_application_target("${CMAKE_PROJECT_NAME}")
if(MUDOCK_ENABLE_MPI)
  target_link_libraries("${CMAKE_PROJECT_NAME}" PRIVATE MPI::MPI_CXX)
endif()

add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/src/bench" bench)
if(MUDOCK_ENABLE_TEST)
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/src/tests" tests)
endif()

# if(MUDOCK_ENABLE_LIKWID)
#   # target_include_directories("${CMAKE_PROJECT_NAME}" PRIVATE
#   # ${LIKWID_INCLUDE_DIR})
#   target_link_libraries("${CMAKE_PROJECT_NAME}" likwid::likwid)
#   target_link_libraries(test_score likwid::likwid)
#
#   add_definitions(-DLIKWID_PERFMON)
# endif()

# ##############################################################################
# ### Declare the install step
# ##############################################################################
# ##############################################################################
# ### Declare the install step
# ##############################################################################

# define the install step
install(TARGETS "${CMAKE_PROJECT_NAME}"
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

cmake_minimum_required(VERSION 3.18)
project(pysme_astro LANGUAGES C CXX Fortran)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module NumPy)

set(PLATFORM "${CMAKE_SYSTEM_NAME}")
string(TOLOWER "${PLATFORM}" PLATFORM)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/platform.h.in
    ${CMAKE_CURRENT_BINARY_DIR}/platform.h
    @ONLY
)

# Prefer submodule checkout in this repository, fall back to sibling SMElib tree.
set(SMELIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/smelib")
if(NOT EXISTS "${SMELIB_DIR}/src/sme/sme_synth_faster.cpp")
    set(SMELIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../SMElib")
endif()
if(NOT EXISTS "${SMELIB_DIR}/src/sme/sme_synth_faster.cpp")
    message(FATAL_ERROR "Could not find SMElib sources. Run with submodules or provide ../SMElib.")
endif()

# Resolve a reproducible SMElib source identifier for runtime reporting.
set(SMELIB_VERSION_ID "unknown")
execute_process(
    COMMAND git -C "${SMELIB_DIR}" describe --tags --dirty --always
    OUTPUT_VARIABLE SMELIB_VERSION_ID
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
    RESULT_VARIABLE SMELIB_DESCRIBE_RC
)
if(NOT SMELIB_DESCRIBE_RC EQUAL 0 OR SMELIB_VERSION_ID STREQUAL "")
    set(SMELIB_VERSION_ID "unknown")
endif()
if(SMELIB_VERSION_ID STREQUAL "unknown" AND EXISTS "${SMELIB_DIR}/.version")
    file(READ "${SMELIB_DIR}/.version" SMELIB_VERSION_FROM_FILE)
    string(STRIP "${SMELIB_VERSION_FROM_FILE}" SMELIB_VERSION_FROM_FILE)
    if(NOT SMELIB_VERSION_FROM_FILE STREQUAL "")
        set(SMELIB_VERSION_ID "${SMELIB_VERSION_FROM_FILE}")
    endif()
endif()

set(SMELIB_SOURCES
    ${SMELIB_DIR}/src/sme/sme_synth_faster.cpp
    ${SMELIB_DIR}/src/eos/eos.f
    ${SMELIB_DIR}/src/eos/eos_eqns.f
    ${SMELIB_DIR}/src/eos/eos_math_special.f
    ${SMELIB_DIR}/src/eos/kp_q_spln.f
    ${SMELIB_DIR}/external/hlinop/hlinop.f
    ${SMELIB_DIR}/external/hlinop/hlinprof.f
    ${SMELIB_DIR}/external/hlinop/hbop.f
)
if(NOT EXISTS "${SMELIB_DIR}/external/hlinop/hlinop.f")
    message(FATAL_ERROR "SMElib's submodule external/hlinop is missing: run git submodule update --init --recursive")
endif()

add_library(sme SHARED ${SMELIB_SOURCES})
string(REGEX REPLACE "^v" "" SMELIB_VERSION "${SMELIB_VERSION_ID}")
target_compile_definitions(sme PRIVATE
    "SMELIB_VERSION=\"${SMELIB_VERSION}\""
)
if(WIN32)
    target_compile_definitions(sme PRIVATE BUILDING_SME_WIN_DLL)
endif()
target_include_directories(sme PRIVATE
    ${CMAKE_CURRENT_BINARY_DIR}
    ${SMELIB_DIR}/src/sme
)
target_compile_options(sme PRIVATE -O3)

# Keep existing runtime naming convention expected by pysme.smelib.libtools.
if(WIN32)
    set_target_properties(sme PROPERTIES
        PREFIX ""
        OUTPUT_NAME "libsme-5"
    )
elseif(APPLE)
    set_target_properties(sme PROPERTIES
        OUTPUT_NAME "sme"
        INSTALL_RPATH "@loader_path"
        BUILD_WITH_INSTALL_RPATH TRUE
        INSTALL_NAME_DIR "@rpath"
        MACOSX_RPATH TRUE
    )
else()
    set(SME_ARCH "${CMAKE_SYSTEM_PROCESSOR}")
    if(SME_ARCH STREQUAL "amd64")
        set(SME_ARCH "x86_64")
    endif()
    set_target_properties(sme PROPERTIES
        PREFIX ""
        SUFFIX ""
        OUTPUT_NAME "sme_synth.so.linux.${SME_ARCH}.64"
        INSTALL_RPATH "$ORIGIN"
        BUILD_WITH_INSTALL_RPATH TRUE
    )
endif()

Python_add_library(_smelib MODULE src/pysme/smelib/_smelib.cpp)
target_include_directories(_smelib PRIVATE
    ${CMAKE_CURRENT_BINARY_DIR}
    ${SMELIB_DIR}/src/sme
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pysme/smelib
    ${Python_NumPy_INCLUDE_DIRS}
)
target_compile_definitions(_smelib PRIVATE
    "PYSME_SMELIB_VERSION_ID=\"${SMELIB_VERSION_ID}\""
)
target_link_libraries(_smelib PRIVATE sme ${CMAKE_DL_LIBS})

if(APPLE)
    set_target_properties(_smelib PROPERTIES
        INSTALL_RPATH "@loader_path/../lib"
        BUILD_WITH_INSTALL_RPATH TRUE
    )
elseif(UNIX)
    set_target_properties(_smelib PROPERTIES
        INSTALL_RPATH "$ORIGIN/../lib"
        BUILD_WITH_INSTALL_RPATH TRUE
    )
endif()

install(TARGETS sme
    LIBRARY DESTINATION ${SKBUILD_PLATLIB_DIR}/pysme/lib
    RUNTIME DESTINATION ${SKBUILD_PLATLIB_DIR}/pysme/lib
)

install(TARGETS _smelib
    LIBRARY DESTINATION ${SKBUILD_PLATLIB_DIR}/pysme/smelib
)

# src/data/stehle_long.dat is a symbolic link into SMElib's submodule;
# install the file it points to (wheels cannot hold symbolic links).
install(DIRECTORY ${SMELIB_DIR}/src/data/
    DESTINATION ${SKBUILD_PLATLIB_DIR}/pysme/share/libsme
    PATTERN "stehle_long.dat" EXCLUDE
)
install(FILES ${SMELIB_DIR}/external/hlinop/stehle_long.dat
    DESTINATION ${SKBUILD_PLATLIB_DIR}/pysme/share/libsme
)

install(FILES
    src/pysme/config_default.json
    src/pysme/datafiles_atmospheres.json
    src/pysme/datafiles_nlte.json
    src/pysme/lineprof.dat.gz
    DESTINATION ${SKBUILD_PLATLIB_DIR}/pysme
)

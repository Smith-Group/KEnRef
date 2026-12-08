# ============================================================================
# KENREF CORE MODULE
# Permissive license - no GROMACS dependencies
# ============================================================================

message(STATUS "Configuring KENREF CORE...")

# SEPARATE CORE SOURCES (Permissive license)
# CONFIGURE_DEPENDS: re-glob at build time so newly added files are auto-detected (and registered with
# the targets / IDE) without a manual cmake reconfigure. Plain GLOB is evaluated only at configure time.
FILE(GLOB core_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/core/*.cpp")  # Only pure math/algorithms
# Public headers — listed on the targets purely so IDEs (CLion/clangd) treat them as project files
# with the target's include flags (CMake does not compile .h). Keeps new headers recognised.
FILE(GLOB core_headers CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/include_core/core/*.h")

# Create separate targets with clear boundaries (libraries with simple names)
add_library(kenref_core STATIC ${core_sources} ${core_headers})  # Lowercase, no namespace

# Create namespace aliases
add_library(KENREF::CORE ALIAS kenref_core)

# ============================================================================
# CREATE KENREF_AND_EIGEN3 LIBRARY (FOR PLUMED WHEN EIGEN3 IS NOT AVAILABLE)
# ============================================================================

message(STATUS "Preparing kenref_and_eigen3 library...")

# Create a target that includes Eigen headers
add_library(kenref_and_eigen3 STATIC ${core_sources} ${core_headers})

# Copy Eigen headers to our source tree for distribution
set(EIGEN_HEADERS_DEST "${CMAKE_CURRENT_BINARY_DIR}/eigen_headers")
file(MAKE_DIRECTORY "${EIGEN_HEADERS_DEST}")

# Function to copy Eigen headers
function(copy_eigen_headers eigen_source_dir dest_dir)
    file(GLOB_RECURSE eigen_headers
        "${eigen_source_dir}/Eigen/*"
        "${eigen_source_dir}/unsupported/Eigen/*"
    )
    foreach(header IN LISTS eigen_headers)
        file(RELATIVE_PATH rel_path "${eigen_source_dir}" "${header}")
        set(dest_file "${dest_dir}/${rel_path}")
        get_filename_component(dest_dir_path "${dest_file}" DIRECTORY)
        file(MAKE_DIRECTORY "${dest_dir_path}")
        configure_file("${header}" "${dest_file}" COPYONLY)
    endforeach()
endfunction()

# Copy Eigen headers if they exist
if(EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen")
    copy_eigen_headers("${EIGEN3_INCLUDE_DIR}" "${EIGEN_HEADERS_DEST}")
    message(STATUS "Eigen headers copied to: ${EIGEN_HEADERS_DEST}")
else()
    message(WARNING "Eigen headers not found at ${EIGEN3_INCLUDE_DIR}/Eigen")
endif()

# Create the kenref_and_eigen3 library
target_include_directories(kenref_and_eigen3 PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include_core>
    $<BUILD_INTERFACE:${EIGEN_HEADERS_DEST}>
    $<INSTALL_INTERFACE:include/core>
    $<INSTALL_INTERFACE:include/eigen>
)

# NOTE: no MPI here. kenref_core contains no MPI code; MPI belongs to the gmx interface + tools (which link it
# themselves), and the PLUMED bias uses PLUMED's own Communicator. See CMakeLists.txt (kenref_provide_mpi).

# Create namespace alias
add_library(KENREF::CORE_WITH_EIGEN ALIAS kenref_and_eigen3)

# ============================================================================
# SEPARATE DEPENDENCIES based on license compatibility
# ============================================================================

# Core: Only permissively licensed dependencies
target_link_libraries(kenref_core PUBLIC
    Eigen3::Eigen          # MPL2 - permissive
    # NO GROMACS here!  and NO MPI: the core has no MPI code (consumers that need it link it themselves).
)

# OpenMP (optional): when found, enables -fopenmp so the core's `#pragma omp` directives are active.
# Linked conditionally so a machine without OpenMP can still configure and build (serial) the core.
if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(kenref_core PUBLIC OpenMP::OpenMP_CXX)
    target_link_libraries(kenref_and_eigen3 PUBLIC OpenMP::OpenMP_CXX)
endif()

# Separate include directories
target_include_directories(kenref_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include_core>
    $<INSTALL_INTERFACE:include/core>
    # BUILD-only: keeps the (possibly in-build-tree, e.g. FetchContent) Eigen path out of the exported
    # interface. Installed consumers resolve Eigen from the bundled kenref_and_eigen3 headers instead.
    $<BUILD_INTERFACE:${EIGEN3_INCLUDE_DIR}>
)

# ============================================================================
# SHARED VARIANT OF THE CORE (Phase E)
# ============================================================================
# Build kenref_core also as a SHARED library so distributors / PLUMED can link it dynamically. This is
# ADDITIVE: the static kenref_core above is untouched, so every existing consumer keeps linking the .a.
# Same sources + usage requirements; OUTPUT_NAME kenref_core => libkenref_core.so beside libkenref_core.a.
add_library(kenref_core_shared SHARED ${core_sources} ${core_headers})
add_library(KENREF::CORE_SHARED ALIAS kenref_core_shared)
target_link_libraries(kenref_core_shared PUBLIC Eigen3::Eigen)   # no MPI (see kenref_core above)
if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(kenref_core_shared PUBLIC OpenMP::OpenMP_CXX)
endif()
target_include_directories(kenref_core_shared PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include_core>
    $<INSTALL_INTERFACE:include/core>
    $<BUILD_INTERFACE:${EIGEN3_INCLUDE_DIR}>   # build-only; keeps a fetched (in-tree) Eigen out of the export
)
set_target_properties(kenref_core_shared PROPERTIES
    OUTPUT_NAME kenref_core
    POSITION_INDEPENDENT_CODE ON
)

# ============================================================================
# PER-MODEL ENABLE DEFINITIONS (Style-2 registration; options in top CMakeLists.txt)
# ============================================================================
# bootstrapModels() guards each register*Model() with #if KENREF_ENABLE_<MODEL>; drive those from the
# CMake options so a model can be dropped at compile time. Applied to all core targets (PUBLIC so
# consumers that include the headers see the same switches).
foreach(kenref_lib kenref_core kenref_core_shared kenref_and_eigen3)
    target_compile_definitions(${kenref_lib} PUBLIC
        KENREF_ENABLE_SIGMA=$<BOOL:${KENREF_ENABLE_SIGMA}>
        KENREF_ENABLE_PLATEAUS=$<BOOL:${KENREF_ENABLE_PLATEAUS}>
        KENREF_ENABLE_RELAX=$<BOOL:${KENREF_ENABLE_RELAX}>
    )
endforeach()
# Export the scalar type with the targets: CMake consumers (find_package(KEnRefCore)) must compile
# KEnRef_Real_t the same way the library was built, as pkg-config consumers already do via scalardefs.
if(KENREF_DOUBLE)
    foreach(kenref_lib kenref_core kenref_core_shared kenref_and_eigen3)
        target_compile_definitions(${kenref_lib} PUBLIC KENREF_DOUBLE)
    endforeach()
endif()

# ============================================================================
# COMPILE-TIME KENREF <-> EIGEN ABI GUARD
# ============================================================================
# kenref_core stores Eigen objects in its own containers, so Eigen's alignment is baked into libkenref_core's
# ABI. Generate a header recording the EIGEN_MAX_ALIGN_BYTES / version kenref_core is built with (via a tiny
# generator compiled with THIS build's flags + Eigen), which core/EigenAbiCheck.h (included from core/KEnRef.h)
# static_asserts against — so a consumer TU whose Eigen disaligns from kenref_core FAILS TO COMPILE. Skipped
# when cross-compiling (the generator can't run on the build host); the runtime SIMD gate still covers it.
set(_kn_eigen_abi_hdr "${CMAKE_BINARY_DIR}/generated/core/KEnRefEigenAbi.h")
if(NOT CMAKE_CROSSCOMPILING)
    add_executable(kenref_eigen_abi_gen "${CMAKE_CURRENT_SOURCE_DIR}/cmake/eigen_abi_gen.cpp")
    target_link_libraries(kenref_eigen_abi_gen PRIVATE Eigen3::Eigen)
    # Run the generator through a wrapper that degrades gracefully: executing a just-built binary can fail in
    # perfectly valid environments (e.g. -stdlib=libc++ with the toolchain's runtime libs not on
    # LD_LIBRARY_PATH -> exec fails), and the compile-time guard is only a belt over the runtime check — it
    # must never break the build. See cmake/RunEigenAbiGen.cmake.
    add_custom_command(OUTPUT "${_kn_eigen_abi_hdr}"
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_BINARY_DIR}/generated/core"
        COMMAND "${CMAKE_COMMAND}" "-DKN_GEN=$<TARGET_FILE:kenref_eigen_abi_gen>" "-DKN_OUT=${_kn_eigen_abi_hdr}"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunEigenAbiGen.cmake"
        DEPENDS kenref_eigen_abi_gen
        COMMENT "Recording kenref_core's Eigen ABI (alignment/version) -> KEnRefEigenAbi.h"
        VERBATIM)
    add_custom_target(kenref_eigen_abi DEPENDS "${_kn_eigen_abi_hdr}")
    foreach(kenref_lib kenref_core kenref_core_shared kenref_and_eigen3)
        add_dependencies(${kenref_lib} kenref_eigen_abi)
        target_include_directories(${kenref_lib} PUBLIC $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/generated>)
    endforeach()
    # Install alongside the other core headers (include/core/core/*.h) so external consumers get the guard too.
    install(FILES "${_kn_eigen_abi_hdr}" DESTINATION include/core/core)
endif()

# ============================================================================
# PKG-CONFIG GENERATION FOR PLUMED INTEGRATION
# ============================================================================

# OpenMP link libraries for the templates (@KENREF_OPENMP_LIBS_STR@). Computed HERE, immediately before
# the templates are expanded, because OpenMP is provided lazily (kenref_provide_openmp) and is not yet
# found where the other .pc substitution variables are set in the top-level CMakeLists.
#
# The cores are STATIC archives holding unresolved OpenMP calls, so the CONSUMER must supply the runtime.
# Without this a pkg-config-only consumer links and gets `undefined reference to __kmpc_fork_call`
# (LLVM) or `GOMP_parallel` (GCC). Export the concrete libraries rather than the `-fopenmp` flag: the
# flag means "*this* compiler's runtime", which is the wrong one whenever the consumer is built by a
# different compiler than the library -- a case we must support, since PLUMED and GROMACS compile their
# own side. FindOpenMP does not set OpenMP_CXX_LIBRARIES, so assemble it from OpenMP_CXX_LIB_NAMES,
# preferring the resolved full path (OpenMP_<name>_LIBRARY) and falling back to -l<name>.
#
# KENREF_PC_OPENMP_BY_NAME (on under KENREF_PACKAGING) always writes -l<name>. A package is built in one
# prefix and installed in another, and the absolute path names a library in the BUILD environment
# (conda: $BUILD_PREFIX), which does not exist where the package is used. pkg-config then hands the consumer
# a missing file and the link fails; PLUMED's configure treats that as "KEnRef not installed" and quietly
# builds without it. By name, the runtime is found where the package manager put it.
set(_kn_omp_libs "")
if(TARGET OpenMP::OpenMP_CXX)
    foreach(_kn_omp_name IN LISTS OpenMP_CXX_LIB_NAMES)
        if(OpenMP_${_kn_omp_name}_LIBRARY AND NOT KENREF_PC_OPENMP_BY_NAME)
            list(APPEND _kn_omp_libs "${OpenMP_${_kn_omp_name}_LIBRARY}")
        else()
            list(APPEND _kn_omp_libs "-l${_kn_omp_name}")
        endif()
    endforeach()
endif()
string(REPLACE ";" " " KENREF_OPENMP_LIBS_STR "${_kn_omp_libs}")
message(STATUS "KEnRef pkg-config OpenMP libs: ${KENREF_OPENMP_LIBS_STR}")

# Create pkg-config file for kenref_core (with external Eigen)
configure_file(
		"${CMAKE_CURRENT_SOURCE_DIR}/cmake/kenref_core.pc.in"
		"${CMAKE_CURRENT_BINARY_DIR}/kenref_core.pc"
		@ONLY
)

# Create pkg-config file for kenref_and_eigen3 (self-contained)
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/kenref_and_eigen3.pc.in"
    "${CMAKE_CURRENT_BINARY_DIR}/kenref_and_eigen3.pc"
    @ONLY
)

# Create pkg-config file for the PLUMED interface (Option A: exposes the repo's plumedinterface header
# + source include paths so the PLUMED fork's frozen frame compiles src/plumedinterface within PLUMED's
# build without hardcoding a checkout path). Installed/headers+source below.
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/kenref_plumed.pc.in"
    "${CMAKE_CURRENT_BINARY_DIR}/kenref_plumed.pc"
    @ONLY
)

# Self-contained counterpart, mirroring kenref_and_eigen3.pc on the LIBRARY side. Without it the two
# halves fall out of step: on a machine with no eigen3.pc the library check succeeds via
# kenref_and_eigen3 while the include check fails, because kenref_plumed.pc `Requires: eigen3`.
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/kenref_plumed_and_eigen3.pc.in"
    "${CMAKE_CURRENT_BINARY_DIR}/kenref_plumed_and_eigen3.pc"
    @ONLY
)

# ============================================================================
# INSTALLATION
# ============================================================================

# Install libraries. The shared library always; the static archives unless a package manager asked for the
# shared library only (KENREF_INSTALL_STATIC / KENREF_INSTALL_BUNDLED_EIGEN, see CMakeLists.txt). Leaving a
# target out of install(TARGETS) also leaves it out of the exported KEnRefCoreTargets.cmake, so the CMake
# config never names a file that is not there.
set(_kn_install_targets "")
if(KENREF_INSTALL_STATIC)
	list(APPEND _kn_install_targets kenref_core)
endif()
list(APPEND _kn_install_targets kenref_core_shared)
if(KENREF_INSTALL_BUNDLED_EIGEN)
	list(APPEND _kn_install_targets kenref_and_eigen3)
endif()
install(TARGETS ${_kn_install_targets}
		EXPORT KEnRefCoreTargets
		DESTINATION lib
		INCLUDES DESTINATION include
)

# Install headers
# CLI11 is excluded: only the tools use it, and its header is a .hpp that "*.h" never matched, so all the
# directory ever installed was an empty include/core/CLI11.
install(DIRECTORY include_core/
		DESTINATION include/core
		FILES_MATCHING PATTERN "*.h"
		PATTERN "CLI11" EXCLUDE
)

# Install the PLUMED interface headers + SOURCE — ONLY when asked (KENREF_EXPORT_PLUMEDINTERFACE). Option A:
# the fork compiles src/plumedinterface in its own build, so a PLUMED build needs these exported; a plain
# core build does not, and should not carry them. Headers -> include/plumedinterface/plumedinterface/*.h ;
# source -> src/plumedinterface/*. kenref_plumed.pc's Cflags (-I include/plumedinterface, -I src) make the
# frame's #include forwarders resolve.
if(KENREF_EXPORT_PLUMEDINTERFACE)
	install(DIRECTORY include_plumedinterface/
			DESTINATION include/plumedinterface
			FILES_MATCHING PATTERN "*.h"
	)
	# <prefix>/src by default; share/kenref under KENREF_PACKAGING. kenref_plumed.pc's plumedsrcdir follows.
	install(DIRECTORY src/plumedinterface
			DESTINATION "${KENREF_PLUMEDSRC_DESTINATION}"
			FILES_MATCHING PATTERN "*.cpp"
	)
endif()

# For self-contained version, install Eigen headers
if(KENREF_INSTALL_BUNDLED_EIGEN)
install(DIRECTORY "${EIGEN_HEADERS_DEST}/Eigen"
    DESTINATION include/eigen
    PATTERN "*.h"
)
endif()

if(KENREF_INSTALL_BUNDLED_EIGEN AND EXISTS "${EIGEN_HEADERS_DEST}/unsupported")
    install(DIRECTORY "${EIGEN_HEADERS_DEST}/unsupported/Eigen"
        DESTINATION include/unsupported/eigen
        PATTERN "*.h"
    )
endif()

# Ship the KEnRef-BUILT Eigen (external flavor) INTO the kenref prefix, so the install is self-sufficient
# (external kenref_core Requires: eigen3 -> resolves from the same prefix). Only when WE built it
# (KENREF_EIGEN_FETCHED); an external/system Eigen is left where the user has it. Copies the staged Eigen
# tree (include/eigen3 + share/{pkgconfig,eigen3}) into the kenref prefix at `cmake --install`.
# KENREF_INSTALL_EIGEN is declared in CMakeLists.txt (its default follows KENREF_PACKAGING).
if(KENREF_EIGEN_FETCHED AND KENREF_INSTALL_EIGEN)
    install(DIRECTORY "${KENREF_EIGEN_STAGED_DIR}/" DESTINATION ".")
endif()

# Install pkg-config files in BOTH standard locations (core ones always; kenref_plumed.pc only when the
# plumedinterface is exported — it points at plumedinterface paths that aren't installed otherwise).
# The *_and_eigen3 files describe kenref_and_eigen3, so they go only where that library does. A package
# installs them in lib/pkgconfig only: the package manager puts that on PKG_CONFIG_PATH, and a second copy
# in share/pkgconfig would just be a duplicate for it to track.
set(_kn_pc_files "${CMAKE_CURRENT_BINARY_DIR}/kenref_core.pc")
if(KENREF_INSTALL_BUNDLED_EIGEN)
	list(APPEND _kn_pc_files "${CMAKE_CURRENT_BINARY_DIR}/kenref_and_eigen3.pc")
endif()
if(KENREF_EXPORT_PLUMEDINTERFACE)
	list(APPEND _kn_pc_files "${CMAKE_CURRENT_BINARY_DIR}/kenref_plumed.pc")
	if(KENREF_INSTALL_BUNDLED_EIGEN)
		list(APPEND _kn_pc_files "${CMAKE_CURRENT_BINARY_DIR}/kenref_plumed_and_eigen3.pc")
	endif()
endif()
install(FILES ${_kn_pc_files} DESTINATION lib/pkgconfig)
if(NOT KENREF_PACKAGING)
	install(FILES ${_kn_pc_files} DESTINATION share/pkgconfig)
endif()

# Install export configuration: the targets go in KEnRefCoreTargets.cmake, and KEnRefCoreConfig.cmake (the
# file consumers load) finds the core's public dependencies before including them -- see the template.
install(EXPORT KEnRefCoreTargets
		FILE KEnRefCoreTargets.cmake
		NAMESPACE KENREF::
		DESTINATION lib/cmake/KEnRef
)
if(TARGET OpenMP::OpenMP_CXX)
	set(KENREF_CORE_USES_OPENMP ON)
else()
	set(KENREF_CORE_USES_OPENMP OFF)
endif()
configure_file(
		"${CMAKE_CURRENT_SOURCE_DIR}/cmake/KEnRefCoreConfig.cmake.in"
		"${CMAKE_CURRENT_BINARY_DIR}/KEnRefCoreConfig.cmake"
		@ONLY
)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/KEnRefCoreConfig.cmake" DESTINATION lib/cmake/KEnRef)

# A version file, so `find_package(KEnRefCore 2.0)` can be answered: same major version = compatible, which
# matches the soname (libkenref_core.so.<major>).
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
		"${CMAKE_CURRENT_BINARY_DIR}/KEnRefCoreConfigVersion.cmake"
		VERSION ${PROJECT_VERSION}
		COMPATIBILITY SameMajorVersion
)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/KEnRefCoreConfigVersion.cmake" DESTINATION lib/cmake/KEnRef)

# The config lives in lib/cmake/KEnRef, but find_package(KEnRefCore) only searches directories named
# KEnRefCore*, so a plain `find_package(KEnRefCore)` with CMAKE_PREFIX_PATH=<prefix> never found it. A small
# forwarder in lib/cmake/KEnRefCore fixes that without moving anything: existing consumers that point
# KENREF_CORE_CMAKE_PATH (or KEnRefCore_DIR) at lib/cmake/KEnRef keep working.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/forward/KEnRefCoreConfig.cmake"
		"# Forwarder: the KEnRef core config is in ../KEnRef (see cmake/KEnRefCore.cmake).\n"
		"include(\"\${CMAKE_CURRENT_LIST_DIR}/../KEnRef/KEnRefCoreConfig.cmake\")\n")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/forward/KEnRefCoreConfig.cmake"
		"${CMAKE_CURRENT_BINARY_DIR}/KEnRefCoreConfigVersion.cmake"
		DESTINATION lib/cmake/KEnRefCore)

# Install license files
install(FILES LICENSE_CORE.txt DESTINATION share/licenses/kenref)
# CLI11 is compiled into the tools only (BUILD_KENREF_GMX); a core-only install contains none of it.
if(BUILD_KENREF_GMX)
	install(FILES LICENSE_CLI11.txt DESTINATION share/licenses/cli11)
endif()

# ============================================================================
# ADDITIONAL TARGET PROPERTIES
# ============================================================================

# Set VERSION / SOVERSION from the single source of truth (project(KEnRef VERSION ...) in CMakeLists.txt),
# so the shared-library soname tracks the same version as the pkg-config files and the PLUMED floor.
#
# POSITION_INDEPENDENT_CODE applies to the STATIC archives too, not just kenref_core_shared. Our static
# libraries are not end products: consumers link them *into a shared object* -- PLUMED embeds one in
# libplumedKernel.so, and the GROMACS force provider does the same. A non-PIC .a cannot go into a .so at
# all; ld rejects it outright with
#     relocation R_X86_64_PC32 against symbol ... can not be used when making a shared object
# Setting it only on the shared target hid the bug locally, because where libkenref_core.so sits beside
# libkenref_core.a the linker silently prefers the .so. The self-contained kenref_and_eigen3 flavour has
# no shared counterpart, so on any machine without eigen3.pc -- which is what selects that flavour -- the
# non-PIC archive is the only candidate and the consumer's link fails.
set_target_properties(kenref_core kenref_core_shared kenref_and_eigen3
    PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    POSITION_INDEPENDENT_CODE ON
)

# ----------------------------------------------------------------------------
# Version-consistency manifest — written by CMake at install time (single source of truth; replaces the
# hand-rolled one build.sh used to emit). Records what this kenref_core actually is, so a downstream
# PLUMED/GROMACS build (or a later run) can confirm it is pinned to the expected version/ISA.
# ----------------------------------------------------------------------------
execute_process(COMMAND git -C "${CMAKE_SOURCE_DIR}" rev-parse --short HEAD
    OUTPUT_VARIABLE _kn_git_sha OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
if(NOT _kn_git_sha)
    set(_kn_git_sha "n/a")
endif()
install(CODE "file(WRITE \"\${CMAKE_INSTALL_PREFIX}/${KENREF_MANIFEST_DESTINATION}/kenref-build-manifest.txt\"
\"# KEnRef build manifest (generated by CMake at install)
kenref_version = ${PROJECT_VERSION}
kenref_git     = ${_kn_git_sha}
build_type     = ${CMAKE_BUILD_TYPE}
accel          = ${ACCEL}
cxx            = ${CMAKE_CXX_COMPILER}
\")")

# ============================================================================
# SIMD / EIGEN-ABI SELF-CHECK, FORCED AT INSTALL
# ============================================================================
# A tiny executable (core flags, links kenref_core) that returns non-zero if the caller's Eigen alignment
# differs from the linked core's. Run at `cmake --install` via install(CODE) so an ISA/ABI-mismatched build
# cannot be installed. Trivially passes for a single-configure core build; the real bite is the gmx/plumed
# consumer check (KEnRefGMX.cmake) against a pre-installed core of a different ACCEL. See core/SimdSignature.h.
add_executable(kenref_simd_check "${CMAKE_CURRENT_SOURCE_DIR}/cmake/simd_check_main.cpp")
target_link_libraries(kenref_simd_check PRIVATE kenref_core)
target_include_directories(kenref_simd_check PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include_core")

# The check must be able to RUN with NO environment. It executes inside `cmake --install`, and installing
# into a system prefix means that runs under sudo — whose env_reset strips LD_LIBRARY_PATH. So a toolchain
# whose runtime libs are not on the system loader path (e.g. clang's libc++ from a module) makes the check
# die with "libc++.so.1: cannot open shared object file", rc=127. The install hook below treats that as
# "could not run" and merely warns, so the build installs anyway — meaning the one guard against an
# ISA/ABI mismatch passes by never executing. Baking the compiler's own implicit link directories into the
# check's RUNPATH makes it self-contained, exactly as the PLUMED side solves the same sudo problem.
# BUILD_RPATH (not INSTALL_RPATH): this executable is never installed, only run from the build tree.
if(CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
    set_target_properties(kenref_simd_check PROPERTIES
        BUILD_RPATH "${CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES}")
endif()

# Skip the runtime gate when cross-compiling (the check exe can't run on the build host).
if(NOT CMAKE_CROSSCOMPILING)
    # rc 0 = match, rc 1 = genuine mismatch (simd_check_main's only failure return). ANY OTHER rc means the
    # check could not RUN (e.g. 127: built with -stdlib=libc++ but libc++.so is not loadable here) — that is
    # not evidence of a mismatch, so warn instead of falsely accusing the build and refusing to install.
    install(CODE "
        message(STATUS \"KEnRef: verifying kenref_core SIMD/Eigen ABI ...\")
        execute_process(COMMAND \"$<TARGET_FILE:kenref_simd_check>\" RESULT_VARIABLE _kn_simd_rc)
        if(_kn_simd_rc EQUAL 1)
            message(FATAL_ERROR \"kenref_core SIMD/Eigen ABI self-check FAILED — refusing to install an ISA-mismatched build.\")
        elseif(NOT _kn_simd_rc EQUAL 0)
            message(WARNING \"KEnRef: could not RUN the SIMD/Eigen ABI self-check (rc=\${_kn_simd_rc}); skipping it. \"
                            \"This is not a mismatch — commonly the compiler's runtime libs are not loadable \"
                            \"(e.g. -stdlib=libc++ without LD_LIBRARY_PATH).\")
        endif()
    ")
endif()

# ============================================================================
# TESTING
# ============================================================================

# CREATE A SIMPLE TEST FOR PLUMED INTEGRATION
add_executable(test_kenref_plumed
		${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_plumed_integration.cpp
)
target_link_libraries(test_kenref_plumed PRIVATE kenref_and_eigen3)
target_include_directories(test_kenref_plumed PRIVATE
		${CMAKE_CURRENT_SOURCE_DIR}/include_core
)

# Test that both libraries work
add_executable(test_kenref_core
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_plumed_integration.cpp
)
target_link_libraries(test_kenref_core PRIVATE kenref_core)
target_include_directories(test_kenref_core PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include_core
		${EIGEN3_INCLUDE_DIR}
)

# ----------------------------------------------------------------------------
# POSITION-INDEPENDENCE PROBES
# ----------------------------------------------------------------------------
# The two probes above link the archives into EXECUTABLES, which succeeds even when the objects are not
# position-independent -- which is exactly why a non-PIC libkenref_and_eigen3.a reached PLUMED's CI
# undetected. Our consumers do not link executables: they embed these archives in SHARED objects
# (PLUMED's libplumedKernel.so, the GROMACS force provider). Probe that, so the build fails here rather
# than in someone else's project.
#
# MODULE (not SHARED) because this is a dlopen-style artefact nobody links against, and WHOLE_ARCHIVE so
# every member is pulled in -- otherwise the check would silently depend on which objects the probe TU
# happens to reference, and the offending one (IoUtils.cpp.o) might never be pulled.
foreach(kenref_pic_lib kenref_core kenref_and_eigen3)
    add_library(kenref_pic_probe_${kenref_pic_lib} MODULE
        ${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_pic_probe.cpp
    )
    target_link_libraries(kenref_pic_probe_${kenref_pic_lib} PRIVATE
        "$<LINK_LIBRARY:WHOLE_ARCHIVE,${kenref_pic_lib}>"
    )
    target_include_directories(kenref_pic_probe_${kenref_pic_lib} PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/include_core
        ${EIGEN3_INCLUDE_DIR}
    )
    # Deliberately part of ALL rather than a ctest: the failure mode is a LINK error, so building the
    # probe *is* the test, and there is nothing for a test runner to add. Keeping it in the default
    # target means a regression breaks the build of whoever introduced it, instead of waiting for a
    # consumer's CI -- which is how this bug was found. enable_testing() is also conditional on
    # BUILD_TESTS and runs after this file, so add_test() here would be silently dropped in most builds.
    # Cost is two small links; nothing is installed.
endforeach()

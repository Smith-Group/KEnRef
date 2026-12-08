# ============================================================================
# PostInstall.cmake — after any KEnRef install, ALWAYS:
#   * write ${prefix}/env.sh (source-able: PATH / LD_LIBRARY_PATH / PKG_CONFIG_PATH / CMAKE_PREFIX_PATH),
#   * generate a TCL environment-modules modulefile UNDER the prefix (${prefix}/modulefiles/kenref/<version>),
#     unless KENREF_MODULEFILE_DIR is emptied, and OPTIONALLY symlink it into a system modulefiles dir,
#   * print a clear summary of WHERE libs/executables went and WHAT to add to the environment.
#
# ONE common prefix: core libs + gmx executables + the plumedinterface export all live under
# CMAKE_INSTALL_PREFIX, so there is a single env.sh / modulefile for the whole install.
# Included from CMakeLists.txt (for core and/or gmx builds).
# ============================================================================

# --- component identity: one prefix -> one module name ------------------------
set(_kn_comp "kenref")

# --- assemble the environment path lists (everything under the one prefix) ----
set(_kn_bins "")
set(_kn_libs "${CMAKE_INSTALL_PREFIX}/lib")
set(_kn_pcs  "${CMAKE_INSTALL_PREFIX}/lib/pkgconfig" "${CMAKE_INSTALL_PREFIX}/share/pkgconfig")
set(_kn_prefixes "${CMAKE_INSTALL_PREFIX}")
if(BUILD_KENREF_GMX)
    list(APPEND _kn_bins "${CMAKE_INSTALL_PREFIX}/bin")       # KEnRef, energycalc, s2calc
endif()
# external eigen3.pc (if this build used a system/fetched Eigen that ships one), so a downstream PLUMED build
# that sources env.sh prefers "kenref_core + external eigen3" over the self-contained kenref_and_eigen3 flavor.
foreach(_ed "${Eigen3_DIR}" "${Eigen3_DIR}/share/pkgconfig" "${Eigen3_DIR}/lib/pkgconfig"
            "${Eigen3_DIR}/../../pkgconfig"              # <prefix>/share/eigen3/cmake -> <prefix>/share/pkgconfig
            "${EIGEN3_INCLUDE_DIR}/../share/pkgconfig" "${EIGEN3_INCLUDE_DIR}/../../share/pkgconfig")
    if(_ed AND EXISTS "${_ed}/eigen3.pc")
        list(APPEND _kn_pcs "${_ed}")
        break()
    endif()
endforeach()
list(REMOVE_DUPLICATES _kn_libs)
list(REMOVE_DUPLICATES _kn_pcs)

# --- env.sh (colon-joined, source-able) --------------------------------------
string(REPLACE ";" ":" _kn_bins_s "${_kn_bins}")
string(REPLACE ";" ":" _kn_libs_s "${_kn_libs}")
string(REPLACE ";" ":" _kn_pcs_s  "${_kn_pcs}")
string(REPLACE ";" ":" _kn_pref_s "${_kn_prefixes}")

# NB: every expansion is ${VAR:+:$VAR}, which adds the separator only when VAR is non-empty. Two reasons:
#  * env.sh is routinely sourced by scripts running under `set -u` (the plumed-side build scripts use
#    `set -euo pipefail`), where a bare ${PKG_CONFIG_PATH} on a machine that has never set it is an "unbound
#    variable" error that ABORTS the caller's build. ${VAR:+...} never expands an unset VAR.
#  * the earlier "dir:${VAR:-}" left a trailing ':' whenever VAR started empty, and an empty entry is not
#    nothing: in LD_LIBRARY_PATH and PATH it means the CURRENT directory, so the loader searched wherever the
#    user happened to run from.
set(_kn_env "#!/bin/sh\n# KEnRef ${_kn_comp} ${PROJECT_VERSION} — `source` this file to use the installed KEnRef.\n")
# The GROMACS this build links. KEnRef and energycalc/s2calc need its libgromacs at run time, and nothing else
# here provides it, so without this `source env.sh; KEnRef` fails with "libgromacs_mpi.so.NN: not found". Located from
# the imported library itself, so it is the GROMACS actually linked, not whatever GROMACS_DIR was guessed.
# Preferred: GROMACS's own GMXRC.bash (the file its bin/GMXRC hands every sh-family shell to). It sets PATH,
# LD_LIBRARY_PATH, GMXDATA etc. consistently, and replaces its previous entries, so re-sourcing is harmless.
# It is not nounset-clean (it reads $GMXLDLIB unset), so nounset is suspended around it and restored. Its
# directory is checked at run time, and if it is gone only libgromacs's directory is prepended. It comes first,
# so the KEnRef entries prepended after it stay ahead of GROMACS's.
if(BUILD_KENREF_GMX AND TARGET Gromacs::libgromacs)
    get_target_property(_kn_gmx_lib Gromacs::libgromacs LOCATION)
    if(_kn_gmx_lib)
        get_filename_component(_kn_gmx_libdir "${_kn_gmx_lib}" DIRECTORY)
        get_filename_component(_kn_gmx_prefix "${_kn_gmx_libdir}" DIRECTORY)
        set(_kn_gmxrc "${_kn_gmx_prefix}/bin/GMXRC.bash")
        string(APPEND _kn_env "# GROMACS this KEnRef was built against\n")
        string(APPEND _kn_env "if [ -r \"${_kn_gmxrc}\" ]; then\n")
        string(APPEND _kn_env "    case \$- in *u*) _kn_nounset=1; set +u ;; *) _kn_nounset= ;; esac\n")
        string(APPEND _kn_env "    . \"${_kn_gmxrc}\"\n")
        string(APPEND _kn_env "    if [ -n \"\$_kn_nounset\" ]; then set -u; fi\n")
        string(APPEND _kn_env "    unset _kn_nounset\n")
        string(APPEND _kn_env "else\n")
        string(APPEND _kn_env "    export LD_LIBRARY_PATH=\"${_kn_gmx_libdir}\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}\"\n")
        string(APPEND _kn_env "fi\n")
    else()
        message(WARNING "env.sh: Gromacs::libgromacs has no LOCATION, so env.sh will not set up GROMACS; "
                        "source its GMXRC yourself before running KEnRef.")
    endif()
endif()
if(_kn_bins)
    string(APPEND _kn_env "export PATH=\"${_kn_bins_s}\${PATH:+:\$PATH}\"\n")
endif()
string(APPEND _kn_env "export LD_LIBRARY_PATH=\"${_kn_libs_s}\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}\"\n")
string(APPEND _kn_env "export PKG_CONFIG_PATH=\"${_kn_pcs_s}\${PKG_CONFIG_PATH:+:\$PKG_CONFIG_PATH}\"\n")
string(APPEND _kn_env "export CMAKE_PREFIX_PATH=\"${_kn_pref_s}\${CMAKE_PREFIX_PATH:+:\$CMAKE_PREFIX_PATH}\"\n")
file(WRITE "${CMAKE_BINARY_DIR}/kenref-env.sh" "${_kn_env}")
# KENREF_INSTALL_ENV_SH is off under KENREF_PACKAGING: activating the package manager's environment sets
# these paths, and a package must not put files at the prefix root.
if(KENREF_INSTALL_ENV_SH)
    install(FILES "${CMAKE_BINARY_DIR}/kenref-env.sh" DESTINATION "." RENAME "env.sh")
endif()

# --- TCL modulefile: UNDER the prefix by default -----------------------------
# Everything from the KEnRef project lives in one prefix, so the modulefile does too:
# ${prefix}/modulefiles/<comp>/<version>. Override with KENREF_MODULEFILE_DIR (empty = skip generation).
# NOT a CACHE default: a cached derived value would go STALE when the same build dir is re-configured with a
# different --prefix (the modulefile would then be written under the OLD prefix). Deriving it as a normal
# variable makes it track CMAKE_INSTALL_PREFIX; an explicit -DKENREF_MODULEFILE_DIR=... is still honoured
# (CMake defines it, so the `if(NOT DEFINED ...)` below leaves it alone). Set it empty to skip generation.
if(NOT DEFINED KENREF_MODULEFILE_DIR)
    set(KENREF_MODULEFILE_DIR "${CMAKE_INSTALL_PREFIX}/modulefiles/${_kn_comp}")
endif()
# Optionally ALSO expose it from a shared system modulefiles dir via a symlink, so `module use <link-dir>`
# finds it without adding the in-prefix path. Empty = no link (default; build.sh offers to set it to
# /usr/local/modulefiles). The link is skipped when it would coincide with the real dir (e.g. prefix=/usr/local).
set(KENREF_MODULEFILE_LINK_DIR "" CACHE PATH "System modulefiles dir to symlink the modulefile into (empty = none)")

set(_kn_mod "#%Module1.0\n")
string(APPEND _kn_mod "## KEnRef ${_kn_comp} ${PROJECT_VERSION}\n")
string(APPEND _kn_mod "module-whatis \"KEnRef ${_kn_comp} ${PROJECT_VERSION} (kinetic ensemble refinement)\"\n")
# The paired GROMACS, as env.sh sets it up, and FIRST for the same reason: modules prepend in file order, so
# KEnRef's own entries below end up ahead of GROMACS's. env.sh sources GROMACS's GMXRC.bash; a modulefile
# cannot do that portably (`source-sh` needs Environment Modules >= 4.6; the lab machines run 4.5.2), so this
# sets what GMXRC.bash sets, by hand. MANPATH is left out: a prepend to an empty MANPATH would hide the
# system man pages (GMXRC first seeds an empty MANPATH with ':' to avoid exactly that). libgromacs's
# directory is prepended unconditionally, because KEnRef cannot start without it; the rest only when that
# GROMACS install is still there, the same test env.sh makes.
if(_kn_gmx_libdir)
    string(APPEND _kn_mod "## GROMACS this KEnRef was built against\n")
    string(APPEND _kn_mod "prepend-path LD_LIBRARY_PATH ${_kn_gmx_libdir}\n")
    string(APPEND _kn_mod "if {[file readable ${_kn_gmxrc}]} {\n")
    string(APPEND _kn_mod "    setenv GROMACS_DIR ${_kn_gmx_prefix}\n")
    string(APPEND _kn_mod "    setenv GMXBIN ${_kn_gmx_prefix}/bin\n")
    string(APPEND _kn_mod "    setenv GMXLDLIB ${_kn_gmx_libdir}\n")
    string(APPEND _kn_mod "    setenv GMXMAN ${_kn_gmx_prefix}/share/man\n")
    string(APPEND _kn_mod "    setenv GMXDATA ${_kn_gmx_prefix}/share/gromacs\n")
    string(APPEND _kn_mod "    prepend-path PATH ${_kn_gmx_prefix}/bin\n")
    string(APPEND _kn_mod "    prepend-path PKG_CONFIG_PATH ${_kn_gmx_libdir}/pkgconfig\n")
    string(APPEND _kn_mod "}\n")
endif()
foreach(_d IN LISTS _kn_bins)
    string(APPEND _kn_mod "prepend-path PATH ${_d}\n")
endforeach()
foreach(_d IN LISTS _kn_libs)
    string(APPEND _kn_mod "prepend-path LD_LIBRARY_PATH ${_d}\n")
endforeach()
foreach(_d IN LISTS _kn_pcs)
    string(APPEND _kn_mod "prepend-path PKG_CONFIG_PATH ${_d}\n")
endforeach()
foreach(_d IN LISTS _kn_prefixes)
    string(APPEND _kn_mod "prepend-path CMAKE_PREFIX_PATH ${_d}\n")
endforeach()
file(WRITE "${CMAKE_BINARY_DIR}/kenref-modulefile" "${_kn_mod}")

if(KENREF_MODULEFILE_DIR)
    install(FILES "${CMAKE_BINARY_DIR}/kenref-modulefile"
            DESTINATION "${KENREF_MODULEFILE_DIR}" RENAME "${PROJECT_VERSION}")

    # Optional system-dir symlink: <link-dir>/<comp> -> <modulefile-dir>. Best-effort (a permission failure
    # warns, doesn't abort the install). Skipped when the link target equals the real dir.
    if(KENREF_MODULEFILE_LINK_DIR)
        set(_kn_link_comp_dir "${KENREF_MODULEFILE_LINK_DIR}/${_kn_comp}")
        if(NOT _kn_link_comp_dir STREQUAL KENREF_MODULEFILE_DIR)
            install(CODE "
                set(_lnk  \"${_kn_link_comp_dir}\")
                set(_real \"${KENREF_MODULEFILE_DIR}\")
                get_filename_component(_lnk_parent \"\${_lnk}\" DIRECTORY)
                file(MAKE_DIRECTORY \"\${_lnk_parent}\")
                if(EXISTS \"\${_lnk}\" OR IS_SYMLINK \"\${_lnk}\")
                    file(REMOVE \"\${_lnk}\")
                endif()
                execute_process(COMMAND \"${CMAKE_COMMAND}\" -E create_symlink \"\${_real}\" \"\${_lnk}\"
                                RESULT_VARIABLE _kn_lnrc)
                if(_kn_lnrc EQUAL 0)
                    message(STATUS \"modulefiles linked: \${_lnk} -> \${_real}\")
                else()
                    message(WARNING \"could not link modulefiles into \${_lnk} (permission?). Manually: \"
                        \"ln -sfn \${_real} \${_lnk}\")
                endif()
            ")
        endif()
    endif()
endif()

# --- clear post-install summary (printed at `cmake --install` time) ----------
if(BUILD_KENREF_GMX)
    set(_kn_exe_line "  executables -> ${CMAKE_INSTALL_PREFIX}/bin   (KEnRef, energycalc, s2calc)\n")
else()
    set(_kn_exe_line "")
endif()
if(KENREF_MODULEFILE_DIR)
    get_filename_component(_kn_mod_parent "${KENREF_MODULEFILE_DIR}" DIRECTORY)
    set(_kn_mod_line "  or:     module use ${_kn_mod_parent} && module load ${_kn_comp}/${PROJECT_VERSION}\n")
    if(KENREF_MODULEFILE_LINK_DIR AND NOT "${KENREF_MODULEFILE_LINK_DIR}/${_kn_comp}" STREQUAL KENREF_MODULEFILE_DIR)
        string(APPEND _kn_mod_line "  or:     module use ${KENREF_MODULEFILE_LINK_DIR} && module load ${_kn_comp}/${PROJECT_VERSION}\n")
    endif()
else()
    set(_kn_mod_line "")
endif()
if(DEFINED _kn_install_targets)
    string(REPLACE ";" ", " _kn_libs_line "${_kn_install_targets}")
else()
    set(_kn_libs_line "the kenref-gmx interface")
endif()
if(KENREF_INSTALL_ENV_SH)
    set(_kn_env_line "  source ${CMAKE_INSTALL_PREFIX}/env.sh\n")
else()
    set(_kn_env_line "")
endif()
install(CODE "message(STATUS \"\n\
================ KEnRef ${_kn_comp} ${PROJECT_VERSION} installed ================\n\
  libraries   -> ${CMAKE_INSTALL_PREFIX}/lib   (${_kn_libs_line})\n\
${_kn_exe_line}\
To use it:\n\
${_kn_env_line}\
${_kn_mod_line}\
  or add manually:  PATH+=[${_kn_bins_s}]  LD_LIBRARY_PATH+=${_kn_libs_s}  PKG_CONFIG_PATH+=${_kn_pcs_s}  CMAKE_PREFIX_PATH+=${_kn_pref_s}\n\
==========================================================================\")")

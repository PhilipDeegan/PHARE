cmake_minimum_required (VERSION 3.20.1)

project(phare_python3)

if(NOT PHARE_PERMUTATIONS)
  set(PHARE_PERMUTATIONS "${PHARE_PROJECT_DIR}/res/sim/all.txt")
endif()

# -DPHARE_MHD_SOLVERS=listed : each MHD module holds the solvers named by the permutation lines
# -DPHARE_MHD_SOLVERS=all    : each MHD module holds every valid solver for its ghost width
set(PHARE_MHD_SOLVERS "listed" CACHE STRING "MHD solvers built per module: listed or all")
set_property(CACHE PHARE_MHD_SOLVERS PROPERTY STRINGS listed all)

# -DunityModules=ON : each cpp_<id> module is one translation unit again, least CPU for a full
#  build on few cores, but the most memory per unit and any edit recompiles the whole module
option(unityModules "Compile each cpp_<id> module as one translation unit" OFF)

file(STRINGS ${PHARE_PERMUTATIONS} THIS_FILE)

# each cpp_<id> module is split over several translation units to bound compile time
#  and compiler memory, see src/simulator/simulator_decl.hpp
set(PHARE_CPP_SIMULATOR_SOURCES
    cpp_simulator.cpp
    cpp_simulator_etc.cpp
    cpp_simulator_models.cpp
    cpp_simulator_solvers.cpp
    cpp_simulator_solver_steps.cpp
    cpp_simulator_restarts.cpp
    cpp_simulator_integrator.cpp
    cpp_simulator_messengers.cpp
    cpp_simulator_diagnostics.cpp
)

# a module is identified by what its data layout depends on (SimOpts)
#   hybrid  dim,interp,nbRefinedPart                 -> cpp_<dim>_<interp>
#   MHD     dim,mhd<ghosts>                          -> cpp_<dim>_mhd<ghosts>
#   coupled dim,interp,nbRefinedPart,mhd<ghosts>     -> cpp_<dim>_<interp>_mhd<ghosts>
# the refined particle count is chosen at run time among every implemented one for dim and interp,
#  see refined_particle_counts in src/simulator/simulator_def.hpp
# the MHD solver (reconstruction,limiter,riemann,hall) is chosen at run time among those built in
#  the module, each in its own translation unit, see src/simulator/simulator_mhd_solvers.hpp
# a line naming a solver adds it to its module:
#   MHD     dim,reconstruction,limiter,riemann,hall
#   coupled dim,interp,nbRefinedPart,reconstruction,limiter,riemann,hall

# every valid solver, see the selectors in src/amr/solvers/mhd_resolver.hpp
set(PHARE_MHD_RECON_LIMITERS Constant:None Linear:VanLeer Linear:MinMod WENO3:None WENOZ:None MP5:None)
set(PHARE_MHD_RIEMANNS Rusanov HLL HLLD)
set(PHARE_MHD_HALLS true false)

function(phare_mhd_ghost_width recon out) # see MHDOpts::field_ghost_width
  if("${recon}" STREQUAL "Constant")
    set(${out} 2 PARENT_SCOPE)
  elseif("${recon}" MATCHES "^(Linear|WENO3|WENOZ|MP5)$")
    set(${out} 4 PARENT_SCOPE)
  else()
    message(FATAL_ERROR "PHARE unknown MHD reconstruction: ${recon}")
  endif()
endfunction()

function(phare_mhd_all_solvers ghosts out)
  set(_all "")
  foreach(_rl IN LISTS PHARE_MHD_RECON_LIMITERS)
    string(REPLACE ":" ";" _rl "${_rl}")
    list(GET _rl 0 _recon)
    list(GET _rl 1 _limiter)
    phare_mhd_ghost_width(${_recon} _g)
    if(_g EQUAL ${ghosts})
      foreach(_riemann IN LISTS PHARE_MHD_RIEMANNS)
        foreach(_hall IN LISTS PHARE_MHD_HALLS)
          list(APPEND _all "${_recon}_${_limiter}_${_riemann}_${_hall}")
        endforeach()
      endforeach()
    endif()
  endforeach()
  set(${out} ${_all} PARENT_SCOPE)
endfunction()


# pass 1: modules and the MHD solvers each holds
set(PHARE_MODULES "")
while(THIS_FILE)
    list(POP_FRONT THIS_FILE LINE)

    # Skip empty lines and comments
    string(STRIP "${LINE}" LINE)
    if("${LINE}" STREQUAL "" OR "${LINE}" MATCHES "^#" OR NOT "${LINE}" MATCHES "^[0-9]")
        continue()
    endif()

    string(REPLACE "," ";" LINE_LIST ${LINE})
    list(LENGTH LINE_LIST LINE_LENGTH)

    set(_HYBRID "")  # dim,interp,nbRefinedPart or empty
    set(_GHOSTS 0)   # MHD ghost width, 0 is no MHD
    set(_SOLVER "")  # recon_limiter_riemann_hall or empty
    list(GET LINE_LIST 0 _DIM)

    if(LINE_LENGTH EQUAL 3)
        set(_HYBRID "${LINE_LIST}")
    elseif(LINE_LENGTH EQUAL 2 OR LINE_LENGTH EQUAL 4)
        list(GET LINE_LIST -1 _LAST)
        if(NOT _LAST MATCHES "^mhd(2|4)$")
            message(FATAL_ERROR "PHARE permutation line '${LINE}': expected mhd2 or mhd4 last")
        endif()
        string(SUBSTRING "${_LAST}" 3 -1 _GHOSTS)
        if(LINE_LENGTH EQUAL 4)
            list(SUBLIST LINE_LIST 0 3 _HYBRID)
        endif()
    elseif(LINE_LENGTH EQUAL 5 OR LINE_LENGTH EQUAL 7)
        math(EXPR _FROM "${LINE_LENGTH}-4")
        list(SUBLIST LINE_LIST ${_FROM} 4 _MHD)
        list(GET _MHD 0 _RECON)
        phare_mhd_ghost_width(${_RECON} _GHOSTS)
        list(JOIN _MHD "_" _SOLVER)
        if(LINE_LENGTH EQUAL 7)
            list(SUBLIST LINE_LIST 0 3 _HYBRID)
        endif()
    else()
        message(FATAL_ERROR "PHARE permutation line has unsupported arity (${LINE_LENGTH}): ${LINE}")
    endif()

    if(_HYBRID)
        list(SUBLIST _HYBRID 0 2 _LAYOUT) # dim,interp: the count is chosen at run time
        list(JOIN _LAYOUT "_" _ID)
        list(JOIN _LAYOUT "," _SIM_STR)
    else()
        set(_ID "${_DIM}")
        set(_SIM_STR "${_DIM},0")
    endif()
    if(_GHOSTS GREATER 0)
        set(_ID "${_ID}_mhd${_GHOSTS}")
        set(_SIM_STR "${_SIM_STR},${_GHOSTS}")
    endif()

    if(NOT "${_ID}" IN_LIST PHARE_MODULES)
        list(APPEND PHARE_MODULES "${_ID}")
        set(PHARE_MODULE_SIM_STR_${_ID} "${_SIM_STR}")
        set(PHARE_MODULE_GHOSTS_${_ID} ${_GHOSTS})
        set(PHARE_MODULE_SOLVERS_${_ID} "")
    endif()
    if(_SOLVER)
        list(APPEND PHARE_MODULE_SOLVERS_${_ID} "${_SOLVER}")
    endif()
endwhile()


# pass 2: one target per module
foreach(_ID IN LISTS PHARE_MODULES)
    set(MOD_STR "cpp_${_ID}")
    set(_GHOSTS ${PHARE_MODULE_GHOSTS_${_ID}})
    set(_SOLVERS ${PHARE_MODULE_SOLVERS_${_ID}})
    if(_GHOSTS GREATER 0 AND ("${PHARE_MHD_SOLVERS}" STREQUAL "all" OR NOT _SOLVERS))
        phare_mhd_all_solvers(${_GHOSTS} _SOLVERS)
    endif()
    list(REMOVE_DUPLICATES _SOLVERS)

    set(_MOD_SOURCES ${PHARE_CPP_SIMULATOR_SOURCES})
    set(_MHD_SOLVERS_STR "")
    foreach(_SOLVER IN LISTS _SOLVERS)
        string(REPLACE "_" ";" _S "${_SOLVER}")
        list(GET _S 0 _RECON)
        list(GET _S 1 _LIMITER)
        list(GET _S 2 _RIEMANN)
        list(GET _S 3 _HALL)
        set(PHARE_MHD_SOLVER "ReconstructionType::${_RECON},SlopeLimiterType::${_LIMITER},RiemannSolverType::${_RIEMANN},${_HALL}")
        set(_SRC "${CMAKE_CURRENT_BINARY_DIR}/mhd_solvers/cpp_mhd_solver_${_SOLVER}.cpp")
        configure_file(cpp_simulator_mhd_solver.cpp.in "${_SRC}" @ONLY)
        list(APPEND _MOD_SOURCES "${_SRC}")
        if(_MHD_SOLVERS_STR)
            string(APPEND _MHD_SOLVERS_STR ",")
        endif()
        string(APPEND _MHD_SOLVERS_STR "MHDSolverOpts{${PHARE_MHD_SOLVER}}")
    endforeach()

    pybind11_add_module(${MOD_STR} ${_MOD_SOURCES})
    if(unityModules)
        set_target_properties(${MOD_STR} PROPERTIES UNITY_BUILD ON UNITY_BUILD_BATCH_SIZE 0)
    endif()
    target_link_libraries(${MOD_STR} PUBLIC phare_simulator)
    target_compile_options(${MOD_STR} PRIVATE
        ${PHARE_WERROR_FLAGS}
        -DPHARE_HAS_HIGHFIVE=${PHARE_HAS_HIGHFIVE}
        -DPHARE_SIM_ID=${_ID}
        "-DPHARE_SIM_STR=${PHARE_MODULE_SIM_STR_${_ID}}"
    )
    if(_MHD_SOLVERS_STR)
        # in a generated header, not a -D flag: a shell would brace expand MHDSolverOpts{...}
        set(_LIST_DIR "${CMAKE_CURRENT_BINARY_DIR}/modules/${_ID}")
        file(CONFIGURE OUTPUT "${_LIST_DIR}/python3/cpp_simulator_mhd_solvers_list.hpp" CONTENT
"// generated by src/python3/CMakeLists.txt: the MHD solvers built into ${MOD_STR}
#define PHARE_MHD_SOLVERS ${_MHD_SOLVERS_STR}
")
        target_include_directories(${MOD_STR} PRIVATE "${_LIST_DIR}")
    endif()
    set_target_properties(${MOD_STR}
        PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/pybindlibs"
    )
    # this is on by default "pybind11_add_module" but can interfere with coverage so we disable it if coverage is enabled
    set_property(TARGET ${MOD_STR} PROPERTY INTERPROCEDURAL_OPTIMIZATION ${PHARE_INTERPROCEDURAL_OPTIMIZATION})
    set_property(TARGET ${MOD_STR} APPEND_STRING PROPERTY LINK_FLAGS " ${PHARE_LINK_FLAGS}")
    list(LENGTH _SOLVERS _NSOLVERS)
    message(STATUS "PHARE module ${MOD_STR}: ${PHARE_MODULE_SIM_STR_${_ID}}, ${_NSOLVERS} MHD solvers")
endforeach()

# cpp_etc == everything not simulator related!
pybind11_add_module(cpp_etc cpp_etc.cpp)
target_compile_options(cpp_etc PRIVATE ${PHARE_WERROR_FLAGS} -DPHARE_HAS_HIGHFIVE=${PHARE_HAS_HIGHFIVE})
target_link_libraries(cpp_etc PUBLIC phare_amr phare_diagnostic)
set_target_properties(cpp_etc
    PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/pybindlibs"
)
# this is on by default "pybind11_add_module" but can interfere with coverage so we disable it if coverage is enabled
set_property(TARGET cpp_etc PROPERTY INTERPROCEDURAL_OPTIMIZATION ${PHARE_INTERPROCEDURAL_OPTIMIZATION})
set_property(TARGET cpp_etc APPEND_STRING PROPERTY LINK_FLAGS " ${PHARE_LINK_FLAGS}")

# Labels of the unit tests: "unit" (ctest -L unit runs them all) and the module of the code tested (core, sm, tm, mpm,
# am), so that ctest -L unit -L sm runs the sm unit tests and ctest -L '^sm$' the sm regression and unit tests.
#   test_list  the TEST_LIST variable of catch_discover_tests
#   ARGN       the module label(s)
# catch_discover_tests hands PROPERTIES through several command lines, which split a list of labels such as
# "unit;sm" (only "unit" is kept); the labels are therefore set after the discovery, from its TEST_LIST.
# Call it after catch_discover_tests: the include files run in the order they were added. It replaces the labels (tags
# given to ctest by ADD_TAGS_AS_LABELS would be lost). Keep LABELS "unit" in the PROPERTIES of catch_discover_tests too:
# the loop walks a CMake list, and a test name with [, ] or ; would break it, leaving the tests after it with "unit" only.
function(oofem_unit_test_labels test_list)
    if (NOT ARGN)
        message(FATAL_ERROR "oofem_unit_test_labels(${test_list}): the module label is missing")
    endif ()
    set(_file "${CMAKE_CURRENT_BINARY_DIR}/${test_list}_labels.cmake")
    file(WRITE "${_file}"
        "foreach(_t IN LISTS ${test_list})\n"
        "    set_tests_properties(\"\${_t}\" PROPERTIES LABELS \"unit;${ARGN}\")\n"
        "endforeach()\n")
    set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES "${_file}")
endfunction()

include(CTest)
include(Catch)

# structural material models (sm module)
if (USE_SM)
    add_executable(test_concretedpm2_planestress test_concretedpm2_planestress.C)
    target_link_libraries(test_concretedpm2_planestress PRIVATE Catch2::Catch2WithMain liboofem)

    if (WIN32)
        add_custom_command(
            TARGET test_concretedpm2_planestress
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_concretedpm2_planestress>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()

    catch_discover_tests(test_concretedpm2_planestress
        TEST_LIST concretedpm2_planestress_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(concretedpm2_planestress_unit_tests sm)

    add_executable(test_misesmatcore test_misesmatcore.C)
    target_link_libraries(test_misesmatcore PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_misesmatcore
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_misesmatcore>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_misesmatcore
        TEST_LIST misesmatcore_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(misesmatcore_unit_tests sm)
endif ()

add_executable(test_floatmatrix_solve test_floatmatrix_solve.C)
target_link_libraries(test_floatmatrix_solve PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32)
    add_custom_command(
        TARGET test_floatmatrix_solve
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_floatmatrix_solve>
        COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
    )
endif()
catch_discover_tests(test_floatmatrix_solve
    TEST_LIST floatmatrix_solve_unit_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(floatmatrix_solve_unit_tests core)

if (USE_SM)
    add_executable(test_quad1mindlin test_quad1mindlin.C)
    target_link_libraries(test_quad1mindlin PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_quad1mindlin
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_quad1mindlin>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_quad1mindlin
        TEST_LIST quad1mindlin_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(quad1mindlin_unit_tests sm)
    add_executable(test_mitc4shell test_mitc4shell.C)
    target_link_libraries(test_mitc4shell PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_mitc4shell
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_mitc4shell>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_mitc4shell
        TEST_LIST mitc4shell_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(mitc4shell_unit_tests sm)
    add_executable(test_libeam2dnl test_libeam2dnl.C)
    target_link_libraries(test_libeam2dnl PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_libeam2dnl
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_libeam2dnl>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_libeam2dnl
        TEST_LIST libeam2dnl_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(libeam2dnl_unit_tests sm)
    add_executable(test_libeam3dnl test_libeam3dnl.C)
    target_link_libraries(test_libeam3dnl PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_libeam3dnl
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_libeam3dnl>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_libeam3dnl
        TEST_LIST libeam3dnl_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(libeam3dnl_unit_tests sm)
    add_executable(test_nonconvergence test_nonconvergence.C)
    target_link_libraries(test_nonconvergence PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_nonconvergence
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_nonconvergence>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_nonconvergence
        TEST_LIST nonconvergence_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(nonconvergence_unit_tests sm)

    add_executable(test_trshell11mass test_trshell11mass.C)
    target_link_libraries(test_trshell11mass PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_trshell11mass
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_trshell11mass>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_trshell11mass
        TEST_LIST trshell11mass_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(trshell11mass_unit_tests sm)

    add_executable(test_surfaceload test_surfaceload.C)
    target_link_libraries(test_surfaceload PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_surfaceload
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_surfaceload>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_surfaceload
        TEST_LIST surfaceload_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(surfaceload_unit_tests sm)
endif()

add_executable(test_floatmatrix_jaco test_floatmatrix_jaco.C)
target_link_libraries(test_floatmatrix_jaco PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32)
    add_custom_command(
        TARGET test_floatmatrix_jaco
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_floatmatrix_jaco>
        COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
    )
endif()
catch_discover_tests(test_floatmatrix_jaco
    TEST_LIST floatmatrix_jaco_unit_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(floatmatrix_jaco_unit_tests core)

if (USE_MPM)
    message(STATUS "Building unit test for MPM evaluator")
    add_executable(test_mpmevaluator test_mpmevaluator.C)
    target_link_libraries(test_mpmevaluator PRIVATE Catch2::Catch2WithMain liboofem)

    if (WIN32)
        # 1. Copy the DLL (Only on Windows)
        add_custom_command(
            TARGET test_mpmevaluator 
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_mpmevaluator>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()

    # 2. Debug echo
    add_custom_command(
        TARGET test_mpmevaluator 
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E echo "DEBUG: liboofem directory is: $<TARGET_FILE_DIR:liboofem>"
    )

    # 3. Discover tests
    catch_discover_tests(test_mpmevaluator
        TEST_LIST mpmevaluator_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(mpmevaluator_unit_tests mpm)
endif()

# Geometry services of continuum interpolations (evaldNdx, jacobian)
add_executable(test_feinterpol test_feinterpol.C)
target_link_libraries(test_feinterpol PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32 AND USE_SHARED_LIB)
    # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
    # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
    add_custom_command(
        TARGET test_feinterpol
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_feinterpol>
        COMMENT "Copying oofem.dll to test directory"
    )
endif()
catch_discover_tests(test_feinterpol
    TEST_LIST feinterpol_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(feinterpol_tests core)

# Output writers (structured output of output modules)
add_executable(test_outputwriter test_outputwriter.C)
target_link_libraries(test_outputwriter PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32 AND USE_SHARED_LIB)
    add_custom_command(
        TARGET test_outputwriter
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_outputwriter>
        COMMENT "Copying oofem.dll to test directory"
    )
endif()
catch_discover_tests(test_outputwriter
    TEST_LIST outputwriter_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(outputwriter_tests core)

# ActiveDof: master dof managers of dofs tied by an active boundary condition
add_executable(test_activedof test_activedof.C)
target_link_libraries(test_activedof PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32 AND USE_SHARED_LIB)
    add_custom_command(
        TARGET test_activedof
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_activedof>
        COMMENT "Copying oofem.dll to test directory"
    )
endif()
catch_discover_tests(test_activedof
    TEST_LIST activedof_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(activedof_tests core)

# BCTracker: element records rebuilt after reset
add_executable(test_bctracker test_bctracker.C)
target_link_libraries(test_bctracker PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32 AND USE_SHARED_LIB)
    add_custom_command(
        TARGET test_bctracker
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_bctracker>
        COMMENT "Copying oofem.dll to test directory"
    )
endif()
catch_discover_tests(test_bctracker
    TEST_LIST bctracker_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(bctracker_tests core)

# Parsing of arrays and matrices in text and XML input records
add_executable(test_inputrecord test_inputrecord.C)
target_link_libraries(test_inputrecord PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32 AND USE_SHARED_LIB)
    # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
    # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
    add_custom_command(
        TARGET test_inputrecord
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_inputrecord>
        COMMENT "Copying oofem.dll to test directory"
    )
endif()
catch_discover_tests(test_inputrecord
    TEST_LIST inputrecord_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(inputrecord_tests core)

# SPR recovery (stype 2) on the 8- and 9-node quadrilaterals (SPRQuadraticQuadInterface)
if (USE_SM)
    add_executable(test_sprrecovery test_sprrecovery.C)
    target_link_libraries(test_sprrecovery PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_sprrecovery
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_sprrecovery>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_sprrecovery
        TEST_LIST sprrecovery_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(sprrecovery_tests sm)
endif()

# Nodal averaging (stype 0) of elements without its interface: the linear fit of their integration point values
if (USE_SM)
    add_executable(test_nodalaveraging test_nodalaveraging.C)
    target_link_libraries(test_nodalaveraging PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_nodalaveraging
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_nodalaveraging>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_nodalaveraging
        TEST_LIST nodalaveraging_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(nodalaveraging_tests sm)
endif()

# Zienkiewicz-Zhu nodal recovery on quadratic elements (lumped HRZ and consistent projection)
if (USE_SM)
    add_executable(test_zzrecovery test_zzrecovery.C)
    target_link_libraries(test_zzrecovery PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_zzrecovery
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_zzrecovery>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_zzrecovery
        TEST_LIST zzrecovery_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(zzrecovery_tests sm)
endif()

# Output file name read by the text input reader
add_executable(test_txtdatareader test_txtdatareader.C)
target_link_libraries(test_txtdatareader PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32 AND USE_SHARED_LIB)
    # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
    # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
    add_custom_command(
        TARGET test_txtdatareader
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_txtdatareader>
        COMMENT "Copying oofem.dll to test directory"
    )
endif()
catch_discover_tests(test_txtdatareader
    TEST_LIST txtdatareader_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(txtdatareader_tests core)

# Batched transport elements: the source tangent of NLTransientTransportProblem (tm module)
if (USE_TM)
    add_executable(test_transportbatch test_transportbatch.C)
    target_link_libraries(test_transportbatch PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_transportbatch
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_transportbatch>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_transportbatch
        TEST_LIST transportbatch_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(transportbatch_tests tm)
endif()

# Errors in OpenMP parallel regions reach the caller (ParallelErrorGuard; tm module for the problems)
if (USE_TM)
    add_executable(test_parallelerrors test_parallelerrors.C)
    target_link_libraries(test_parallelerrors PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_parallelerrors
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_parallelerrors>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_parallelerrors
        TEST_LIST parallelerrors_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(parallelerrors_tests tm)
endif()

# Internal source of hisoheat with the hydration model (tm module)
if (USE_TM)
    add_executable(test_hydratingisoheatmat test_hydratingisoheatmat.C)
    target_link_libraries(test_hydratingisoheatmat PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_hydratingisoheatmat
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_hydratingisoheatmat>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_hydratingisoheatmat
        TEST_LIST hydratingisoheatmat_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(hydratingisoheatmat_tests tm)
endif()

# Update of the material statuses of NLStructuralElement at large deformations (sm module)
if (USE_SM)
    add_executable(test_nlstructuralelement test_nlstructuralelement.C)
    target_link_libraries(test_nlstructuralelement PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_nlstructuralelement
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_nlstructuralelement>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_nlstructuralelement
        TEST_LIST nlstructuralelement_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(nlstructuralelement_tests sm)
endif()

# Node blocks of the block diagonal preconditioner of the IML solver
if (USE_IML)
    add_executable(test_blockdiagpre test_blockdiagpre.C)
    target_link_libraries(test_blockdiagpre PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32 AND USE_SHARED_LIB)
        # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
        # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
        add_custom_command(
            TARGET test_blockdiagpre
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_blockdiagpre>
            COMMENT "Copying oofem.dll to test directory"
        )
    endif()
    catch_discover_tests(test_blockdiagpre
        TEST_LIST blockdiagpre_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(blockdiagpre_tests core)
endif ()

# Kinematics of element families with Lanes<4> against double (the batched and the object oriented paths), with the
# vector extension types of Lanes and with its plain arrays (OOFEM_LANES_NO_VECTOR_EXT, used by other compilers)
if (USE_SM)
    foreach (variant IN ITEMS vector array)
        add_executable(test_lanes_${variant} test_lanes.C)
        target_link_libraries(test_lanes_${variant} PRIVATE Catch2::Catch2WithMain liboofem)
        if (variant STREQUAL "array")
            target_compile_definitions(test_lanes_${variant} PRIVATE OOFEM_LANES_NO_VECTOR_EXT)
        endif ()
        # the test compares double and Lanes results exactly: no contraction of a * b + c into FMA, which a compiler
        # may do differently in the two versions (GCC contracts by default where FMA is available)
        target_compile_options(test_lanes_${variant} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>)
        if (WIN32 AND USE_SHARED_LIB)
            # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
            # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
            add_custom_command(
                TARGET test_lanes_${variant}
                POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_FILE:liboofem>
                    $<TARGET_FILE_DIR:test_lanes_${variant}>
                COMMENT "Copying oofem.dll to test directory"
            )
        endif ()
        catch_discover_tests(test_lanes_${variant}
            TEST_PREFIX "${variant}: "
            TEST_LIST lanes_${variant}_tests
            PROPERTIES
                ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
                LABELS "unit"
        )
        oofem_unit_test_labels(lanes_${variant}_tests sm)
    endforeach ()
endif ()

# Large deformation kinematics of Solid3d against the dense BH matrix, and Lanes<4> against double (as test_lanes)
if (USE_SM)
    foreach (variant IN ITEMS vector array)
        add_executable(test_solid3dfinite_${variant} test_solid3dfinite.C)
        target_link_libraries(test_solid3dfinite_${variant} PRIVATE Catch2::Catch2WithMain liboofem)
        if (variant STREQUAL "array")
            target_compile_definitions(test_solid3dfinite_${variant} PRIVATE OOFEM_LANES_NO_VECTOR_EXT)
        endif ()
        # exact comparisons of double and Lanes: no FMA contraction (see test_lanes)
        target_compile_options(test_solid3dfinite_${variant} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>)
        if (WIN32 AND USE_SHARED_LIB)
            # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
            # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
            add_custom_command(
                TARGET test_solid3dfinite_${variant}
                POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_FILE:liboofem>
                    $<TARGET_FILE_DIR:test_solid3dfinite_${variant}>
                COMMENT "Copying oofem.dll to test directory"
            )
        endif ()
        catch_discover_tests(test_solid3dfinite_${variant}
            TEST_PREFIX "${variant}: "
            TEST_LIST solid3dfinite_${variant}_tests
            PROPERTIES
                ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
                LABELS "unit"
        )
        oofem_unit_test_labels(solid3dfinite_${variant}_tests sm)
    endforeach ()
endif ()

# Large deformation kinematics of the 2D families (Solid2dFinite) against the dense BH matrices, and Lanes<4> against double (as test_lanes)
if (USE_SM)
    foreach (variant IN ITEMS vector array)
        add_executable(test_solid2dfinite_${variant} test_solid2dfinite.C)
        target_link_libraries(test_solid2dfinite_${variant} PRIVATE Catch2::Catch2WithMain liboofem)
        if (variant STREQUAL "array")
            target_compile_definitions(test_solid2dfinite_${variant} PRIVATE OOFEM_LANES_NO_VECTOR_EXT)
        endif ()
        # exact comparisons of double and Lanes: no FMA contraction (see test_lanes)
        target_compile_options(test_solid2dfinite_${variant} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>)
        if (WIN32 AND USE_SHARED_LIB)
            # catch_discover_tests runs the executable at build time (POST_BUILD), when oofem.dll is not on PATH;
            # copy it next to the test to avoid exit code 0xc0000135 (DLL not found)
            add_custom_command(
                TARGET test_solid2dfinite_${variant}
                POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_FILE:liboofem>
                    $<TARGET_FILE_DIR:test_solid2dfinite_${variant}>
                COMMENT "Copying oofem.dll to test directory"
            )
        endif ()
        catch_discover_tests(test_solid2dfinite_${variant}
            TEST_PREFIX "${variant}: "
            TEST_LIST solid2dfinite_${variant}_tests
            PROPERTIES
                ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
                LABELS "unit"
        )
        oofem_unit_test_labels(solid2dfinite_${variant}_tests sm)
    endforeach ()
endif ()

# The 2D element families (plane stress, plane strain): the same checks as test_lanes, built the same way
if (USE_SM)
    foreach (variant IN ITEMS vector array)
        add_executable(test_lanes2d_${variant} test_lanes2d.C)
        target_link_libraries(test_lanes2d_${variant} PRIVATE Catch2::Catch2WithMain liboofem)
        if (variant STREQUAL "array")
            target_compile_definitions(test_lanes2d_${variant} PRIVATE OOFEM_LANES_NO_VECTOR_EXT)
        endif ()
        # exact comparisons of double and Lanes results: no FMA contraction (see test_lanes)
        target_compile_options(test_lanes2d_${variant} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>)
        if (WIN32 AND USE_SHARED_LIB)
            add_custom_command(
                TARGET test_lanes2d_${variant}
                POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_FILE:liboofem>
                    $<TARGET_FILE_DIR:test_lanes2d_${variant}>
                COMMENT "Copying oofem.dll to test directory"
            )
        endif ()
        catch_discover_tests(test_lanes2d_${variant}
            TEST_PREFIX "${variant}: "
            TEST_LIST lanes2d_${variant}_tests
            PROPERTIES
                ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
                LABELS "unit"
        )
        oofem_unit_test_labels(lanes2d_${variant}_tests sm)
    endforeach ()
endif ()

# The axisymmetric element family: the same checks as test_lanes, built the same way
if (USE_SM)
    foreach (variant IN ITEMS vector array)
        add_executable(test_lanes_axi_${variant} test_lanes_axi.C)
        target_link_libraries(test_lanes_axi_${variant} PRIVATE Catch2::Catch2WithMain liboofem)
        if (variant STREQUAL "array")
            target_compile_definitions(test_lanes_axi_${variant} PRIVATE OOFEM_LANES_NO_VECTOR_EXT)
        endif ()
        # exact comparisons of double and Lanes results: no FMA contraction (see test_lanes)
        target_compile_options(test_lanes_axi_${variant} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>)
        if (WIN32 AND USE_SHARED_LIB)
            add_custom_command(
                TARGET test_lanes_axi_${variant}
                POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    $<TARGET_FILE:liboofem>
                    $<TARGET_FILE_DIR:test_lanes_axi_${variant}>
                COMMENT "Copying oofem.dll to test directory"
            )
        endif ()
        catch_discover_tests(test_lanes_axi_${variant}
            TEST_PREFIX "${variant}: "
            TEST_LIST lanes_axi_${variant}_tests
            PROPERTIES
                ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
                LABELS "unit"
        )
        oofem_unit_test_labels(lanes_axi_${variant}_tests sm)
    endforeach ()
endif ()


# Elements made in the code (label, parallel mode) and the map of the element labels of Domain (core; truss1d of sm)
if (USE_SM)
    add_executable(test_domainelements test_domainelements.C)
    target_link_libraries(test_domainelements PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_domainelements
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_domainelements>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_domainelements
        TEST_LIST domainelements_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(domainelements_unit_tests core)
endif ()

# LinearEdgeLoad in global coordinates (core; the deck uses truss2d of sm)
if (USE_SM)
    add_executable(test_linearedgeload test_linearedgeload.C)
    target_link_libraries(test_linearedgeload PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_linearedgeload
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_linearedgeload>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_linearedgeload
        TEST_LIST linearedgeload_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(linearedgeload_unit_tests core)
endif ()

# PiecewiseLinFunction (core)
add_executable(test_piecewiselinfunction test_piecewiselinfunction.C)
target_link_libraries(test_piecewiselinfunction PRIVATE Catch2::Catch2WithMain liboofem)
if (WIN32)
    add_custom_command(
        TARGET test_piecewiselinfunction
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:liboofem>
            $<TARGET_FILE_DIR:test_piecewiselinfunction>
        COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
    )
endif()
catch_discover_tests(test_piecewiselinfunction
    TEST_LIST piecewiselinfunction_unit_tests
    PROPERTIES
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
        LABELS "unit"
)
oofem_unit_test_labels(piecewiselinfunction_unit_tests core)

# Transport elements: computeNumberOfDofs (tm module)
if (USE_TM)
    add_executable(test_transportdofs test_transportdofs.C)
    target_link_libraries(test_transportdofs PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_transportdofs
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_transportdofs>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_transportdofs
        TEST_LIST transportdofs_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(transportdofs_unit_tests tm)
endif ()

# The round trip of input records (core; the element records of truss2d and truss3dnl of sm)
if (USE_SM)
    add_executable(test_inputrecordroundtrip test_inputrecordroundtrip.C)
    target_link_libraries(test_inputrecordroundtrip PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_inputrecordroundtrip
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_inputrecordroundtrip>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_inputrecordroundtrip
        TEST_LIST inputrecordroundtrip_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(inputrecordroundtrip_unit_tests core sm)
endif ()

# The element states of the modes of EigenValueDynamic and LinearStability (sm)
if (USE_SM)
    add_executable(test_modestates test_modestates.C)
    target_link_libraries(test_modestates PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_modestates
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_modestates>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_modestates
        TEST_LIST modestates_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(modestates_unit_tests sm)
endif ()

# The failures of local algorithms of materials (sm)
if (USE_SM)
    add_executable(test_materiallocalfailure test_materiallocalfailure.C)
    target_link_libraries(test_materiallocalfailure PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_materiallocalfailure
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_materiallocalfailure>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_materiallocalfailure
        TEST_LIST materiallocalfailure_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(materiallocalfailure_unit_tests sm)
endif ()

if (USE_AM)
    add_executable(test_amnonconvergence test_amnonconvergence.C)
    target_link_libraries(test_amnonconvergence PRIVATE Catch2::Catch2WithMain liboofem)
    if (WIN32)
        add_custom_command(
            TARGET test_amnonconvergence
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_amnonconvergence>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_amnonconvergence
        TEST_LIST amnonconvergence_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(amnonconvergence_unit_tests am)
endif ()

if (USE_PFEM AND USE_FM AND USE_SM)
    add_executable(test_fsinonconvergence test_fsinonconvergence.C)
    target_link_libraries(test_fsinonconvergence PRIVATE Catch2::Catch2WithMain liboofem)
    # the test reads the input files of the benchmark fmpfem/pfemStructureInteraction
    target_compile_definitions(test_fsinonconvergence PRIVATE OOFEM_TEST_SOURCE_DIR="${oofem_SOURCE_DIR}")
    if (WIN32)
        add_custom_command(
            TARGET test_fsinonconvergence
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:liboofem>
                $<TARGET_FILE_DIR:test_fsinonconvergence>
            COMMENT "Copying oofem.dll to test directory to fix Exit code 0xc0000135"
        )
    endif()
    catch_discover_tests(test_fsinonconvergence
        TEST_LIST fsinonconvergence_unit_tests
        PROPERTIES
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:liboofem>"
            LABELS "unit"
    )
    oofem_unit_test_labels(fsinonconvergence_unit_tests fm fmpfem)
endif ()

# tests/regression/CMakeLists.txt

# Ensure CTest is enabled
include(CTest)

# Find Python if some regression tests use Python scripts
find_package(Python3 COMPONENTS Interpreter)

if(USE_OOFEM_EXE)
set (oofem_REGRESSION_TEST_DIR "${oofem_SOURCE_DIR}/tests/regression")
set (oofem_BENCHMARK_DIR "${oofem_REGRESSION_TEST_DIR}/benchmark")
set (oofem_cmd $<TARGET_FILE:oofem>)
#file(TO_CMAKE_PATH "${oofem_TEST_DIR}/valgrind.supp" MEMORYCHECK_SUPPRESSIONS_FILE)
#set (CTEST_MEMORYCHECK_SUPPRESSIONS_FILE ${oofem_TEST_DIR}/tests/valgrind.supp)

if (USE_MPI_PARALLEL)
    set (test_rel_dir "tests/regression/partests")
    set (test_dir "${oofem_SOURCE_DIR}/${test_rel_dir}")
    file (GLOB parallel_tests RELATIVE "${test_dir}" "${test_dir}/*/")
    foreach (case ${parallel_tests})
        file (GLOB files "${test_dir}/${case}/${case}.oofem.in.*")
        list (LENGTH files num_files)
        add_test (NAME "${test_rel_dir}/${case}" WORKING_DIRECTORY ${test_dir}/${case} COMMAND "mpirun" "--oversubscribe" "-np" ${num_files} ${oofem_cmd} "-p" "-f" ${case}.oofem.in "-ksp_type" "cg")
    endforeach (case)
    # partest_brazil_2d_nl7 requires more time on testing server than default 1500
    set_tests_properties(${test_rel_dir}/brazil_2d_nl7 PROPERTIES TIMEOUT 2500)
endif ()

set (oofem_cmd $<TARGET_FILE:oofem> -Werror)
set (oofem_bare_cmd $<TARGET_FILE:oofem>)
function(oofem_regression_ctest dir label)
    cmake_parse_arguments(PARSE_ARGS "" "" "EXCLUDE;BARE_CMD" ${ARGN})

    # discover tests
    set (test_rel_dir "tests/regression")
    file(GLOB gg RELATIVE "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}/*.in")
    if(PARSE_ARGS_EXCLUDE)
        list(REMOVE_ITEM gg ${PARSE_ARGS_EXCLUDE})
    endif()
    foreach(case ${gg})
        set(current_cmd ${oofem_cmd})
        list(FIND PARSE_ARGS_BARE_CMD ${case} is_bare)
        if (is_bare GREATER -1)
            set(current_cmd ${oofem_bare_cmd})
        endif()
        add_test(NAME "${test_rel_dir}/${dir}/${case}" WORKING_DIRECTORY "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" COMMAND ${current_cmd} "-f" ${case})
        set_tests_properties("${test_rel_dir}/${dir}/${case}" PROPERTIES LABELS ${label})
    endforeach(case)

    # discover benchmarks
    set (benchmark_rel_dir "tests/regression/benchmark")
    file(GLOB gg RELATIVE "${oofem_SOURCE_DIR}/${benchmark_rel_dir}/${dir}" "${oofem_BENCHMARK_DIR}/${dir}/*.in")
    if(PARSE_ARGS_EXCLUDE)
        list(REMOVE_ITEM gg ${PARSE_ARGS_EXCLUDE})
    endif()
    foreach(case ${gg})
        set(current_cmd ${oofem_cmd})
        list(FIND PARSE_ARGS_BARE_CMD ${case} is_bare)
        if (is_bare GREATER -1)
            set(current_cmd ${oofem_bare_cmd})
        endif()
        add_test(NAME "${benchmark_rel_dir}/${dir}/${case}" WORKING_DIRECTORY "${oofem_SOURCE_DIR}/${benchmark_rel_dir}/${dir}" COMMAND ${current_cmd} "-f" ${case})
        set_tests_properties("${benchmark_rel_dir}/${dir}/${case}" PROPERTIES LABELS "${label};benchmark")
    endforeach(case)
    

    # repeat inside xml/ for both tests and benchmarks, if XML is enabled
    if(USE_XML)
        set (test_rel_dir "tests/regression")
        file(GLOB gg RELATIVE "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" "${oofem_REGRESSION_TEST_DIR}/${dir}/*.xml")
        set(xml_exclusions "")
        if(PARSE_ARGS_EXCLUDE)
            foreach(ex ${PARSE_ARGS_EXCLUDE})
                string(REPLACE ".in" ".xml" ex_xml ${ex})
                list(APPEND xml_exclusions ${ex_xml})
            endforeach()
            list(REMOVE_ITEM gg ${xml_exclusions})
        endif()
        set(xml_bare_cmd "")
        if(PARSE_ARGS_BARE_CMD)
            foreach(ex ${PARSE_ARGS_BARE_CMD})
                string(REPLACE ".in" ".xml" ex_xml ${ex})
                list(APPEND xml_bare_cmd ${ex_xml})
            endforeach()
        endif()
        foreach(case ${gg})
            # skip subproblems; they could be called something else than *.xml but then DataReader would not detect XML correctly
            if(${case} MATCHES "\\.(fragment|frag)\\.xml$")
                continue()
            endif()
            set(current_cmd ${oofem_cmd})
            list(FIND xml_bare_cmd ${case} is_bare)
            if (is_bare GREATER -1)
                set(current_cmd ${oofem_bare_cmd})
            endif()
            add_test(NAME "${test_rel_dir}/${dir}/${case}" WORKING_DIRECTORY "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" COMMAND ${current_cmd} "-f" ${case})
            set_tests_properties("${test_rel_dir}/${dir}/${case}" PROPERTIES LABELS ${label})
        endforeach(case)
    endif()
endfunction()

function(add_oofem_benchmarks dir wildcard)
endfunction()

# Sequential test cases
if (USE_SM)
    oofem_regression_ctest(sm "sm" BARE_CMD "adapt02.in" EXCLUDE "jsonoutput01.in" "jsonexport01.in")
    oofem_regression_ctest(sm/NAFEMS "sm")
    # The batched decks take their reference values from the object oriented path, so they would also pass with
    # their elements left on that path. These tests run a deck once more and require the lines of the split between
    # the batches and the object oriented path that the run prints (each argument after the case one line, as a
    # fixed string), and a successful run. RESOURCE_LOCK: the deck and this test write the same output file.
    if (UNIX)
        function(oofem_batch_split_ctest case)
            string(JOIN " " cmd ${oofem_cmd})
            set(script "out=$(${cmd} -f ${case} 2>&1) || { printf '%s\\n' \"$out\"; exit 1; }")
            foreach(line ${ARGN})
                string(APPEND script "; grep -qxF '${line}' <<< \"$out\" || { printf '%s\\n' \"$out\"; echo 'missing line: ${line}'; exit 1; }")
            endforeach()
            set(name "tests/regression/sm/${case}:split")
            add_test(NAME ${name} WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/sm" COMMAND bash -c "${script}")
            set_tests_properties(${name} PROPERTIES LABELS "sm" RESOURCE_LOCK ${case})
            set_tests_properties("tests/regression/sm/${case}" PROPERTIES RESOURCE_LOCK ${case})
        endfunction()
        oofem_batch_split_ctest(batch14.in
            "Batched elements (domain 1): 27 of 27"
            "  batch PlaneStress2d + IsotropicLinearElasticMaterial (plane stress): 5 elements, 20 integration points"
            "  batch Q9PlaneStress2d + IsotropicLinearElasticMaterial (plane stress): 5 elements, 20 integration points"
            "  batch QPlaneStress2d + IsotropicLinearElasticMaterial (plane stress): 5 elements, 20 integration points"
            "  batch QTrPlaneStress2d + IsotropicLinearElasticMaterial (plane stress): 6 elements, 24 integration points"
            "  batch TrPlaneStress2d + IsotropicLinearElasticMaterial (plane stress): 6 elements, 6 integration points")
        oofem_batch_split_ctest(batch15.in
            "Batched elements (domain 1): 5 of 10"
            "  batch PlaneStress2d + OrthotropicLinearElasticMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch TrPlaneStress2d + OrthotropicLinearElasticMaterial (object oriented material): 1 elements, 1 integration points"
            "  object oriented path: 1 elements, PlaneStress2d: material orientation"
            "  object oriented path: 1 elements, Q9PlaneStress2d: material orientation")
        oofem_batch_split_ctest(batch16.in
            "Batched elements (domain 1): 27 of 27"
            "  batch PlaneStress2d + IsotropicDamageMaterial1 (object oriented material): 5 elements, 20 integration points"
            "  batch QTrPlaneStress2d + IsotropicDamageMaterial1 (object oriented material): 6 elements, 24 integration points")
        oofem_batch_split_ctest(batch17.in
            "Batched elements (domain 1): 6 of 6"
            "  batch PlaneStress2d + MisesMat (plane stress): 6 elements, 24 integration points")
        oofem_batch_split_ctest(batch18.in
            "Batched elements (domain 1): 6 of 6"
            "  batch PlaneStress2d + MisesMat (plane stress): 6 elements, 24 integration points")
        oofem_batch_split_ctest(batch19.in
            "Batched elements (domain 1): 2 of 2"
            "  batch PlaneStress2d + MisesMat (object oriented material): 2 elements, 8 integration points"
            "  object oriented material: 2 elements, MisesMat: temperature or eigenstrain load")
        oofem_batch_split_ctest(batch20.in
            "Batched elements (domain 1): 27 of 27"
            "  batch PlaneStress2d + IsotropicLinearElasticMaterial (object oriented material): 5 elements, 20 integration points, stored geometry"
            "  batch Q9PlaneStress2d + IsotropicLinearElasticMaterial (object oriented material): 5 elements, 20 integration points, stored geometry"
            "  object oriented material: 27 elements, IsotropicLinearElasticMaterial: cross section other than SimpleCrossSection")
        oofem_batch_split_ctest(batch21.in
            "Batched elements (domain 1): 22 of 22"
            "  batch QPlaneStrain + IsotropicLinearElasticMaterial (plane strain): 5 elements, 20 integration points"
            "  batch QTrPlaneStrain + IsotropicLinearElasticMaterial (plane strain): 6 elements, 24 integration points"
            "  batch Quad1PlaneStrain + IsotropicLinearElasticMaterial (plane strain): 5 elements, 20 integration points"
            "  batch TrPlaneStrain + IsotropicLinearElasticMaterial (plane strain): 6 elements, 6 integration points")
        oofem_batch_split_ctest(batch22.in
            "Batched elements (domain 1): 22 of 22"
            "  batch QPlaneStrain + IsotropicDamageMaterial1 (object oriented material): 5 elements, 20 integration points, stored geometry"
            "  batch QTrPlaneStrain + IsotropicDamageMaterial1 (object oriented material): 6 elements, 24 integration points, stored geometry"
            "  batch Quad1PlaneStrain + IsotropicDamageMaterial1 (object oriented material): 5 elements, 20 integration points, stored geometry"
            "  batch TrPlaneStrain + IsotropicDamageMaterial1 (object oriented material): 6 elements, 6 integration points, stored geometry")
        oofem_batch_split_ctest(batch23.in
            "Batched elements (domain 1): 6 of 6"
            "  batch Quad1PlaneStrain + MisesMat (object oriented material): 6 elements, 24 integration points")
        oofem_batch_split_ctest(batch24.in
            "Batched elements (domain 1): 16 of 16"
            "  batch Axisymm3d + IsotropicLinearElasticMaterial: 6 elements, 6 integration points"
            "  batch L4Axisymm + IsotropicLinearElasticMaterial: 5 elements, 20 integration points"
            "  batch Q4Axisymm + IsotropicLinearElasticMaterial: 5 elements, 20 integration points")
        # the Q4Axisymm elements of batch25 keep nipfish 1 (the 2x2 rule lets Newton cycle in its softening): not batched
        oofem_batch_split_ctest(batch25.in
            "Batched elements (domain 1): 11 of 16"
            "  batch Axisymm3d + IsotropicDamageMaterial1 (object oriented material): 6 elements, 6 integration points, stored geometry"
            "  batch L4Axisymm + IsotropicDamageMaterial1 (object oriented material): 5 elements, 20 integration points, stored geometry"
            "  object oriented path: 5 elements, Q4axisymm: other integration of the shear terms")
        oofem_batch_split_ctest(batch26.in
            "Batched elements (domain 1): 6 of 6"
            "  batch L4Axisymm + MisesMat: 6 elements, 24 integration points")
        oofem_batch_split_ctest(batch27.in
            "Batched elements (domain 1): 3 of 6"
            "  batch Axisymm3d + OrthotropicLinearElasticMaterial (object oriented material): 1 elements, 1 integration points"
            "  batch L4Axisymm + OrthotropicLinearElasticMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch Q4Axisymm + OrthotropicLinearElasticMaterial (object oriented material): 1 elements, 4 integration points"
            "  object oriented path: 1 elements, Axisymm3d: material orientation"
            "  object oriented path: 1 elements, L4Axisymm: material orientation"
            "  object oriented path: 1 elements, Q4axisymm: material orientation")
        oofem_batch_split_ctest(batch28.in
            "Batched elements (domain 1): 4 of 4"
            "  batch Q4Axisymm + MisesMat: 4 elements, 16 integration points, stored geometry")
        # elements without a material (the quasicontinuum interpolation elements) stay on the object oriented path
        oofem_batch_split_ctest(quasicontinuum3d_batch01.in
            "Batched elements (domain 1): 0 of 804"
            "  object oriented path: 24 elements, LTRSpace: no material")
        oofem_batch_split_ctest(nldyn_batch01.in
            "Batched elements (domain 1): 4 of 4"
            "  batch PlaneStress2d + MisesMat (plane stress): 4 elements, 16 integration points")
    endif()
    if (USE_PETSC)
        # PETSc-only inputs live below the general SM directory so builds
        # without PETSc do not discover solvers and matrix types they lack.
        oofem_regression_ctest(sm/petsc "sm")
    endif()
    # likewise the inputs of the optional linear solvers (benchmark cubes checked against skyline)
    if (USE_ONEAPI OR USE_INTEL_MKL_PARDISO)
        oofem_regression_ctest(sm/pardiso "sm")
    endif()
    if (USE_MUMPS)
        oofem_regression_ctest(sm/mumps "sm")
    endif()
    if (USE_AMGCL)
        oofem_regression_ctest(sm/amgcl "sm")
    endif()


    if (NOT WIN32)
        message(STATUS "Identifying workflow tests for SM module 2")

        set (test_rel_dir "tests/regression/sm")
        file (GLOB sm_tests RELATIVE "${oofem_SOURCE_DIR}/${test_rel_dir}" "${oofem_SOURCE_DIR}/${test_rel_dir}/*.sh")
        foreach (case ${sm_tests})
            add_test (NAME "${test_rel_dir}/${case}" WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir} COMMAND bash ${case} ${oofem_cmd})
            set_tests_properties("${test_rel_dir}/${case}" PROPERTIES LABELS "workflow")
        endforeach (case)

        # Negative tests (tests/regression/sm/errors, not discovered as regression decks): the input is refused with the
        # expected message. Run through a pipe, as the mpms_err tests: the exit status is that of the grep.
        foreach (case matcs_nlgeo_planestress matcs_nlgeo_3d matcs_nlgeo_axisym matcs_nlgeo_set)
            add_test (NAME "${test_rel_dir}/errors/${case}.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors
                      COMMAND bash -c "$<TARGET_FILE:oofem> -f ${case}.in 2>&1 | grep -q 'material orientation (matcs) is not supported at large deformations'")
            set_tests_properties ("${test_rel_dir}/errors/${case}.in" PROPERTIES LABELS "sm")
        endforeach ()
        foreach (case matcs_unsupported matcs_unsupported_3d matcs_unsupported_set matcs_unsupported_truss matcs_unsupported_macro)
            add_test (NAME "${test_rel_dir}/errors/${case}.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors
                      COMMAND bash -c "$<TARGET_FILE:oofem> -f ${case}.in 2>&1 | grep -q 'material orientation (matcs) is not supported by'")
            set_tests_properties ("${test_rel_dir}/errors/${case}.in" PROPERTIES LABELS "sm")
        endforeach ()

        # An errorcheck rule naming a dof that the node does not have fails with a warning (before: read past the end of
        # the dof list); the deck also checks the existing dof, so the exit status alone would not show the difference
        add_test (NAME "${test_rel_dir}/errors/errorcheck_missing_dof.in"
                  WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors
                  COMMAND bash -c "$<TARGET_FILE:oofem> -f errorcheck_missing_dof.in 2>&1 | grep -q 'Dof 2 of dof manager 2 not found'")
        set_tests_properties ("${test_rel_dir}/errors/errorcheck_missing_dof.in" PROPERTIES LABELS "sm")

        # A stress control of a material that does not converge outside the solution of a step (the stresses of
        # LinearStatic computed in its update) is an OOFEM error (it left a ConvergenceException uncaught)
        add_test (NAME "${test_rel_dir}/errors/stresscontrol_linearstatic.in"
                  WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors
                  COMMAND bash -c "$<TARGET_FILE:oofem> -f stresscontrol_linearstatic.in 2>&1 | grep -q 'OOFEM Error exception: Convergence Exception Reason: the iteration for sigma_z = 0 did not converge'")
        set_tests_properties ("${test_rel_dir}/errors/stresscontrol_linearstatic.in" PROPERTIES LABELS "sm")

        # An element cut partitioning whose remote dof manager differs from its original in the boundary conditions is
        # refused in all partitions (MPI, two ranks)
        if (USE_MPI_PARALLEL)
            add_test (NAME "${test_rel_dir}/errors/elementcut_mismatch"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors/elementcut_mismatch
                      COMMAND bash -c "mpirun --oversubscribe -np 2 $<TARGET_FILE:oofem> -p -f elementcut_mismatch.oofem.in > run.log 2>&1; grep -q 'dof manager 5 has other dofs or boundary conditions in partition 1 than its remote copy in partition 0' run.log && grep -q 'inconsistent remote dof managers in another partition' run.log")
            set_tests_properties ("${test_rel_dir}/errors/elementcut_mismatch" PROPERTIES LABELS "sm")
        endif ()

        # Element cut partitionings that are not supported or not consistent are refused in all partitions, before
        # any result (MPI, two ranks; the strip of partests/static_elementcut01 with one defect each). Each entry:
        # test name | message expected in the output
        if (USE_MPI_PARALLEL AND USE_PETSC)
            set (elementcut_errors
            "elementcut_unsupported|remote dof managers are not supported by LinearStatic with this input"
            "elementcut_disagree|the partitions disagree whether LinearStatic supports remote dof managers"
            "elementcut_bcid|dof manager 5 has other dofs or boundary conditions in partition 1 than its remote copy in partition 0"
            "elementcut_load|dof manager 6 has other nodal loads or slave dofs in partition 1 than its remote copy in partition 0"
            "elementcut_missing|partition 0 has element 2 at the cut, connected to dof manager 5 owned by partition 1, which does not hold the element"
            "elementcut_differs|element 2 at the cut differs between partitions"
            "elementcut_sharedcut|which share its dof manager 4"
            "elementcut_slave|a slave dof of dof manager 4 with a master on the remote dof manager 5"
            "elementcut_activebc|not supported with active boundary condition 5 (partition 0)"
            "elementcut_nopartitions|remote dof manager 5 of partition 0 needs exactly one other partition in its partition list")
            foreach (item ${elementcut_errors})
                string (REPLACE "|" ";" parts "${item}")
                list (GET parts 0 case)
                list (GET parts 1 pattern)
                add_test (NAME "${test_rel_dir}/errors/${case}"
                          WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors/${case}
                          COMMAND bash -c "timeout 120 mpirun --oversubscribe -np 2 $<TARGET_FILE:oofem> -p -f ${case}.oofem.in > run.log 2>&1; r=$?; test $r -ne 0 && test $r -ne 124 && grep -qF '${pattern}' run.log")
                set_tests_properties ("${test_rel_dir}/errors/${case}" PROPERTIES LABELS "sm" PROCESSORS 2)
            endforeach ()
        endif ()

        # An error raised in one process only aborts all processes (MPI, two ranks); the error in partition 0, the root of
        # the error statistics, used to leave the run hanging (timeout exit status 124)
        if (USE_MPI_PARALLEL)
            add_test (NAME "${test_rel_dir}/errors/mpi_onerank_error"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors/mpi_onerank_error
                      COMMAND bash -c "timeout 120 mpirun --oversubscribe -np 2 $<TARGET_FILE:oofem> -p -f mpi_onerank_error.oofem.in > run.log 2>&1; r=$?; test $r -ne 0 && test $r -ne 124 && grep -q 'reported (process 0)' run.log")
            set_tests_properties ("${test_rel_dir}/errors/mpi_onerank_error" PROPERTIES LABELS "sm")
        endif ()

        # Frames of the integration point values in the export modules (ipcs, regionipcs): negative tests
        add_test (NAME "${test_rel_dir}/errors/ipcs_mixed_axes.in"
                  WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors
                  COMMAND bash -c "$<TARGET_FILE:oofem> -f ipcs_mixed_axes.in 2>&1 | grep -q 'the material axes of element 2 differ from those of element 1 in region 1'")
        set_tests_properties ("${test_rel_dir}/errors/ipcs_mixed_axes.in" PROPERTIES LABELS "sm")
        add_test (NAME "${test_rel_dir}/errors/ipcs_regionipcs_size.in"
                  WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/errors
                  COMMAND bash -c "$<TARGET_FILE:oofem> -f ipcs_regionipcs_size.in 2>&1 | grep -q 'one frame per region of regionsets expected'")
        set_tests_properties ("${test_rel_dir}/errors/ipcs_regionipcs_size.in" PROPERTIES LABELS "sm")

        # Global components of the rotations and moment reactions of nodes with a local coordinate system
        # (tests nodelcs01-05 in output/; nodelcs04.xml, the XML rules, is in sm/ where the xml glob runs it)
        add_test (NAME "${test_rel_dir}/output/nodelcs03.in"
                  WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                  COMMAND $<TARGET_FILE:oofem> -Werror -f nodelcs03.in)
        set_tests_properties ("${test_rel_dir}/output/nodelcs03.in" PROPERTIES LABELS "sm")

        # Structured output (jsonoutput module): run the analysis (checked by errorcheck as usual)
        # and compare the JSON Lines output with the standard text output
        find_package(Python3 COMPONENTS Interpreter QUIET)
        if (Python3_Interpreter_FOUND)
            add_test (NAME "${test_rel_dir}/jsonoutput01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f jsonoutput01.in && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py jsonoutput01.out.m0.jsonl jsonoutput01.out")
            set_tests_properties("${test_rel_dir}/jsonoutput01.in" PROPERTIES LABELS "sm")
            add_test (NAME "${test_rel_dir}/jsonexport01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f jsonexport01.in && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py --subset jsonexport01.out.m0.jsonl jsonexport01.out")
            set_tests_properties("${test_rel_dir}/jsonexport01.in" PROPERTIES LABELS "sm")
            # Nodes with a local coordinate system: global components in the text and json output and in the
            # export modules (progress, vtkxml, matlab, json export); the matlab file is not covered by .gitignore
            add_test (NAME "${test_rel_dir}/output/nodelcs01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f nodelcs01.in && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py nodelcs01.out.m1.jsonl nodelcs01.out && ${Python3_EXECUTABLE} -I nodelcs_check.py nodelcs01.out; r=$?; rm -f nodelcs01_out_m4_1.m; exit $r")
            set_tests_properties("${test_rel_dir}/output/nodelcs01.in" PROPERTIES LABELS "sm")
            add_test (NAME "${test_rel_dir}/output/nodelcs02.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f nodelcs02.in && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py --subset nodelcs02.out.m0.jsonl nodelcs02.out")
            set_tests_properties("${test_rel_dir}/output/nodelcs02.in" PROPERTIES LABELS "sm")
            add_test (NAME "${test_rel_dir}/output/nodelcs05.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f nodelcs05.in && grep -Eq 'global dofs 1 2 3 +d .* v .* a ' nodelcs05.out && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py nodelcs05.out.m0.jsonl nodelcs05.out")
            set_tests_properties("${test_rel_dir}/output/nodelcs05.in" PROPERTIES LABELS "sm")
            # Export modules in the frames of the integration point values (ipcs, regionipcs)
            foreach (case ipframe04 ipframe05)
                add_test (NAME "${test_rel_dir}/output/${case}.in"
                          WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                          COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f ${case}.in && ${Python3_EXECUTABLE} -I ipframe_check.py ${case}.out")
                set_tests_properties ("${test_rel_dir}/output/${case}.in" PROPERTIES LABELS "sm")
            endforeach ()
            # Integration point export of the composite shells tr_shell01 and tr_shell02
            add_test (NAME "${test_rel_dir}/output/gpexport_shell01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f gpexport_shell01.in && ${Python3_EXECUTABLE} -I gpexport_check.py gpexport_shell01.out.m0.1.gp")
            set_tests_properties ("${test_rel_dir}/output/gpexport_shell01.in" PROPERTIES LABELS "sm")
            # Nodal recovery (ZZ, SPR) of a value that some elements of a region do not have or have with another
            # size; without -Werror: the nodes of those elements are undetermined and warned about
            add_test (NAME "${test_rel_dir}/output/recovery01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -f recovery01.in > recovery01.log 2>&1 && grep -q 'IST_DamageScalar: some values of some dofmanagers undetermined' recovery01.log && grep -q '^\\[7 8 \\]' recovery01.log && grep -q 'values of IST_DamageTensor in dofmanager 7 undetermined' recovery01.log && ${Python3_EXECUTABLE} -I recovery_check.py recovery01.out")
            set_tests_properties ("${test_rel_dir}/output/recovery01.in" PROPERTIES LABELS "sm")
            # ... and of a value that no element of the region has: zero, without warnings (-Werror)
            add_test (NAME "${test_rel_dir}/output/recovery02.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f recovery02.in && ${Python3_EXECUTABLE} -I recovery_check.py recovery02.out")
            set_tests_properties ("${test_rel_dir}/output/recovery02.in" PROPERTIES LABELS "sm")
            # ... the ZZ warning lists at most 20 undetermined nodes (here 21 of them) and then "..."
            add_test (NAME "${test_rel_dir}/output/recovery03.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -f recovery03.in > recovery03.log 2>&1 && grep -q '^\\[1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 \\.\\.\\.\\]$' recovery03.log")
            set_tests_properties ("${test_rel_dir}/output/recovery03.in" PROPERTIES LABELS "sm")
            # ... the nodal averaging warns once per undetermined node, not once per component (6 here)
            add_test (NAME "${test_rel_dir}/output/recovery08.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output
                      COMMAND bash -c "$<TARGET_FILE:oofem> -f recovery08.in > recovery08.log 2>&1 && test $(grep -c 'values of dofmanager 5 undetermined' recovery08.log) -eq 1 && test $(grep -c 'values of dofmanager 6 undetermined' recovery08.log) -eq 1")
            set_tests_properties ("${test_rel_dir}/output/recovery08.in" PROPERTIES LABELS "sm")
            # ... in parallel (MPI, two ranks, PETSc solver): a rank without the value (04, 05; the warnings give the
            # node labels 5, 6, not the local numbers 3, 4), both ranks with the value (06), values of different sizes (07)
            if (USE_MPI_PARALLEL AND USE_PETSC)
                set (recovery04_grep "grep -q 'values of IST_DamageScalar in dofmanager 5 undetermined' run.log &&")
                set (recovery05_grep "grep -q 'values of dofmanager 5 undetermined' run.log &&")
                foreach (case recovery04 recovery05 recovery06 recovery07)
                    add_test (NAME "${test_rel_dir}/output/${case}"
                              WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output/${case}
                              COMMAND bash -c "mpirun --oversubscribe -np 2 $<TARGET_FILE:oofem> -p -f ${case}.oofem.in -ksp_type cg > run.log 2>&1 && ${${case}_grep} ${Python3_EXECUTABLE} -I ../recovery_check.py ${case}.oofem.out")
                    set_tests_properties ("${test_rel_dir}/output/${case}" PROPERTIES LABELS "sm")
                endforeach ()
                # #GLOBALNODE in parallel: a rule that cannot be evaluated on a node the rank owns fails (before it passed)
                add_test (NAME "${test_rel_dir}/output/errorcheck_par01"
                          WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}/output/errorcheck_par01
                          COMMAND bash -c "! mpirun --oversubscribe -np 2 $<TARGET_FILE:oofem> -p -f errorcheck_par01.oofem.in -ksp_type cg > run.log 2>&1 && grep -q 'Global value of node 1 dof 10: not a node or not a vector DOF' run.log && grep -q 'Rule not passed' run.log")
                set_tests_properties ("${test_rel_dir}/output/errorcheck_par01" PROPERTIES LABELS "sm")
            endif ()
        endif ()
    endif()
endif ()


if (USE_FM)
    oofem_regression_ctest(fm "fm")
endif()

if (USE_TM)
    oofem_regression_ctest(tm "tm")
    # The batched transport decks take their reference values from the object oriented path: as for the sm decks
    # (oofem_batch_split_ctest), these tests require the printed split between the batches and the object oriented
    # path and a successful run, so that a deck does not pass with its elements left on that path.
    if (UNIX)
        function(oofem_tm_batch_split_ctest case)
            string(JOIN " " cmd ${oofem_cmd})
            set(script "out=$(${cmd} -f ${case} 2>&1) || { printf '%s\\n' \"$out\"; exit 1; }")
            foreach(line ${ARGN})
                string(APPEND script "; grep -qxF '${line}' <<< \"$out\" || { printf '%s\\n' \"$out\"; echo 'missing line: ${line}'; exit 1; }")
            endforeach()
            set(name "tests/regression/tm/${case}:split")
            add_test(NAME ${name} WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/tm" COMMAND bash -c "${script}")
            set_tests_properties(${name} PROPERTIES LABELS "tm" RESOURCE_LOCK ${case})
            set_tests_properties("tests/regression/tm/${case}" PROPERTIES RESOURCE_LOCK ${case})
        endfunction()
        oofem_tm_batch_split_ctest(transportbatch01.in
            "Batched elements (domain 1): 6 of 6"
            "  batch Brick1_ht + IsotropicHeatTransferMaterial: 6 elements, 48 integration points, stored geometry")
        oofem_tm_batch_split_ctest(transportbatch02.in
            "Batched elements (domain 1): 6 of 8"
            "  batch Quad1_ht + IsotropicHeatTransferMaterial (2D): 4 elements, 16 integration points"
            "  batch TrAxisym1_htElement + IsotropicHeatTransferMaterial (2D): 2 elements, 2 integration points")
        oofem_tm_batch_split_ctest(transportbatch03.in
            "Batched elements (domain 1): 6 of 6"
            "  batch Tr1_htElement + HydratingConcreteMat (object oriented material): 6 elements, 6 integration points")
        oofem_tm_batch_split_ctest(transportbatch04.in
            "Batched elements (domain 1): 6 of 6"
            "  batch Tetrah1_ht + IsotropicHeatTransferMaterial (object oriented material): 6 elements, 6 integration points")
        oofem_tm_batch_split_ctest(transportbatch05.in
            "Batched elements (domain 1): 4 of 4"
            "  batch QBrick1_ht + IsotropicHeatTransferMaterial: 1 elements, 27 integration points"
            "  batch QWedge_ht + IsotropicHeatTransferMaterial: 1 elements, 6 integration points"
            "  batch Tetrah1_ht + IsotropicHeatTransferMaterial: 1 elements, 1 integration points"
            "  batch Wedge_ht + IsotropicHeatTransferMaterial: 1 elements, 6 integration points")
        oofem_tm_batch_split_ctest(transportbatch06.in
            "Batched elements (domain 1): 3 of 3"
            "  batch QQuad1_ht + IsotropicHeatTransferMaterial (2D): 1 elements, 4 integration points"
            "  batch QuadAxisym1_ht + IsotropicHeatTransferMaterial (2D): 1 elements, 4 integration points"
            "  batch Tr1_htElement + IsotropicHeatTransferMaterial (2D): 1 elements, 1 integration points")
        oofem_tm_batch_split_ctest(transportbatch07.in
            "Batched elements (domain 1): 7 of 7"
            "  batch Brick1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 8 integration points"
            "  batch QBrick1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 27 integration points"
            "  batch QQuad1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch Quad1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch QuadAxisym1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch Tr1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 1 integration points"
            "  batch TrAxisym1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 1 integration points")
        oofem_tm_batch_split_ctest(transportbatch08.in
            "Batched elements (domain 1): 5 of 6"
            "  batch Brick1_ht + IsotropicHeatTransferMaterial: 5 elements, 40 integration points, stored geometry"
            "  object oriented path: 1 elements, Brick1_ht: boundary or body loads in the element record")
        oofem_tm_batch_split_ctest(transportbatch09.in
            "Batched elements (domain 1): 6 of 8"
            "  batch Quad1_ht + IsotropicHeatTransferMaterial (2D): 4 elements, 16 integration points"
            "  batch TrAxisym1_htElement + IsotropicHeatTransferMaterial (2D): 2 elements, 2 integration points")
        oofem_tm_batch_split_ctest(transportbatch10.in
            "Batched elements (domain 1): 6 of 6"
            "  batch Tr1_htElement + HydratingConcreteMat (object oriented material): 6 elements, 6 integration points")
        oofem_tm_batch_split_ctest(transportbatch11.in
            "Batched elements (domain 1): 5 of 6"
            "  batch Brick1_ht + IsotropicHeatTransferMaterial: 5 elements, 40 integration points"
            "  object oriented path: 1 elements, Brick1_ht: boundary or body loads in the element record")
        oofem_tm_batch_split_ctest(transportbatch12.in
            "Batched elements (domain 1): 7 of 7"
            "  batch Brick1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 8 integration points"
            "  batch QBrick1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 27 integration points"
            "  batch QQuad1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch Quad1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch QuadAxisym1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 4 integration points"
            "  batch Tr1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 1 integration points"
            "  batch TrAxisym1_mt + NlIsoMoistureMaterial (object oriented material): 1 elements, 1 integration points")
        oofem_tm_batch_split_ctest(transportbatch13.in
            "Batched elements (domain 1): 8 of 8"
            "  batch Quad1_ht + HydratingIsoHeatMaterial (object oriented material): 8 elements, 32 integration points")
        oofem_tm_batch_split_ctest(transportbatch14.in
            "Batched elements (domain 1): 5 of 6"
            "  batch Brick1_ht + IsotropicHeatTransferMaterial: 5 elements, 40 integration points"
            "  object oriented path: 1 elements, Brick1_ht: boundary or body loads in the element record")
        oofem_tm_batch_split_ctest(transportbatch15.in
            "Batched elements (domain 1): 6 of 6"
            "  batch Brick1_ht + HydratingConcreteMat (object oriented material): 6 elements, 48 integration points")
        # the linear triangles and tetrahedra with one material point and their capacity points on the batched path
        oofem_tm_batch_split_ctest(capacity_exact02.in
            "Batched elements (domain 1): 4 of 4"
            "  batch Tr1_htElement + IsotropicHeatTransferMaterial (2D): 2 elements, 2 integration points"
            "  batch TrAxisym1_htElement + IsotropicHeatTransferMaterial (2D): 2 elements, 2 integration points")
        oofem_tm_batch_split_ctest(capacity_exact03.in
            "Batched elements (domain 1): 2 of 2"
            "  batch Tetrah1_ht + IsotropicHeatTransferMaterial: 2 elements, 2 integration points")
        # loads given by sets keep the elements on the batched path (the loads are added by the set loop)
        oofem_tm_batch_split_ctest(nonstat_setloads01.in
            "Batched elements (domain 1): 4 of 4"
            "  batch Quad1_ht + IsotropicHeatTransferMaterial (2D): 4 elements, 16 integration points")
        oofem_tm_batch_split_ctest(nltransient_setloads01.in
            "Batched elements (domain 1): 4 of 4"
            "  batch Quad1_ht + IsotropicHeatTransferMaterial (2D): 4 elements, 16 integration points")
        oofem_tm_batch_split_ctest(nonstat_setloads03.in
            "Batched elements (domain 1): 3 of 4"
            "  batch Quad1_ht + IsotropicHeatTransferMaterial (2D): 3 elements, 12 integration points"
            "  object oriented path: 1 elements, Quad1_ht: activity time function")
        oofem_tm_batch_split_ctest(nonstat_setloads02.in
            "Batched elements (domain 1): 4 of 4"
            "  batch Brick1_ht + IsotropicHeatTransferMaterial: 4 elements, 32 integration points")
        # Restart tests: the deck runs with context files (-c), then again from the context file of the given step
        # (-r); its errorcheck rules check the steps after the restart against the uninterrupted run. The first step
        # the second run solves (the line "user time consumed by solution step" of EngngModel) must be the one after
        # the restart step. The context files (<output file>.<step>.0.osf, the output file named on the first line
        # of the deck) are removed at the end.
        function(oofem_tm_restart_ctest case step)
            string(JOIN " " cmd ${oofem_cmd})
            math(EXPR next "${step} + 1")
            set(script "outfile=$(head -n1 ${case} | tr -d '\\r'); trap 'rm -f \"$outfile\".*.osf' EXIT")
            string(APPEND script "; out=$(${cmd} -f ${case} -c 2>&1) || { printf '%s\\n' \"$out\"; exit 1; }")
            string(APPEND script "; out=$(${cmd} -f ${case} -r ${step} 2>&1) || { printf '%s\\n' \"$out\"; exit 1; }")
            string(APPEND script "; grep -m1 'consumed by solution step' <<< \"$out\" | grep -q 'solution step ${next}:' || { printf '%s\\n' \"$out\"; echo 'the restarted run does not start with step ${next}'; exit 1; }")
            set(name "tests/regression/tm/${case}:restart")
            add_test(NAME ${name} WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/tm" COMMAND bash -c "${script}")
            set_tests_properties(${name} PROPERTIES LABELS "tm" RESOURCE_LOCK ${case})
            set_tests_properties("tests/regression/tm/${case}" PROPERTIES RESOURCE_LOCK ${case})
        endfunction()
        oofem_tm_restart_ctest(nonstat_restart01.in 2)
        oofem_tm_restart_ctest(nltransient_restart01.in 2)
        oofem_tm_restart_ctest(stationary_restart01.in 2)
        oofem_tm_restart_ctest(hydratingconcretemat_restart01.in 2)
        oofem_tm_restart_ctest(hisoheat_restart01.in 2)
        oofem_tm_restart_ctest(hemokunzel_restart01.in 2)
    endif()
endif()

if (USE_AM)
    oofem_regression_ctest(am "am")
endif()

if (USE_LM)
    oofem_regression_ctest(lm "lm")
endif()

if (USE_TM AND USE_SM)
    oofem_regression_ctest(tmsm "tmsm")
endif()

if (USE_TM AND USE_FM)
    oofem_regression_ctest(tmfm "tmfm")
endif()

if (USE_TM AND USE_CEMHYD)
    oofem_regression_ctest(tmcemhyd "tmcemhyd")
endif()

if (USE_FM AND USE_SM AND USE_PFEM)
    oofem_regression_ctest(fmpfem "fmpfem")
endif()

if (USE_SM AND USE_MFRONT)
    oofem_regression_ctest(smmfront "smmfront")
endif()

if (USE_SM AND USE_PYTHON_EXTENSION)
    oofem_regression_ctest(sm/python "sm/python")
endif()

if (USE_MPM)
    # mpms_err_* are negative tests: they are expected to fail, and to say why. mpms_warn_* are
    # expected to succeed but to emit a diagnostic, which the suite's -Werror would otherwise
    # promote to a failure. Both are registered separately, below.
    oofem_regression_ctest(mpm "mpm" EXCLUDE mpms_err_dualto.in mpms_warn_dofquantity.in)
    # the optional direct solvers on an unsymmetric (thermo-mechanical) matrix
    if (USE_ONEAPI OR USE_INTEL_MKL_PARDISO)
        oofem_regression_ctest(mpm/pardiso "mpm")
    endif()
    if (USE_MUMPS)
        oofem_regression_ctest(mpm/mumps "mpm")
    endif()

    # Run through a pipe: the solver reports the error by throwing, which reaches ctest as a
    # crashed subprocess and would be judged a failure before PASS_REGULAR_EXPRESSION is consulted.
    # Piping makes the test's exit status that of the grep, i.e. "did it say the right thing".
    if (UNIX)
        add_test(NAME "tests/regression/mpm/mpms_err_dualto.in"
                 WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/mpm"
                 COMMAND bash -c "$<TARGET_FILE:oofem> -f mpms_err_dualto.in 2>&1 | grep -q 'supplied by more than one unknown'")
        set_tests_properties("tests/regression/mpm/mpms_err_dualto.in" PROPERTIES LABELS mpm)

        # This one must both run to completion and warn, so the pipeline checks the message and
        # PASS_REGULAR_EXPRESSION alone would not be enough. Run bare: with -Werror the warning
        # this deck exists to produce would abort it.
        add_test(NAME "tests/regression/mpm/mpms_warn_dofquantity.in"
                 WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/mpm"
                 COMMAND bash -c "$<TARGET_FILE:oofem> -f mpms_warn_dofquantity.in 2>&1 | tee /dev/stderr | grep -q 'conventionally carries'")
        set_tests_properties("tests/regression/mpm/mpms_warn_dofquantity.in" PROPERTIES LABELS mpm)
    endif()
endif()

if (USE_TM AND USE_SM AND USE_DSS AND USE_IML)
    oofem_regression_ctest(tmsmdssiml "tmsmdssiml")
endif()


# add unit tests from tests/unit

add_subdirectory(unit)

# Custom targets for test and benchmarks (which can conveniently be accessed from IDEs)

#ProcessorCount(N)
if (N EQUAL 0)
  set (N 1)
endif ()
if (USE_OPENMP_PARALLEL) # OPENMP will use all processors by default
  set (N 1)
endif ()

if (MSVC)
    add_custom_target (tests      COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^test" "-C" "Debug")
    add_custom_target (partests   COMMAND ${CMAKE_CTEST_COMMAND} "-R" "^partest" "-C" "Debug")
    add_custom_target (benchmarks COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^benchmark" "-C" "Debug")
else ()
    add_custom_target (tests      COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^test")
    add_custom_target (partests   COMMAND ${CMAKE_CTEST_COMMAND} "-R" "^partest")
    add_custom_target (benchmarks COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^benchmark")
endif ()

# Performance benchmarks (tools/bench, see tools/bench/README.md)
if (BUILD_PERF_BENCH AND Python3_Interpreter_FOUND)
    set (bench_dir "${oofem_SOURCE_DIR}/tools/bench")
    set (bench_work "${CMAKE_BINARY_DIR}/bench")
    # Smoke tests: small cubes solved with 1 and 2 threads; the scripts must work and the results
    # of both thread counts must agree (different summation order -> small differences allowed)
    set (bench_elems "")
    if (USE_SM)
        list (APPEND bench_elems lspace ltrspace)
    endif ()
    if (USE_MPM)
        list (APPEND bench_elems tmbrick11)
    endif ()
    foreach (elem ${bench_elems})
        set (case "${elem}_n4_skyline_mnr")
        add_test (NAME "tools/bench/${elem}"
                  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
                  COMMAND bash -c "rm -rf ${bench_work}/smoke/${case} && ${Python3_EXECUTABLE} -I ${bench_dir}/run_bench.py --oofem $<TARGET_FILE:oofem> --elem ${elem} --n 4 --threads 1 2 --repeat 1 --workdir ${bench_work}/smoke -o ${bench_work}/smoke/records.jsonl && ${Python3_EXECUTABLE} -I ${bench_dir}/compare.py results ${bench_work}/smoke/${case}/results_t1_r0.jsonl ${bench_work}/smoke/${case}/results_t2_r0.jsonl --rtol 1e-10")
        set_tests_properties ("tools/bench/${elem}" PROPERTIES LABELS "perf")
    endforeach ()
    # Baseline grid (long running): cmake --build . --target bench
    # Sizes are limited by the default skyline solver (memory and factorization time grow fast).
    add_custom_target (bench
        COMMAND ${Python3_EXECUTABLE} -I ${bench_dir}/run_bench.py --oofem $<TARGET_FILE:oofem>
                --elem ${bench_elems} --n 8 12 16 --threads 1 4 8 --repeat 3
                --workdir ${bench_work}/grid -o ${bench_work}/records.jsonl
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        DEPENDS oofem
        USES_TERMINAL)
endif ()
endif(USE_OOFEM_EXE)

######################## Tests of Python bindings ########################################
if (USE_PYBIND_BINDINGS)
    add_test (NAME "bindings/python/tests" WORKING_DIRECTORY ${oofem_SOURCE_DIR}/bindings/python/tests COMMAND ${Python3_EXECUTABLE} "-m" "pytest" ${oofem_SOURCE_DIR}/bindings/python/tests)
    set_tests_properties("bindings/python/tests" PROPERTIES ENVIRONMENT PYTHONPATH=${CMAKE_BINARY_DIR}:${oofem_SOURCE_DIR}/bindings/python/oofem)
endif()
######################## End of tests of Python bindings ########################################

######################## OpenMP threads of the tests ########################################
# In OpenMP builds each oofem run starts one thread per core by default, so `ctest -jN` (N the number of cores) would
# run up to N^2 threads; the oversubscribed, spinning OpenMP threads slow the decks with many short parallel regions
# (e.g. the batched element path) by orders of magnitude. The regression, benchmark, workflow and python tests of this
# directory therefore run with OOFEM_TEST_OMP_THREADS threads (OMP_NUM_THREADS) and count as that many processors
# (PROCESSORS): `ctest -jN` then runs N / OOFEM_TEST_OMP_THREADS tests at a time, N threads in total. Not for the MPI
# tests (several processes each), the perf smoke tests (tools/bench, which set their own thread counts) and the unit
# tests (tests/unit, registered in their directory). This block must stay the last one: a test registered after it
# would not get the properties.
if (USE_OPENMP_PARALLEL)
    set (OOFEM_TEST_OMP_THREADS 2 CACHE STRING "OpenMP threads of each test (OMP_NUM_THREADS and the ctest PROCESSORS property)")
    if (NOT OOFEM_TEST_OMP_THREADS MATCHES "^[1-9][0-9]*$")
        message (FATAL_ERROR "OOFEM_TEST_OMP_THREADS must be a positive integer (is '${OOFEM_TEST_OMP_THREADS}')")
    endif ()
    get_property (oofem_tests DIRECTORY PROPERTY TESTS)
    foreach (t ${oofem_tests})
        if (NOT t MATCHES "^tests/regression/partests/" AND NOT t MATCHES "^tools/bench/")
            set_property (TEST ${t} APPEND PROPERTY ENVIRONMENT "OMP_NUM_THREADS=${OOFEM_TEST_OMP_THREADS}")
            set_tests_properties (${t} PROPERTIES PROCESSORS ${OOFEM_TEST_OMP_THREADS})
        endif ()
    endforeach ()
endif ()

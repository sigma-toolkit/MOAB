# Driver for the regression suite's partition tests.
#
# mbpart derives the name of its --inferred output from the slave file
# (<slave>_inferred.h5m) with no way to override it, so every partition test that infers a
# partition for the same source mesh writes the same file. Those files are NOT
# interchangeable: they differ in rank count and in the RCB box of the target they were
# partitioned against. Under `ctest -j` the last writer wins and an np4 run can end up reading
# a 2-part mesh. This wrapper runs mbpart and then renames its inferred output to a name
# unique to the test.
#
# Required: MBPART, NPROCS, TARGET, OUTPUT_TARGET, SOURCE, OUTPUT_INFERRED, WORKDIR

execute_process(
  COMMAND ${MBPART} ${NPROCS} -z RCB ${TARGET} ${OUTPUT_TARGET}
          --inferred ${SOURCE}
          --project_on_sphere 2 --recompute_rcb_box --scale_sphere
  WORKING_DIRECTORY ${WORKDIR}
  RESULT_VARIABLE _rc)
if(NOT _rc EQUAL 0)
  message(FATAL_ERROR "mbpart failed (${_rc})")
endif()

string(REGEX REPLACE "\\.h5m$" "_inferred.h5m" _produced "${SOURCE}")
if(NOT EXISTS "${WORKDIR}/${_produced}")
  message(FATAL_ERROR "mbpart did not produce ${_produced}")
endif()
file(RENAME "${WORKDIR}/${_produced}" "${WORKDIR}/${OUTPUT_INFERRED}")

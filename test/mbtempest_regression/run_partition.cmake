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

# No --scale_sphere: it rescales the inferred mesh to the master's measured radius and back,
# which moves most coordinates by an ulp or two (3456 of 16200 rll90 cells, 2662 of 5400 ne30
# cells). The serial-vs-parallel compares assume the parallel run reads the SAME mesh, and
# every mesh in this suite is already on the unit sphere. --project_on_sphere only transforms
# a copy of the coordinates for the partition computation and leaves the file untouched.
execute_process(
  COMMAND ${MBPART} ${NPROCS} -z RCB ${TARGET} ${OUTPUT_TARGET}
          --inferred ${SOURCE}
          --inferred_output ${OUTPUT_INFERRED}
          --project_on_sphere 2 --recompute_rcb_box
  WORKING_DIRECTORY ${WORKDIR}
  RESULT_VARIABLE _rc)
if(NOT _rc EQUAL 0)
  message(FATAL_ERROR "mbpart failed (${_rc})")
endif()

# Required: MBPART, NPROCS, TARGET, OUTPUT_TARGET, SOURCE, OUTPUT_INFERRED, WORKDIR, MBSIZE
# The file must carry exactly NPROCS partition sets. A file with fewer parts than the ranks that
# will read it leaves some ranks with no partition set at all, and READ_PART segfaults on them
# -- so a wrong count here becomes eighteen segfaults in the remap tests with nothing pointing
# back at the partition. (That is exactly what happened when a macro edit left this at 2.)
foreach(_f ${OUTPUT_TARGET} ${OUTPUT_INFERRED})
  if(NOT EXISTS "${WORKDIR}/${_f}")
    string(REGEX REPLACE "\\.h5m$" "_inferred.h5m" _legacy "${SOURCE}")
    if(EXISTS "${WORKDIR}/${_legacy}")
      message(FATAL_ERROR
        "mbpart wrote ${_legacy} instead of ${_f}: this mbpart predates --inferred_output. "
        "Rebuild the mbpart target. (The derived name is shared by every pair with the same "
        "source mesh, which is what made concurrent partition tests race.)")
    endif()
    message(FATAL_ERROR "mbpart did not produce ${_f}")
  endif()
endforeach()

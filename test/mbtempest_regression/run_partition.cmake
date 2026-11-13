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

# No --scale_sphere by default: every mesh in this suite is already on the unit sphere.
# SCALE_SPHERE=ON adds it, for the test that mbpart leaves the coordinates untouched (it once
# moved most of them by an ulp or two on the way back to the slave's radius, which broke the
# serial-vs-parallel compares). --project_on_sphere only transforms a copy of the coordinates
# for the partition computation and leaves the file untouched.
set(_scale "")
if(SCALE_SPHERE)
  set(_scale --scale_sphere)
endif()
execute_process(
  COMMAND ${MBPART} ${NPROCS} -z RCB ${TARGET} ${OUTPUT_TARGET}
          --inferred ${SOURCE}
          --inferred_output ${OUTPUT_INFERRED}
          --project_on_sphere 2 --recompute_rcb_box ${_scale}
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

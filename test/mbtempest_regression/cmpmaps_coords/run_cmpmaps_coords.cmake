# Builds two map files from CDL with ncgen and compares them with mbcmpmaps -t 0 -a.
# Required: NCGEN, MBCMPMAPS, CDL1, CDL2, WORKDIR, PREFIX (unique per test, so concurrent tests
# do not share files), EXPECT (exit code mbcmpmaps must return)
get_filename_component(_n1 ${CDL1} NAME_WE)
get_filename_component(_n2 ${CDL2} NAME_WE)
foreach(_pair "${CDL1};${WORKDIR}/${PREFIX}_${_n1}.nc" "${CDL2};${WORKDIR}/${PREFIX}_${_n2}.nc")
  list(GET _pair 0 _cdl)
  list(GET _pair 1 _nc)
  execute_process(COMMAND ${NCGEN} -o ${_nc} ${_cdl} RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "ncgen failed on ${_cdl}")
  endif()
endforeach()
execute_process(COMMAND ${MBCMPMAPS} -i ${WORKDIR}/${PREFIX}_${_n1}.nc -j ${WORKDIR}/${PREFIX}_${_n2}.nc -t 0 -a
                RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _out)
message("${_out}")
if(NOT _rc EQUAL EXPECT)
  message(FATAL_ERROR "mbcmpmaps returned ${_rc}, expected ${EXPECT}")
endif()
